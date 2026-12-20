#!/usr/bin/env python3
"""ts_s2_pedestal_states.py -- S2 of the timing_states plan: discrete pedestal states per PbWO4 module and run.

D7 (ts_common.discreteness, kind 'ped') on the SCAN `ch_ped` per (module, run) and per (module, run, split).

Row selection (decided after reading pileup_rates.py): SCAN keeps only channels with a fitted pulse >= 10 ADC, so every
row has a pulse in the record.  ch_ped = the 2-sigma-clipped mean of the first 30 samples + dped (the fitted baseline
offset, clipped to +-1 sigma on the main rows).  A pulse (or the tail of one before sample 0) inside the 30 samples biases
the mean up and is what a dped at the +-1 sigma clip signals.  The clean sample is therefore PbWO4 rows with ch_k == 1
(no second pulse found anywhere in the record); the pulse-in-window bias of an unseen earlier pulse remains and is read
through the clip fraction per state.  Must-report modules also get the all-rows cell (k_all_rows) as a cross-check.
Split of a row: SCAN has no ev_split; the n_splits - 1 largest gaps of the monotonic ev_number are the split boundaries
(verified identical to BSCAN ev_split on all 13 runs; re-checked at run time when the BSCAN npz exists).
Clip fraction: |ch_dped| / ch_sig >= 0.999 (the definition of pileup_rates.py:2058), per posterior state (>= 0.8).
ch_nclip is the number of overflow samples of the record, unrelated to the dped clip.

Cost control: per-split cells are computed only when the run-level cell is multi-state (needed for split_dependent)
and for the must-report modules; per-split cells below 2000 rows are `insufficient`.

USAGE   python3 ts_s2_pedestal_states.py [--parallel 8] [--runs R ...] [--s1-tsv PATH] [--cache]
Outputs ts_S2_pedestal_states_20261121.pdf / .tsv here; per-run caches output/timing_states/s2_<run>.pkl.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import pickle
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ts_common as C

HERE = C.HERE
PDF = os.path.join(HERE, f"ts_S2_pedestal_states_{C.STAMP}.pdf")
TSV = os.path.join(HERE, f"ts_S2_pedestal_states_{C.STAMP}.tsv")
S1_TSV = os.path.join(HERE, f"ts_S1_cluster_rf_states_{C.STAMP}.tsv")
MAP_FILE = os.path.join(C.PYS, "..", "..", "database", "hycal_map.json")
MIN_ROWS = 2000
CLIP = 0.999            # |dped| / sig at the +-1 sigma clip (pileup_rates.py:2058)
N_PLOT = 4000
COLS = ["run", "run_type", "module", "split", "n", "n_used", "frac_drop", "status", "k", "sig_ped", "mu_c",
        "centres_rel", "centres_abs", "seps", "weights", "weight_lo", "weight_hi", "widths", "dbic",
        "robust_sigma", "kurtosis", "frac_clip", "frac_clip_by_state", "n_split_enough", "n_split_k2",
        "split_dependent", "k_all_rows", "n_all_rows", "k_floor1", "dbic_best", "reject", "floor_adc", "flagged_s1"]


def split_of(ev_number, n_splits):
    """Split index per event: boundaries at the n_splits - 1 largest gaps of the monotonic ev_number."""
    ev = np.asarray(ev_number)
    if n_splits <= 1 or ev.size < 2:
        return np.zeros(ev.size, np.int64)
    cut = np.sort(np.argsort(-np.diff(ev), kind="stable")[:n_splits - 1])
    return np.searchsorted(cut, np.arange(ev.size), side="left").astype(np.int64)


def cell_row(ped, sig_ped, dsig=None, min_rows=MIN_ROWS):
    """D7 on one cell.  Returns (row dict, Cell or None).  Rows below min_rows are `insufficient` and not fitted."""
    n = int(np.isfinite(ped).sum())
    row = dict(n=n, sig_ped=float(sig_ped))
    if n < max(min_rows, 20):
        row.update(status="insufficient", k=0)
        if n < 20:
            return row, None
    cell = C.discreteness(ped, "ped", sig_ped=sig_ped)
    fit = cell.n >= 20
    if not fit:
        return row, None
    if n >= min_rows:
        row["status"] = "multi-state" if cell.k >= 2 else "continuous"
    row.update(n_used=cell.n, frac_drop=1.0 - cell.n / n, k=cell.k, mu_c=cell.mu_c, centres_rel=cell.centres,
               centres_abs=cell.centres_abs, seps=cell.seps, weights=cell.weights, weight_lo=cell.weight_lo,
               weight_hi=cell.weight_hi, widths=cell.widths, dbic=cell.dbic, robust_sigma=cell.robust_sigma,
               kurtosis=cell.kurtosis, dbic_best=float(cell.bic[0] - min(cell.bic[1], cell.bic[2])),
               reject=cell.reject, floor_adc=max(1.0, 2.0 * float(sig_ped)))
    if dsig is not None:
        atclip = np.abs(dsig) >= CLIP
        lab = cell.labels
        row["frac_clip"] = float(atclip[np.isfinite(ped)].mean())
        row["frac_clip_by_state"] = np.array([atclip[lab == i].mean() if (lab == i).any() else np.nan
                                              for i in range(cell.k)])
    return row, cell


def _payload(ped, ev, spl, cell, row, rng):
    """Plot data of one run-level cell: histogram counts, mixture, decimated (event, ped, split)."""
    xc = ped - cell.mu_c
    h, _ = np.histogram(xc, np.arange(-15.0, 15.0 + 0.125, 0.25))
    idx = np.arange(ped.size) if ped.size <= N_PLOT else np.sort(rng.choice(ped.size, N_PLOT, replace=False))
    return dict(h=h, ev=ev[idx], ped=ped[idx], split=spl[idx], mu_c=cell.mu_c, centres=cell.centres,
                weights=cell.weights, widths=cell.widths, n_used=cell.n, k=cell.k, dbic=row.get("dbic", np.nan))


def analyse_module(ped, sig, dped, ev, spl, run, name, must=False, ped_all=None, min_rows=MIN_ROWS):
    """All TSV rows (run level, then per split) and the plot payload of one module-run.

    ped, sig, dped, ev (event number), spl (split index) are the selected rows; ped_all the all-rows pedestals
    (must-report cross-check only)."""
    sig_ped = float(np.median(sig)) if sig.size else np.nan
    dsig = dped / np.maximum(sig, 1e-6)
    base = dict(run=run, run_type=C.RUN_TYPE[run], module=name)
    r, cell = cell_row(ped, sig_ped, dsig, min_rows)
    r.update(base, split="all")
    rows, pay = [r], None
    if cell is not None and (cell.k >= 2 or must):
        pay = _payload(ped, ev, spl, cell, r, np.random.default_rng(0))
    if must:
        r["k_floor1"] = cell_row(ped, 0.0, None, min_rows)[0].get("k", 0)
    if ped_all is not None:
        ra, _ = cell_row(ped_all, sig_ped, None, min_rows)
        r["k_all_rows"], r["n_all_rows"] = ra.get("k", 0), ra["n"]
    if cell is not None and (cell.k >= 2 or must):
        enough = []
        for s in np.unique(spl):
            m = spl == s
            rs, cs = cell_row(ped[m], sig_ped, dsig[m], min_rows)
            rs.update(base, split=int(s))
            rows.append(rs)
            if rs["n"] >= min_rows and cs is not None:
                enough.append(rs["k"])
        r["n_split_enough"] = len(enough)
        r["n_split_k2"] = int(sum(k >= 2 for k in enough))
        r["split_dependent"] = bool(r.get("k", 0) >= 2 and len(enough) >= 2 and all(k == 1 for k in enough))
        if pay is not None:
            pay["split_mu"] = {rs["split"]: rs.get("mu_c", np.nan) for rs in rows[1:]}
    return rows, pay


def analyze_run(run, check_bscan=True):
    t0 = time.time()
    z = np.load(os.path.join(C.PYS, "output", "pileup_rates", "scan", f"run_{run}.npz"), allow_pickle=True)
    need = ("ch_midx", "ch_ev", "ch_k", "ch_ped", "ch_sig", "ch_dped", "ev_number", "splits", "mod_name",
            "mod_pwo4", "mod_b_ref")
    miss = [k for k in need if k not in z.files]
    if miss:
        raise KeyError(f"SCAN run {run} lacks {miss}")      # lighter than C.load_scan: ch_a / ch_t (600 MB) not needed
    midx, cev, ck = z["ch_midx"], z["ch_ev"], z["ch_k"]
    names, pwo4, evn, splits = z["mod_name"], z["mod_pwo4"], z["ev_number"], z["splits"]
    spl_ev = split_of(evn, len(splits))
    chk = ""
    if check_bscan:
        g = glob.glob(C.BSCAN_GLOB % run)
        if g:
            b = np.load(g[0], allow_pickle=True)
            same = np.array_equal(b["ev_number"], evn) and np.array_equal(b["ev_split"], np.asarray(splits)[spl_ev])
            chk = "match" if same else "MISMATCH"
    pw = pwo4[midx]
    sel = pw & (ck == 1)
    n_pw, n_sel = int(pw.sum()), int(sel.sum())
    ped_all_arr = z["ch_ped"]
    ped, sig, dped = z["ch_ped"][sel].astype(np.float64), z["ch_sig"][sel].astype(np.float64), z["ch_dped"][sel].astype(np.float64)
    mi, ev_row = midx[sel], cev[sel]
    order = np.argsort(mi, kind="stable")
    mi_s = mi[order]
    bounds = np.searchsorted(mi_s, np.arange(len(names) + 1))
    must = set(C.must_report())
    # all-rows pedestals of the must-report modules (cross-check)
    allrows = {}
    for nm in must:
        j = np.flatnonzero(names == nm)
        if j.size:
            allrows[nm] = ped_all_arr[(midx == j[0]) & pw].astype(np.float64)
    rows, pays = [], {}
    for j in np.flatnonzero(pwo4):
        sl = order[bounds[j]:bounds[j + 1]]
        nm = str(names[j])
        im = nm in must
        if sl.size < 20 and not im:
            rows.append(dict(run=run, run_type=C.RUN_TYPE[run], module=nm, split="all", n=int(sl.size), status="insufficient", k=0))
            continue
        evs = evn[ev_row[sl]]
        rr, pay = analyse_module(ped[sl], sig[sl], dped[sl], evs, spl_ev[ev_row[sl]], run, nm, im,
                                 allrows.get(nm), MIN_ROWS)
        rows.extend(rr)
        if pay is not None:
            pays[nm] = pay
    return dict(run=run, rows=rows, pays=pays, n_pwo4_rows=n_pw, n_sel=n_sel, n_splits=len(splits), split_check=chk,
                wall=time.time() - t0)


def _load_run(run, use_cache):
    p = os.path.join(C.CACHE, f"s2_{run}.pkl")
    if use_cache and os.path.exists(p):
        with open(p, "rb") as fh:
            return pickle.load(fh)
    o = analyze_run(run)
    os.makedirs(C.CACHE, exist_ok=True)
    with open(p, "wb") as fh:
        pickle.dump(o, fh)
    return o


def _fmt(v, f="{:.3f}"):
    if v is None:
        return ""
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (list, tuple, np.ndarray)):
        return ";".join(f.format(x) for x in v)
    if isinstance(v, (float, np.floating)):
        return "" if not np.isfinite(v) else f.format(v)
    return str(v)


def write_tsv(rows, path=TSV):
    with open(path, "w") as fh:
        fh.write("# S2 pedestal states (D7 on SCAN ch_ped, PbWO4 rows with ch_k == 1; ped in ADC; split blank/all = run level;"
                 " lists are ';'-joined sorted by weight; frac_clip = |dped|/sig >= 0.999)\n")
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r.get(c), "{:.4f}" if c in ("weights", "weight_lo", "weight_hi", "frac_clip_by_state",
                                                             "frac_drop", "frac_clip") else "{:.3f}")
                               if c not in ("n", "n_used", "k", "n_split_enough", "n_split_k2", "k_all_rows", "n_all_rows", "k_floor1")
                               else ("" if r.get(c) is None else str(r.get(c))) for c in COLS) + "\n")


def s1_flags(path):
    """{(run, module): bool} from the S1 TSV (flagged = any-d raw k >= 2), or None when absent."""
    if not os.path.exists(path):
        return None
    out = {}
    with open(path) as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    hdr = lines[0].rstrip("\n").split("\t")
    ir, im, ifl = hdr.index("run"), hdr.index("module"), hdr.index("flagged")
    for ln in lines[1:]:
        f = ln.rstrip("\n").split("\t")
        if len(f) <= max(ir, im, ifl):
            continue
        key = (int(f[ir]), f[im])
        out[key] = out.get(key, False) or f[ifl].strip().lower() in ("true", "1")
    return out


def summarize(rows, s1):
    """Per run type counts for page 1 and the console."""
    out = {}
    for rt in dict.fromkeys(C.RUN_TYPE[r] for r in C.RUNS):
        rr = [r for r in rows if r["run_type"] == rt and r["split"] == "all"]
        multi = [r for r in rr if r["status"] == "multi-state"]
        sd = [r for r in multi if r.get("split_dependent")]
        d = dict(n=len(rr), insufficient=sum(r["status"] == "insufficient" for r in rr),
                 continuous=sum(r["status"] == "continuous" for r in rr), multi=len(multi), split_dep=len(sd),
                 k3=sum(r.get("k") == 3 for r in multi))
        if s1 is None:
            d["overlap"] = None
        else:
            fl = {(r["run"], r["module"]) for r in rr if s1.get((r["run"], r["module"]))}
            mm = {(r["run"], r["module"]) for r in multi}
            d["overlap"] = (len(mm & fl), len(mm), len(fl))
        out[rt] = d
    return out


def top_multi(rows, rt, n=10):
    rr = [r for r in rows if r["run_type"] == rt and r["split"] == "all" and r["status"] == "multi-state"]
    return sorted(rr, key=lambda r: -r["dbic"])[:n]


def _draw_cell(ax_h, ax_e, pay, title):
    xs = np.arange(-15.0, 15.0 + 0.125, 0.25)
    ctr = 0.5 * (xs[1:] + xs[:-1])
    ax_h.step(ctr + pay["mu_c"], pay["h"], where="mid", color="0.3", lw=0.8)
    tot = np.zeros_like(ctr)
    for w, c, s in zip(pay["weights"], pay["centres"], pay["widths"]):
        g = pay["n_used"] * w * 0.25 * np.exp(-0.5 * ((ctr - c) / s) ** 2) / (s * np.sqrt(2 * np.pi))
        ax_h.plot(ctr + pay["mu_c"], g, lw=0.8)
        tot += g
    ax_h.plot(ctr + pay["mu_c"], tot, "r", lw=0.8)
    ax_h.set_title(title, fontsize=6.5)
    ax_h.tick_params(labelsize=6)
    sp = pay["split"]
    ax_e.scatter(pay["ev"], pay["ped"], c=sp, s=0.5, cmap="tab10", vmin=0, vmax=9)
    ax_e.tick_params(labelsize=6)
    ax_e.set_ylim(pay["mu_c"] - 15, pay["mu_c"] + 15)


def write_pdf(res, rows, summ, s1_path, s1, top_n=20):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    by_run = {o["run"]: o for o in res}
    runs_ = [r for r in C.RUNS if r in by_run]
    types = list(dict.fromkeys(C.RUN_TYPE[r] for r in runs_))
    must = C.must_report()
    with PdfPages(PDF) as pdf:
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.04, 0.96, f"S2 pedestal states ({C.STAMP}): D7 on SCAN ch_ped, PbWO4 rows with ch_k == 1", fontsize=12,
                 weight="bold", va="top")
        hdr = f"{'run type':<14} {'module-runs':>11} {'insuff.':>8} {'continuous':>10} {'multi-state':>11} {'(k=3)':>6} {'split-dep only':>14} {'overlap with S1 flagged':>40}"
        lines = [hdr]
        for rt in types:
            d = summ[rt]
            ov = "overlap n/a (S1 TSV absent)" if d["overlap"] is None else \
                f"{d['overlap'][0]} of {d['overlap'][1]} multi-state are S1-flagged ({d['overlap'][2]} S1-flagged)"
            lines.append(f"{rt:<14} {d['n']:>11} {d['insufficient']:>8} {d['continuous']:>10} {d['multi']:>11} {d['k3']:>6} {d['split_dep']:>14}  {ov}")
        fig.text(0.04, 0.88, "\n".join(lines), family="monospace", fontsize=6.8, va="top")
        sel_lines = ["Per run: PbWO4 rows / rows with ch_k == 1 kept / splits / split-map check vs BSCAN ev_split"]
        for r in runs_:
            o = by_run[r]
            sel_lines.append(f"  {r} {C.RUN_TYPE[r]:<14} {o['n_pwo4_rows']:>9} {o['n_sel']:>9} ({100 * o['n_sel'] / max(o['n_pwo4_rows'], 1):.1f} %) "
                             f"{o['n_splits']:>2} splits  {o['split_check'] or 'n/a'}")
        fig.text(0.04, 0.62, "\n".join(sel_lines), family="monospace", fontsize=6.8, va="top")
        fig.text(0.04, 0.30, "multi-state: D7 k >= 2 on the module-run ch_ped (>= 2000 rows); split-dep only: every per-split cell with >= 2000 rows is k = 1\n"
                 "(levels differ between splits); per-split cells are fitted only for run-level multi-state modules and the must-report modules.\n"
                 "Rows outside the module-run median +- 15 ADC are dropped by the helper (frac_drop in the TSV).\n"
                 "ch_ped includes dped (|dped| <= 1 sigma clip); frac_clip_by_state = share of rows at the clip per posterior state.", fontsize=7.5, va="top")
        pdf.savefig(fig)
        plt.close(fig)
        # must-report pages: per run type and module, per run histogram with mixture + ped vs event
        for rt in types:
            rr = [r for r in runs_ if C.RUN_TYPE[r] == rt]
            for nm in must:
                fig, ax = plt.subplots(len(rr), 2, figsize=(11, 2.2 * len(rr) + 0.6), squeeze=False)
                fig.suptitle(f"{nm}: ch_ped per run, {rt} (left: histogram + mixture, right: ch_ped vs event number, colour = split)",
                             fontsize=8)
                for i, r in enumerate(rr):
                    pay = by_run[r]["pays"].get(nm)
                    row = next((x for x in rows if x["run"] == r and x["module"] == nm and x["split"] == "all"), None)
                    if pay is None:
                        ax[i, 0].text(0.1, 0.5, f"run {r}: no data", transform=ax[i, 0].transAxes)
                        continue
                    ttl = (f"run {r} n={row['n']} k={row['k']} {row['status']} centres {_fmt(row['centres_abs'])} "
                           f"w {_fmt(row['weights'], '{:.2f}')} dBIC {_fmt(row['dbic'], '{:.1f}')}")
                    _draw_cell(ax[i, 0], ax[i, 1], pay, ttl)
                fig.tight_layout(rect=(0, 0, 1, 0.96))
                pdf.savefig(fig)
                plt.close(fig)
        # multi-state pages (non must-report), top by dbic per run type
        for rt in types:
            items = [r for r in top_multi(rows, rt, 10 ** 6) if r["module"] not in must and r["module"] in by_run[r["run"]]["pays"]][:top_n]
            for p0 in range(0, len(items), 4):
                chunk = items[p0:p0 + 4]
                fig, ax = plt.subplots(len(chunk), 2, figsize=(11, 2.3 * len(chunk) + 0.6), squeeze=False)
                fig.suptitle(f"multi-state pedestals, {rt}, ranks {p0 + 1}-{p0 + len(chunk)} by dBIC", fontsize=8)
                for i, row in enumerate(chunk):
                    pay = by_run[row["run"]]["pays"][row["module"]]
                    ttl = (f"{row['module']} run {row['run']} n={row['n']} k={row['k']} centres {_fmt(row['centres_abs'])} "
                           f"w {_fmt(row['weights'], '{:.2f}')} dBIC {row['dbic']:.0f} sd={row.get('split_dependent')}")
                    _draw_cell(ax[i, 0], ax[i, 1], pay, ttl)
                fig.tight_layout(rect=(0, 0, 1, 0.96))
                pdf.savefig(fig)
                plt.close(fig)
        # HyCal map of k, per run type, one panel per run
        geo = {e["n"]: e["geo"] for e in json.load(open(MAP_FILE)) if e["t"] == "PbWO4"}
        colors = {0: "#d0d0d0", 1: "#9ecae1", 2: "#e6550d", 3: "#7f0000"}
        for rt in types:
            rr = [r for r in runs_ if C.RUN_TYPE[r] == rt]
            fig, axs = plt.subplots(1, len(rr), figsize=(4.2 * len(rr), 4.6), squeeze=False)
            fig.suptitle(f"pedestal-state k per PbWO4 module, {rt} (grey insufficient, blue k=1, orange k=2, dark red k=3)", fontsize=8)
            for ax, r in zip(axs[0], rr):
                kmap = {x["module"]: x.get("k", 0) for x in rows if x["run"] == r and x["split"] == "all"}
                pat, col = [], []
                for nm, g in geo.items():
                    pat.append(Rectangle((g["x"] - g["sx"] / 2, g["y"] - g["sy"] / 2), g["sx"], g["sy"]))
                    col.append(colors[min(kmap.get(nm, 0), 3)])
                ax.add_collection(PatchCollection(pat, facecolors=col, edgecolors="0.5", linewidths=0.2))
                xs = [g["x"] for g in geo.values()]
                ys = [g["y"] for g in geo.values()]
                ax.set_xlim(min(xs) - 25, max(xs) + 25)
                ax.set_ylim(min(ys) - 25, max(ys) + 25)
                ax.set_aspect("equal")
                ax.set_title(f"run {r}", fontsize=7)
                ax.tick_params(labelsize=6)
            fig.tight_layout(rect=(0, 0, 1, 0.94))
            pdf.savefig(fig)
            plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--parallel", type=int, default=8)
    ap.add_argument("--runs", type=int, nargs="*", default=C.RUNS)
    ap.add_argument("--s1-tsv", default=S1_TSV)
    ap.add_argument("--cache", action="store_true", help="reuse output/timing_states/s2_<run>.pkl when present")
    a = ap.parse_args()
    t0 = time.time()
    import multiprocessing as mp
    with mp.get_context("spawn").Pool(min(a.parallel, len(a.runs))) as pool:
        res = pool.starmap(_load_run, [(r, a.cache) for r in a.runs])
    t_fit = time.time() - t0
    s1 = s1_flags(a.s1_tsv)
    rows = []
    for o in res:
        rows.extend(o["rows"])
    for r in rows:
        if r["split"] == "all":
            r["flagged_s1"] = None if s1 is None else bool(s1.get((r["run"], r["module"]), False))
    write_tsv(rows)
    summ = summarize(rows, s1)
    write_pdf(res, rows, summ, a.s1_tsv, s1)
    print(f"wall {t_fit:.0f} s analysis (8 procs), {time.time() - t0:.0f} s total")
    for o in res:
        print(f"run {o['run']}: PbWO4 rows {o['n_pwo4_rows']} kept(ch_k==1) {o['n_sel']} ({100 * o['n_sel'] / max(o['n_pwo4_rows'], 1):.1f} %), "
              f"splits {o['n_splits']}, split-map vs BSCAN {o['split_check'] or 'n/a'}, worker {o['wall']:.0f} s")
    for rt, d in summ.items():
        ov = "overlap n/a (S1 TSV absent)" if d["overlap"] is None else f"overlap with S1 flagged {d['overlap']}"
        print(f"[{rt}] module-runs {d['n']} insufficient {d['insufficient']} continuous {d['continuous']} multi-state {d['multi']} "
              f"(k=3 {d['k3']}) split-dependent {d['split_dep']}; {ov}")
    tot = [r for r in rows if r["split"] == "all" and r.get("n_used")]
    n_in, n_drop = sum(r["n"] for r in tot), sum(r["n"] - r["n_used"] for r in tot)
    print(f"rows dropped outside median +-15 ADC: {n_drop} of {n_in} ({100 * n_drop / max(n_in, 1):.3f} %) over fitted run-level cells")
    for nm in C.must_report():
        for r in rows:
            if r["module"] == nm and r["split"] == "all":
                print(f"MUST {nm} run {r['run']} n={r['n']} k={r.get('k')} {r['status']} centres_abs={_fmt(r.get('centres_abs'))} "
                      f"w={_fmt(r.get('weights'), '{:.3f}')} seps={_fmt(r.get('seps'))} dbic={_fmt(r.get('dbic'), '{:.1f}')} "
                      f"rsig={_fmt(r.get('robust_sigma'))} k_all={r.get('k_all_rows')} split_dep={r.get('split_dependent')} "
                      f"clip_by_state={_fmt(r.get('frac_clip_by_state'), '{:.3f}')}")
    for rt in summ:
        print(f"[{rt}] top 10 by dBIC:")
        for r in top_multi(rows, rt, 10):
            print(f"   {r['module']} run {r['run']} n={r['n']} k={r['k']} dbic={r['dbic']:.0f} centres={_fmt(r['centres_abs'])} "
                  f"w={_fmt(r['weights'], '{:.2f}')} sd={r.get('split_dependent')}")


if __name__ == "__main__":
    main()
