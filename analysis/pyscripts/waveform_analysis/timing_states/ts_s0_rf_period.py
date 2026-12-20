#!/usr/bin/env python3
"""ts_s0_rf_period.py -- S0 of the timing_states plan: RF period, TDC edge convention, fold checks.

Per BSCAN run and split (the splits listed in the run's BSCAN npz):
  1. RF dump (TDC only, rf_time_dump.process_split) cached under output/timing_states/rf/ (stage `dump`, parallel).
  2. P_meas from the A edges and from the B edges (D6), errors, edge and gap counts, join rate to the BSCAN events.
  3. Hit-level walk test: PbWO4 hits (not h_extra, h_k == 1, h_a >= 100 ADC; clusters arrive in S1) with
     phi = fold(t_hit - t_nearest_A, P) under P = 4.008 and P = P_meas of the split; circular mean in bins of
     d = t_hit - t_nearest (16 ns) and of t_hit position in the FADC window (20 ns); weighted slope.
  4. Nearest-vs-next test: delta = fold(t - t_next, P) - fold(t - t_near, P) re-folded (zero by construction
     when the nearest edge is the next one, so statistics are given for the subset whose nearest edge is the previous).
  5. Missing edges: spacings > 136 ns of consecutive A edges (implied missing edges) and hits with no next / previous edge.
Groups: all PbWO4 hits, and the must-report modules (must_report.txt).

USAGE   python3 ts_s0_rf_period.py [dump|analyze|report|all] [--parallel N] [--runs R ...]
Outputs  ts_S0_rf_period_20261121.pdf / .tsv here; caches output/timing_states/ (not for git).
"""
from __future__ import annotations

import argparse
import os
import pickle
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ts_common as C

TSV = os.path.join(C.HERE, f"ts_S0_rf_period_{C.STAMP}.tsv")
PDF = os.path.join(C.HERE, f"ts_S0_rf_period_{C.STAMP}.pdf")
DB, DR = 0.001, 0.3                      # delta histogram: 1 ps bins over +-0.3 ns
DNB = int(round(2 * DR / DB))
WD_EDGES = np.linspace(-64.0, 64.0, 9)   # d = t - t_near bins (16 ns)
WT_EDGES = np.linspace(130.0, 190.0, 13) # window position bins (5 ns over 130-190; the plan's 20 ns bins leave one populated bin, hits sit at 146-173 ns)
A_MIN = 100.0


def splits_of(run):
    return [int(s) for s in C.load_bscan(run)["splits"]]


def all_jobs(runs):
    return [(C.evio_path(r, s), C.RF_DIR) for r in runs for s in splits_of(r) if not os.path.exists(C.rf_path(r, s))]


def stage_dump(runs, parallel):
    sys.path.insert(0, C.PYS)
    import rf_time_dump as RFD
    todo = all_jobs(runs)
    print(f"[dump] {len(todo)} split(s) to dump", flush=True)
    t0 = time.monotonic()
    if parallel <= 1:
        res = [RFD._job(a) for a in todo]
    else:
        import multiprocessing as mp
        with mp.get_context("spawn").Pool(parallel) as pool:
            res = list(pool.imap_unordered(RFD._job, todo))
    bad = [r for r in res if r.startswith("[FAIL]")]
    for r in bad:
        print(r)
    print(f"[dump] done, {len(bad)} failed, wall {time.monotonic() - t0:.1f} s", flush=True)
    return len(bad)


def _bin_stats(x, edges, ang, P):
    """per bin: n, sum sin, sum cos of the phase angle."""
    ib = np.digitize(x, edges) - 1
    ok = (ib >= 0) & (ib < len(edges) - 1)
    n = np.bincount(ib[ok], minlength=len(edges) - 1).astype(np.float64)
    s = np.bincount(ib[ok], weights=np.sin(ang[ok]), minlength=len(edges) - 1)
    c = np.bincount(ib[ok], weights=np.cos(ang[ok]), minlength=len(edges) - 1)
    return n, s, c


def analyze_run(run):
    """All S0 per-split numbers and per-group walk/delta accumulators of one run; cached as a pickle.

    Pass 1 per split: RF numbers, nearest/next edge of every selected hit (kept in memory).  Between the passes the
    circular mean mu_m of phi per module is taken over the run (each module has its own phase, the TCAL offset is not
    applied, so a sum over modules would be uniform).  Pass 2: walk and delta accumulators, phi re-centred by mu_m.
    """
    cp = os.path.join(C.CACHE, f"s0_run_{run}.pkl")
    sp_list = splits_of(run)
    if os.path.exists(cp):
        o = pickle.load(open(cp, "rb"))
        if o["splits"] == sp_list and o.get("version") == 2:
            return o
    b = C.load_bscan(run)
    names = [str(n) for n in b["mod_name"]]
    mr = C.must_report()
    groups = {"PbWO4": None}
    for m in mr:
        groups[m] = names.index(m)
    pw = b["mod_pwo4"]
    nmod = len(names)
    hsel = (pw[b["h_mod"]] & ~b["h_extra"] & (b["h_k"] == 1) & (b["h_a"] >= A_MIN) & np.isfinite(b["h_t"]))
    ev_split = b["ev_split"]
    ev_number = b["ev_number"].astype(np.int64)
    h_ev = b["h_ev"]
    h_split = ev_split[h_ev]
    rows, store = [], {}
    msin = {l: np.zeros(nmod) for l in ("fix", "meas")}
    mcos = {l: np.zeros(nmod) for l in ("fix", "meas")}
    for s in sp_list:
        rf = C.rf_dump(run, s)
        bi = np.flatnonzero(ev_split == s)
        rf_ev = rf["ev_num"]
        pos = np.minimum(np.searchsorted(rf_ev, ev_number[bi]), len(rf_ev) - 1)
        join = rf_ev[pos] == ev_number[bi]
        pa, pb = C.period(rf, 0), C.period(rf, 8)
        evA, tA = C.rf_edges(rf, 0)
        nA = np.bincount(evA, minlength=len(rf_ev))
        nB = int((rf["rf_ch"] == 8).sum())
        P_s = pa["P"]
        k = np.flatnonzero(hsel & (h_split == s))
        ev_rank = np.searchsorted(rf_ev, ev_number[h_ev[k]])
        ok = (ev_rank < len(rf_ev))
        ok[ok] = rf_ev[ev_rank[ok]] == ev_number[h_ev[k]][ok]
        k, ev_rank = k[ok], ev_rank[ok]
        t = b["h_t"][k].astype(np.float64)
        mod = b["h_mod"][k].astype(np.int64)
        tn, tx, miss = C.nearest_next(t, ev_rank, evA, tA)
        good = np.isfinite(tn)
        store[s] = (t[good], tn[good], tx[good], mod[good], P_s)
        for label, P in (("fix", C.P_FIX), ("meas", P_s)):
            ang = 2 * np.pi * C.fold(t[good] - tn[good], P) / P
            msin[label] += np.bincount(mod[good], weights=np.sin(ang), minlength=nmod)
            mcos[label] += np.bincount(mod[good], weights=np.cos(ang), minlength=nmod)
        rows.append(dict(level="split", run=run, split=s, module="", n_dump=len(rf_ev), n_bscan=len(bi),
                         join_rate=float(join.mean()), frac_ev_A=float((nA[pos[join]] >= 1).mean()),
                         A_per_ev=pa["n_edges"] / len(rf_ev), B_per_ev=nB / len(rf_ev),
                         P_A=pa["P"], err_A=pa["err"], n_sp_A=pa["n"], P_B=pb["P"], err_B=pb["err"], n_sp_B=pb["n"],
                         gap_A=pa["n_gap"], short_A=pa["n_short"], gap_B=pb["n_gap"], short_B=pb["n_short"],
                         miss_edge_frac_A=pa["n_gap"] / max(pa["n_gap"] + pa["n"], 1),
                         miss_edge_frac_B=pb["n_gap"] / max(pb["n_gap"] + pb["n"], 1),
                         n_hits=int(k.size), no_prev_frac=float(np.isnan(tp_of(t, ev_rank, evA, tA)).mean()) if k.size else np.nan,
                         no_next_frac=float(np.isnan(tx).mean()) if k.size else np.nan,
                         miss_hit_frac=float(miss.mean()) if k.size else np.nan,
                         elapsed_s=float(rf["elapsed_s"])))
    mu_m = {l: np.arctan2(msin[l], mcos[l]) for l in msin}      # radians, per module
    acc = {g: {} for g in groups}
    for row, s in zip(rows, sp_list):
        t, tn, tx, mod, P_s = store[s]
        has_next = np.isfinite(tx)
        nn = has_next & (tx != tn)
        for g, mi in groups.items():
            sel = np.ones(t.size, bool) if mi is None else mod == mi
            if not sel.any():
                continue
            tt, near, nxt, md = t[sel], tn[sel], tx[sel], mod[sel]
            hn = has_next[sel]
            nns = nn[sel]
            for label, P in (("fix", C.P_FIX), ("meas", P_s)):
                phi = C.fold(tt - near, P)
                ang = 2 * np.pi * phi / P - mu_m[label][md]
                dlt = C.delta_next(tt[hn], near[hn], nxt[hn], P)
                x = acc[g].setdefault(label, dict(
                    walk_d=[np.zeros(len(WD_EDGES) - 1) for _ in range(3)],
                    walk_t=[np.zeros(len(WT_EDGES) - 1) for _ in range(3)],
                    delta_nn=np.zeros(DNB, np.int64), delta_all=np.zeros(DNB, np.int64),
                    n=0, delta_nn_n=0, sum_sin=0.0, sum_cos=0.0, Pw=0.0))
                for w, edges, xv in (("walk_d", WD_EDGES, tt - near), ("walk_t", WT_EDGES, tt)):
                    for i, v in enumerate(_bin_stats(xv, edges, ang, P)):
                        x[w][i] += v
                x["delta_nn"] += np.histogram(dlt[nns[hn]], bins=DNB, range=(-DR, DR))[0]
                x["delta_all"] += np.histogram(dlt, bins=DNB, range=(-DR, DR))[0]
                x["n"] += int(sel.sum())
                x["delta_nn_n"] += int(nns.sum())
                x["sum_sin"] += float(np.sin(ang).sum())
                x["sum_cos"] += float(np.cos(ang).sum())
                x["Pw"] += P * int(sel.sum())
                if g == "PbWO4":
                    row[f"delta_nn_n_{label}"] = int(nns.sum())
                    row.update(delta_stats(np.histogram(dlt[nns[hn]], bins=DNB, range=(-DR, DR))[0], f"dnn_{label}"))
                    row.update(delta_stats(np.histogram(dlt, bins=DNB, range=(-DR, DR))[0], f"dall_{label}"))
        print(f"[s0] run {run} split {s}: P_A {row['P_A']:.7f}+-{row['err_A']:.7f} P_B {row['P_B']:.7f}+-{row['err_B']:.7f} "
              f"join {row['join_rate']:.5f} hits {row['n_hits']} no_prev {row['no_prev_frac']:.3f}", flush=True)
    mu_ps = {l: {n: float(mu_m[l][i] * (C.P_FIX if l == "fix" else np.mean([store[s][4] for s in sp_list])) / (2 * np.pi) * 1e3)
                 for n, i in ((m, names.index(m)) for m in mr)} for l in mu_m}
    o = dict(run=run, splits=sp_list, rows=rows, acc=acc, groups=list(groups), mu_ps=mu_ps, version=2)
    pickle.dump(o, open(cp, "wb"))
    return o


def tp_of(t, evk, ev_a, ta):
    """previous edge (NaN if none) of times t, same keyed searchsorted as nearest_next."""
    K = ev_a.astype(np.float64) * C.KEY + ta
    i = np.searchsorted(K, np.asarray(evk, np.int64) * C.KEY + t) - 1
    ok = (i >= 0) & (ev_a[np.clip(i, 0, len(K) - 1)] == evk)
    return np.where(ok, ta[np.clip(i, 0, len(K) - 1)], np.nan)


def hist_centres():
    return -DR + DB * (np.arange(DNB) + 0.5)


def delta_stats(h, pre):
    """mean, rms, median, p16, p84 (ps) and the discrete peak values (ps) of a delta histogram."""
    n = h.sum()
    if n == 0:
        return {f"{pre}_{k}": np.nan for k in ("mean_ps", "rms_ps", "med_ps", "p16_ps", "p84_ps")} | {f"{pre}_peaks_ps": ""}
    x = hist_centres() * 1e3
    mean = (h * x).sum() / n
    rms = np.sqrt((h * (x - mean) ** 2).sum() / n)
    cdf = np.cumsum(h) / n
    q = lambda p: float(np.interp(p, cdf, x))
    from scipy.signal import find_peaks
    from scipy.ndimage import gaussian_filter1d
    hs = gaussian_filter1d(h.astype(float), 3.0)
    pk, _ = find_peaks(hs, prominence=0.05 * hs.max())
    pk = pk[np.argsort(hs[pk])[::-1]][:4]
    return {f"{pre}_mean_ps": float(mean), f"{pre}_rms_ps": float(rms), f"{pre}_med_ps": q(0.5),
            f"{pre}_p16_ps": q(0.16), f"{pre}_p84_ps": q(0.84),
            f"{pre}_peaks_ps": ";".join(f"{x[i]:.0f}({hs[i] / hs.sum():.2f})" for i in pk)}


def walk_curve(stats, P):
    """circular mean per bin (ps) and error (ps) from (n, sum sin, sum cos)."""
    n, s, c = stats
    with np.errstate(all="ignore"):
        R = np.hypot(s, c) / n
        mu = np.arctan2(s, c) * P / (2 * np.pi)
        err = np.sqrt(-2 * np.log(R)) * P / (2 * np.pi) / np.sqrt(n)
    return mu * 1e3, err * 1e3


def slope_fit(stats, edges, P):
    """weighted linear slope of the binned circular mean vs bin centre, in ps/ns, with its error."""
    mu, err = walk_curve(stats, P)
    x = 0.5 * (edges[1:] + edges[:-1])
    ok = np.isfinite(mu) & np.isfinite(err) & (err > 0) & (stats[0] >= 0.05 * stats[0].max())
    if ok.sum() < 3:
        return np.nan, np.nan
    w = 1 / err[ok] ** 2
    xm = (w * x[ok]).sum() / w.sum()
    sxx = (w * (x[ok] - xm) ** 2).sum()
    sl = (w * (x[ok] - xm) * mu[ok]).sum() / sxx
    return float(sl), float(1 / np.sqrt(sxx))


def run_rows(o):
    """run-level and run x module rows from the accumulators; split rows are in o['rows']."""
    P_runs = {}
    sp = o["rows"]
    wA = np.array([r["n_sp_A"] for r in sp], float)
    wB = np.array([r["n_sp_B"] for r in sp], float)
    PA = float((np.array([r["P_A"] for r in sp]) * wA).sum() / wA.sum())
    PB = float((np.array([r["P_B"] for r in sp]) * wB).sum() / wB.sum())
    eA = float(np.sqrt((((np.array([r["err_A"] for r in sp]) * wA) ** 2).sum()) / wA.sum() ** 2))
    eB = float(np.sqrt((((np.array([r["err_B"] for r in sp]) * wB) ** 2).sum()) / wB.sum() ** 2))
    out = []
    for g in o["groups"]:
        a = o["acc"][g]
        if "fix" not in a:
            continue
        row = dict(level="run" if g == "PbWO4" else "run_module", run=o["run"], split="", module="" if g == "PbWO4" else g)
        if g == "PbWO4":
            row.update(P_A=PA, err_A=eA, n_sp_A=int(wA.sum()), P_B=PB, err_B=eB, n_sp_B=int(wB.sum()),
                       gap_A=sum(r["gap_A"] for r in sp), short_A=sum(r["short_A"] for r in sp),
                       gap_B=sum(r["gap_B"] for r in sp), short_B=sum(r["short_B"] for r in sp),
                       n_dump=sum(r["n_dump"] for r in sp), n_bscan=sum(r["n_bscan"] for r in sp),
                       join_rate=sum(r["join_rate"] * r["n_bscan"] for r in sp) / sum(r["n_bscan"] for r in sp),
                       n_hits=sum(r["n_hits"] for r in sp), elapsed_s=sum(r["elapsed_s"] for r in sp))
            row["miss_edge_frac_A"] = row["gap_A"] / max(row["gap_A"] + row["n_sp_A"], 1)
            row["miss_edge_frac_B"] = row["gap_B"] / max(row["gap_B"] + row["n_sp_B"], 1)
            for key in ("no_prev_frac", "miss_hit_frac"):
                row[key] = sum(r[key] * r["n_hits"] for r in sp) / max(row["n_hits"], 1)
            row["no_next_frac"] = sum(r["no_next_frac"] * r["n_hits"] for r in sp) / max(row["n_hits"], 1)
        row["n_hits_used"] = a["fix"]["n"]
        for label, P in (("fix", C.P_FIX), ("meas", PA)):
            x = a[label]
            row[f"mu_c_{label}_ps"] = float(np.arctan2(x["sum_sin"], x["sum_cos"]) * P / (2 * np.pi) * 1e3)
            row[f"R_{label}"] = float(np.hypot(x["sum_sin"], x["sum_cos"]) / x["n"])
            for w, edges in (("d", WD_EDGES), ("t", WT_EDGES)):
                sl, se = slope_fit(x[f"walk_{w}"], edges, P)
                row[f"slope_{w}_{label}_psns"] = sl
                row[f"slope_{w}_{label}_err"] = se
            row[f"delta_nn_n_{label}"] = x["delta_nn_n"]
            row.update(delta_stats(x["delta_nn"], f"dnn_{label}"))
            row.update(delta_stats(x["delta_all"], f"dall_{label}"))
        if g != "PbWO4":
            row["mu_raw_fix_ps"] = o["mu_ps"]["fix"][g]
            row["mu_raw_meas_ps"] = o["mu_ps"]["meas"][g]
        row["slope_d_pred_fix_psns"] = (PA - C.P_FIX) / C.P_FIX * 1e3
        out.append(row)
    return out


def write_tsv(all_rows):
    cols = []
    for r in all_rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(TSV, "w") as fh:
        fh.write("# ts_s0_rf_period.py 20261121; walk/delta on PbWO4 hits (h_k==1, h_a>=100, not extra); slopes in ps per ns; "
                 "delta in ps (nn = nearest edge is the previous one)\n")
        fh.write("\t".join(cols) + "\n")
        for r in all_rows:
            fh.write("\t".join("" if r.get(c) is None else (f"{r[c]:.9g}" if isinstance(r[c], float) else str(r[c]))
                               for c in cols) + "\n")
    print("wrote", TSV)


def write_pdf(res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    runs = [o["run"] for o in res]
    rr = {o["run"]: {r.get("module", "") or "PbWO4": r for r in run_rows(o)} for o in res}
    with PdfPages(PDF) as pdf:
        fig = plt.figure(figsize=(11, 8.5))
        fig.text(0.04, 0.96, "S0 RF period and edge convention (20261121)", fontsize=13, weight="bold", va="top")
        hdr = f"{'run':>6} {'type':<16} {'P_A [ns]':>17} {'P_B [ns]':>17} {'A-4.008 [ps]':>13} {'walk slope d fix/meas [ps/ns]':>31} {'pred fix':>9} {'delta nn fix/meas mean [ps]':>28} {'miss edge A':>11}"
        lines = [hdr]
        for r in runs:
            x = rr[r]["PbWO4"]
            lines.append(f"{r:>6} {C.RUN_TYPE[r]:<16} {x['P_A']:.5f}+-{x['err_A']:.5f} {x['P_B']:.5f}+-{x['err_B']:.5f} "
                         f"{(x['P_A'] - C.P_FIX) * 1e3:13.1f} {x['slope_d_fix_psns']:+9.3f}+-{x['slope_d_fix_err']:.3f} / "
                         f"{x['slope_d_meas_psns']:+8.3f}+-{x['slope_d_meas_err']:.3f} {x['slope_d_pred_fix_psns']:+9.3f} "
                         f"{x['dnn_fix_mean_ps']:+9.1f} / {x['dnn_meas_mean_ps']:+8.1f} {x['miss_edge_frac_A']:11.2e}")
        fig.text(0.02, 0.9, "\n".join(lines), family="monospace", fontsize=6.3, va="top")
        fig.text(0.04, 0.45, "Walk: circular mean of phi = fold(t_hit - t_nearest_A) in bins of d = t_hit - t_nearest (16 ns), PbWO4 hits.\n"
                 "'pred fix' = (P_meas,A - 4.008)/4.008 x 1000 ps/ns, the slope a pure period mismatch gives under the fixed fold.\n"
                 "delta nn = fold(t - t_next) - fold(t - t_near), events whose nearest edge is the previous one.", fontsize=8, va="top")
        pdf.savefig(fig)
        plt.close(fig)
        # P_meas vs split
        fig, ax = plt.subplots(2, 1, figsize=(11, 8.5), sharex=True)
        xi = 0
        ticks, labs = [], []
        for o in res:
            sp = o["rows"]
            x = np.arange(len(sp)) + xi
            for a, key, col in ((ax[0], "A", "C0"), (ax[0], "B", "C1")):
                a.errorbar(x + (0.15 if key == "B" else -0.15), [r[f"P_{key}"] for r in sp], [r[f"err_{key}"] for r in sp],
                           fmt="o", ms=3, color=col, label=f"P_meas {key}" if xi == 0 else None)
            ax[1].plot(x, [(r["P_A"] - r["P_B"]) * 1e3 for r in sp], "ko", ms=3)
            ticks.append(xi + len(sp) / 2)
            labs.append(str(o["run"]))
            xi += len(sp) + 1
        ax[0].axhline(C.P_FIX, color="r", ls="--", label="4.008 (C++)")
        ax[0].axhline(4.00771, color="g", ls=":", label="4.00771 (notes)")
        ax[0].set_ylabel("P_meas [ns]")
        ax[0].legend(fontsize=7)
        ax[1].axhline(0, color="gray")
        ax[1].set_ylabel("P_A - P_B [ps]")
        ax[1].set_xticks(ticks)
        ax[1].set_xticklabels(labs, fontsize=7)
        ax[1].set_xlabel("run (one point per split)")
        pdf.savefig(fig)
        plt.close(fig)
        # walk curves and delta histograms: run-level sum (all runs) and must-report modules
        for kind in ("walk", "delta"):
            for g in res[0]["groups"]:
                fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
                fig.suptitle(f"{'walk of phi' if kind == 'walk' else 'delta nearest vs next'} : {g}", fontsize=11)
                for o2 in res:
                    a = o2["acc"].get(g, {})
                    if "fix" not in a:
                        continue
                    for j, label in enumerate(("fix", "meas")):
                        P = C.P_FIX if label == "fix" else float(a[label]["Pw"] / a[label]["n"])
                        if kind == "walk":
                            mu, err = walk_curve(a[label]["walk_d"], P)
                            ax[0, j].errorbar(0.5 * (WD_EDGES[1:] + WD_EDGES[:-1]), mu - np.nanmean(mu), err, fmt="-o", ms=2, lw=0.7,
                                              label=str(o2["run"]))
                            mu, err = walk_curve(a[label]["walk_t"], P)
                            ax[1, j].errorbar(0.5 * (WT_EDGES[1:] + WT_EDGES[:-1]), mu - np.nanmean(mu), err, fmt="-o", ms=2, lw=0.7)
                        else:
                            h = a[label]["delta_nn"]
                            ax[0, j].plot(hist_centres() * 1e3, h / max(h.sum(), 1), lw=0.7, label=str(o2["run"]))
                            h = a[label]["delta_all"]
                            ax[1, j].plot(hist_centres() * 1e3, h / max(h.sum(), 1), lw=0.7)
                for j, label in enumerate(("fix 4.008", "P_meas")):
                    if kind == "walk":
                        ax[0, j].set_title(f"fold {label}: vs d = t - t_near [ns]", fontsize=8)
                        ax[1, j].set_title(f"fold {label}: vs t_hit window position [ns]", fontsize=8)
                        ax[0, j].set_ylabel("circ mean - mean [ps]")
                        ax[1, j].set_ylabel("circ mean - mean [ps]")
                    else:
                        ax[0, j].set_title(f"fold {label}: delta, nearest = previous edge [ps]", fontsize=8)
                        ax[1, j].set_title(f"fold {label}: delta, all hits with a next edge [ps]", fontsize=8)
                        ax[1, j].set_yscale("log")
                ax[0, 0].legend(fontsize=5, ncol=2)
                pdf.savefig(fig)
                plt.close(fig)
    print("wrote", PDF)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", nargs="?", default="all", choices=("dump", "analyze", "report", "all"))
    ap.add_argument("--parallel", type=int, default=8)
    ap.add_argument("--runs", type=int, nargs="*", default=C.RUNS)
    a = ap.parse_args()
    os.makedirs(C.RF_DIR, exist_ok=True)
    if a.stage in ("dump", "all"):
        if stage_dump(a.runs, a.parallel):
            sys.exit(1)
    if a.stage in ("analyze", "report", "all"):
        if a.stage != "report":
            import multiprocessing as mp
            with mp.get_context("spawn").Pool(min(a.parallel, 4)) as pool:
                res = pool.map(analyze_run, a.runs)
        else:
            res = [analyze_run(r) for r in a.runs]
        rows = []
        for o in res:
            rows.extend(o["rows"])
            rows.extend(run_rows(o))
        write_tsv(rows)
        write_pdf(res)


if __name__ == "__main__":
    main()
