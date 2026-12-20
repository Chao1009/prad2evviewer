#!/usr/bin/env python3
"""ct_split_dtrf.py -- e-p seed-time phase against the RF, EVIO split by EVIO split (no merging of runs).

phi = fold(t_seed_c - nearest RF-A edge, P_meas) of the e-p sample (ct_common.table(run, ep=True) + ep_mask, as results_ep_20261219.md).
Each module is recentred by its RUN-level circular mean (modules with >= SIG_FLOOR_N clusters in the run), so a shift of a whole split
stays visible.  Per split the modules are pooled: circular mean (recentred and raw), core and robust sigma, N, discreteness k and, for k = 2,
the peak positions and weights; the per-module scatter of the split circular means (board-level step flag: > 3 x the median over the run's splits).
Run 24386 additionally gets the RF check (RF-B and next/previous edge instead of nearest RF-A) and the state-vs-split correlations.

python3 ct_split_dtrf.py            # all runs, PDF + TSV + 24386 extras (caches under output/cluster_time/split_dtrf_<run>.npz)
python3 ct_split_dtrf.py --runs 24386 --redo
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ct_common as K

C = K.C
PM = K.P_MEAS
STAMP = "20261219"
EP_RUNS = [24698, 24911, 24937, 24386, 25800, 26138, 26230]      # 24937 has no e-p cluster (empty pool)
CTRL_RUNS = [25228, 25257, 25260, 25299, 25320]                 # 2.24 GeV H2 control
CTRL_PAGES = [25228, 25320]                                     # control runs drawn in the PDF (all are in the TSV)
N_MIN_SPLIT = 300           # smallest split sample that gets a discreteness test
N_MIN_MOD = 20              # smallest module sample of a split for the board-scatter estimate
SCATTER_X = 3.0             # board-step flag: module scatter > SCATTER_X x median over the run's splits
TICK_S = 4e-9               # RF-dump 'ts' tick (assumed 250 MHz TI clock; only relative rates are used)
TSV = os.path.join(K.HERE, f"ct_split_dtrf_ep_{STAMP}.tsv")
PDF = os.path.join(K.HERE, f"ct_split_dtrf_ep_{STAMP}.pdf")
TSV24 = os.path.join(K.HERE, f"ct_split_dtrf_24386_{STAMP}.tsv")


# ---------------------------------------------------------------------------------------------------- pure helpers
def run_recentre(phi, seed, P=PM, nmin=K.SIG_FLOOR_N):
    """phi minus the run-level circular mean of its seed module, folded to (-P/2, P/2]; NaN for modules below nmin clusters."""
    phi = np.asarray(phi, float)
    seed = np.asarray(seed, np.int64)
    r = np.full(phi.size, np.nan)
    cnt = np.bincount(seed)
    fin = np.isfinite(phi)
    cnt = np.bincount(seed[fin], minlength=cnt.size)
    for m in np.flatnonzero(cnt >= nmin):
        i = (seed == m) & fin
        r[i] = C.fold(phi[i] - C.circ_mean(phi[i], P), P)
    return r


def circ_err(x, P=PM):
    """Error of a circular mean: circular std / sqrt(n)."""
    a = 2.0 * np.pi * np.asarray(x, float) / P
    R = float(np.hypot(np.sin(a).mean(), np.cos(a).mean()))
    return float(P / (2.0 * np.pi) * np.sqrt(-2.0 * np.log(max(R, 1e-12))) / np.sqrt(len(a)))


def split_row(r, phi, seed, P=PM, do_disc=True, nmod=N_MIN_MOD):
    """Statistics of one split: r = run-recentred phi (finite), phi = raw, seed = module index per cluster."""
    n = int(r.size)
    row = dict(n=n)
    mu = C.circ_mean(r, P)
    row |= dict(mu_rc=mu, err_rc=circ_err(r, P), mu_raw=C.circ_mean(phi, P), err_raw=circ_err(phi, P))
    x = C.fold(r - mu, P)
    _, sc, _, _ = K.gauss_core(x)
    row |= dict(sig_core=sc, sig_rob=K.robust_sigma(x))
    row |= dict(k=np.nan, dbic=np.nan, peaks=[], weights=[], frac_high=np.nan)
    if do_disc and n >= N_MIN_SPLIT:
        c = C.discreteness(r, kind="phi", P=P)
        o = np.argsort(c.centres_abs)
        row |= dict(k=int(c.k), dbic=float(c.dbic), peaks=[float(v) for v in c.centres_abs[o]], weights=[float(v) for v in c.weights[o]])
        row["frac_high"] = row["weights"][-1] if c.k == 2 else np.nan
    devs = []
    for m in np.unique(seed):
        i = seed == m
        if i.sum() >= nmod:
            devs.append(float(C.fold(C.circ_mean(r[i], P) - mu, P)))
    row |= dict(n_mod=len(devs), mod_scatter=float(np.sqrt(np.mean(np.square(devs)))) if devs else np.nan)
    return row


def per_split(phi, seed, split, P=PM, nmin_mod=K.SIG_FLOOR_N, do_disc=True, nmod=N_MIN_MOD):
    """Rows (one per split, ascending) from per-cluster phi, seed module, split: run-level recentre, then the split statistics, then the
    board-step flag (scatter / median scatter over the run's splits > SCATTER_X)."""
    phi, seed, split = (np.asarray(v) for v in (phi, seed, split))
    r = run_recentre(phi, seed, P, nmin_mod)
    ok = np.isfinite(r)
    rows = []
    for s in np.unique(split[ok]):
        i = ok & (split == s)
        rows.append(dict(split=int(s)) | split_row(r[i], phi[i], seed[i], P, do_disc, nmod))
    med = np.nanmedian([w["mod_scatter"] for w in rows]) if rows else np.nan
    for w in rows:
        w["scatter_ratio"] = w["mod_scatter"] / med if med and np.isfinite(med) else np.nan
        w["flag"] = bool(w["scatter_ratio"] > SCATTER_X)
    return rows, r


# ---------------------------------------------------------------------------------------------------- data
def cache_path(run):
    return os.path.join(K.OUT, f"split_dtrf_{run}.npz")


def split_info(run, splits):
    """Per split from the RF dump: physics events, duration (s, 4 ns ticks), event-number span."""
    out = {}
    for s in splits:
        rf = C.rf_dump(run, int(s))
        ts = rf["ts"].astype(np.float64)
        out[int(s)] = dict(n_ev=int(len(rf["ev_num"])), dur_s=float((ts.max() - ts.min()) * TICK_S))
    return out


def load(run, redo=False):
    """Per-cluster arrays of the e-p sample of a run (cached): split, evn, seed, phi (raw), r (run-recentred), plus per-split info."""
    p = cache_path(run)
    if os.path.exists(p) and not redo:
        z = np.load(p, allow_pickle=True)
        return {q: z[q] for q in z.files}
    t = K.table(run, ep=True)
    sel, _, flow = K.ep_mask(run, t)
    d = K.residuals(t, sel=sel, extra={"split": t["split"], "evn": t["ev_number"], "tseed_c": t["t_seed_c"]})
    ph = d["phi"]
    r = run_recentre(ph, d["seed"])
    assert r.size == 0 or np.abs(C.fold(r - d["r"], PM)).max() < 5e-3, "run_recentre differs from ct_common.residuals"
    sp = np.unique(d["split"])
    inf = split_info(run, sp) if sp.size else {}
    out = dict(split=d["split"].astype(np.int32), evn=d["evn"].astype(np.int64), seed=d["seed"].astype(np.int64), phi=ph, r=r,
               tseed_c=d["tseed_c"], splits=sp, sp_nev=np.array([inf[int(s)]["n_ev"] for s in sp]),
               sp_dur=np.array([inf[int(s)]["dur_s"] for s in sp]), mod_name=d["mod_name"])
    os.makedirs(K.OUT, exist_ok=True)
    np.savez_compressed(p, **out)
    return out


def run_rows(run, redo=False):
    d = load(run, redo)
    if d["split"].size == 0:
        return [], d
    rows, _ = per_split(d["phi"], d["seed"], d["split"])
    info = {int(s): (int(n), float(t)) for s, n, t in zip(d["splits"], d["sp_nev"], d["sp_dur"])}
    for w in rows:
        n_ev, dur = info[w["split"]]
        w |= dict(run=run, run_type=K.RUN_TYPE[run], n_events=n_ev, dur_s=dur, rate_hz=n_ev / dur if dur > 0 else np.nan,
                  ep_rate_hz=w["n"] / dur if dur > 0 else np.nan)
    return rows, d


# ---------------------------------------------------------------------------------------------------- 24386 RF check
def edges_around(t, evk, ev_e, te):
    """Previous and next edge (<= / > t) of times t in their event; NaN where the event has none (keyed searchsorted as C.nearest_next)."""
    Kk = ev_e.astype(np.float64) * C.KEY + te
    i = np.searchsorted(Kk, np.asarray(evk, np.int64) * C.KEY + t)
    ip, inx = i - 1, i
    okp = (ip >= 0) & (ev_e[np.clip(ip, 0, len(Kk) - 1)] == evk)
    okn = (inx < len(Kk)) & (ev_e[np.clip(inx, 0, len(Kk) - 1)] == evk)
    return (np.where(okp, te[np.clip(ip, 0, len(Kk) - 1)], np.nan), np.where(okn, te[np.clip(inx, 0, len(Kk) - 1)], np.nan))


def rf_variants(run, d):
    """For every e-p cluster of the run: edge-based phases and edge spacings.  Returns dict of arrays aligned with d:
    phiA_near/next/prev and phiB_near/next/prev (raw phi = fold(t_seed_c - edge, P_split of that channel)), spA, spB (spacing of the two
    edges around the seed time, ns), dAB (nearest A minus nearest B, ns, folded to +-64)."""
    n = d["split"].size
    o = {q: np.full(n, np.nan) for q in ("phiA_near", "phiA_next", "phiA_prev", "phiB_near", "phiB_next", "phiB_prev", "spA", "spB", "dAB")}
    for s in np.unique(d["split"]):
        i = np.flatnonzero(d["split"] == s)
        rf = C.rf_dump(run, int(s))
        rk = np.searchsorted(rf["ev_num"], d["evn"][i])
        ok = rf["ev_num"][np.minimum(rk, len(rf["ev_num"]) - 1)] == d["evn"][i]
        t = d["tseed_c"][i]
        near = {}
        for ch, tag in ((0, "A"), (8, "B")):
            ev_e, te = C.rf_edges(rf, ch)
            P = C.period(rf, ch)["P"]
            tp, tn = edges_around(t, rk, ev_e, te)
            tnear = np.where(np.abs(t - tp) <= np.abs(tn - t), tp, tn)
            tnear = np.where(np.isfinite(tp) & np.isfinite(tn), tnear, np.where(np.isfinite(tp), tp, tn))
            near[tag] = tnear
            for nm, e in (("near", tnear), ("next", tn), ("prev", tp)):
                o["phi" + tag + "_" + nm][i] = np.where(ok, C.fold(t - e, P), np.nan)
            o["sp" + tag][i] = np.where(ok, tn - tp, np.nan)
        o["dAB"][i] = np.where(ok, near["A"] - near["B"], np.nan)
        o["dAB"][i] = (o["dAB"][i] + 64.0) % 128.0 - 64.0
    return o


def state_stats(label, v, seed, lab):
    """Recentre v per module (run level), then: pooled discreteness, circular mean of each A-state group and their separation."""
    r = run_recentre(v, seed)
    ok = np.isfinite(r) & (lab >= 0)
    c = C.discreteness(r[ok], kind="phi", P=PM)
    m0, m1 = (C.circ_mean(r[ok & (lab == k)], PM) for k in (0, 1))
    sep = float(C.fold(m1 - m0, PM))
    s0, s1 = (K.gauss_core(C.fold(r[ok & (lab == k)] - m, PM))[1] for k, m in ((0, m0), (1, m1)))
    return dict(variant=label, n=int(ok.sum()), k=int(c.k), peaks=[round(float(v), 3) for v in np.sort(c.centres_abs)],
                weights=[round(float(w), 3) for w in c.weights[np.argsort(c.centres_abs)]], dbic=round(float(c.dbic), 1),
                sep_ns=sep, sig0=s0, sig1=s1, robust=K.robust_sigma(r[ok])), r


def check_24386(d, rows):
    """RF-B / next-edge / previous-edge test and state-vs-split correlations of run 24386.  Returns (tsv rows, plot data)."""
    from scipy.stats import spearmanr
    out = []
    r = d["r"]
    st, lab, cut = K.state_split(r, d["seed"])          # lab: 0 low, 1 high of the A-nearest residual
    ok = np.isfinite(r)
    lab = np.where(ok, lab, -1)
    out.append(("state", "cut_ns", cut))
    out.append(("state", "frac_high", float((lab == 1).sum() / max((lab >= 0).sum(), 1))))
    v = rf_variants(24386, d)
    res = {}
    for nm in ("phiA_near", "phiB_near", "phiA_next", "phiB_next", "phiA_prev", "phiB_prev"):
        sres, rr = state_stats(nm, v[nm], d["seed"], lab)
        res[nm] = rr
        for k_, val in sres.items():
            if k_ != "variant":
                out.append((nm, k_, val if not isinstance(val, list) else " ".join(f"{x:.3f}" for x in val)))
    for tag in ("spA", "spB", "dAB"):
        x = v[tag]
        for k in (0, 1):
            j = (lab == k) & np.isfinite(x)
            out.append((tag, f"state{k}_mean", float(x[j].mean())))
            out.append((tag, f"state{k}_std", float(x[j].std())))
            out.append((tag, f"state{k}_n", int(j.sum())))
        out.append((tag, "median", float(np.nanmedian(x))))
    # state fraction per split vs split-level quantities
    fh = np.array([w["frac_high"] for w in rows])
    nn = np.array([w["n"] for w in rows], float)
    rate = np.array([w["rate_hz"] for w in rows])
    eprate = np.array([w["ep_rate_hz"] for w in rows])
    idx = np.arange(len(rows))
    fh2 = np.array([float((lab[d["split"] == w["split"]] == 1).sum() / max((lab[d["split"] == w["split"]] >= 0).sum(), 1)) for w in rows])
    bi = (fh2 > 0.05) & (fh2 < 0.95)                     # splits with both states
    for nm, q in (("split_index", idx), ("n_ep", nn), ("event_rate", rate), ("ep_rate", eprate)):
        for tag, m_ in (("all", np.ones(len(rows), bool)), ("bimodal", bi)):
            rho, p = spearmanr(fh2[m_], q[m_])
            out.append(("corr_frac_high_vs", f"{nm}_{tag}_rho", float(rho)))
            out.append(("corr_frac_high_vs", f"{nm}_{tag}_p", float(p)))
    for w, f in zip(rows, fh2):
        out.append(("split_frac_high_cut", str(w["split"]), f))
    # inside a split: first / last decile of the e-p events, lag-1 persistence of the state
    first, last, same, n_pair, exp_same = [], [], 0, 0, []
    for w in rows:
        j = np.flatnonzero((d["split"] == w["split"]) & (lab >= 0))
        j = j[np.argsort(d["evn"][j])]
        L = lab[j]
        if L.size < 100 or not 0.05 < L.mean() < 0.95:
            continue
        q = max(L.size // 10, 1)
        first.append(float(L[:q].mean()))
        last.append(float(L[-q:].mean()))
        p_ = L.mean()
        same += int((L[1:] == L[:-1]).sum())
        n_pair += L.size - 1
        exp_same.append((L.size - 1) * (p_ ** 2 + (1 - p_) ** 2))
    out.append(("within_split", "n_bimodal_splits_used", len(first)))
    out.append(("within_split", "frac_high_first_decile_mean", float(np.mean(first))))
    out.append(("within_split", "frac_high_last_decile_mean", float(np.mean(last))))
    out.append(("within_split", "lag1_same_state", same / n_pair))
    out.append(("within_split", "lag1_same_state_expected_random", float(sum(exp_same) / n_pair)))
    return out, dict(v=v, lab=lab, res=res, r=r)


# ---------------------------------------------------------------------------------------------------- output
COLS = ["run", "run_type", "split", "n", "mu_rc_ns", "err_rc_ns", "mu_raw_ns", "err_raw_ns", "sig_core_ps", "sig_rob_ps", "k", "dbic",
        "peak1_ns", "w1", "peak2_ns", "w2", "peak3_ns", "w3", "frac_high", "n_mod", "mod_scatter_ns", "scatter_ratio", "board_flag",
        "n_events", "dur_s", "rate_hz", "ep_rate_hz"]


def tsv_row(w):
    pk, wt = list(w["peaks"]) + [np.nan] * 3, list(w["weights"]) + [np.nan] * 3
    f = lambda x, nd=4: "" if x is None or (isinstance(x, float) and not np.isfinite(x)) else (f"{x:.{nd}f}" if isinstance(x, float) else x)   # noqa: E731
    return [w["run"], w["run_type"], w["split"], w["n"], f(w["mu_rc"]), f(w["err_rc"]), f(w["mu_raw"]), f(w["err_raw"]),
            f(w["sig_core"] * 1e3, 1), f(w["sig_rob"] * 1e3, 1), f(w["k"], 0) if np.isfinite(w["k"]) else "", f(w["dbic"], 1),
            f(pk[0]), f(wt[0], 3), f(pk[1]), f(wt[1], 3), f(pk[2]), f(wt[2], 3), f(w["frac_high"], 3), w["n_mod"], f(w["mod_scatter"]),
            f(w["scatter_ratio"], 2), int(w["flag"]), w["n_events"], f(w["dur_s"], 1), f(w["rate_hz"], 1), f(w["ep_rate_hz"], 3)]


def page(pdf, run, rows, d):
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    ns = len(rows)
    ncol = 5
    nrow = int(np.ceil(ns / ncol))
    fig = plt.figure(figsize=(11, 6.2 + 1.7 * nrow))
    gs = GridSpec(2 + nrow, ncol, figure=fig, height_ratios=[2.2, 1.4] + [1.0] * nrow, hspace=0.75, wspace=0.3)
    x = np.arange(ns)
    lab = [str(w["split"]) for w in rows]
    a = fig.add_subplot(gs[0, :])
    a.errorbar(x - 0.08, [w["mu_rc"] for w in rows], [w["err_rc"] for w in rows], fmt="o", c="C0", ms=5, label="recentred (run-level module mean)")
    a.errorbar(x + 0.08, [w["mu_raw"] for w in rows], [w["err_raw"] for w in rows], fmt="s", mfc="none", c="C1", ms=5, label="raw (module-pooled)")
    for v, ls, t in ((PM / 2, "--", "P/2"), (-PM / 2, "--", None), (PM / 3, ":", "P/3"), (-PM / 3, ":", None), (0, "-", None)):
        a.axhline(v, c="gray", ls=ls, lw=0.8, label=t)
    for i, w in enumerate(rows):
        if w["flag"]:
            a.axvspan(i - 0.4, i + 0.4, color="red", alpha=0.15)
    a.set_xticks(x, lab)
    a.set_xlabel("EVIO split")
    a.set_ylabel("circular mean of phi (ns)")
    a.set_ylim(-PM / 2 - 0.2, PM / 2 + 0.2)
    a.legend(fontsize=7, ncol=4, loc="upper center")
    a.set_title(f"run {run} ({K.RUN_TYPE[run]}), e-p seed time vs RF-A: per-split circular mean; errors = circular std / sqrt(N); red band = board-step flag", fontsize=9)
    b = fig.add_subplot(gs[1, :])
    fh = [w["frac_high"] if w["k"] == 2 else np.nan for w in rows]
    b.plot(x, fh, "o-", c="C3")
    for i, w in enumerate(rows):
        if np.isfinite(w["k"]):
            b.annotate(f"k={int(w['k'])}", (i, 0.02), ha="center", fontsize=7, color="gray")
    b.set_xticks(x, lab)
    b.set_ylim(0, 1)
    b.set_ylabel("weight of the higher peak (k = 2)")
    b.set_xlabel("EVIO split")
    edges = np.linspace(-PM / 2, PM / 2, 81)
    for i, w in enumerate(rows):
        h = fig.add_subplot(gs[2 + i // ncol, i % ncol])
        j = d["split"] == w["split"]
        ok = j & np.isfinite(d["r"])
        h.hist(d["r"][ok], edges, color="C0", alpha=0.7)
        h.hist(d["phi"][ok], edges, histtype="step", color="C1", lw=0.6)
        ttl = f"s{w['split']} N={w['n']}" + (f" k={int(w['k'])}" if np.isfinite(w["k"]) else "")
        if w["k"] == 2:
            ttl += f" f={w['frac_high']:.2f}"
        h.set_title(ttl, fontsize=7, color="red" if w["flag"] else "k")
        h.tick_params(labelsize=6)
        h.set_yticks([])
    pdf.savefig(fig)
    plt.close(fig)


def rf_page(pdf, d, extra):
    import matplotlib.pyplot as plt
    v, lab, res = extra["v"], extra["lab"], extra["res"]
    fig, ax = plt.subplots(3, 3, figsize=(11, 8.5))
    e = np.linspace(-PM / 2, PM / 2, 101)
    for a, nm in zip(ax.ravel()[:6], ("phiA_near", "phiB_near", "phiA_next", "phiB_next", "phiA_prev", "phiB_prev")):
        r = res[nm]
        a.hist(r[np.isfinite(r)], e, color="gray", alpha=0.4, label="all")
        for k, c in ((0, "C0"), (1, "C3")):
            a.hist(r[(lab == k) & np.isfinite(r)], e, histtype="step", color=c, label=f"A-near state {k}")
        a.set_title(f"{nm} (run-recentred)", fontsize=8)
        a.legend(fontsize=6)
    for a, tag, rg in ((ax[2, 0], "spA", (127.0, 129.5)), (ax[2, 1], "spB", (127.0, 129.5)), (ax[2, 2], "dAB", None)):
        x = v[tag]
        rg = rg or (np.nanpercentile(x, 0.5), np.nanpercentile(x, 99.5))
        eb = np.linspace(*rg, 120)
        for k, c in ((0, "C0"), (1, "C3")):
            a.hist(x[(lab == k) & np.isfinite(x)], eb, histtype="step", color=c, label=f"A-near state {k}")
        a.set_yscale("log")
        a.set_title({"spA": "spacing of the two RF-A edges around the seed (ns)", "spB": "same, RF-B", "dAB": "nearest A minus nearest B (ns, wrapped)"}[tag], fontsize=8)
        a.legend(fontsize=6)
    fig.suptitle("run 24386: RF-A / RF-B / next-edge / previous-edge phase and edge spacing, split by the A-near state", fontsize=10)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", type=int, nargs="*", default=EP_RUNS + CTRL_RUNS)
    ap.add_argument("--redo", action="store_true")
    ap.add_argument("--no-pdf", action="store_true")
    a = ap.parse_args()
    from matplotlib.backends.backend_pdf import PdfPages
    K.warn_flagged(a.runs)
    allrows, pages, extra = [], {}, None
    for run in a.runs:
        rows, d = run_rows(run, a.redo)
        print(f"run {run} {K.RUN_TYPE[run]}: {len(rows)} splits, N = {sum(w['n'] for w in rows)}", flush=True)
        if not rows:
            continue
        allrows += rows
        pages[run] = (rows, d)
        for w in rows:
            print(f"  s{w['split']:>3} N={w['n']:>6} mu_rc={w['mu_rc']:+.3f} mu_raw={w['mu_raw']:+.3f} sig={w['sig_core'] * 1e3:5.1f}/{w['sig_rob'] * 1e3:5.1f} ps "
                  f"k={w['k']} peaks={np.round(w['peaks'], 3).tolist()} w={np.round(w['weights'], 2).tolist()} scat={w['mod_scatter']:.3f} x{w['scatter_ratio']:.1f}"
                  + (" FLAG" if w["flag"] else ""))
        if run == 24386:
            ex_rows, extra = check_24386(d, rows)
            with open(TSV24, "w", newline="") as fh:
                fh.write(f"# run 24386 RF check and state correlations (ct_split_dtrf.py, {STAMP}); state label = A-near residual vs the minimum of the smoothed pooled histogram\n")
                wr = csv.writer(fh, delimiter="\t")
                wr.writerow(["section", "name", "value"])
                for s_, n_, v_ in ex_rows:
                    wr.writerow([s_, n_, f"{v_:.5g}" if isinstance(v_, float) else v_])
            for s_, n_, v_ in ex_rows:
                print("  24386x", s_, n_, v_)
    with open(TSV, "w", newline="") as fh:
        fh.write(f"# per run x EVIO split, e-p seed time vs RF-A (ct_split_dtrf.py, {STAMP}); recentred = run-level per-module circular mean, modules pooled in the split; "
                 f"k, peaks, weights: C.discreteness (N >= {N_MIN_SPLIT}); frac_high = weight of the higher peak (k = 2 only); mod_scatter = rms of per-module "
                 f"(>= {N_MIN_MOD}) circular means about the split mean; board_flag: scatter > {SCATTER_X:g} x run median; rate_hz assumes 4 ns ts ticks\n")
        wr = csv.writer(fh, delimiter="\t")
        wr.writerow(COLS)
        for w in allrows:
            wr.writerow(tsv_row(w))
    if not a.no_pdf:
        with PdfPages(PDF) as pdf:
            for run, (rows, d) in pages.items():
                if run in CTRL_RUNS and run not in CTRL_PAGES:
                    continue
                page(pdf, run, rows, d)
                if run == 24386 and extra is not None:
                    rf_page(pdf, d, extra)
    print("wrote", TSV, PDF, TSV24)


if __name__ == "__main__":
    main()
