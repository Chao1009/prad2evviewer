#!/usr/bin/env python3
"""ct_common.py -- helpers of the cluster_time study: seed-time resolution against the RF (results_20261219.md).

Everything but the old 3.49 GeV run reuses timing_states/ts_common.py (cluster tables, RF dumps, fold, circular
mean).  Run 24386 ('3p49GeV_H2_old') has a scan split over three npz (_a/_b/_c) that ts_common cannot glob; `old_table`
merges them under output/cluster_time/ and calls ts_common.build_clusters with redirected globals (ts_common is not edited).
Fit helpers: iterative Gaussian core, robust sigma, FWHM/2.355, tail fraction, and the amplitude model sigma^2 = a^2/A^2 + b^2.
"""
from __future__ import annotations

import glob
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "timing_states"))
import numpy as np
import ts_common as C
from scipy.optimize import curve_fit

STAMP = "20261219"
OUT = os.path.join(C.PYS, "output", "cluster_time")       # caches (output/** is gitignored)
OLD_RUN = 24386
RUNS = C.RUNS + [OLD_RUN]
RT_ORDER = ["0.73 GeV H2", "2.24 GeV H2", "3.49 GeV H2", "3.49 GeV H2 old", "3.49 GeV H2 old, per state", "2.24 GeV Ta X17"]
RUN_TYPE = dict(C.RUN_TYPE) | {OLD_RUN: "3.49 GeV H2 old"}
P_MEAS = 4.00771
LSB = 0.0234                       # TDC LSB, ns
JITTER_FLOOR = LSB / np.sqrt(12)   # ns, rms of a uniformly quantised edge time (6.8 ps)
K_MIN = 1                          # seed h_k selection (S1 elastic sample)
SIG_FLOOR_N = 200                  # minimum clusters for a module recentre / a bin fit


# ---------------------------------------------------------------------------------------------------- tables
def old_table(log=print):
    """Cluster table of run 24386 (cached under output/cluster_time/), built from the merged a/b/c scan."""
    p = os.path.join(OUT, f"clusters_{OLD_RUN}.npz")
    if os.path.exists(p):
        z = np.load(p, allow_pickle=False)
        return {q: z[q] for q in z.files}
    d = os.path.join(OUT, "scan", "3p49GeV_H2_old")
    os.makedirs(d, exist_ok=True)
    src = sorted(glob.glob(os.path.join(C.PYS, "output", "energy_resolution", "scan", "3p49GeV_H2_old",
                                        f"run_{OLD_RUN}_[abc].npz")))
    zs = [np.load(f, allow_pickle=True) for f in src]
    m = {k: zs[0][k] for k in zs[0].files}
    off = 0
    parts = {k: [] for k in ("ev_number", "ev_split", "h_ev", "h_mod", "h_t", "h_e", "h_a", "h_k", "h_extra", "splits")}
    for z in zs:
        for k in parts:
            parts[k].append(z["h_ev"] + off if k == "h_ev" else z[k])
        off += len(z["ev_number"])
    m |= {k: np.concatenate(v) for k, v in parts.items()}
    np.savez(os.path.join(d, f"run_{OLD_RUN}.npz"), **m)
    old_g, old_c = C.BSCAN_GLOB, C.CACHE
    C.BSCAN_GLOB = os.path.join(OUT, "scan", "*", "run_%d.npz")
    C.CACHE = OUT
    try:
        return C.build_clusters(OLD_RUN, log)
    finally:
        C.BSCAN_GLOB, C.CACHE = old_g, old_c


def flags_path(run):
    return os.path.join(OUT, "rf_frame_flags", f"{run}.npz")


def load_flags(run):
    """rf_frame_flag.py output of a run (dict of arrays) or None when not computed."""
    p = flags_path(run)
    if not os.path.exists(p):
        return None
    z = np.load(p, allow_pickle=False)
    return {q: z[q] for q in z.files}


def warn_flagged(runs, log=print):
    """One console line listing the run:split pairs flagged multistate (rf_frame_flag.py) among runs; silent when none or not computed."""
    bad = []
    for r in runs:
        z = load_flags(r)
        if z is not None:
            bad += [f"{r}:{int(s)}" for s, f in zip(z["split"], z["flag"]) if f == "multistate"]
    if bad:
        log("WARNING: RF-frame multistate splits (rf_frame_flag.py; not corrected here): " + " ".join(bad))


def _rf_state(run, tab):
    """Per-row state index of the event's split from rf_frame_flag (-1: split not multistate, event not in the flag sample, or no flag file)."""
    st = np.full(len(tab["ev_number"]), -1, np.int8)
    z = load_flags(run)
    if z is None or not (z["state"] >= 0).any():
        return st
    key = lambda s, e: np.asarray(s, np.int64) * (1 << 40) + np.asarray(e, np.int64)    # noqa: E731
    k0 = key(z["ev_split"], z["ev_number"])
    o = np.argsort(k0)
    k1 = key(tab["split"], tab["ev_number"])
    j = np.clip(np.searchsorted(k0[o], k1), 0, max(k0.size - 1, 0))
    hit = k0[o][j] == k1
    st[hit] = z["state"][o][j][hit]
    return st


def table(run, ep=False):
    """Cluster table of a run plus the column rf_state (see _rf_state).  Base builder: _table."""
    t = _table(run, ep)
    return dict(t, rf_state=_rf_state(run, t))


def _table(run, ep=False):
    """Cluster table of a run.  ep=True: the same builder (ts_common.build_clusters, not edited) with its cluster-count threshold set to the
    benchmark's single-cluster threshold SIGNAL_MIN x kE instead of 200 MeV (C.E_CL_MIN redirected for the call), cached under
    output/cluster_time/ep_tables/; the 200 MeV table would drop the e-p events that have a second cluster of 200-500 MeV x kE, which the
    benchmark's pool keeps (about 20 % of the 2.24 GeV H2 and 60 % of the Ta pool clusters)."""
    if not ep:
        return old_table() if run == OLD_RUN else C.clusters(run)
    if run == OLD_RUN:
        old_table()                                        # makes the merged scan under OUT/scan
    saved = (C.E_CL_MIN, C.CACHE, C.BSCAN_GLOB)
    C.E_CL_MIN = SIGNAL_MIN * EP_CFG[RUN_TYPE[run]]["ebeam"] / E_REF
    C.CACHE = os.path.join(OUT, "ep_tables")
    if run == OLD_RUN:
        C.BSCAN_GLOB = os.path.join(OUT, "scan", "*", "run_%d.npz")
    try:
        return C.clusters(run)
    finally:
        C.E_CL_MIN, C.CACHE, C.BSCAN_GLOB = saved


# ---------------------------------------------------------------------------------------------------- e-p selection
# Hard-coded copy of the benchmark's e-p (elastic) selection, control v3 chain (energy_resolution_benchmark.py = BM, the file next to
# this directory; line numbers of 2026-12-19).  The benchmark is not imported (it needs prad2py).  The cluster energies, positions and
# the module set come from its report with THR_DUMP=True (output/cluster_time/ep_report/<run type>/thr_clusters.npz, run.sh there).
SIGNAL_MIN = 500.0           # MeV at E_REF (x kE): the event has exactly one cluster above it          BM:118 SIGNAL_MIN, BM:1349-1350 cluster_events, BM:2499
SEED_MIN = 200.0             # MeV at E_REF (x kE): seed module energy >= this                           BM:119 SEED_MIN, BM:1363 cluster_events, BM:2499
INNER_R = 200.0              # mm: seed module centre radius < this                                      BM:120 INNER_R, BM:1146-1150 pool_modules
EXCLUDE_ROWCOL = (15, 20, 15, 20)   # seed not in PbWO4 rows 15-20 x columns 15-20 (1-based, inclusive)  BM:121 EXCLUDE_ROWCOL, BM:1146-1150
E_REF = 2239.51              # MeV, reference beam energy of the pool cuts: kE = E_beam / E_REF           BM:117 E_REF, BM:2479 kE
YIELD_NSIGMA = 2.5           # elastic window |E / E'(seed) - 1| <= YIELD_NSIGMA * s_ref                  BM:161 YIELD_NSIGMA, BM:1636-1641 peak_yield
MOLLER_KIN_N, MOLLER_KIN_M = 3.0, 2.0     # Moller tag: |E - E_ee| < N sigma and |E - E'| > M sigma        BM:208 MOLLER_KIN_N/M, BM:2091-2098 moller_tag
MOLLER_RES_A, MOLLER_RES_B = 0.025, 0.007  # sigma = E' sqrt((A / sqrt(E' / GeV))^2 + B^2)                  BM:158 MOLLER_RES_A/B, BM:2097
M_PROTON, M_ELECTRON, U_AMU = 938.272, 0.51099895, 931.494   # MeV                                        BM:72
MASS = {"H2": M_PROTON, "Ta": 180.948 * U_AMU}               # elastic target                              BM:73 TARGET_MASS, BM:1533 pool_mass
# per run type: E_beam (MeV, database/runinfo/general.json "configurations" via BM:803-814 run_config), target, HyCal z (mm, geo["hz"] of the
# dump, BM:1126), s_ref = median over the splits of the legacy path's sig_fix / mu_fix (Gaussian width over peak position of the
# legacy pool, BM:1644-1651 evaluate; both pile-up variants pooled in the median, NaN ignored; the benchmark's yield also uses the legacy-and-path common modules, here only the path's used flag) from ep_report/<run type>/splits.tsv of this study's report (v3 defaults)
EP_CFG = {
    "0.73 GeV H2":     dict(dir="0p73GeV_H2",      ebeam=728.9,   target="H2", hz=6265.89, s_ref=0.0406),
    "2.24 GeV H2":     dict(dir="2p24GeV_H2",      ebeam=2239.51, target="H2", hz=6265.89, s_ref=0.0180),
    "3.49 GeV H2":     dict(dir="3p49GeV_H2",      ebeam=3485.41, target="H2", hz=6265.89, s_ref=0.0151),
    "3.49 GeV H2 old": dict(dir="3p49GeV_H2_old",  ebeam=3488.43, target="H2", hz=6265.89, s_ref=0.0149),
    "2.24 GeV Ta X17": dict(dir="2p24GeV_Ta_X17",  ebeam=2239.51, target="Ta", hz=7530.68, s_ref=0.0221),
}
EP_DIR = os.path.join(OUT, "ep_report")


def energy_loss(theta):
    """Target and window material loss (MeV) at polar angle theta (degrees).  BM:1389-1392 energy_loss."""
    c = np.cos(np.radians(theta))
    return (0.5 * 1.6 + 0.12 * 1.6 + 0.1 * 2.0 + 0.48 * 1.8) * np.where(c > 0.01, 1.0 / np.maximum(c, 0.01), 100.0)


def e_elastic(theta, ebeam, m_target):
    """Elastic E' = E M / (M + E (1 - cos theta)) minus the energy loss.  BM:1395-1397."""
    return ebeam * m_target / (m_target + ebeam * (1.0 - np.cos(np.radians(theta)))) - energy_loss(theta)


def e_moller(theta, ebeam):
    """Moller E_ee(theta) minus the energy loss; 0 where the denominator is not positive.  BM:1400-1405."""
    c2 = np.cos(np.radians(theta)) ** 2
    g = ebeam / M_ELECTRON
    den = (g + 1.0) - (g - 1.0) * c2
    return np.where(den > 0, M_ELECTRON * ((g + 1.0) + (g - 1.0) * c2) / np.where(den > 0, den, 1.0) - energy_loss(theta), 0.0)


def theta_deg(x, y, hz):
    """Polar angle (degrees) of a point on HyCal (no shower depth, no beam offset).  BM:1408-1410."""
    return np.degrees(np.arctan(np.hypot(x, y) / hz))


def moller_tag(e, x, y, run_type):
    """Kinematic Moller tag of clusters (old chain's moller_kin via BM:2091-2098): at the polar angle of the cluster centroid,
    |E - E_ee| < MOLLER_KIN_N sigma and |E - E'| > MOLLER_KIN_M sigma, sigma = E' sqrt((A / sqrt(E' / GeV))^2 + B^2)."""
    c = EP_CFG[run_type]
    th = theta_deg(x, y, c["hz"])
    ep, ee = e_elastic(th, c["ebeam"], MASS[c["target"]]), e_moller(th, c["ebeam"])
    sig = ep * np.hypot(MOLLER_RES_A / np.sqrt(ep / 1000.0), MOLLER_RES_B)
    return (np.abs(e - ee) < MOLLER_KIN_N * sig) & (np.abs(e - ep) > MOLLER_KIN_M * sig)


def pool_rowcol(mod_x, mod_y, mod_pwo4):
    """1-based (row, col) of every module from the ranks of the distinct PbWO4 centre coordinates (34 x 34 grid); lead glass gets
    ranks beyond the grid or 0 and is never in the pool."""
    ux, uy = (np.unique(np.round(v[mod_pwo4], 1)) for v in (mod_x, mod_y))
    return np.searchsorted(uy, np.round(mod_y, 1)) + 1, np.searchsorted(ux, np.round(mod_x, 1)) + 1


def select_ep(run_type, e, x, y, seed, seed_e, n_big, used, mod_x, mod_y, mod_pwo4, flow=None):
    """Boolean mask of the e-p (elastic) clusters, the benchmark's control-chain selection, each cut with its provenance:
      1 single cluster   n_big == 1: exactly one cluster above SIGNAL_MIN x kE in the event (a Moller pair has n_big == 2)
                         BM:118, BM:1349-1350 (cluster_events: len(big) != 1 -> event dropped)
      2 pool seed        PbWO4 seed with centre radius < INNER_R, outside rows 15-20 x cols 15-20 (BM:1146-1150 pool_modules; no
                         dead-module neighbour cut exists in the benchmark, dead channels only have no hits, BM:910-942)
      3 seed energy      seed_e >= SEED_MIN x kE (BM:1363), kE = E_beam / E_REF (BM:2479)
      4 module set       used: the seed module is in the run type's elastic-window module set (BM:1537-1568 module_set: >= 30 events
                         within 2 sigma_M of its prefit and an elastic-Moller gap >= 3 sigma_M); computed by the report, passed in
      5 elastic window   |e / E'(theta of the seed module centre) - 1| <= YIELD_NSIGMA s_ref (BM:1636-1641 peak_yield)
      6 not Moller       ~moller_tag (BM:2091-2098, N = 3, M = 2, cluster centroid angle).  MOLLER_REJECT is False by default in the
                         benchmark (BM:205, "pending user confirmation"); this study applies it (brief: the +Moller arm)
    e: cluster energy (MeV) after gains and position correction (default arm, in sample); x, y: centroid (mm); seed: module index;
    seed_e: raw seed module energy (MeV); n_big, used: per cluster; mod_*: module geometry.  flow (dict, optional) receives the
    cumulative counts after each cut."""
    c = EP_CFG[run_type]
    kE = c["ebeam"] / E_REF
    row, col = pool_rowcol(mod_x, mod_y, mod_pwo4)
    seed = np.asarray(seed, np.int64)
    rl, rh, cl, ch = EXCLUDE_ROWCOL
    pool_mod = (mod_pwo4 & (mod_x ** 2 + mod_y ** 2 < INNER_R ** 2)
                & ~((rl <= row) & (row <= rh) & (cl <= col) & (col <= ch)))
    th_seed = theta_deg(mod_x[seed], mod_y[seed], c["hz"])
    ep_seed = e_elastic(th_seed, c["ebeam"], MASS[c["target"]])
    steps = [("single", np.asarray(n_big) == 1),
             ("pool_seed", pool_mod[seed]),
             ("seed_e", np.asarray(seed_e) >= SEED_MIN * kE),
             ("used_module", np.asarray(used, bool)),
             ("window", np.abs(np.asarray(e) / ep_seed - 1.0) <= YIELD_NSIGMA * c["s_ref"]),
             ("not_moller", ~moller_tag(np.asarray(e), np.asarray(x), np.asarray(y), run_type))]
    m = np.ones(len(seed), bool)
    if flow is not None:
        flow["input"] = int(m.sum())
    for name, s in steps:
        m &= s
        if flow is not None:
            flow[name] = int(m.sum())
    return m


def ep_dump(run):
    """Pool clusters of one run from the benchmark report dump (thr_clusters.npz of its run type), with the EVIO event number
    (ev indexes the scan file that holds the split; run 24386 has three)."""
    rt = RUN_TYPE[run]
    z = np.load(os.path.join(EP_DIR, EP_CFG[rt]["dir"], "thr_clusters.npz"))
    m = z["run"] == run
    d = {q: z[q][m] for q in ("split", "ev", "seed", "x", "y", "e", "er", "used")}
    evn = np.zeros(d["ev"].size, np.int64)
    pat = os.path.join(C.PYS, "output", "energy_resolution", "scan", EP_CFG[rt]["dir"], f"run_{run}*.npz")
    for f in sorted(glob.glob(pat)):
        s = np.load(f, allow_pickle=True)
        for sp in s["splits"]:
            i = d["split"] == sp
            evn[i] = s["ev_number"][d["ev"][i]]
    d["ev_number"] = evn
    return d


def _key(split, evn, seed):
    return (np.asarray(split, np.int64) << 40) | (np.asarray(evn, np.int64) << 12) | np.asarray(seed, np.int64)


def ep_mask(run, tab):
    """e-p mask over the rows of a cluster table: the report's pool clusters (dump) are joined to the table on (split, EVIO event
    number, seed module) and select_ep is applied to the joined clusters (energy, centroid, used flag from the dump; raw seed energy
    from the table).  Returns the mask, extra arrays (e_corr, x, y at the table rows, NaN elsewhere) and the cut flow.  A pool
    cluster without a table row (a second cluster of 200-500 MeV x kE in its event, no RF edge, ...) cannot be timed: it is counted
    in flow['pool_unmatched'] and is not selected."""
    rt = RUN_TYPE[run]
    d = ep_dump(run)
    kt = _key(tab["split"], tab["ev_number"], tab["seed"])
    o = np.argsort(kt)
    kd = _key(d["split"], d["ev_number"], d["seed"])
    pos = np.minimum(np.searchsorted(kt[o], kd), kt.size - 1)
    hit = kt[o][pos] == kd
    row = o[pos][hit]
    flow = dict(pool_clusters=int(d["e"].size), pool_unmatched=int((~hit).sum()))
    n_big = np.ones(row.size, int)               # the dump holds the events with exactly one cluster above SIGNAL_MIN x kE
    m = select_ep(rt, d["e"][hit], d["x"][hit], d["y"][hit], d["seed"][hit], np.asarray(tab["seed_e"])[row], n_big, d["used"][hit],
                  np.asarray(tab["mod_x"]), np.asarray(tab["mod_y"]), np.asarray(tab["mod_pwo4"], bool), flow)
    sel = np.zeros(kt.size, bool)
    sel[row[m]] = True
    ex = {q: np.full(kt.size, np.nan) for q in ("e_corr", "x", "y")}
    for q, v in (("e_corr", d["e"]), ("x", d["x"]), ("y", d["y"])):
        ex[q][row] = v[hit]
    flow["selected"] = int(sel.sum())
    return sel, ex, flow


def residuals(tab, P=P_MEAS, sel=None, extra=None):
    """Per-cluster dict for the elastic sample of one table (the S1 selection plus h_k == 1 of the seed); sel (bool per table row,
    e.g. from ep_mask) restricts it further before the per-module recentre (e-p study, results_ep_20261219.md); extra: dict of
    per-table-row arrays carried to the output at the kept rows.

    phi = fold(t_seed_c - t_rf_near_c, P_meas of the split) with the TCAL offsets applied (tcal convention), then
    r = phi - circular mean of the seed module in this run (per-module recentring), folded to (-P/2, P/2].
    Returns r, seed module index, a_seed, seed_e, and the counts of the cuts."""
    Pc = tab["P_meas"]
    ph = C.phi(tab, "seed", "tcal")
    ok = (tab["k_seed"] == K_MIN) & np.isfinite(ph) & np.isfinite(tab["a_seed"]) & (tab["e_cl"] >= C.E_CL_MIN)
    n_all = len(ph)
    n_k1_all = int(ok.sum())
    if sel is not None:
        ok &= np.asarray(sel, bool)
    seed = tab["seed"].astype(np.int64)
    r = np.full(n_all, np.nan)
    ncl = np.bincount(seed[ok], minlength=len(tab["mod_name"]))
    nmod = 0
    for m in np.flatnonzero(ncl >= SIG_FLOOR_N):
        i = ok & (seed == m)
        mu = C.circ_mean(ph[i], P)
        r[i] = C.fold(ph[i] - mu, Pc[i])
        nmod += 1
    keep = np.isfinite(r)
    return dict(r=r[keep], phi=ph[keep], mod_name=np.asarray(tab['mod_name']).astype(str), seed=seed[keep], a=tab["a_seed"][keep], e=tab["seed_e"][keep], n_selected=n_all,
                n_k1=int(ok.sum()), n_pre_sel=n_k1_all, n_used=int(keep.sum()), n_mod=nmod,
                n_mod_used=int(np.unique(seed[keep]).size), **{q: np.asarray(v)[keep] for q, v in (extra or {}).items()})


def state_split(r, seed, lo=-0.6, hi=0.3, bw=0.02):
    """Two-state recentring (run 24386 is bimodal after the per-module recentre): the cut is the minimum of the smoothed
    pooled histogram of r between lo and hi; each (module, state) with >= SIG_FLOOR_N clusters is recentred on its own mean.
    Returns r_state (NaN where a cell is too small), the state label (0 low, 1 high) and the cut."""
    from scipy.ndimage import gaussian_filter1d
    e = np.arange(lo, hi + bw, bw)
    h, _ = np.histogram(r, e)
    cut = float(0.5 * (e[1:] + e[:-1])[gaussian_filter1d(h.astype(float), 2.0).argmin()])
    lab = (r > cut).astype(np.int8)
    out = np.full(r.size, np.nan)
    for m in np.unique(seed):
        for st in (0, 1):
            i = (seed == m) & (lab == st)
            if i.sum() >= SIG_FLOOR_N:
                out[i] = r[i] - r[i].mean()
    return out, lab, cut


def recentre_wrapped(phi, P=P_MEAS):
    """Per-module recentre of phi (any wrap): circular mean subtracted, result folded to (-P/2, P/2]."""
    return C.fold(np.asarray(phi, float) - C.circ_mean(phi, P), P)


# ---------------------------------------------------------------------------------------------------- fits
def gauss_core(x, nsig=2.0, iters=30, floor=20):
    """Iterative Gaussian core: start at (median, robust sigma); mu, sigma of the points within mu +- nsig*sigma are
    refitted by an unbinned truncated-normal maximum likelihood (the plain std of a truncated sample is biased low by
    1 - 0.88 at 2 sigma); iterate to convergence.  Returns mu, sigma, error (sigma / sqrt(2 n_core)), n_core."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size < floor:
        return np.nan, np.nan, np.nan, 0
    mu = float(np.median(x))
    s = float(1.4826 * np.median(np.abs(x - mu)))
    if not s > 0:
        return mu, np.nan, np.nan, 0
    from scipy.stats import norm
    from scipy.optimize import minimize
    for _ in range(iters):
        a, b = mu - nsig * s, mu + nsig * s
        xs = x[(x >= a) & (x <= b)]
        if xs.size < floor:
            break

        def nll(p, xs=xs, a=a, b=b):
            m, ls = p
            sg = np.exp(ls)
            z = norm.cdf((b - m) / sg) - norm.cdf((a - m) / sg)
            return float(np.sum(0.5 * ((xs - m) / sg) ** 2 + ls) + xs.size * np.log(max(z, 1e-300)))

        res = minimize(nll, [xs.mean(), np.log(s)], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-8))
        m2, s2 = float(res.x[0]), float(np.exp(res.x[1]))
        done = abs(m2 - mu) < 1e-4 * s and abs(s2 - s) < 1e-4 * s
        mu, s = m2, s2
        if done:
            break
    n_core = int(((x >= mu - nsig * s) & (x <= mu + nsig * s)).sum())
    return mu, s, float(s / np.sqrt(2.0 * max(n_core, 1))), n_core


def robust_sigma(x):
    x = np.asarray(x, float)
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def fwhm_sigma(x, bw=None):
    """FWHM / 2.355 from a histogram (bin = robust sigma / 8 unless given), half-maximum crossings of the smoothed peak
    interpolated linearly."""
    x = np.asarray(x, float)
    rs = robust_sigma(x)
    bw = bw or rs / 8.0
    lo, hi = np.median(x) - 6 * rs, np.median(x) + 6 * rs
    h, e = np.histogram(x, np.arange(lo, hi + bw, bw))
    from scipy.ndimage import gaussian_filter1d
    hs = gaussian_filter1d(h.astype(float), 2.0)
    pk = int(hs.argmax())
    half = hs[pk] / 2.0
    c = 0.5 * (e[1:] + e[:-1])
    i = pk
    while i > 0 and hs[i] > half:
        i -= 1
    j = pk
    while j < len(hs) - 1 and hs[j] > half:
        j += 1
    xl = c[i] + (half - hs[i]) / (hs[i + 1] - hs[i]) * (c[i + 1] - c[i]) if hs[i + 1] != hs[i] else c[i]
    xr = c[j - 1] + (hs[j - 1] - half) / (hs[j - 1] - hs[j]) * (c[j] - c[j - 1]) if hs[j - 1] != hs[j] else c[j]
    return float((xr - xl) / 2.3548)


def tail_fraction(x, mu, s, k=3.0):
    x = np.asarray(x, float)
    return float((np.abs(x - mu) > k * s).mean())


def summarize(x):
    """Resolution numbers of one residual sample."""
    x = np.asarray(x, float)
    mu, s, es, nc = gauss_core(x)
    return dict(n=int(x.size), mu=mu, sig_core=s, err_core=es, sig_rob=robust_sigma(x), sig_fwhm=fwhm_sigma(x) if x.size >= 100 else np.nan,
                tail3=tail_fraction(x, mu, s) if np.isfinite(s) else np.nan,
                tail3_gauss=0.0027, std=float(x.std()))


def amp_model(A, a, b):
    """sigma(A) = sqrt(a^2 / A^2 + b^2)"""
    return np.sqrt((a / A) ** 2 + b ** 2)


def fit_amp(A, s, err):
    """Fit sigma^2 = a^2/A^2 + b^2 to bin centres A, widths s, errors err (weights on sigma).  Returns a, b, errors, chi2, ndf."""
    A, s, err = (np.asarray(v, float) for v in (A, s, err))
    ok = np.isfinite(s) & np.isfinite(err) & (err > 0)
    A, s, err = A[ok], s[ok], err[ok]
    if A.size < 3:
        return dict(a=np.nan, b=np.nan, ea=np.nan, eb=np.nan, chi2=np.nan, ndf=0)
    p0 = [float(s[0] * A[0]), float(max(s[-1], 1e-3))]
    p, cov = curve_fit(lambda q, a, b: amp_model(q, abs(a), abs(b)), A, s, p0=p0, sigma=err, absolute_sigma=True, maxfev=20000)
    chi2 = float((((s - amp_model(A, *np.abs(p))) / err) ** 2).sum())
    e = np.sqrt(np.diag(cov))
    sc = max(1.0, np.sqrt(chi2 / max(A.size - 2, 1)))     # errors scaled by sqrt(chi2/ndf) when the fit is poor
    return dict(a=float(abs(p[0])), b=float(abs(p[1])), ea=float(e[0] * sc), eb=float(e[1] * sc), chi2=chi2, ndf=int(A.size - 2))


def log_bins(v, nb=12, lo_q=0.005, hi_q=0.995, min_n=2000):
    """Log-spaced bin edges between the quantiles of v, at least 5 bins, shrunk until each holds >= min_n entries."""
    lo, hi = np.quantile(v, [lo_q, hi_q])
    for n in range(nb, 4, -1):
        e = np.geomspace(lo, hi, n + 1)
        if np.histogram(v, e)[0].min() >= min_n:
            return e
    return np.geomspace(lo, hi, 6)
