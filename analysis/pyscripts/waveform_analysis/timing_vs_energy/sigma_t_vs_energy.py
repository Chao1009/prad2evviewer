#!/usr/bin/env python3
"""sigma_t_vs_energy.py -- energy-dependent time resolution of PbWO4 hits in e-p clusters, compared with the NPS result
(W. Hamdi et al., NIM A 1086 (2026) 171323, Fig. 11 and Eq. 11: sigma_t(E) = 0.112 ns (E / 1 GeV)^-0.845, fitted 50-700 MeV).

Sample: the e-p clusters of cluster_time (ct_common.ep_mask + ct_common.residuals: select_ep, seed h_k == 1, module-runs with
>= 200 clusters), runs of the 0.73, 2.24 and 3.49 GeV H2 run types.

(A) NPS pair method.  Members of each e-p cluster from the benchmark report dump (ep_report/<rt>/thr_clusters.npz, mi / me),
    joined to the scan hit (non-extra row) of the same event and module: time t = h_t (matched-filter template fit, onset + t50)
    minus the TCAL offset; energy E = g x me (me: the dump's raw member energy, scan h_e = pulse integral x database calibration
    factor; g: the report's per-run module gain, gains.tsv, ring/gains.tsv for modules absent there, 1 otherwise).  A member
    counts when PbWO4, h_k == 1 (single pulse), |t - t_seed| <= 20 ns and E >= E_MIN.  Pairs: every two counted members of
    one cluster, dt = t(lower module index) - t(higher); both energies in the same energy bin.  sigma_t = sigma_dt / sqrt(2)
    from a Gaussian + constant fit (iterative truncated Gaussian core, ct_common.gauss_core, as cross-check).
(B) RF method.  Residual r = fold(t_seed - nearest RF edge) minus the circular mean of the seed module in its run (ct_common);
    sigma_core (ct_common.gauss_core) in bins of the calibrated seed energy g x seed_e, and of the corrected cluster energy.
Bins: log grid of BINS_PER_DECADE per decade from E_MIN to the beam energy, swept upward: a bin is widened by the next fine bins
until it holds N_MIN entries while hi/lo <= R_MAX, else its first fine bin is dropped (listed) (merge_bins).
Fits: Eq. (11) form a (E / GeV)^p over 50-700 MeV (free p, and p fixed at -0.845), and sigma^2 = (a/E)^2 + (b/sqrt(E))^2 + c^2
(E in GeV) over the full range.  TDC quantisation floor 6.8 ps (ct_common.JITTER_FLOOR, RF method only) is quoted, and
subtracted in quadrature only in the labelled column.

USAGE   python3 waveform_analysis/timing_vs_energy/sigma_t_vs_energy.py [--rebuild]      (from analysis/pyscripts)
Caches  output/timing_vs_energy/pairs_<run>.npz (gitignored).  Outputs here: sigma_t_vs_energy_<STAMP>.pdf / .tsv,
        results_<STAMP>.md.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cluster_time"))
import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import norm

import ct_common as K

C = K.C
STAMP = "20261230"
OUT = os.path.join(C.PYS, "output", "timing_vs_energy")
ENERGIES = [("0.73 GeV H2", (24590, 24603)),
            ("2.24 GeV H2", (25228, 25257, 25260, 25299, 25320)),
            ("3.49 GeV H2", (24698, 24911, 24937))]
E_MIN = 10.0                 # MeV, member energy threshold and lowest bin edge
T_WIN = C.T_MEM              # ns, member window about the seed time (20 ns, timing_states D2)
BINS_PER_DECADE = 10
N_MIN = 500                  # minimum pairs (A) or clusters (B) per bin
R_MAX = 2.0                  # largest hi / lo of a merged bin; pairs with max(E) / min(E) > R_MAX are not stored
FIT_LO, FIT_HI = 50.0, 700.0
NPS_A, NPS_P = 0.112, -0.845
CHECK_E = (100.0, 500.0, 1000.0)
FLOOR = K.JITTER_FLOOR       # ns
HALF_NCORE = 4.0             # Gaussian + constant fit window: +- HALF_NCORE core widths about the core mean,
HALF_MAX = 3.5               # ns, capped below the +-4 ns accidental-bunch shoulders
TSV = os.path.join(HERE, f"sigma_t_vs_energy_{STAMP}.tsv")
PDF = os.path.join(HERE, f"sigma_t_vs_energy_{STAMP}.pdf")
MD = os.path.join(HERE, f"results_{STAMP}.md")


def nps_eq11(e_mev):
    """NPS Eq. (11), ns."""
    return NPS_A * (np.asarray(e_mev, float) / 1000.0) ** NPS_P


# ------------------------------------------------------------------------------------------------ pure helpers (tested)
def make_pairs(cl, mod, t, e):
    """All member pairs within each cluster.  cl, mod, t, e: flat member arrays (one row per counted member).  Pair order: the
    lower module index first, dt = t1 - t2.  Returns dict e1, e2, dt, m1, m2, cl (one row per pair)."""
    cl, mod = np.asarray(cl, np.int64), np.asarray(mod, np.int64)
    o = np.lexsort((mod, cl))
    cl, mod, t, e = cl[o], mod[o], np.asarray(t, float)[o], np.asarray(e, float)[o]
    u, start, cnt = np.unique(cl, return_index=True, return_counts=True)
    out = {q: [] for q in ("i", "j")}
    for n in np.unique(cnt[cnt >= 2]):
        s = start[cnt == n]
        a, b = np.triu_indices(n, 1)
        out["i"].append((s[:, None] + a[None, :]).ravel())
        out["j"].append((s[:, None] + b[None, :]).ravel())
    i = np.concatenate(out["i"]) if out["i"] else np.zeros(0, np.int64)
    j = np.concatenate(out["j"]) if out["j"] else np.zeros(0, np.int64)
    return dict(e1=e[i], e2=e[j], dt=t[i] - t[j], m1=mod[i], m2=mod[j], cl=cl[i])


def fine_edges(e_hi, e_lo=E_MIN, per_decade=BINS_PER_DECADE):
    n = max(1, int(np.ceil(per_decade * np.log10(e_hi / e_lo))))
    return np.geomspace(e_lo, e_hi, n + 1)


def merge_bins(e1, e2, edges, nmin=N_MIN, rmax=R_MAX):
    """Bins from the fine grid, swept upward: a bin starting at fine edge a is extended by the next fine bins until it holds >= nmin
    pairs with both energies inside it, while its hi / lo <= rmax; when even the widest allowed span holds fewer, fine bin a is
    dropped and the sweep restarts at a + 1.  For a single energy per entry pass e2 = e1.
    Returns (kept, dropped): lists of (lo, hi, n), dropped per fine bin."""
    edges = np.asarray(edges, float)
    nf = edges.size - 1
    b1 = np.searchsorted(edges, e1, "right") - 1
    b2 = np.searchsorted(edges, e2, "right") - 1
    ok = (b1 >= 0) & (b1 < nf) & (b2 >= 0) & (b2 < nf)
    lo_b, hi_b = np.minimum(b1[ok], b2[ok]), np.maximum(b1[ok], b2[ok])
    M = np.bincount(lo_b * nf + hi_b, minlength=nf * nf).reshape(nf, nf)        # upper-triangular pair counts of fine bins
    count = lambda a, b: int(M[a:b, a:b].sum())                                  # noqa: E731  (fine bins a..b-1)
    kept, dropped = [], []
    a = 0
    while a < nf:
        b = a + 1
        while count(a, b) < nmin and b < nf and edges[b + 1] / edges[a] <= rmax * (1 + 1e-9):
            b += 1
        if count(a, b) >= nmin:
            kept.append((float(edges[a]), float(edges[b]), count(a, b)))
            a = b
            continue
        dropped.append((float(edges[a]), float(edges[a + 1]), count(a, a + 1)))
        a += 1
    return kept, dropped


def in_bin(e1, e2, lo, hi):
    return (e1 >= lo) & (e1 < hi) & (e2 >= lo) & (e2 < hi)


def fit_gauss_const(x, nbins=80, half=None):
    """Binned fit of N w Gauss(mu, s) + k to x within mu_core +- half (default HALF_NCORE x the 2-sigma Gaussian core width of
    ct_common.gauss_core, at least 0.3 ns and at most HALF_MAX = 3.5 ns, below the accidental-bunch shoulders at +-4 ns of the
    low-energy bins); Pearson-weighted least squares iterated three times on the model.
    Returns dict mu, sig, esig, k, chi2, ndf, n, edges, h, p, half."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    med, rs, _, _ = K.gauss_core(x)
    if not np.isfinite(rs):
        med, rs = float(np.median(x)), K.robust_sigma(x)
    half = half or min(max(HALF_NCORE * rs, 0.3), HALF_MAX)
    h, ed = np.histogram(x, nbins, (med - half, med + half))
    c, w = 0.5 * (ed[1:] + ed[:-1]), ed[1] - ed[0]

    def f(c, N, mu, s, k):
        return N * w * norm.pdf(c, mu, s) + k

    p = [max(h.sum(), 1.0), med, max(rs, w), max(float(np.median(np.r_[h[:5], h[-5:]])), 0.0)]
    sg = np.sqrt(np.maximum(h, 1.0))
    cov = None
    for _ in range(3):
        try:
            p, cov = curve_fit(f, c, h, p0=p, sigma=sg, absolute_sigma=True,
                               bounds=([0, med - half, w / 10, 0], [np.inf, med + half, 2 * half, np.inf]), maxfev=20000)
        except RuntimeError:
            break
        sg = np.sqrt(np.maximum(f(c, *p), 1.0))
    m = f(c, *p)
    chi2 = float(np.sum((h - m) ** 2 / np.maximum(m, 1.0)))
    es = float(np.sqrt(cov[2, 2])) if cov is not None and np.isfinite(cov[2, 2]) else np.nan
    return dict(mu=float(p[1]), sig=float(p[2]), esig=es, k=float(p[3]), chi2=chi2, ndf=nbins - 4, n=int(x.size), edges=ed, h=h,
                p=np.asarray(p, float), half=float(half))


def fit_power(e_mev, s, es, lo=FIT_LO, hi=FIT_HI, p_fixed=None):
    """sigma = a (E / GeV)^p on the points with lo <= E <= hi; p_fixed: fit a only.  Returns dict a, ea, p, ep, chi2, ndf, n."""
    e_mev, s, es = (np.asarray(v, float) for v in (e_mev, s, es))
    m = (e_mev >= lo) & (e_mev <= hi) & np.isfinite(s) & np.isfinite(es) & (es > 0)
    npar = 1 if p_fixed is not None else 2
    out = dict(a=np.nan, ea=np.nan, p=np.nan if p_fixed is None else p_fixed, ep=np.nan if p_fixed is None else 0.0,
               chi2=np.nan, ndf=int(m.sum()) - npar, n=int(m.sum()))
    if m.sum() < npar + 1:
        return out
    x = e_mev[m] / 1000.0
    if p_fixed is None:
        f = lambda x, a, p: a * x ** p                                          # noqa: E731
        p0 = [float(np.median(s[m] * x ** 0.8)), -0.8]
    else:
        f = lambda x, a: a * x ** p_fixed                                       # noqa: E731
        p0 = [float(np.median(s[m] / x ** p_fixed))]
    pp, cov = curve_fit(f, x, s[m], p0=p0, sigma=es[m], absolute_sigma=True, maxfev=20000)
    out.update(a=float(pp[0]), ea=float(np.sqrt(cov[0, 0])), chi2=float(np.sum(((s[m] - f(x, *pp)) / es[m]) ** 2)))
    if p_fixed is None:
        out.update(p=float(pp[1]), ep=float(np.sqrt(cov[1, 1])))
    return out


def quad_model(e_gev, a, b, c):
    e_gev = np.asarray(e_gev, float)
    return np.sqrt((a / e_gev) ** 2 + b ** 2 / e_gev + c ** 2)


def fit_quad(e_mev, s, es):
    """sigma^2 = (a/E)^2 + (b/sqrt(E))^2 + c^2, E in GeV, a, b, c >= 0.  Returns dict a, b, c, ea, eb, ec, corr (3 x 3), chi2, ndf,
    n, at_bound (names of parameters at 0), degenerate (pairs with |corr| > 0.9)."""
    e_mev, s, es = (np.asarray(v, float) for v in (e_mev, s, es))
    m = np.isfinite(s) & np.isfinite(es) & (es > 0)
    out = dict(a=np.nan, b=np.nan, c=np.nan, ea=np.nan, eb=np.nan, ec=np.nan, corr=np.full((3, 3), np.nan), chi2=np.nan,
               ndf=int(m.sum()) - 3, n=int(m.sum()), at_bound=[], degenerate=[])
    if m.sum() < 4:
        return out
    x = e_mev[m] / 1000.0
    best = None
    smin = float(s[m].min())
    for p0 in ([0.01, 0.05, 0.5 * smin], [0.05, 0.01, 0.5 * smin], [0.001, 0.1, 0.1 * smin], [0.02, 0.02, 0.9 * smin]):
        try:
            pp, cov = curve_fit(quad_model, x, s[m], p0=p0, sigma=es[m], absolute_sigma=True, bounds=(0, np.inf), maxfev=50000)
        except RuntimeError:
            continue
        chi2 = float(np.sum(((s[m] - quad_model(x, *pp)) / es[m]) ** 2))
        if best is None or chi2 < best[2] - 1e-9:
            best = (pp, cov, chi2)
    if best is None:
        return out
    pp, cov, chi2 = best
    err = np.sqrt(np.clip(np.diag(cov), 0, None))
    with np.errstate(invalid="ignore", divide="ignore"):
        corr = cov / np.outer(err, err)
    names = ("a", "b", "c")
    bound = [i for i in range(3) if pp[i] < 1e-6 * max(pp.max(), 1e-12)]
    err = np.where(np.isin(np.arange(3), bound), np.nan, err)             # the covariance is meaningless for a parameter at its bound
    out.update(a=float(pp[0]), b=float(pp[1]), c=float(pp[2]), ea=float(err[0]), eb=float(err[1]), ec=float(err[2]), corr=corr,
               chi2=chi2, at_bound=[names[i] for i in bound],
               degenerate=[f"{names[i]}-{names[j]}" for i in range(3) for j in range(i + 1, 3) if abs(corr[i, j]) > 0.9],
               cov=cov)
    return out


def quad_err(e_mev, fq):
    """sigma and its error from fit_quad at energies e_mev (numerical gradient on the covariance)."""
    x = np.atleast_1d(np.asarray(e_mev, float)) / 1000.0
    p = np.array([fq["a"], fq["b"], fq["c"]])
    v = quad_model(x, *p)
    if "cov" not in fq:
        return v, np.full_like(v, np.nan)
    g = np.zeros((x.size, 3))
    for i in range(3):
        d = np.zeros(3)
        d[i] = max(1e-6, 1e-4 * abs(p[i]))
        g[:, i] = (quad_model(x, *(p + d)) - quad_model(x, *np.clip(p - d, 0, None))) / (p[i] + d[i] - max(p[i] - d[i], 0))
    free = ~np.isin(["a", "b", "c"], fq["at_bound"])                       # a parameter at its bound counts as fixed
    cov = fq["cov"] * np.outer(free, free)
    return v, np.sqrt(np.einsum("ni,ij,nj->n", g, cov, g))


def interp_loglog(e, xs, ys, es):
    """Log-log interpolation of the points (xs, ys +- es) at e; None outside [min xs, max xs].  Error: linear interpolation of es."""
    xs, ys, es = (np.asarray(v, float) for v in (xs, ys, es))
    o = np.argsort(xs)
    xs, ys, es = xs[o], ys[o], es[o]
    if xs.size == 0 or e < xs[0] or e > xs[-1]:
        return None
    if xs.size == 1:
        return float(ys[0]), float(es[0])
    j = int(np.clip(np.searchsorted(xs, e), 1, xs.size - 1))
    f = (np.log(e) - np.log(xs[j - 1])) / (np.log(xs[j]) - np.log(xs[j - 1]))
    return float(np.exp((1 - f) * np.log(ys[j - 1]) + f * np.log(ys[j]))), float((1 - f) * es[j - 1] + f * es[j])


# ------------------------------------------------------------------------------------------------ data
_DUMP = {}


def dump(rt):
    """thr_clusters.npz of a run type as a dict with member offsets 'off'."""
    if rt not in _DUMP:
        z = np.load(os.path.join(K.EP_DIR, K.EP_CFG[rt]["dir"], "thr_clusters.npz"))
        d = {q: z[q] for q in ("run", "split", "ev", "seed", "nmem", "mi", "me")}
        d["off"] = np.concatenate([[0], np.cumsum(d["nmem"])])
        _DUMP[rt] = d
    return _DUMP[rt]


def gains(rt, run, names):
    """Per-module gain of a run: gains.tsv (moller 0, nonlinear 0), then ring/gains.tsv for modules absent there, else 1.
    Returns g (per module index) and the source code per module (0 unity, 1 pool table, 2 ring table)."""
    g = np.ones(len(names))
    src = np.zeros(len(names), np.int8)
    idx = {str(n): i for i, n in enumerate(names)}
    for code, rel in ((2, os.path.join("ring", "gains.tsv")), (1, "gains.tsv")):        # pool table last: it wins
        p = os.path.join(K.EP_DIR, K.EP_CFG[rt]["dir"], rel)
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                if int(r["run"]) == run and r["moller"] == "0" and r["nonlinear"] == "0" and r["module"] in idx:
                    g[idx[r["module"]]] = float(r["g"])
                    src[idx[r["module"]]] = code
    return g, src


def build_run(run, log=print):
    """Per-run cache: the e-p sample (RF method arrays) and the member pairs (NPS method)."""
    rt = K.RUN_TYPE[run]
    tab = K.table(run, ep=True)
    sel, ex, flow = K.ep_mask(run, tab)
    res = K.residuals(tab, sel=sel, extra=dict(ex, row=np.arange(len(tab["seed"]))))
    row = res["row"].astype(np.int64)
    names = np.asarray(tab["mod_name"]).astype(str)
    pwo4 = np.asarray(tab["mod_pwo4"], bool)
    g, gsrc = gains(rt, run, names)
    n_ep = row.size
    out = dict(run=run, r=res["r"], seed=res["seed"], e_seed=g[res["seed"]] * res["e"], e_seed_raw=res["e"], e_cl=res["e_corr"],
               n_ep=n_ep)
    if n_ep == 0:
        log(f"[pairs] run {run}: no e-p clusters")
        return out | {q: np.zeros(0) for q in ("e1", "e2", "dt", "m1", "m2", "cl")} | dict(n_mem=0, n_mem_cut=0, n_pairs_all=0,
                                                                                           me_over_he=np.nan, gain_frac=np.zeros(3))
    # e-p cluster -> dump row
    d = dump(rt)
    s = np.load(glob_scan(run), allow_pickle=True)
    evn_scan = s["ev_number"]
    di = np.flatnonzero(d["run"] == run)
    kd = K._key(d["split"][di], evn_scan[d["ev"][di]], d["seed"][di])
    ke = K._key(tab["split"][row], tab["ev_number"][row], tab["seed"][row])
    o = np.argsort(kd)
    pos = np.minimum(np.searchsorted(kd[o], ke), kd.size - 1)
    hit = kd[o][pos] == ke
    if not hit.all():
        raise RuntimeError(f"run {run}: {int((~hit).sum())} e-p clusters without a dump row")
    drow = di[o][pos]
    # flat members
    ln = d["nmem"][drow]
    cl = np.repeat(np.arange(n_ep), ln)
    st = np.repeat(d["off"][drow], ln)
    k = np.arange(ln.sum()) - np.repeat(np.cumsum(ln) - ln, ln)
    mi, me = d["mi"][st + k].astype(np.int64), d["me"][st + k].astype(float)
    evi = np.repeat(d["ev"][drow].astype(np.int64), ln)
    _, first = np.unique(cl * 4096 + mi, return_index=True)        # first occurrence of a module in a cluster (the larger pulse)
    first.sort()
    cl, mi, me, evi = cl[first], mi[first], me[first], evi[first]
    # scan hits (non-extra) of (event, module)
    hx = s["h_extra"]
    keep = np.flatnonzero(~hx)
    kk = s["h_ev"][keep].astype(np.int64) * 4096 + s["h_mod"][keep].astype(np.int64)
    p = np.minimum(np.searchsorted(kk, evi * 4096 + mi), kk.size - 1)
    found = kk[p] == evi * 4096 + mi
    hr = keep[p]
    t = np.where(found, s["h_t"][hr].astype(float) - np.asarray(tab["toff"])[mi], np.nan)
    hk = np.where(found, s["h_k"][hr], -1)
    he = np.where(found, s["h_e"][hr].astype(float), np.nan)
    e = g[mi] * me
    tseed = tab["t_seed_c"][row][cl]
    ok = found & pwo4[mi] & (hk == 1) & np.isfinite(t) & (np.abs(t - tseed) <= T_WIN) & (e >= E_MIN)
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = me[found & (he > 50)] / he[found & (he > 50)]
    pr = make_pairs(cl[ok], mi[ok], t[ok], e[ok])
    n_all = pr["e1"].size
    m = np.maximum(pr["e1"], pr["e2"]) <= R_MAX * np.minimum(pr["e1"], pr["e2"])
    pr = {q: v[m] for q, v in pr.items()}
    gf = np.array([(gsrc[mi[ok]] == c).mean() for c in (0, 1, 2)])
    log(f"[pairs] run {run}: {n_ep} e-p clusters, {found.sum()} stored members of {mi.size}, {ok.sum()} counted, "
        f"{n_all} pairs, {m.sum()} with max/min E <= {R_MAX}; me/h_e median {np.median(ratio):.4f}")
    return out | dict(e1=pr["e1"].astype(np.float32), e2=pr["e2"].astype(np.float32), dt=pr["dt"].astype(np.float32),
                      m1=pr["m1"].astype(np.int16), m2=pr["m2"].astype(np.int16), cl=pr["cl"].astype(np.int32),
                      n_mem=int(mi.size), n_mem_found=int(found.sum()), n_mem_cut=int(ok.sum()), n_pairs_all=int(n_all),
                      me_over_he=float(np.median(ratio)) if ratio.size else np.nan, gain_frac=gf)


def glob_scan(run):
    import glob
    f = sorted(glob.glob(C.BSCAN_GLOB % run))
    if len(f) != 1:
        raise RuntimeError(f"run {run}: expected one scan file, found {f}")
    return f[0]


def load_run(run, rebuild=False, log=print):
    p = os.path.join(OUT, f"pairs_{run}.npz")
    if os.path.exists(p) and not rebuild:
        z = np.load(p)
        return {q: z[q] for q in z.files}
    d = build_run(run, log)
    os.makedirs(OUT, exist_ok=True)
    np.savez(p, **{q: np.asarray(v) for q, v in d.items()})
    return {q: np.asarray(v) for q, v in d.items()}


# ------------------------------------------------------------------------------------------------ analysis
def analyse(rebuild=False, log=print):
    R = {}
    for rt, runs in ENERGIES:
        ebeam = K.EP_CFG[rt]["ebeam"]
        D = {r: load_run(r, rebuild, log) for r in runs}
        cat = lambda q: np.concatenate([np.atleast_1d(D[r][q]) for r in runs])        # noqa: E731
        e1, e2, dt = cat("e1").astype(float), cat("e2").astype(float), cat("dt").astype(float)
        ckey = np.repeat(np.arange(len(runs), dtype=np.int64), [np.size(D[r]["e1"]) for r in runs]) << 32 | cat("cl").astype(np.int64)
        edges = fine_edges(ebeam)
        kept, dropped = merge_bins(e1, e2, edges)
        nps = []
        for lo, hi, n in kept:
            m = in_bin(e1, e2, lo, hi)
            x = dt[m]
            f = fit_gauss_const(x)
            mu, s, es, nc = K.gauss_core(x)
            ec = float(np.exp(np.mean(np.log(np.r_[e1[m], e2[m]]))))
            nps.append(dict(lo=lo, hi=hi, n=int(m.sum()), e=ec, n_cl=int(np.unique(ckey[m]).size),
                            sig=f["sig"] / np.sqrt(2), esig=f["esig"] / np.sqrt(2), mu=f["mu"], k=f["k"], chi2=f["chi2"], ndf=f["ndf"],
                            core=s / np.sqrt(2), ecore=es / np.sqrt(2), fit=f))
        rf = {}
        for var, lab in (("e_seed", "seed"), ("e_cl", "cluster")):
            ev, r = cat(var).astype(float), cat("r").astype(float)
            ok = np.isfinite(ev)
            ev, r = ev[ok], r[ok]
            kb, db = merge_bins(ev, ev, fine_edges(ebeam * 1.2))
            rows = []
            for lo, hi, n in kb:
                m = (ev >= lo) & (ev < hi)
                mu, s, es, nc = K.gauss_core(r[m])
                rows.append(dict(lo=lo, hi=hi, n=int(m.sum()), e=float(np.exp(np.mean(np.log(ev[m])))), sig=s, esig=es, mu=mu,
                                 sig_q=float(np.sqrt(max(s ** 2 - FLOOR ** 2, 0.0)))))
            rf[lab] = dict(rows=rows, dropped=db)
        fits = {}
        for meth, rows in (("NPS", nps), ("RF seed", rf["seed"]["rows"]), ("RF cluster", rf["cluster"]["rows"])):
            xs = np.array([q["e"] for q in rows])
            ys = np.array([q["sig"] for q in rows])
            es = np.array([q["esig"] for q in rows])
            fits[meth] = dict(pow=fit_power(xs, ys, es), pow_fixed=fit_power(xs, ys, es, p_fixed=NPS_P), quad=fit_quad(xs, ys, es))
        info = dict(runs=runs, n_ep={r: int(D[r]["n_ep"]) for r in runs},
                    n_mem={r: int(D[r].get("n_mem", 0)) for r in runs}, n_mem_found={r: int(D[r].get("n_mem_found", 0)) for r in runs},
                    n_mem_cut={r: int(D[r].get("n_mem_cut", 0)) for r in runs}, n_pairs_all={r: int(D[r].get("n_pairs_all", 0)) for r in runs},
                    n_pairs_kept={r: int(np.size(D[r]["e1"])) for r in runs},
                    me_over_he={r: float(D[r].get("me_over_he", np.nan)) for r in runs},
                    gain_frac={r: np.asarray(D[r].get("gain_frac", np.zeros(3))) for r in runs}, ebeam=ebeam)
        R[rt] = dict(nps=nps, dropped=dropped, rf=rf, fits=fits, info=info)
        log(f"[{rt}] NPS bins {len(nps)} (dropped {len(dropped)}), pairs in bins {sum(q['n'] for q in nps)}")
    # pooled NPS-method fit over the three energies
    xs = np.array([q["e"] for rt in R for q in R[rt]["nps"]])
    ys = np.array([q["sig"] for rt in R for q in R[rt]["nps"]])
    es = np.array([q["esig"] for rt in R for q in R[rt]["nps"]])
    pooled = dict(pow=fit_power(xs, ys, es), pow_fixed=fit_power(xs, ys, es, p_fixed=NPS_P), quad=fit_quad(xs, ys, es))
    return R, pooled


def compare_nps(R, pooled):
    """Our sigma_t at CHECK_E: per energy by log-log interpolation of the NPS-method bins and of the RF-method seed-energy bins."""
    out = []
    for e in CHECK_E:
        row = dict(e=e, nps=float(nps_eq11(e)))
        for rt in R:
            q = R[rt]["nps"]
            v = interp_loglog(e, [x["e"] for x in q], [x["sig"] for x in q], [x["esig"] for x in q])
            row[rt] = v
            q = R[rt]["rf"]["seed"]["rows"]
            row["RF " + rt] = interp_loglog(e, [x["e"] for x in q], [x["sig"] for x in q], [x["esig"] for x in q])
        out.append(row)
    return out


# ------------------------------------------------------------------------------------------------ outputs
COLORS = {"0.73 GeV H2": "#4c78a8", "2.24 GeV H2": "#f58518", "3.49 GeV H2": "#54a24b"}
FMT = lambda v, e, d=1: ("%.*f +- %.*f" % (d, v, d, e)) if np.isfinite(v) else "n/a"        # noqa: E731


def ps(v):
    return 1e3 * v


def write_tsv(R, pooled):
    cols = ["table", "run_type", "method", "lo_mev", "hi_mev", "e_mev", "n", "sig_ps", "err_ps", "core_ps", "core_err_ps", "mu_ps",
            "const", "chi2", "ndf", "sig_minus_floor_ps", "note"]
    rows = []
    for rt in R:
        for q in R[rt]["nps"]:
            rows.append(dict(table="bin", run_type=rt, method="NPS pair", lo_mev="%.2f" % q["lo"], hi_mev="%.2f" % q["hi"], e_mev="%.2f" % q["e"],
                             n=q["n"], sig_ps="%.2f" % ps(q["sig"]), err_ps="%.2f" % ps(q["esig"]), core_ps="%.2f" % ps(q["core"]),
                             core_err_ps="%.2f" % ps(q["ecore"]), mu_ps="%.2f" % ps(q["mu"]), const="%.2f" % q["k"],
                             chi2="%.1f" % q["chi2"], ndf=q["ndf"], note=f"clusters {q['n_cl']}"))
        for lo, hi, n in R[rt]["dropped"]:
            rows.append(dict(table="dropped", run_type=rt, method="NPS pair", lo_mev="%.2f" % lo, hi_mev="%.2f" % hi, n=n))
        for lab in ("seed", "cluster"):
            for q in R[rt]["rf"][lab]["rows"]:
                rows.append(dict(table="bin", run_type=rt, method=f"RF {lab}", lo_mev="%.2f" % q["lo"], hi_mev="%.2f" % q["hi"],
                                 e_mev="%.2f" % q["e"], n=q["n"], sig_ps="%.2f" % ps(q["sig"]), err_ps="%.2f" % ps(q["esig"]),
                                 mu_ps="%.2f" % ps(q["mu"]), sig_minus_floor_ps="%.2f" % ps(q["sig_q"])))
    for rt, F in [(rt, R[rt]["fits"]) for rt in R] + [("pooled", {"NPS": pooled})]:
        for meth, f in F.items():
            for kind in ("pow", "pow_fixed"):
                p = f[kind]
                rows.append(dict(table="fit_" + kind, run_type=rt, method=meth, n=p["n"], chi2="%.2f" % p["chi2"], ndf=p["ndf"],
                                 note="a = %.4f +- %.4f ns, p = %.4f +- %.4f, %g-%g MeV" % (p["a"], p["ea"], p["p"], p["ep"], FIT_LO, FIT_HI)))
            q = f["quad"]
            rows.append(dict(table="fit_quad", run_type=rt, method=meth, n=q["n"], chi2="%.2f" % q["chi2"], ndf=q["ndf"],
                             note="a = %.5f +- %.5f ns GeV, b = %.5f +- %.5f ns GeV^0.5, c = %.5f +- %.5f ns; at bound %s; |corr| > 0.9 %s"
                             % (q["a"], q["ea"], q["b"], q["eb"], q["c"], q["ec"], q["at_bound"] or "-", q["degenerate"] or "-")))
    with open(TSV, "w") as fh:
        fh.write(f"# sigma_t vs energy, e-p clusters, PbWO4; NPS pair method sigma = sigma_dt / sqrt(2) (Gaussian + constant), RF method "
                 f"sigma_core; TDC floor {ps(FLOOR):.1f} ps quoted (RF only, sig_minus_floor_ps = quadrature-subtracted variant)\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def fit_lines(f, unit_ps=True):
    p, pf, q = f["pow"], f["pow_fixed"], f["quad"]
    return [f"power 50-700 MeV: a = {p['a']:.4f} +- {p['ea']:.4f} ns, p = {p['p']:.3f} +- {p['ep']:.3f}, chi2/ndf = {p['chi2']:.1f}/{p['ndf']}",
            f"power, p = -0.845 fixed: a = {pf['a']:.4f} +- {pf['ea']:.4f} ns, chi2/ndf = {pf['chi2']:.1f}/{pf['ndf']}",
            f"quadrature: a = {q['a']:.4f} +- {q['ea']:.4f} ns GeV, b = {q['b']:.4f} +- {q['eb']:.4f} ns GeV^1/2, "
            f"c = {q['c']:.4f} +- {q['ec']:.4f} ns, chi2/ndf = {q['chi2']:.1f}/{q['ndf']}"
            + (f"; at bound: {','.join(q['at_bound'])}" if q["at_bound"] else "")
            + (f"; |corr| > 0.9: {','.join(q['degenerate'])}" if q["degenerate"] else "")]


def plots(R, pooled, cmp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    ee = np.geomspace(8, 4000, 300)
    with PdfPages(PDF) as pdf:
        # cover
        fig = plt.figure(figsize=(8.5, 11))
        fig.text(0.07, 0.95, "Energy-dependent time resolution of PbWO4 hits in e-p clusters", fontsize=14, weight="bold")
        lines = [f"cluster_time e-p sample, {STAMP}; script waveform_analysis/timing_vs_energy/sigma_t_vs_energy.py", ""]
        for rt in R:
            I = R[rt]["info"]
            import textwrap
            lines += textwrap.wrap(f"{rt} (E_beam {I['ebeam']:.1f} MeV): runs " + ", ".join(f"{r} ({I['n_ep'][r]:,} e-p clusters)"
                                                                                       for r in I["runs"]), 110, subsequent_indent="    ")
            lines.append(f"    counted members {sum(I['n_mem_cut'].values()):,}, pairs {sum(I['n_pairs_all'].values()):,}, "
                         f"in same-bin bins {sum(q['n'] for q in R[rt]['nps']):,}")
        lines += ["",
                  "Selection: select_ep (ct_common; single cluster above 500 MeV x kE, pool seed, seed energy >= 200 MeV x kE, used module,",
                  "elastic window, Moller tag rejected), seed h_k == 1, module-runs with >= 200 clusters.  PbWO4 members only.",
                  "",
                  "Hit time: matched-filter template fit (onset + t50, energy_resolution_benchmark scan h_t) minus the TCAL offset.",
                  "Hit energy: g x me; me = dump member energy (scan h_e = pulse integral x database calibration factor),",
                  "g = per-run module gain of the control v3 report (ep_report/<rt>/gains.tsv; ring/gains.tsv; else 1).",
                  "",
                  "(A) NPS pair method (Hamdi et al., Sec. 4.2): members with h_k == 1, |t - t_seed| <= 20 ns, E >= 10 MeV;",
                  "    all pairs in one cluster with both energies in the same bin; dt = t(lower module index) - t(higher);",
                  "    Gaussian + constant fit within +-4 core widths; sigma_t = sigma_dt / sqrt(2).",
                  "    Cross-check: iterative 2-sigma Gaussian core (ct_common.gauss_core) / sqrt(2).",
                  "(B) RF method: r = fold(t_seed - nearest RF edge) - circular mean of the seed module in its run;",
                  "    sigma_core vs calibrated seed energy (and vs corrected cluster energy).",
                  f"Bins: {BINS_PER_DECADE} per decade from 10 MeV to E_beam, widened upward to >= {N_MIN} entries (hi/lo <= {R_MAX:g}), else dropped.",
                  "",
                  "NPS Eq. (11):  sigma_t(E) = (0.112 ns) [E / (1 GeV)]^-0.845, fitted 50-700 MeV",
                  "(W. Hamdi et al., NIM A 1086 (2026) 171323, Fig. 11).",
                  "Our fits: a (E/GeV)^p over 50-700 MeV (free p; p = -0.845 fixed), and",
                  "sigma^2 = (a/E)^2 + (b/sqrt(E))^2 + c^2 (E in GeV) over the full range.",
                  f"TDC quantisation floor {ps(FLOOR):.1f} ps (RF method only): quoted, not subtracted (labelled column in the tables).",
                  "", "Our sigma_t vs Eq. (11) (log-log interpolation of the bins; '-' outside them):"]
        for row in cmp:
            s = f"  E = {row['e']:.0f} MeV: NPS {ps(row['nps']):.0f} ps;"
            for rt in R:
                v = row[rt]
                s += f" {rt.split()[0]} " + (f"{ps(v[0]):.0f} +- {ps(v[1]):.0f}" if v else "-") + ";"
            rfs = [f"{rt.split()[0]} {ps(row['RF ' + rt][0]):.0f} +- {ps(row['RF ' + rt][1]):.0f}" for rt in R if row["RF " + rt]]
            lines += [s, "      RF method: " + ("; ".join(rfs) or "-") + (" ps" if rfs else "")]
        fig.text(0.07, 0.91, "\n".join(lines), fontsize=7.6, va="top", family="monospace")
        pdf.savefig(fig)
        plt.close(fig)
        # page 1 money plot
        fig, ax = plt.subplots(figsize=(9, 7))
        for rt in R:
            q = R[rt]["nps"]
            ax.errorbar([x["e"] / 1000 for x in q], [x["sig"] for x in q], [x["esig"] for x in q],
                        xerr=[[(x["e"] - x["lo"]) / 1000 for x in q], [(x["hi"] - x["e"]) / 1000 for x in q]],
                        fmt="o", ms=4, color=COLORS[rt], label=f"{rt}, NPS pair method", lw=0.8)
            pw = R[rt]["fits"]["NPS"]["pow"]
            if np.isfinite(pw["a"]):
                xx = np.geomspace(FIT_LO, FIT_HI, 50)
                ax.plot(xx / 1000, pw["a"] * (xx / 1000) ** pw["p"], "-", color=COLORS[rt], lw=1, alpha=0.7)
        ax.plot(ee / 1000, nps_eq11(ee), ":", color="gray", lw=1)
        m = (ee >= FIT_LO) & (ee <= FIT_HI)
        ax.plot(ee[m] / 1000, nps_eq11(ee[m]), ":", color="red", lw=2, label="NPS Eq. (11), 50-700 MeV")
        fq = pooled["quad"]
        if np.isfinite(fq["a"]):
            ax.plot(ee / 1000, quad_model(ee / 1000, fq["a"], fq["b"], fq["c"]), "k--", lw=1.2,
                    label="our fit a/E + b/sqrt(E) + c (quadrature), three energies:\n"
                          f"a = {fq['a']*1e3:.1f} ps GeV, b = {fq['b']*1e3:.1f} ps GeV^1/2, c = {fq['c']*1e3:.1f} ps"
                          + (f" ({', '.join(fq['at_bound'])} at bound 0; chi2/ndf {fq['chi2']:.0f}/{fq['ndf']})" if fq["at_bound"] else ""))
        pp = pooled["pow"]
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("block energy (GeV)")
        ax.set_ylabel("sigma_t (ns)")
        ax.set_xlim(0.008, 4)
        ax.set_title("sigma_t vs block energy, NPS pair method, e-p clusters (PbWO4)\n"
                     f"thin lines: per-energy a (E/GeV)^p over 50-700 MeV; three energies pooled: a = {pp['a']:.3f} +- {pp['ea']:.3f} ns, "
                     f"p = {pp['p']:.3f} +- {pp['ep']:.3f}", fontsize=9)
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=8)
        pdf.savefig(fig)
        plt.close(fig)
        # page 2 RF method
        fig, ax = plt.subplots(figsize=(9, 7))
        for rt in R:
            for lab, mk, fill in (("seed", "s", True), ("cluster", "D", False)):
                q = R[rt]["rf"][lab]["rows"]
                ax.errorbar([x["e"] / 1000 for x in q], [x["sig"] for x in q], [x["esig"] for x in q], fmt=mk, ms=4, color=COLORS[rt],
                            mfc=COLORS[rt] if fill else "none", lw=0.8, label=f"{rt}, RF vs {lab} energy")
            q = R[rt]["nps"]
            ax.plot([x["e"] / 1000 for x in q], [x["sig"] for x in q], "o", ms=3, color=COLORS[rt], alpha=0.3)
        ax.plot(ee[m] / 1000, nps_eq11(ee[m]), ":", color="red", lw=2, label="NPS Eq. (11), 50-700 MeV")
        ax.plot(ee / 1000, nps_eq11(ee), ":", color="gray", lw=1)
        ax.axhline(FLOOR, color="gray", lw=0.8, ls="-.", label=f"TDC quantisation floor {ps(FLOOR):.1f} ps")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(0.008, 4)
        ax.set_xlabel("seed or cluster energy (GeV)")
        ax.set_ylabel("sigma_core of t_seed - t_RF (ns)")
        ax.set_title("RF method: seed time minus RF, per-module recentred (faint circles: NPS pair method)", fontsize=9)
        ax.grid(True, which="both", alpha=0.3)
        ax.legend(fontsize=7)
        pdf.savefig(fig)
        plt.close(fig)
        # page 3 example dt histograms
        fig, axs = plt.subplots(len(R), 2, figsize=(9, 3.3 * len(R)))
        for ax2, rt in zip(np.atleast_2d(axs), R):
            q = R[rt]["nps"]
            for ax, x in zip(ax2, (q[0], q[-1])):
                f = x["fit"]
                c = 0.5 * (f["edges"][1:] + f["edges"][:-1])
                w = f["edges"][1] - f["edges"][0]
                ax.errorbar(c, f["h"], np.sqrt(f["h"]), fmt=".", color="k", ms=3, lw=0.6)
                cc = np.linspace(c[0], c[-1], 400)
                N, mu, s, k = f["p"]
                ax.plot(cc, N * w * norm.pdf(cc, mu, s) + k, color=COLORS[rt], lw=1.4)
                ax.axhline(k, color="gray", ls=":", lw=0.8)
                ax.set_title(f"{rt}: both {x['lo']:.0f}-{x['hi']:.0f} MeV, {x['n']:,} pairs\n"
                             f"sigma_dt = {ps(f['sig']):.0f} +- {ps(f['esig']):.0f} ps -> sigma_t = {ps(x['sig']):.0f} ps, "
                             f"chi2/ndf {f['chi2']:.0f}/{f['ndf']}", fontsize=8)
                ax.set_xlabel("dt = t1 - t2 (ns)", fontsize=8)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)
        # table pages
        for rt in R:
            hdr = ["bin (MeV)", "E (MeV)", "pairs", "clusters", "sigma_t (ps)", "core/sqrt2 (ps)", "mu_dt (ps)", "const", "chi2/ndf"]
            cells = [[f"{q['lo']:.1f}-{q['hi']:.1f}", f"{q['e']:.1f}", f"{q['n']:,}", f"{q['n_cl']:,}", FMT(ps(q["sig"]), ps(q["esig"])),
                      FMT(ps(q["core"]), ps(q["ecore"])), f"{ps(q['mu']):.0f}", f"{q['k']:.1f}", f"{q['chi2']:.0f}/{q['ndf']}"] for q in R[rt]["nps"]]
            table_page(pdf, plt, f"{rt}: NPS pair method, per bin", hdr, cells,
                       fit_lines(R[rt]["fits"]["NPS"]) + [f"dropped bins (fewer than {N_MIN} pairs, no merge within hi/lo <= {R_MAX:g}): "
                                                         + (", ".join(f"{lo:.0f}-{hi:.0f} ({n})" for lo, hi, n in R[rt]["dropped"]) or "none")])
        for rt in R:
            hdr = ["axis", "bin (MeV)", "E (MeV)", "clusters", "sigma_core (ps)", "minus 6.8 ps floor (ps)", "mu (ps)"]
            cells = [[lab, f"{q['lo']:.1f}-{q['hi']:.1f}", f"{q['e']:.1f}", f"{q['n']:,}", FMT(ps(q["sig"]), ps(q["esig"])),
                      f"{ps(q['sig_q']):.1f}", f"{ps(q['mu']):.1f}"] for lab in ("seed", "cluster") for q in R[rt]["rf"][lab]["rows"]]
            table_page(pdf, plt, f"{rt}: RF method, per bin", hdr, cells,
                       ["seed energy: " + "; ".join(fit_lines(R[rt]["fits"]["RF seed"])),
                        "cluster energy: " + "; ".join(fit_lines(R[rt]["fits"]["RF cluster"]))])


def table_page(pdf, plt, title, hdr, cells, notes):
    fig, ax = plt.subplots(figsize=(11, 8.5))
    ax.axis("off")
    ax.set_title(title, fontsize=11)
    if cells:
        t = ax.table(cellText=cells, colLabels=hdr, loc="upper center", cellLoc="center")
        t.auto_set_font_size(False)
        t.set_fontsize(7)
        t.scale(1, 1.25)
    import textwrap
    txt = "\n".join(textwrap.fill(s, 150) for s in notes)
    ax.text(0.0, -0.02, txt, transform=ax.transAxes, fontsize=7, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


def pv(v, e, d=4):
    """value +- error for the md tables: n/a when not fitted, '0 (bound)' for a parameter at its bound."""
    if not np.isfinite(v):
        return "n/a"
    if not np.isfinite(e):
        return "%.*f (bound)" % (d, v)
    return "%.*f +- %.*f" % (d, v, d, e)


def cn(f):
    return f"{f['chi2']:.1f}/{f['ndf']}" if np.isfinite(f["chi2"]) else "n/a"


def write_md(R, pooled, cmp):
    L = [f"# sigma_t vs energy, e-p clusters, PbWO4 ({STAMP}): numbers", "",
         "Generated by `sigma_t_vs_energy.py`; prose and interpretation in `README.md`. Times in ps; errors are statistical "
         "(fit covariance; pairs of one cluster share members, so the pair-method errors are somewhat underestimated).", "",
         "## Data", "", "| run type | run | e-p clusters | members (dump) | members with a stored hit | counted members | pairs | pairs max/min E <= 2 | me / h_e (median) | counted members with gain from pool / ring / unity table (%) |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for rt in R:
        I = R[rt]["info"]
        for r in I["runs"]:
            gf = I["gain_frac"][r]
            L.append(f"| {rt} | {r} | {I['n_ep'][r]:,} | {I['n_mem'][r]:,} | {I['n_mem_found'][r]:,} | {I['n_mem_cut'][r]:,} | "
                     f"{I['n_pairs_all'][r]:,} | {I['n_pairs_kept'][r]:,} | {I['me_over_he'][r]:.4f} | "
                     f"{100*gf[1]:.1f} / {100*gf[2]:.1f} / {100*gf[0]:.1f} |")
    L += ["", "## NPS pair method per bin (sigma_t = sigma_dt / sqrt(2), Gaussian + constant; core = iterative 2-sigma Gaussian core / sqrt(2))", ""]
    for rt in R:
        L += [f"### {rt}", "", "| bin (MeV) | E (MeV, geometric mean) | pairs | clusters | sigma_t | core | mu_dt | constant / bin | chi2/ndf |",
              "|---|---|---|---|---|---|---|---|---|"]
        for q in R[rt]["nps"]:
            L.append(f"| {q['lo']:.1f}-{q['hi']:.1f} | {q['e']:.1f} | {q['n']:,} | {q['n_cl']:,} | {FMT(ps(q['sig']), ps(q['esig']))} | "
                     f"{FMT(ps(q['core']), ps(q['ecore']))} | {ps(q['mu']):.1f} | {q['k']:.2f} | {q['chi2']:.1f}/{q['ndf']} |")
        L += ["", "Dropped bins (fewer than %d pairs and no merge within hi/lo <= %g): " % (N_MIN, R_MAX)
              + (", ".join(f"{lo:.0f}-{hi:.0f} MeV ({n} pairs)" for lo, hi, n in R[rt]["dropped"]) or "none"), ""]
    L += ["## RF method per bin (sigma_core of the per-module recentred seed-minus-RF residual)", ""]
    for rt in R:
        L += [f"### {rt}", "", "| axis | bin (MeV) | E (MeV) | clusters | sigma_core | sigma_core minus 6.8 ps floor (quadrature) | mu |", "|---|---|---|---|---|---|---|"]
        for lab in ("seed", "cluster"):
            for q in R[rt]["rf"][lab]["rows"]:
                L.append(f"| {lab} | {q['lo']:.1f}-{q['hi']:.1f} | {q['e']:.1f} | {q['n']:,} | {FMT(ps(q['sig']), ps(q['esig']))} | {ps(q['sig_q']):.1f} | {ps(q['mu']):.1f} |")
        L.append("")
    L += ["## Fits", "", "| run type | method | power 50-700 MeV: a (ns), p, chi2/ndf | p = -0.845 fixed: a (ns), chi2/ndf | quadrature: a (ns GeV), b (ns GeV^1/2), c (ns), chi2/ndf | notes |",
          "|---|---|---|---|---|---|"]
    for rt, F in [(rt, R[rt]["fits"]) for rt in R] + [("three energies pooled", {"NPS": pooled})]:
        for meth, f in F.items():
            p, pf, q = f["pow"], f["pow_fixed"], f["quad"]
            note = []
            if q["at_bound"]:
                note.append("at bound 0: " + ",".join(q["at_bound"]))
            if q["degenerate"]:
                note.append("abs(corr) > 0.9: " + ",".join(q["degenerate"]))
            if p["n"] < 3:
                note.append(f"{p['n']} bin(s) in 50-700 MeV")
            if not np.isfinite(p["a"]) and not np.isfinite(q["a"]):
                L.append(f"| {rt} | {meth} | n/a | n/a | n/a | {'; '.join(note) or '-'} |")
                continue
            L.append(f"| {rt} | {meth} | {pv(p['a'], p['ea'])}, {pv(p['p'], p['ep'], 3)}, {cn(p)} | {pv(pf['a'], pf['ea'])}, {cn(pf)} | "
                     f"{pv(q['a'], q['ea'])}, {pv(q['b'], q['eb'])}, {pv(q['c'], q['ec'])}, {cn(q)} | {'; '.join(note) or '-'} |")
    L += ["", "The comparison with the August amplitude-binned study (a = 0.353 ns, b = 0.535 ns floor), the interpretation and the "
          "caveats are in README.md (sections 'Comparison with the August study' and 'Caveats').", ""]
    L += ["", "## Comparison with NPS Eq. (11) (log-log interpolation between bins; '-' outside the bins)", "",
          "| E (MeV) | Eq. (11) | " + " | ".join(f"NPS method {rt}" for rt in R) + " | " + " | ".join(f"RF method {rt}" for rt in R)
          + " |", "|---|---|" + "---|" * (2 * len(R))]
    for row in cmp:
        cells = [(FMT(ps(row[k][0]), ps(row[k][1])) if row[k] else "-") for k in list(R) + [f"RF {rt}" for rt in R]]
        L.append(f"| {row['e']:.0f} | {ps(row['nps']):.1f} | " + " | ".join(cells) + " |")
    L.append("")
    with open(MD, "w") as fh:
        fh.write("\n".join(L))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuild", action="store_true", help="rebuild the per-run pair caches")
    a = ap.parse_args()
    R, pooled = analyse(a.rebuild)
    cmp = compare_nps(R, pooled)
    write_tsv(R, pooled)
    write_md(R, pooled, cmp)
    plots(R, pooled, cmp)
    for rt in R:
        for meth, f in R[rt]["fits"].items():
            print(rt, meth, *fit_lines(f), sep="\n  ")
    print("pooled NPS", *fit_lines(pooled), sep="\n  ")
    for row in cmp:
        print(row["e"], {k: v for k, v in row.items() if k != "e"})
    print("wrote", TSV, MD, PDF)


if __name__ == "__main__":
    main()
