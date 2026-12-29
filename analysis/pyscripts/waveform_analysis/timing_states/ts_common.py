#!/usr/bin/env python3
"""ts_common.py -- shared helpers of the timing_states study (plan notes/plan_timing_baseline_states_20261121.md).

S0 part (this file so far): paths, fold and circular mean, RF dump cache (rf_time_dump.process_split, TDC only),
RF period from A or B edges (D6), nearest / next A edge of a time (D6, same keyed searchsorted as
plot_module_timing_rf.prep), BSCAN loader.  Cluster, D7 and board parts arrive with S1.
"""
from __future__ import annotations

import glob
import os
import sys

os.environ.setdefault("PRAD2_DATABASE_DIR", "/Users/L00338853/work/PRad/prad2evviewer/database")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PYS = os.path.abspath(os.path.join(HERE, "..", ".."))          # analysis/pyscripts
STAMP = "20261121"
EVIO_DIR = "/Users/L00338853/work/PRad/data/evio"
CACHE = os.path.join(PYS, "output", "timing_states")
RF_DIR = os.path.join(CACHE, "rf")
BSCAN_GLOB = os.path.join(PYS, "output", "energy_resolution", "scan", "*", "run_%d.npz")
RUNS = [24590, 24603, 25228, 25257, 25260, 25299, 25320, 24698, 24911, 24937, 25800, 26138, 26230]
RUN_TYPE = {24590: "0.73 GeV H2", 24603: "0.73 GeV H2", 25228: "2.24 GeV H2", 25257: "2.24 GeV H2",
            25260: "2.24 GeV H2", 25299: "2.24 GeV H2", 25320: "2.24 GeV H2", 24698: "3.49 GeV H2",
            24911: "3.49 GeV H2", 24937: "3.49 GeV H2", 25800: "2.24 GeV Ta X17", 26138: "2.24 GeV Ta X17",
            26230: "2.24 GeV Ta X17"}
P_FIX = 4.008            # C++ RF_PERIOD_NS (RfTime.h)
N_SUB = 32               # recorded edges are the RF divided by 32
SP_LO, SP_HI = 120.0, 136.0
SP_NOM = N_SUB * 4.00771  # 128.2467 ns
KEY = 1024.0             # keyed searchsorted: event * KEY + t (t < 1024 ns)


def fold(x, P):
    """x - P * round(x / P), in (-P/2, P/2]."""
    x = np.asarray(x, dtype=np.float64)
    return x - P * np.round(x / P)


def circ_mean(phi, P):
    """Circular mean of phi (ns, period P) in (-P/2, P/2]."""
    a = 2.0 * np.pi * np.asarray(phi, dtype=np.float64) / P
    return float(P / (2.0 * np.pi) * np.arctan2(np.sin(a).mean(), np.cos(a).mean()))


def must_report():
    with open(os.path.join(HERE, "must_report.txt")) as fh:
        return [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]


def rf_path(run, split):
    return os.path.join(RF_DIR, f"{run:06d}_{split:05d}.npz")


def evio_path(run, split):
    return os.path.join(EVIO_DIR, f"prad_{run:06d}.evio.{split:05d}")


def rf_dump(run, split):
    """RF dump of one split (cached under output/timing_states/rf/); TDC decode only (rf_time_dump.process_split)."""
    p = rf_path(run, split)
    if not os.path.exists(p):
        sys.path.insert(0, PYS)
        import rf_time_dump as RFD
        RFD.process_split(evio_path(run, split), RF_DIR)
    return dict(np.load(p, allow_pickle=True))


def load_bscan(run):
    """BSCAN npz of a run as a dict (checks the D2 keys, plan Assumptions)."""
    f = glob.glob(BSCAN_GLOB % run)
    if not f:
        raise FileNotFoundError(f"no BSCAN npz for run {run}")
    z = np.load(f[0], allow_pickle=True)
    need = ("h_ev", "h_mod", "h_t", "h_e", "h_a", "h_k", "h_extra", "ev_number", "ev_split", "splits",
            "mod_name", "mod_pwo4")
    miss = [k for k in need if k not in z.files]
    if miss:
        raise KeyError(f"BSCAN run {run} lacks {miss}")
    return {k: z[k] for k in need}


def rf_edges(rf, ch=0):
    """Edges of channel ch of an RF dump as (ev_rank_per_hit, t) sorted by (event, t); event rank = row of ev_num."""
    off = rf["rf_off"].astype(np.int64)
    n_ev = len(rf["ev_num"])
    ev_of_hit = np.repeat(np.arange(n_ev), np.diff(off))
    k = np.flatnonzero(rf["rf_ch"] == ch)
    ev, t = ev_of_hit[k], rf["rf_t"][k].astype(np.float64)
    o = np.lexsort((t, ev))
    return ev[o], t[o]


def period(rf, ch=0):
    """D6 period from one TDC channel: mean spacing of consecutive edges of an event within 120-136 ns, / 32.

    Returns dict P, err (std / sqrt(n) / 32), n (spacings), n_gap (missing edges implied by spacings > 136 ns),
    n_short (spacings < 120 ns), n_ev_edges (events with >= 1 edge), n_edges.
    """
    ev, t = rf_edges(rf, ch)
    same = ev[1:] == ev[:-1]
    sp = np.diff(t)[same]
    ok = (sp > SP_LO) & (sp < SP_HI)
    d = sp[ok]
    big = sp[sp >= SP_HI]
    gap = int(np.round(big[big < 1000.0] / SP_NOM - 1.0).clip(0).sum())
    # error: ratio estimator over events (spacings of one event share edges and are anticorrelated)
    evs = ev[1:][same][ok]
    if d.size > 1:
        u, inv = np.unique(evs, return_inverse=True)
        S, m = np.bincount(inv, weights=d), np.bincount(inv).astype(float)
        Pm = S.sum() / m.sum()
        err = float(np.sqrt(((S - Pm * m) ** 2).sum()) / m.sum() / N_SUB)
    else:
        err = np.nan
    return dict(P=float(d.mean() / N_SUB) if d.size else np.nan, err=err,
                n=int(d.size), n_gap=gap, n_short=int((sp < SP_LO).sum()), n_edges=int(ev.size),
                n_ev_edges=int(np.unique(ev).size))


def nearest_next(t, evk, ev_a, ta):
    """Nearest and next A edge of times t (D6; keyed searchsorted as plot_module_timing_rf.prep).

    t: times; evk: event key per time (same key space as ev_a); ev_a, ta: A edges sorted by (event, t).
    Returns t_near (closer of the previous and the next edge, NaN if the event has none), t_next (first edge after
    t, NaN if none: the window end), and `missing` (bool per time: no next edge, or the two neighbours more than 136 ns
    apart, i.e. an edge missing between them; a time before the first edge is not missing).
    """
    t = np.asarray(t, dtype=np.float64)
    evk = np.asarray(evk, dtype=np.int64)
    K = ev_a.astype(np.float64) * KEY + ta
    if not K.size:                                    # no A edges: nothing matches (okp = okn = False below)
        nan = np.full(t.shape, np.nan)
        return nan, nan.copy(), np.ones(t.shape, bool)
    i = np.searchsorted(K, evk * KEY + t)
    ip, inx = i - 1, i
    okp = (ip >= 0) & (ev_a[np.clip(ip, 0, len(K) - 1)] == evk)
    okn = (inx < len(K)) & (ev_a[np.clip(inx, 0, len(K) - 1)] == evk)
    tp = np.where(okp, ta[np.clip(ip, 0, len(K) - 1)], np.nan)
    tn = np.where(okn, ta[np.clip(inx, 0, len(K) - 1)], np.nan)
    dp = np.where(okp, t - tp, np.inf)
    dn = np.where(okn, tn - t, np.inf)
    t_near = np.where(dn < dp, tn, tp)
    t_near = np.where(okp | okn, t_near, np.nan)
    gap = np.where(okp & okn, tn - tp, 0.0) >= SP_HI
    missing = ~okn | gap
    return t_near, tn, missing


def delta_next(t, t_near, t_next, P):
    """D6 delta = fold(t - t_next, P) - fold(t - t_near, P), re-folded (0 when the nearest edge is the next one)."""
    return fold(fold(t - t_next, P) - fold(t - t_near, P), P)


# ---------------------------------------------------------------------------------------------------------------
# D7 discreteness test (S1 and S2).  Shared helper: peak finding on the smoothed histogram, then a 1-D Gaussian
# mixture EM with 1, 2, 3 components (own code; wrapped normals for the circular quantity), BIC choice, floors.
# ---------------------------------------------------------------------------------------------------------------
from dataclasses import dataclass, field

LIN_DIR = os.path.join(HERE, "..", "pileup_analysis", "linearity")


def wilson(k, n, z=1.0):
    """(p, lo err, hi err) Wilson 68 % interval; the one of linearity_s4s7_common (imported lazily, plan D12)."""
    if LIN_DIR not in sys.path:
        sys.path.insert(0, LIN_DIR)
    import linearity_s4s7_common as L
    return L.wilson(k, n, z)


@dataclass
class Cell:
    n: int = 0
    mu_c: float = np.nan                 # circular mean (phi) or median (pedestal): the centring point
    k: int = 1
    centres: np.ndarray = field(default_factory=lambda: np.zeros(0))      # relative to mu_c, sorted by weight desc
    centres_abs: np.ndarray = field(default_factory=lambda: np.zeros(0))  # mu_c + centres (phi: re-folded)
    weights: np.ndarray = field(default_factory=lambda: np.zeros(0))
    weight_lo: np.ndarray = field(default_factory=lambda: np.zeros(0))    # Wilson 68 % errors
    weight_hi: np.ndarray = field(default_factory=lambda: np.zeros(0))
    widths: np.ndarray = field(default_factory=lambda: np.zeros(0))
    seps: np.ndarray = field(default_factory=lambda: np.zeros(0))         # |c_i - c_0| of the other states
    bic: tuple = (np.nan, np.nan, np.nan)
    dbic: float = np.nan                 # BIC(k=1) - BIC(reported k model)
    robust_sigma: float = np.nan
    kurtosis: float = np.nan
    labels: np.ndarray = None            # per input value, state index into centres, -1 = unlabelled (posterior < 0.8)
    posterior: np.ndarray = None         # (n, k)
    n_peaks: int = 0
    reject: str = ""                   # why the best k >= 2 candidate was not accepted: dbic / weight / broad / floor ('' accepted)


def _wn_logpdf(x, mu, sig, P):
    """log of a (wrapped when P) normal density, images -1, 0, +1; returns (n, n_img) log terms stacked by logsumexp."""
    imgs = (-1, 0, 1) if P else (0,)
    z = np.stack([-0.5 * ((x + j * P - mu) / sig) ** 2 for j in imgs], axis=0)
    return z, imgs


def _em(x, mu0, P, sig_min, iters=200, tol=1e-7):
    """EM of a K-component (wrapped) normal mixture started at mu0.  Returns w, mu, sig, loglik."""
    K = len(mu0)
    n = x.size
    w = np.full(K, 1.0 / K)
    mu = np.array(mu0, float)
    sig = np.full(K, max(np.std(x) / max(K, 1), sig_min * 2))
    imgs = (-1, 0, 1) if P else (0,)
    ll_old = -np.inf
    for _ in range(iters):
        lp = np.empty((len(imgs), K, n))
        for j, im in enumerate(imgs):
            xx = x + im * P
            lp[j] = (np.log(w)[:, None] - np.log(sig)[:, None] - 0.5 * np.log(2 * np.pi)
                     - 0.5 * ((xx[None, :] - mu[:, None]) / sig[:, None]) ** 2)
        m = lp.max(axis=(0, 1))
        e = np.exp(lp - m)
        tot = e.sum(axis=(0, 1))
        r = e / tot                                              # (img, K, n)
        ll = float((np.log(tot) + m).sum())
        rk = r.sum(axis=0)                                       # (K, n)
        Nk = rk.sum(axis=1) + 1e-12
        w = Nk / n
        mu = np.array([sum((r[j, k] * (x + im * P)).sum() for j, im in enumerate(imgs)) / Nk[k] for k in range(K)])
        var = np.array([sum((r[j, k] * (x + im * P - mu[k]) ** 2).sum() for j, im in enumerate(imgs)) / Nk[k]
                        for k in range(K)])
        sig = np.sqrt(np.maximum(var, sig_min ** 2))
        if abs(ll - ll_old) < tol * abs(ll):
            break
        ll_old = ll
    return w, mu, sig, ll


def _posterior(x, w, mu, sig, P):
    imgs = (-1, 0, 1) if P else (0,)
    lp = np.zeros((len(w), x.size))
    for k in range(len(w)):
        lp[k] = sum(np.exp(-0.5 * ((x + im * P - mu[k]) / sig[k]) ** 2) for im in imgs) * w[k] / sig[k]
    s = lp.sum(axis=0)
    return (lp / np.maximum(s, 1e-300)).T


def discreteness(x, kind="phi", P=P_FIX, sig_ped=None, n_sub=50000, seed=0, min_w=0.05, dbic_min=10.0):
    """D7: is the distribution of x made of >= 2 discrete states?

    kind 'phi': x is a time modulo P (ns); it is re-centred on its circular mean and wrapped about it (fold-wrap
    rule), histogram 0.1 ns, smoothing 0.3 ns, separation floor max(0.5 ns, 2 sigma_narrow), wrapped normals.
    kind 'ped': x is a pedestal (ADC), re-centred on the median, histogram 0.25 ADC over +-15 (values outside are
    dropped), smoothing 0.5 ADC, floor max(1 ADC, 2 sig_ped), plain normals.
    Peak finding: find_peaks on the smoothed histogram, prominence >= 5 % of the smoothed maximum (the plan's '5 % of
    the entries' cannot be met by a 0.1 ns bin; recorded in results).  Model choice: smallest BIC of k = 1, 2, 3
    started at the peaks; a state counts with weight >= min_w and separation from every other state of at least the
    floor (the lighter of a violating pair is dropped); k >= 2 needs BIC(1) - BIC(k) >= dbic_min.
    The EM runs on at most n_sub random values (seeded); histogram, robust sigma, kurtosis and labels use all.
    """
    from scipy.ndimage import gaussian_filter1d
    from scipy.signal import find_peaks
    x = np.asarray(x, np.float64)
    ok = np.isfinite(x)
    xin = x[ok]
    if kind == "phi":
        per = float(P)
        mu_c = circ_mean(xin, per)
        xc = fold(xin - mu_c, per)
        lo, hi, bw, sm, sepf, sig_min = -per / 2, per / 2, 0.1, 0.3, 0.5, 0.03
    else:
        per = 0.0
        mu_c = float(np.median(xin))
        xc = xin - mu_c
        keep = np.abs(xc) <= 15.0
        xin, xc = xin[keep], xc[keep]
        ok = ok.copy()
        idx = np.flatnonzero(ok)
        ok[:] = False
        ok[idx[keep]] = True
        lo, hi, bw, sm, sepf, sig_min = -15.0, 15.0, 0.25, 0.5, 1.0, 0.1
    n = xc.size
    cell = Cell(n=int(n), mu_c=mu_c)
    if n < 20:
        return cell
    cell.robust_sigma = float(1.4826 * np.median(np.abs(xc - np.median(xc))))
    s = xc.std()
    cell.kurtosis = float(((xc - xc.mean()) ** 4).mean() / s ** 4 - 3.0) if s > 0 else np.nan
    edges = np.arange(lo, hi + bw / 2, bw)
    h, _ = np.histogram(xc, edges)
    hs = gaussian_filter1d(h.astype(float), sm / bw, mode="wrap" if kind == "phi" else "nearest")
    pk, pr = find_peaks(np.concatenate([hs, hs, hs]) if kind == "phi" else hs,
                        prominence=0.05 * hs.max())
    if kind == "phi":
        nb = hs.size
        sel = (pk >= nb) & (pk < 2 * nb)
        pk, prom = pk[sel] - nb, pr["prominences"][sel]
    else:
        prom = pr["prominences"]
    order = np.argsort(-prom)
    pk_c = (edges[pk] + bw / 2)[order]
    cell.n_peaks = int(pk.size)
    rng = np.random.default_rng(seed)
    xe = xc if n <= n_sub else xc[rng.choice(n, n_sub, replace=False)]
    ne = xe.size
    qs = np.quantile(xe, [0.5, 0.2, 0.8, 0.1, 0.9])
    fits = {}
    for K in (1, 2, 3):
        init = list(pk_c[:K])
        for q in qs:                                   # fewer peaks than K: pad with quantile seeds
            if len(init) >= K:
                break
            if all(abs(q - c) > 0.3 * (hi - lo) / 10 for c in init):
                init.append(q)
        while len(init) < K:
            init.append(init[-1] + 0.5)
        fits[K] = _em(xe, init[:K], per, sig_min)
    bic = {K: -2 * fits[K][3] + (3 * K - 1) * np.log(ne) for K in fits}
    cell.bic = (bic[1], bic[2], bic[3])
    sigp = (sig_ped if sig_ped is not None else 0.0)

    def prune(w, mu, sg):
        """indices of the qualifying states (weight, width, separation); reason of the first drop ('' if none dropped)"""
        why = ""
        use = []
        for i in np.argsort(-w):
            if w[i] < min_w:
                why = why or "weight"
            elif kind == "phi" and sg[i] >= per / 4:      # broad, near-flat: accidental background, not a state
                why = why or "broad"
            else:
                use.append(i)
        changed = True
        while changed and len(use) > 1:
            changed = False
            for a_ in range(len(use)):
                for b_ in range(a_ + 1, len(use)):
                    ia, ib = use[a_], use[b_]
                    d = abs(mu[ia] - mu[ib])
                    if kind == "phi":
                        d = min(d, per - d)
                        fl = max(sepf, 2 * min(sg[ia], sg[ib]))
                    else:
                        fl = max(sepf, 2 * sigp)
                    if d < fl:
                        use.remove(ib if w[ib] < w[ia] else ia)
                        why = why or "floor"
                        changed = True
                        break
                if changed:
                    break
        return use, why

    best = None
    reject = "dbic"
    for K in sorted((2, 3), key=lambda k: bic[k]):
        if bic[1] - bic[K] < dbic_min:
            continue
        w, mu, sg, _ = fits[K]
        use, why = prune(w, mu, sg)
        if len(use) < 2:
            reject = why or "floor"
            continue
        if len(use) < K:                       # pruned: refit the surviving model and test it on its own BIC
            Km = len(use)
            wf, muf, sgf, llf = _em(xe, [mu[i] for i in use], per, sig_min)
            bm = -2 * llf + (3 * Km - 1) * np.log(ne)
            if bic[1] - bm < dbic_min:
                reject = "dbic"
                continue
            use2, why2 = prune(wf, muf, sgf)
            if len(use2) < Km:
                reject = why2 or "floor"
                continue
            fits[K], bic[K] = (wf, muf, sgf, llf), bm
            use = list(range(Km))
        best = (K, use)
        reject = ""
        break
    cell.reject = reject
    if best is None:
        w, mu, sg, _ = fits[1]
        use, Kb = [0], 1
        cell.dbic = 0.0
    else:
        Kb, use = best
        w, mu, sg, _ = fits[Kb]
        cell.dbic = float(bic[1] - bic[Kb])
    w = np.asarray(w)[use]
    mu = np.asarray(mu)[use]
    sg = np.asarray(sg)[use]
    o = np.argsort(-w)
    w, mu, sg = w[o], mu[o], sg[o]
    cell.k = len(w)
    cell.centres = fold(mu, per) if kind == "phi" else mu
    cell.centres_abs = fold(mu + mu_c, per) if kind == "phi" else mu + mu_c
    cell.weights, cell.widths = w, sg
    lo_e, hi_e = zip(*[wilson(wi * n, n)[1:] for wi in w])
    cell.weight_lo, cell.weight_hi = np.array(lo_e), np.array(hi_e)
    d = np.abs(cell.centres[1:] - cell.centres[0])
    cell.seps = np.minimum(d, per - d) if kind == "phi" else d
    post = _posterior(xc, w / w.sum(), mu, sg, per) if cell.k > 1 else np.ones((n, 1))
    lab = np.where(post.max(axis=1) >= 0.8, post.argmax(axis=1), -1)
    full_lab = np.full(x.size, -1, int)
    full_lab[ok] = lab
    full_post = np.full((x.size, cell.k), np.nan)
    full_post[ok] = post
    cell.labels, cell.posterior = full_lab, full_post
    return cell


def load_scan(run):
    """SCAN pedestal npz of a run (output/pileup_rates/scan/run_<run>.npz): per-channel rows plus ev_number (checks keys)."""
    p = os.path.join(PYS, "output", "pileup_rates", "scan", f"run_{run}.npz")
    z = np.load(p, allow_pickle=True)
    need = ("ch_midx", "ch_ev", "ch_k", "ch_a", "ch_t", "ch_ped", "ch_sig", "ch_dped", "ev_number", "splits",
            "mod_name", "mod_pwo4", "mod_b_ref")
    miss = [k for k in need if k not in z.files]
    if miss:
        raise KeyError(f"SCAN run {run} lacks {miss}")
    return {k: z[k] for k in need}


# ---------------------------------------------------------------------------------------------------------------
# S1 part: offsets, cluster table (D2, D12), phi per definition and convention, event-relative dt (D2 secondary).
# ---------------------------------------------------------------------------------------------------------------
DB_DIR = os.path.join(PYS, "..", "..", "database")
TCAL_JSON = os.path.join(DB_DIR, "hycal_time_offsets", "time_calib.json")
RFOFF_JSON = os.path.join(DB_DIR, "hycal_rf_offsets", "24840.json")
A_MIN = 100.0            # ADC, member quality cut (D2)
T_MEM = 20.0             # ns, member window about the seed time (D2)
E_CL_MIN = 200.0         # MeV, cluster energy cut (D4; the RF calibration's own cut)
DEFS = ("seed", "mean", "ew")
RUN_GATE = {"0p73GeV_H2": 20.0, "2p24GeV_H2": 16.0, "3p49GeV_H2": 16.0, "2p24GeV_Ta_X17": 4.0}   # = BM.CONTROL_GATE, checked at build


def offsets(kind, names):
    """Per-module offset (ns) of a convention for the module names `names`: 'raw' 0; 'tcal' the TCAL offset (only
    entries with resolved true, as the C++ and BM geo['toff']); 'tcal+rf' TCAL plus RFOFF (modules not listed: 0)."""
    names = [str(n) for n in names]
    if kind == "raw":
        return np.zeros(len(names))
    import json
    with open(TCAL_JSON) as fh:
        tc = {m["name"]: float(m["offset_ns"]) for m in json.load(fh)["modules"] if m.get("resolved")}
    out = np.array([tc.get(n, 0.0) for n in names])
    if kind == "tcal":
        return out
    if kind == "tcal+rf":
        with open(RFOFF_JSON) as fh:
            rf = {m["name"]: float(m["offset_ns"]) for m in json.load(fh)["modules"]}
        return out + np.array([rf.get(n, 0.0) for n in names])
    raise ValueError(kind)


def cluster_times(cl, is_seed, t, tc, e, k, a, found, n_cl):
    """Cluster times from the flat member arrays (D2).  cl: cluster index per member row (the seed's own row has
    is_seed true); t raw hit time, tc calibrated (TCAL) hit time, e member energy, k h_k, a h_a, found: the (event,
    module) hit exists.  A member counts when found and (seed, or h_k == 1, h_a >= A_MIN and |tc - tc_seed| <= T_MEM).
    Returns dict of per-cluster t_seed, t_mean, t_ew (raw), and the same with suffix _c (calibrated), n_members and
    seed_only (no member besides the seed survives: t_mean = t_ew = t_seed)."""
    cl = np.asarray(cl, np.int64)
    seedrow = np.full(n_cl, -1, np.int64)
    sr = np.flatnonzero(is_seed & found)
    seedrow[cl[sr]] = sr
    has = seedrow >= 0
    ts = np.where(has, t[np.maximum(seedrow, 0)], np.nan)
    tcs = np.where(has, tc[np.maximum(seedrow, 0)], np.nan)
    ok = found & (is_seed | ((k == 1) & (a >= A_MIN) & (np.abs(tc - tcs[cl]) <= T_MEM)))
    n = np.bincount(cl[ok], minlength=n_cl).astype(np.float64)
    out = {"n_members": n.astype(np.int16), "seed_only": n <= 1, "t_seed": ts, "t_seed_c": tcs}
    we = np.where(ok, e, 0.0)
    swe = np.bincount(cl, weights=we, minlength=n_cl)
    for suf, tt in (("", t), ("_c", tc)):
        tz = np.where(ok, tt, 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            out["t_mean" + suf] = np.where(has, np.bincount(cl, weights=tz, minlength=n_cl) / np.maximum(n, 1), np.nan)
            ew = np.bincount(cl, weights=we * tz, minlength=n_cl) / swe
            out["t_ew" + suf] = np.where(has & (swe > 0), ew, out["t_mean" + suf])
    return out


def bm_defaults():
    """Defaults of the BM globals that act on the clustering (recorded in the TSV header)."""
    import energy_resolution_benchmark as BM
    g = {q: getattr(BM, q) for q in ("MIN_CENTER_E", "TIME_OFFSETS", "TIME_DEF", "ASYM_WINDOW", "EVAL_REGIONS",
                                     "SECONDARY_DUMP", "MOLLER_PAIRS", "TIME_OFFSETS_FILE", "CLUSTER_SET", "CONTROL_GATE",
                                     "PHASE_RESID", "BELOW_THR", "SIGNAL_MIN")}
    return g


def clusters_path(run):
    return os.path.join(CACHE, f"clusters_{run}.npz")


def build_clusters(run, log=print):
    """Cluster table of a run (D2, D12), written to output/timing_states/clusters_<run>.npz and returned as a dict.

    Control-gate clusterer of the run type (BM.clusterers, BM.CONTROL_GATE), seed >= BM.MIN_CENTER_E, single-cluster
    events (exactly one cluster above E_CL_MIN), cluster energy >= E_CL_MIN, PbWO4 seeds (BM.EVAL_REGIONS is set True
    for the call only: it lifts the pool cut of cluster_events to every PbWO4 seed, nothing else), events with an RF A
    edge (rf_n_a >= 1).  The clusterer sees TCAL-calibrated times (BM.TIME_OFFSETS True, the report default), as in
    production; membership of t_mean and t_ew is cut on calibrated times, the raw and calibrated times are both kept.
    """
    import time as _t
    sys.path.insert(0, os.path.join(HERE, ".."))
    import energy_resolution_benchmark as BM
    b = np.load(glob.glob(BSCAN_GLOB % run)[0], allow_pickle=True)
    rt = str(b["run_type"])
    gate = BM.CONTROL_GATE[rt]
    cls, geo = BM.clusterers(run, str(b["calib"]), (gate,))
    pk = f"g{gate:g}"
    cl1 = {pk: cls[pk]}
    names = np.array([str(n) for n in geo["name"]])
    if [str(n) for n in b["mod_name"]] != list(names):
        raise RuntimeError("BSCAN mod_name differs from the clusterer geometry")
    h_ev = b["h_ev"].astype(np.int64)
    h_mod = b["h_mod"].astype(np.int64)
    h = {q: b[q] for q in ("h_mod", "h_t", "h_e", "h_k", "h_extra")} | {"h_ev": b["h_ev"]}
    h_t = b["h_t"].astype(np.float64)
    h_a, h_k, h_e = b["h_a"].astype(np.float64), b["h_k"], b["h_e"]
    ev_number, ev_split = b["ev_number"].astype(np.int64), b["ev_split"]
    splits = [int(s) for s in b["splits"]]
    toff = geo["toff"]
    recs = []
    t0 = _t.monotonic()
    old = BM.EVAL_REGIONS
    BM.EVAL_REGIONS = True
    try:
        for s in splits:
            evs = np.flatnonzero(ev_split == s)
            if not evs.size:                              # a split without passed events: no clusters
                continue
            lo, hi = np.searchsorted(h_ev, [evs[0], evs[-1] + 1])
            hs = {q: v[lo:hi] for q, v in h.items()}
            res, _ = BM.cluster_events(hs, cl1, geo, E_CL_MIN, BM.MIN_CENTER_E)
            r = res[pk]
            m = r["e"] >= E_CL_MIN
            recs.append({q: r[q][m] for q in ("ev", "seed", "seed_e", "e", "er", "pu", "clip", "mi", "me")})
            log(f"[clusters] run {run} split {s}: {int(m.sum())} clusters, {_t.monotonic() - t0:.0f} s", flush=True)
    finally:
        BM.EVAL_REGIONS = old
    cat = lambda q: np.concatenate([x[q] for x in recs]) if recs else np.zeros(0)       # noqa: E731
    ev, seed = cat("ev").astype(np.int64), cat("seed").astype(np.int64)
    n_cl = ev.size
    mi_all = [x["mi"] for x in recs]
    mi_l = [m for xs in mi_all for m in xs]
    lens = np.array([len(m) for m in mi_l], np.int64)
    cl_idx = np.repeat(np.arange(n_cl), lens)
    mflat = np.concatenate(mi_l).astype(np.int64) if n_cl else np.zeros(0, np.int64)
    meflat = np.concatenate([m for xs in [x["me"] for x in recs] for m in xs]) if n_cl else np.zeros(0)
    # (event, module) hit rows without h_extra, sorted by key
    keep = np.flatnonzero(~b["h_extra"])
    kk = h_ev[keep] * 4096 + h_mod[keep]
    key = ev[cl_idx] * 4096 + mflat
    pos = np.minimum(np.searchsorted(kk, key), max(kk.size - 1, 0))
    found = kk[pos] == key
    row = keep[pos]
    t_raw = np.where(found, h_t[row], np.nan)
    t_cal = t_raw - toff[mflat]
    ct = cluster_times(cl_idx, mflat == seed[cl_idx], t_raw, t_cal, meflat, np.where(found, h_k[row], -1),
                       np.where(found, h_a[row], 0.0), found, n_cl)
    # seed amplitude
    spos = np.minimum(np.searchsorted(kk, ev * 4096 + seed), max(kk.size - 1, 0))
    sfound = kk[spos] == ev * 4096 + seed
    a_seed = np.where(sfound, h_a[keep[spos]], np.nan)
    k_seed = np.where(sfound, h_k[keep[spos]], -1)
    # RF join per split (D3 c); keyed searchsorted on the A edges
    t_near = np.full(n_cl, np.nan)
    t_next = np.full(n_cl, np.nan)
    t_near_c = np.full(n_cl, np.nan)
    P_meas = np.full(n_cl, np.nan)
    join = np.zeros(n_cl, bool)
    spl = ev_split[ev]
    n_noedge = 0
    for s in splits:
        rf = rf_dump(run, s)
        ii = np.flatnonzero(spl == s)
        if not ii.size:
            continue
        rf_ev = rf["ev_num"]
        rk = np.minimum(np.searchsorted(rf_ev, ev_number[ev[ii]]), max(len(rf_ev) - 1, 0))
        jn = (rf_ev[rk] == ev_number[ev[ii]]) if len(rf_ev) else np.zeros(ii.size, bool)     # empty RF dump: no join
        evA, tA = rf_edges(rf, 0)
        nr, nx, _ = nearest_next(ct["t_seed"][ii], rk, evA, tA)
        nrc, _, _ = nearest_next(ct["t_seed_c"][ii], rk, evA, tA)
        t_near[ii], t_next[ii], t_near_c[ii] = np.where(jn, nr, np.nan), np.where(jn, nx, np.nan), np.where(jn, nrc, np.nan)
        P_meas[ii] = period(rf, 0)["P"]
        join[ii] = jn
    n_join_fail = int((~join).sum())
    sel = np.isfinite(t_near) & np.isfinite(t_near_c) & np.isfinite(ct["t_seed"])
    n_noedge = int((join & ~sel).sum())
    pwo4 = np.asarray(geo["pwo4"], bool)
    sel &= pwo4[seed]
    tab = dict(ev=ev, ev_number=ev_number[ev], split=spl.astype(np.int32), seed=seed.astype(np.int16),
               seed_e=cat("seed_e"), e_cl=cat("e"), pu=cat("pu"), clip=cat("clip"), a_seed=a_seed, k_seed=k_seed.astype(np.int8),
               t_rf_near=t_near, t_rf_next=t_next, t_rf_near_c=t_near_c, P_meas=P_meas, **ct)
    tab = {q: v[sel] for q, v in tab.items()}
    tab |= dict(mod_name=names, mod_x=np.asarray(geo["x"]), mod_y=np.asarray(geo["y"]), mod_sx=np.asarray(geo["sx"]),
                mod_sy=np.asarray(geo["sy"]), mod_pwo4=pwo4, toff=np.asarray(toff), run=run, run_type=rt, gate=gate,
                n_clusters_all=n_cl, n_join_fail=n_join_fail, n_noedge=n_noedge, wall_s=_t.monotonic() - t0,
                bm_defaults=repr(bm_defaults()))
    os.makedirs(CACHE, exist_ok=True)
    np.savez_compressed(clusters_path(run), **tab)
    log(f"[clusters] run {run}: {int(sel.sum())} selected of {n_cl} (join failures {n_join_fail}, no edge {n_noedge}); "
        f"{_t.monotonic() - t0:.0f} s", flush=True)
    return tab


def clusters(run, log=print):
    """Cluster table of a run from the cache (built when missing); see build_clusters."""
    p = clusters_path(run)
    if not os.path.exists(p):
        return build_clusters(run, log)
    z = np.load(p, allow_pickle=False)
    return {q: z[q] for q in z.files}


def phi(tab, d, conv="raw", P=None, rf_off=None):
    """phi_d = fold(t_d - t_RF,nearest, P) of the clusters of `tab` (D2); d in DEFS; conv 'raw' or 'tcal' (calibrated
    times and the edge nearest to the calibrated seed time) or 'tcal+rf' (tcal, then minus the RFOFF offset of the seed
    module, re-folded; needs names).  P None: the split's P_meas per cluster; else a scalar period.  The edge
    is the one nearest to the seed time for the three definitions (the other edge shifts phi by 32 P_meas - 128.2467
    ns, nil within the edge jitter, and by 9 ps at P = 4.008)."""
    Pc = tab["P_meas"] if P is None else P
    if conv == "raw":
        x = tab["t_" + {"seed": "seed", "mean": "mean", "ew": "ew"}[d]] - tab["t_rf_near"]
    else:
        x = tab["t_" + d + "_c"] - tab["t_rf_near_c"]
        if conv == "tcal+rf":
            nm = [str(n) for n in tab["mod_name"]]
            ro = offsets("tcal+rf", nm) - offsets("tcal", nm)
            x = fold(x, Pc) - ro[tab["seed"].astype(np.int64)]
    return fold(x, Pc)


def dt_ref(t_seed, seed_mod, mods, t, a, pwo4, min_other=3):
    """D2 secondary: t_seed minus the median time of the other PbWO4 hits of the event with a >= A_MIN (not the seed
    module's own hit); NaN when fewer than `min_other` such hits.  mods, t, a: the event's non-extra hit rows."""
    ok = pwo4[mods] & (mods != seed_mod) & (a >= A_MIN) & np.isfinite(t)
    if ok.sum() < min_other:
        return np.nan
    return float(t_seed - np.median(t[ok]))
