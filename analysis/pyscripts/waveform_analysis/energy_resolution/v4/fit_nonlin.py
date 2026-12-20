#!/usr/bin/env python3
"""fit_nonlin.py -- V1 of notes/plan_v4_calibration_20261219.md: the v4 per-ring nonlinearity term, fitted on the L1 Moller-pair closure (2026-12-19).

    source setup_env.sh; export MPLBACKEND=Agg
    python3 waveform_analysis/energy_resolution/v4/fit_nonlin.py [--rebuild] [--selftest]

Model (D1).  Per seed ring r in (I1, I2, I3, M, O), R_r(E) = 1 + a_r u + b_r u^2, u = ln(E / E0), E0 = 3485 MeV, E = v3 cluster energy E_rec (gains + position
correction).  The L1 ratio E_rec / E_pred of a cluster of run type rt is modelled as R_r(E_rec) / R_r(E_ep[rt][r]), E_ep = elastic E'(theta) at the median radius of the
ring's PbWO4 modules (BM.nonlin_anchor when BM has it, else the local copy of the same formula; both are checked equal).  v4 energy: E' = E_rec R_r(E_ep) / R_r(E_rec).
H -> ring I1 and T -> ring O parameters (fallback), rings without enough pairs -> nearest ring (logged in the json).
Fit (D4).  Strict-arm lower-energy cluster of the EVEN splits (half = ordinal of the split within its run, as the BM report), 100 MeV E_pred bins per ring (le1 BIN), the
three H2 energies jointly (shared a_r, b_r, per-run-type anchors).  Per bin the le1 estimator (le1.core_stats: Crystal Ball above 500 clusters, else median / MAD) gives
mu = E_rec / E_pred and its statistical error; a weighted least squares on the bins (bins with n > 500, E_pred >= 200 MeV, bin error plus 0.3 % in quadrature) gives a_r, b_r and the covariance (scaled by
max(1, chi2/ndf)).  Validation (not fitted): odd splits lower cluster, the higher cluster, E1 + E2, the Ta pairs.  Forms compared by the odd-split closure chi2:
log-quadratic (D1), linear in u (b = 0), official nl1/nl2 (BM nl_view nonlinear=True: members scaled by f = e / er, gains of the nonlinear-0 table).
Cuts as le1 (D10): V3 saturated-seed veto on 2.24 / 3.49 H2; the chi2/dof > 4 & E < 100 MeV cut and the exotic f1-f4 flags are NOT AVAILABLE on this data.
Outputs: V4/nonlin_v4_20261219.json, V4/l1_reclosure_20261219.tsv, V4/l1_reclosure_20261219.pdf, V4/cache/state_<rt>.npz (gitignored).
"""
from __future__ import annotations

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys
import json
import time
import argparse
import hashlib
from pathlib import Path

HERE = Path(__file__).resolve().parent                    # V4
WA = HERE.parent.parent                                   # waveform_analysis
LE = WA / "pileup_analysis" / "low_energy"
sys.dont_write_bytecode = True
for _p in (str(WA), str(LE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np                                        # noqa: E402
import le_common as lc                                    # noqa: E402
import le1_moller_closure as L1                           # noqa: E402  (helpers read-only)
import energy_resolution_benchmark as BM                  # noqa: E402

STAMP = "20261219"
CACHE = HERE / "cache"
E0 = 3485.0                                               # MeV, u = ln(E / E0)
FIT_RTS = ("0p73GeV_H2", "2p24GeV_H2", "3p49GeV_H2")
TA_RT = "2p24GeV_Ta_X17"
ALL_RT = ("0p73GeV_H2", "2p24GeV_H2", "3p49GeV_H2", "3p49GeV_H2_old", TA_RT)   # a'_r rows (3p49 old: geometry of its own scan files)
RINGS = ("I1", "I2", "I3", "M", "O")
CODE = {n: i for i, n in enumerate(BM.REGION_NAMES)}
FALL = {"H": "I1", "T": "O"}                              # region -> ring parameters
N_MIN = 30                                                # bins with fewer clusters are not tabulated (le1 N_MED)
N_TA = 100                                                # Ta pairs (not fitted, all splits): bins with n > N_TA enter the pass table
N_FIT = 500                                               # fit, chi2 and acceptance use bins with n > N_FIT (le1 N_CB: Crystal Ball core bins, as the le1 acceptance); thinner bins sit at ring / fiducial edges
SYS_FLOOR = 0.3                                           # percent, in quadrature to the bin error in every chi2: E_pred error of 1 mm of centroid (le1: 0.3-0.9 % per mm), common to a bin
E_FIT_MIN = 200.0                                         # MeV, lowest E_pred bin edge used (the le1 seed cut)
E_ACC = 300.0                                             # MeV, acceptance range of D4
BIAS_ACC = 1.0                                            # percent
ESUM_ACC = 0.5                                            # percent
MIN_BINS = 6                                              # a ring needs at least this many fit bins from at least 2 run types, else nearest-ring fallback
ARMS = ("v3", "nl1", "v4")
HALF_NAME = {0: "even", 1: "odd", 2: "all"}


# ---------------------------------------------------------------------------- model
def rfun(e, a, b):
    """R(E) = 1 + a u + b u^2."""
    u = np.log(np.asarray(e, float) / E0)
    return 1.0 + a * u + b * u * u


def local_anchor(geo, mass):
    """[7] elastic energy E'(theta) at the median radius of the PbWO4 modules of each BM.REGION_NAMES region (nan where a region has no module); the same formula as BM.nonlin_anchor."""
    reg = BM.module_regions(geo)
    r = np.hypot(geo["x"], geo["y"])
    out = np.full(len(BM.REGION_NAMES), np.nan)
    for k in range(len(BM.REGION_NAMES)):
        m = reg == k
        if m.any():
            out[k] = float(BM.e_elastic(BM.theta_deg(float(np.median(r[m])), 0.0, geo["hz"]), geo["ebeam"], mass))
    return out


def anchor(geo, mass):
    return np.asarray(BM.nonlin_anchor(geo, mass), float)


def par_table(rings):
    """[7, 2] (a, b) by BM.REGION_NAMES code from {ring name: (a, b)} with the H and T fallbacks; nan = no correction."""
    t = np.full((len(BM.REGION_NAMES), 2), np.nan)
    for k, n in enumerate(BM.REGION_NAMES):
        src = rings.get(n, rings.get(FALL.get(n, ""), None))
        if src is not None:
            t[k] = src
    return t


def factor_local(e, reg, anch, par):
    """v4 multiplier R(E_ep) / R(E) per cluster (energies e, region codes reg); 1 where reg < 0 or the ring has no parameters."""
    e, reg = np.asarray(e, float), np.asarray(reg, np.int64)
    ok = reg >= 0
    k = np.where(ok, reg, 0)
    a, b, ep = par[k, 0], par[k, 1], anch[k]
    ok &= np.isfinite(a) & np.isfinite(ep)
    f = rfun(np.where(ok, ep, E0), np.where(ok, a, 0.0), np.where(ok, b, 0.0)) / rfun(e, np.where(ok, a, 0.0), np.where(ok, b, 0.0))
    return np.where(ok, f, 1.0)


def v4_energy(e, reg, anch, par):
    return np.asarray(e, float) * factor_local(e, reg, anch, par)


def check_bm_agree(geo, mass, par, e, reg):
    """When BM has nonlin_anchor / nonlin_factor, both must equal the local copies to 1e-9.  Returns (checked, max deviation)."""
    la, ba = local_anchor(geo, mass), np.asarray(BM.nonlin_anchor(geo, mass), float)
    d = float(np.nanmax(np.abs(la - ba)))
    nl = {"E0": E0, "par": {k: tuple(par[k]) for k in range(par.shape[0]) if np.isfinite(par[k, 0])}}
    d = max(d, float(np.max(np.abs(factor_local(e, reg, ba, par) - np.asarray(BM.nonlin_factor(e, reg, ba, nl), float)))))
    return True, d


def a_prime(a, b, e, cov):
    """dlnR/dlnE at e = (a + 2 b u) / R(e) and its SE from the 2x2 covariance of (a, b)."""
    u = np.log(e / E0)
    r = 1.0 + a * u + b * u * u
    n = a + 2.0 * b * u
    g = np.array([(r - n * u) / r ** 2, (2.0 * u * r - n * u * u) / r ** 2])
    return float(n / r), float(np.sqrt(max(g @ np.asarray(cov) @ g, 0.0)))


# ---------------------------------------------------------------------------- state
def geo_by_run(rt):
    out = {}
    files = L1.scan_files(rt) if rt in lc.RUNS else [(24386, lc.SCAN_ROOT / rt / "run_24386_a.npz")]    # 3p49GeV_H2_old: the first part of run 24386 (geometry only)
    for run, fn in files:
        if fn.exists():
            with np.load(fn, allow_pickle=False) as z:
                out[run] = BM.clusterers(run, str(z["calib"]), (lc_gate(rt),))[1]
    return out


def lc_gate(rt):
    return float(BM.CONTROL_GATE[rt])


def erec_variant(rt, P, geo_of, nl):
    """le1.energies' E_rec with the members scaled by f = e / er per cluster first when nl (the official nl1/nl2 arm); nl False = control v3 exactly as le1 builds it."""
    n = P["e"].size
    out = np.zeros(n)
    sw = (1, 0, int(nl))
    mi_all, me_all = P["mi"].astype(np.int64), P["me"].astype(np.float64)
    geo0 = next(iter(geo_of.values()))
    tab = L1.load_tables(rt, geo0)
    region = lc.ring_of(geo0)
    mass = BM.pool_mass(rt)
    for run in sorted(set(P["run"].tolist())):
        geo = geo_of[run]
        m = np.flatnonzero(P["run"] == run)
        mm = np.repeat(P["run"] == run, P["cnt"])
        sub = dict(seed=P["seed"][m].astype(np.int64), x=P["x"][m], y=P["y"][m], e=P["e"][m], er=P["er"][m], mi=L1.objects(P["cnt"][m], mi_all[mm]),
                   me=L1.objects(P["cnt"][m], me_all[mm]))
        e = BM.apply_arm(sub, sw, {sw: (tab["gains"][run], tab["pc"])}, geo, mass, reject=False)["e"]
        if tab["ring"] is not None:
            rm = np.isin(region[sub["seed"]], tab["ring_codes"])
            if rm.any():
                rs = {k: v[rm] for k, v in sub.items()}
                e = e.copy()
                e[rm] = BM.apply_arm(rs, sw, {sw: (tab["ring"][0][run], tab["ring"][1])}, geo, mass, reject=False)["e"]
        out[m] = e
    return out


def state(rt, rebuild=False):
    """Pairs of the run type with erec (v3, le1.energies), erec_nl (official nl1), frac, seed_e, geometry per run; cached in V4/cache/state_<rt>.npz."""
    L1.set_globals(rt)
    src = lc.CACHE / f"l1_pairs_{rt}.npz"
    z = np.load(src, allow_pickle=False)
    P = {q: z[q] for q in z.files if q != "key"}
    geo_of = geo_by_run(rt)
    st = src.stat()
    key = hashlib.sha1(repr((st.st_size, int(st.st_mtime), sorted(geo_of))).encode()).hexdigest()
    f = CACHE / f"state_{rt}.npz"
    if f.exists() and not rebuild:
        c = np.load(f, allow_pickle=False)
        if str(c["key"]) == key:
            P.update({q: c[q] for q in ("erec", "erec_nl", "frac", "seed_e")})
            P.update(sig_q=np.zeros(P["e"].size), sig_l=np.zeros(P["e"].size))
            return P, geo_of
    t0 = time.monotonic()
    L1.energies(rt, P, geo_of)
    chk = erec_variant(rt, P, geo_of, False)
    dev = float(np.max(np.abs(chk - P["erec"]) / P["erec"]))
    assert dev < 1e-9, f"local E_rec differs from le1.energies by {dev:g}"
    P["erec_nl"] = erec_variant(rt, P, geo_of, True)
    CACHE.mkdir(exist_ok=True)
    np.savez_compressed(f, key=key, **{q: P[q] for q in ("erec", "erec_nl", "frac", "seed_e")})
    print(f"[state] {rt}: {P['e'].size // 2} candidate pairs, {time.monotonic() - t0:.0f} s -> {f} ({f.stat().st_size / 1e6:.1f} MB)", flush=True)
    return P, geo_of


def half_of(P):
    """0 / 1 per cluster: ordinal of the split within its run (splits of the scan file) modulo 2, as the BM report."""
    out = np.zeros(P["e"].size, np.int64)
    for run in sorted(set(P["run"].tolist())):
        rt = None
        m = P["run"] == run
        spl = None
        for q in lc.RUNS:
            fn = lc.SCAN_ROOT / q / f"run_{run}.npz"
            if fn.exists():
                with np.load(fn, allow_pickle=False) as z:
                    spl = sorted(int(s) for s in z["splits"])
                    break
        if spl is None:                                   # Ta pair cache: splits seen in the pairs
            spl = sorted(set(P["split"][m].tolist()))
        idx = {s: i % 2 for i, s in enumerate(spl)}
        out[m] = [idx[int(s)] for s in P["split"][m]]
    return out


class Run:
    """One run type: pairs, selection (le1), per-cluster arrays of the strict lower cluster and the higher cluster."""

    def __init__(self, rt, rebuild=False):
        self.rt = rt
        self.P, self.geo_of = state(rt, rebuild)
        g0 = self.geo_of[min(self.geo_of)]
        self.region = lc.ring_of(g0)
        self.mass = BM.pool_mass(rt)
        self.eb = g0["ebeam"]
        self.S = L1.selection(rt, self.P, self.geo_of, self.region)
        self.S_open = L1.selection(rt, self.P, self.geo_of, self.region, esum_tol=L1.ESUM_OPEN, geom=self.S["geom"])
        self.half = half_of(self.P)
        self.anch = {run: anchor(g, self.mass) for run, g in self.geo_of.items()}
        T = L1.test_arrays(self.S, self.P, "strict")
        self.T = T
        self.ring = self.region[T["seed"]]
        self.ring_p = self.region[T["seed_p"]]
        self.hf = self.half[T["it"]]
        self.run = T["run"]

    def ep_anchor(self, runs, ring):
        out = np.full(runs.size, np.nan)
        for r, a in self.anch.items():
            m = runs == r
            out[m] = a[ring[m]]
        return out


# ---------------------------------------------------------------------------- bins
def bin_rows(epred, ee, erec, ep_anch, min_n=N_MIN):
    """100 MeV E_pred bins: the le1 core estimator of ee / epred.  list of dict(lo, hi, n, epred, erec (median), ep (mean anchor), bias, err) with bias, err in percent."""
    rows = []
    if epred.size == 0:
        return rows
    ed = L1.ebins(epred)
    for lo, hi in zip(ed[:-1], ed[1:]):
        k = (epred >= lo) & (epred < hi)
        if k.sum() < min_n:
            continue
        s = L1.core_stats(ee[k] / epred[k])
        rows.append(dict(lo=float(lo), hi=float(hi), n=int(k.sum()), epred=float(epred[k].mean()), erec=float(np.median(erec[k])), ep=float(np.nanmean(ep_anch[k])),
                         bias=100.0 * (s["mu"] - 1.0), err=100.0 * s["mu_err"], mode=s["mode"]))
    return rows


def arm_energy(arm, R, par, erec, erec_nl, ring, runs):
    """Cluster energy of an arm: v3, official nl1 (erec_nl) or v4 (term of par applied to the v3 energy with the run's anchor)."""
    if arm == "v3":
        return erec
    if arm == "nl1":
        return erec_nl
    out = np.array(erec, float)
    for run, a in R.anch.items():
        m = runs == run
        out[m] = v4_energy(erec[m], ring[m], a, par)
    return out


# ---------------------------------------------------------------------------- fit
def fit_ring(bins, form):
    """Weighted least squares of mu_obs = R(erec) / R(ep) on the bins (list of dict) for one ring; form 'logquad' (a, b) or 'linear' (b = 0).  dict(par, cov, chi2, ndf)."""
    from scipy.optimize import least_squares
    e, ep = np.array([b["erec"] for b in bins]), np.array([b["ep"] for b in bins])
    y, s = 1.0 + 0.01 * np.array([b["bias"] for b in bins]), 0.01 * np.hypot([b["err"] for b in bins], SYS_FLOOR)
    npar = 2 if form == "logquad" else 1

    def res(p):
        a, b = p[0], (p[1] if npar == 2 else 0.0)
        return (y - rfun(e, a, b) / rfun(ep, a, b)) / s

    sol = least_squares(res, np.zeros(npar), method="lm")
    J = sol.jac
    cov = np.linalg.inv(J.T @ J)
    chi2, ndf = float(np.sum(sol.fun ** 2)), len(bins) - npar
    cov = cov * max(1.0, chi2 / max(ndf, 1))
    par = np.r_[sol.x, 0.0] if npar == 1 else sol.x
    cv = np.zeros((2, 2))
    cv[:npar, :npar] = cov
    return dict(par=par, cov=cv, chi2=chi2, ndf=ndf)


def collect_fit_bins(runs):
    """{ring name: [bin dict + rt]}: strict lower cluster, even splits, v3 energy, the three H2 energies."""
    out = {n: [] for n in RINGS}
    for rt in FIT_RTS:
        R = runs[rt]
        T = R.T
        for c, n in enumerate(RINGS):
            k = (R.ring == c) & (R.hf == 0)
            for b in bin_rows(T["epred"][k], T["erec"][k], T["erec"][k], R.ep_anchor(R.run[k], R.ring[k])):
                if b["lo"] >= E_FIT_MIN and b["n"] > N_FIT:
                    out[n].append(b | dict(rt=rt))
    return out


def nearest_ring(n, have):
    i = RINGS.index(n)
    return sorted(have, key=lambda h: (abs(RINGS.index(h) - i), RINGS.index(h)))[0]


def fit_all(fb, form):
    """Per ring fit; rings with fewer than MIN_BINS usable bins fall back to the nearest fitted ring.  Returns (rings {name: fit}, fallback {name: source or None}, log)."""
    fits, log = {}, []
    for n in RINGS:
        if len(fb[n]) >= MIN_BINS and len({b["rt"] for b in fb[n]}) >= 2:
            fits[n] = fit_ring(fb[n], form)
    fallback = {}
    for n in RINGS:
        if n not in fits:
            src = nearest_ring(n, list(fits))
            fits[n] = fits[src] | dict(from_ring=src)
            fallback[n] = src
            log.append(f"ring {n}: {len(fb[n])} usable bins from {len({b['rt'] for b in fb[n]})} run types (need >= {MIN_BINS} bins and 2 run types) -> parameters of ring {src}")
    return fits, fallback, log


def rings_par(fits):
    return {n: tuple(f["par"]) for n, f in fits.items()}


# ---------------------------------------------------------------------------- validation tables
def chi2_odd(runs, par_of, arm):
    """Closure chi2 of bias vs 0 on the odd-split strict lower-cluster bins (n >= N_MIN, E_pred >= E_FIT_MIN, the three H2 energies); returns (chi2, nbins) for E_pred >= 200 and >= 300."""
    c2, nb, c3, nb3 = 0.0, 0, 0.0, 0
    for rt in FIT_RTS:
        R = runs[rt]
        T = R.T
        e = arm_energy(arm, R, par_of, T["erec"], R.P["erec_nl"][T["it"]], R.ring, R.run)
        for c in range(5):
            k = (R.ring == c) & (R.hf == 1)
            for b in bin_rows(T["epred"][k], e[k], e[k], np.zeros(k.sum())):
                if b["lo"] < E_FIT_MIN or b["n"] <= N_FIT:
                    continue
                x = (b["bias"] / np.hypot(b["err"], SYS_FLOOR)) ** 2
                c2, nb = c2 + x, nb + 1
                if b["lo"] >= E_ACC:
                    c3, nb3 = c3 + x, nb3 + 1
    return c2, nb, c3, nb3


def closure_tables(runs, par, tsv):
    """All re-closure rows (arms v3 / nl1 / v4): per rt, ring, 100 MeV bin, half, low / high cluster; returns {(rt, arm, which, half): {ring: rows}} for the summaries."""
    res = {}
    for rt in (*FIT_RTS, TA_RT):
        R = runs[rt]
        T = R.T
        for arm in ARMS:
            for which in ("low", "high"):
                if which == "low":
                    ep_, er_, enl_, ring_ = T["epred"], T["erec"], R.P["erec_nl"][T["it"]], R.ring
                else:
                    ep_, er_, enl_, ring_ = T["epred_p"], T["erec_p"], R.P["erec_nl"][T["ip"]], R.ring_p
                e = arm_energy(arm, R, par, er_, enl_, ring_, R.run)
                for h in (0, 1, 2):
                    for c, n in enumerate(RINGS):
                        k = (ring_ == c) & ((R.hf == h) if h < 2 else True)
                        rows = bin_rows(ep_[k], e[k], e[k], np.zeros(k.sum()))
                        res.setdefault((rt, arm, which, h), {})[n] = rows
                        for b in rows:
                            key = f"{arm}|{which}|{HALF_NAME[h]}|{n}|{b['lo']:.0f}-{b['hi']:.0f}"
                            tsv += [("reclosure", rt, key, "bias_pct", b["bias"], b["err"], b["n"]), ("reclosure", rt, key, "mean_epred_MeV", b["epred"], np.nan, b["n"])]
    return res


def esum_rows(runs, par, tsv):
    """E1 + E2 peak of the opened strict sample (le1: window 0.30 Ebeam) per arm, all splits and odd splits only, against the kinematic expectation.  Returns {(rt, arm, sel): dict}."""
    out = {}
    for rt in (*FIT_RTS, TA_RT):
        R = runs[rt]
        S, P = R.S_open, R.P
        k = S["strict"]
        ia = np.flatnonzero(k) * 2
        th = S["th"]
        exp = (R.eb + BM.M_ELECTRON - BM.energy_loss(th[0]) - BM.energy_loss(th[1])) / R.eb
        ex = float(np.median(exp[k])) if k.any() else np.nan
        for arm in ARMS:
            es = []
            for j in (0, 1):
                i = ia + j
                es.append(arm_energy(arm, R, par, P["erec"][i], P["erec_nl"][i], R.region[P["seed"][i].astype(np.int64)], P["run"][i]))
            tot = (es[0] + es[1]) / R.eb
            for sel, m in (("all", np.ones(ia.size, bool)), ("odd", R.half[ia] == 1)):
                s = L1.core_stats(tot[m])
                d = dict(peak=100 * (s["mu"] - 1), err=100 * s["mu_err"], n=int(s["n"]), expected=100 * (ex - 1), dev=100 * (s["mu"] - ex), mode=s["mode"])
                out[rt, arm, sel] = d
                for q, v, ve in (("peak_over_Ebeam_minus_1_pct", d["peak"], d["err"]), ("expected_peak_over_Ebeam_minus_1_pct", d["expected"], np.nan),
                                 ("peak_minus_expected_pct", d["dev"], d["err"])):
                    tsv.append(("esum", rt, f"{arm}|{sel}", q, v, ve, d["n"]))
    return out


def pass_table(res, tsv):
    """Odd-split lower-cluster closure per rt, ring and arm for bins E_pred >= 300 MeV (n >= N_MIN): worst |bias| with its error, pass if < 1 %."""
    out = {}
    for (rt, arm, which, h), rings in res.items():
        if h != (2 if rt == TA_RT else 1) or which != "low":
            continue
        for n, rows in rings.items():
            rr = [b for b in rows if b["lo"] >= E_ACC and b["n"] > (N_TA if rt == TA_RT else N_FIT)]
            if not rr:
                continue
            w = max(rr, key=lambda b: abs(b["bias"]))
            ok = abs(w["bias"]) < BIAS_ACC
            nn = np.array([b["n"] for b in rr], float)
            pooled = float(np.sum(nn * [b["bias"] for b in rr]) / nn.sum())
            perr = float(np.sqrt(np.sum((nn * [b["err"] for b in rr]) ** 2)) / nn.sum())
            kin = int(sum(abs(b["bias"]) < BIAS_ACC for b in rr))
            fp, flo, fhi = lc.wilson(kin, len(rr))
            out[rt, arm, n] = dict(worst=w["bias"], err=w["err"], bin=f"{w['lo']:.0f}-{w['hi']:.0f}", n=w["n"], ok=ok, nbins=len(rr), pooled=pooled, pooled_err=perr,
                                   frac=100 * fp, frac_err=50 * (fhi - flo), kin=kin)
            tsv += [("closure_odd_low_ge300", rt, f"{arm}|{n}", "pooled_bias_pct", pooled, perr, int(nn.sum())),
                    ("closure_odd_low_ge300", rt, f"{arm}|{n}", "bins_within_1pct_pct", 100 * fp, 50 * (fhi - flo), len(rr)),
                    ("closure_odd_low_ge300", rt, f"{arm}|{n}", "worst_bias_pct", w["bias"], w["err"], w["n"]), ("closure_odd_low_ge300", rt, f"{arm}|{n}", "pass_lt_1pct", float(ok), np.nan, len(rr))]
    return out


# ---------------------------------------------------------------------------- driver
def reproduce(runs):
    """The 11/21 closure_low strict rows of L1_moller_closure_20261121.tsv against the rows rebuilt here (all splits).  Returns (max |d bias| pct, max |d err|, rows, n mismatches)."""
    ref = {}
    for line in (LE / "L1_moller_closure_20261121.tsv").read_text().splitlines():
        f = line.split("\t")
        if len(f) == 7 and f[0] == "closure_low" and f[2].startswith("strict|") and f[3] == "bias_pct":
            ref[f[1], f[2]] = (float(f[4]), float(f[5]), int(f[6]))
    dmax, emax, nrow, bad = 0.0, 0.0, 0, 0
    for rt, R in runs.items():
        rows = L1.closure_rows(R.T)
        for rw in rows:
            key = (rt, f"strict|{rw['lo']:.0f}-{rw['hi']:.0f}")
            if key not in ref:
                bad += 1
                continue
            b, e, n = ref[key]
            nrow += 1
            dmax, emax = max(dmax, abs(rw["bias"] - b)), max(emax, abs(rw["bias_err"] - e))
            bad += int(n != rw["n"])
    return dmax, emax, nrow, bad


def build_json(fits, fallback, anchors, aprime, fitinfo, par_log):
    rings = {n: [float(f["par"][0]), float(f["par"][1])] for n, f in fits.items()}
    rings["H"], rings["T"] = list(rings[FALL["H"]]), list(rings[FALL["T"]])
    return {"form": "log_quadratic", "E0": E0, "rings": rings,
            "fallback": {**{k: v for k, v in fallback.items()}, **FALL},
            "cov": {n: f["cov"].tolist() for n, f in fits.items()},
            "anchors": anchors, "a_prime": aprime, "fit": fitinfo, "log": par_log,
            "inputs": [f"{lc.CACHE.relative_to(WA)}/l1_pairs_{rt}.npz" for rt in (*FIT_RTS, TA_RT)] + ["pileup_analysis/low_energy/le1_moller_closure.py (helpers)",
                                                                                                         "energy_resolution_benchmark.py (e_elastic, theta_deg, module_regions, pool_mass)"]}


def make_pdf(path, fits, runs, par, pt):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    col = {"v3": "#0072B2", "nl1": "#E69F00", "v4": "#D55E00"}
    with PdfPages(path) as pdf:
        for rt in (*FIT_RTS, TA_RT):
            R = runs[rt]
            fig, ax = plt.subplots(1, 5, figsize=(14, 3.2), sharey=True)
            for c, n in enumerate(RINGS):
                for arm in ARMS:
                    e = arm_energy(arm, R, par, R.T["erec"], R.P["erec_nl"][R.T["it"]], R.ring, R.run)
                    k = (R.ring == c) & ((R.hf == 1) if rt != TA_RT else True)
                    rows = bin_rows(R.T["epred"][k], e[k], e[k], np.zeros(k.sum()))
                    if rows:
                        ax[c].errorbar([b["epred"] for b in rows], [b["bias"] for b in rows], [b["err"] for b in rows], fmt="o-", ms=3, color=col[arm], label=arm)
                ax[c].axhline(0, color="k", lw=0.6)
                ax[c].axhline(1, color="0.6", lw=0.6, ls="--")
                ax[c].axhline(-1, color="0.6", lw=0.6, ls="--")
                ax[c].set_title(f"ring {n}", fontsize=8)
                ax[c].set_xlabel("E_pred (MeV)")
                ax[c].grid(alpha=0.25, lw=0.5)
            ax[0].set_ylabel("bias of lower cluster (%)")
            ax[0].legend(fontsize=7)
            fig.suptitle(f"{lc.RT_LABEL[rt]}: odd-split closure, strict lower cluster" if rt != TA_RT else f"{lc.RT_LABEL[rt]}: closure (all splits, not fitted)", fontsize=9)
            fig.tight_layout(rect=(0, 0, 1, 0.94))
            pdf.savefig(fig)
            plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        sys.exit(selftest())
    t0 = time.monotonic()
    runs = {rt: Run(rt, args.rebuild) for rt in (*FIT_RTS, TA_RT)}
    dmax, emax, nrow, bad = reproduce(runs)
    print(f"[reproduce] 11/21 closure_low strict rows: {nrow} rows, max |d bias| {dmax:.2e} %, max |d err| {emax:.2e} %, count mismatches / missing {bad}", flush=True)
    fb = collect_fit_bins(runs)
    print("[bins] fit bins per ring:", {n: len(v) for n, v in fb.items()}, flush=True)
    forms, odd = {}, {}
    for form in ("logquad", "linear"):
        fits, fallback, flog = fit_all(fb, form)
        forms[form] = (fits, fallback, flog)
        odd[form] = chi2_odd(runs, par_table(rings_par(fits)), "v4")
        print(f"[fit] {form}: fit chi2/ndf " + ", ".join(f"{n} {fits[n]['chi2']:.1f}/{fits[n]['ndf']}" for n in RINGS) + f"; odd-split closure chi2 {odd[form][0]:.1f} ({odd[form][1]} bins), >=300 MeV {odd[form][2]:.1f} ({odd[form][3]})", flush=True)
    none_par = par_table({})
    odd["v3"] = chi2_odd(runs, none_par, "v3")
    odd["nl1"] = chi2_odd(runs, none_par, "nl1")
    print("[odd chi2] v3", odd["v3"], "official nl1", odd["nl1"], flush=True)
    chosen = min(("logquad", "linear"), key=lambda f: odd[f][0])
    fits, fallback, flog = forms[chosen]
    par = par_table(rings_par(fits))
    print(f"[choice] {chosen} (odd-split chi2 {odd[chosen][0]:.1f}; the official nl1 chi2 is a reference only: v3 gains, not re-solved); fallbacks {fallback}", flush=True)
    # anchors and a'
    anchors, aprime = {}, {}
    geo_rt = {rt: geo_by_run(rt) for rt in ALL_RT}
    for rt in ALL_RT:
        ge = geo_rt[rt]
        mass = BM.pool_mass(rt)
        an = {run: anchor(g, mass) for run, g in ge.items()}
        run0 = min(an)
        spread = max(float(np.nanmax(np.abs(an[r] / an[run0] - 1))) for r in an)
        anchors[rt] = {n: float(an[run0][CODE[n]]) for n in BM.REGION_NAMES} | {"runs_used": sorted(an), "max_rel_spread_between_runs": spread}
        aprime[rt] = {}
        for n in BM.REGION_NAMES:
            src = n if n in fits else FALL[n]
            aprime[rt][n] = list(a_prime(fits[src]["par"][0], fits[src]["par"][1], an[run0][CODE[n]], fits[src]["cov"]))
        ok, dd = check_bm_agree(ge[run0], mass, par, np.linspace(250, 3400, 40), np.resize(np.arange(-1, 7), 40))
        print(f"[bm-agree] {rt}: BM.nonlin_* present {ok}, max deviation {dd:g}", flush=True)
    # tables
    tsv = []
    res = closure_tables(runs, par, tsv)
    es = esum_rows(runs, par, tsv)
    pt = pass_table(res, tsv)
    for form, (f_, fa_, _) in forms.items():
        for n in RINGS:
            for q, v, ve in (("a", f_[n]["par"][0], np.sqrt(f_[n]["cov"][0, 0])), ("b", f_[n]["par"][1], np.sqrt(f_[n]["cov"][1, 1])), ("chi2", f_[n]["chi2"], np.nan)):
                tsv.append(("fit", "H2_joint", f"{form}|{n}", q, v, ve, f_[n]["ndf"] + 2))
    for k, v in odd.items():
        tsv += [("odd_chi2", "H2_joint", k, "chi2_ge200", v[0], np.nan, v[1]), ("odd_chi2", "H2_joint", k, "chi2_ge300", v[2], np.nan, v[3])]
    for rt in ALL_RT:
        for n in BM.REGION_NAMES:
            tsv += [("anchor", rt, n, "E_ep_MeV", anchors[rt][n], np.nan, 0), ("a_prime", rt, n, "dlnR_dlnE", aprime[rt][n][0], aprime[rt][n][1], 0)]
    tsv.append(("reproduction", "all", "closure_low_strict_vs_20261121", "max_abs_d_bias_pct", dmax, emax, nrow))
    hdr = (f"V1 nonlinearity re-closure {STAMP}; value = percent or MeV as the quantity says, value_err = statistical error (68 %, SE of the le1 core estimator; Wilson for fractions), n = clusters or pairs.\n"
           f"inputs: LE/cache/l1_pairs_<rt>.npz for 0p73GeV_H2 2p24GeV_H2 3p49GeV_H2 (fit) and 2p24GeV_Ta_X17 (validation only); E_rec = control v3 rebuilt as le1.energies, E_pred and selection as le1.selection.\n"
           f"cuts as le1 (D10): both seeds PbWO4 outside H/T, exactly two clusters above 60 MeV, seed >= 200 MeV, |E1+E2-Ebeam| < 0.20 Ebeam, 10 deg coplanarity, tan product 0.15, V3 saturated-seed veto on 2p24/3p49 H2; "
           f"chi2/dof > 4 & E < 100 MeV cut and exotic f1-f4 flags: N/A on this data (not in SCAN or the pair caches).\n"
           f"switches: arms v3 (control v3), nl1 (v3 gains, members scaled by f = e/er, BM nl_view nonlinear=True), v4 (form {chosen}, E0 {E0:g}, E' = E_rec R(E_ep)/R(E_rec)); half = split ordinal in run mod 2 (even = fit, odd = validation); "
           f"bins 100 MeV E_pred, tabulated with n >= {N_MIN}, used (fit, chi2, pass table) with n > {N_FIT}; chi2 errors include {SYS_FLOOR:g} % in quadrature; table reclosure key = arm|low/high|half|ring|bin; closure_odd_low_ge300 = worst bin, pass = |bias| < {BIAS_ACC:g} %; esum peak window 0.30 Ebeam; "
           f"fit weights 1/hypot(err, {SYS_FLOOR:g} %), cov scaled by max(1, chi2/ndf); anchors of the first run of each run type (spread between runs in the json); 24937 excluded.")
    lc.write_tsv(HERE / f"l1_reclosure_{STAMP}.tsv", tsv, hdr)
    info = dict(chosen=chosen, forms={f: dict(odd_chi2=odd[f][0], odd_nbins=odd[f][1], odd_chi2_ge300=odd[f][2], odd_nbins_ge300=odd[f][3]) for f in ("logquad", "linear")},
                reference_odd_chi2={"v3": odd["v3"][0], "nl1_official": odd["nl1"][0]},
                per_ring={n: dict(chi2=fits[n]["chi2"], ndf=fits[n]["ndf"]) for n in RINGS},
                chi2=float(sum(fits[n]["chi2"] for n in RINGS if n not in fallback)), ndf=int(sum(fits[n]["ndf"] for n in RINGS if n not in fallback)),
                reproduction=dict(max_abs_d_bias_pct=dmax, rows=nrow, mismatches=bad), sys_floor_pct=SYS_FLOOR, n_min_fit=N_FIT, bins_per_ring={n: len(fb[n]) for n in RINGS})
    js = build_json(fits, fallback, anchors, aprime, info, flog)
    if chosen == "linear":
        js["form_note"] = "linear in u: b = 0 in every ring"
    (HERE / f"nonlin_v4_{STAMP}.json").write_text(json.dumps(js, indent=1))
    make_pdf(HERE / f"l1_reclosure_{STAMP}.pdf", fits, runs, par, pt)
    report(fits, fallback, odd, pt, es, aprime, anchors, chosen)
    print(f"[done] {time.monotonic() - t0:.0f} s", flush=True)


def report(fits, fallback, odd, pt, es, aprime, anchors, chosen):
    print("\n=== fitted parameters (SE) ===")
    for n in RINGS:
        f = fits[n]
        print(f"{n}: a {f['par'][0]:+.4f} +- {np.sqrt(f['cov'][0, 0]):.4f}  b {f['par'][1]:+.4f} +- {np.sqrt(f['cov'][1, 1]):.4f}  chi2/ndf {f['chi2']:.1f}/{f['ndf']}" + (f"  [fallback from {f['from_ring']}]" if n in fallback else ""))
    print("\n=== odd-split closure, E_pred >= 300 MeV, worst bin per ring (bias +- err, bin, n) pass if |bias| < 1 % ===")
    for rt in (*FIT_RTS, TA_RT):
        for n in RINGS:
            cells = []
            for arm in ARMS:
                d = pt.get((rt, arm, n))
                cells.append(f"{arm} pooled {d['pooled']:+.2f}+-{d['pooled_err']:.2f} worst {d['worst']:+.2f}+-{d['err']:.2f}@{d['bin']} {d['kin']}/{d['nbins']} bins<1% {'PASS' if d['ok'] else 'FAIL'}" if d else f"{arm} n/a")
            print(f"{rt:11s} {n:3s} " + " | ".join(cells))
    print("\n=== E1 + E2 peak minus expected (%), pass if < 0.5 ===")
    for (rt, arm, sel), d in es.items():
        print(f"{rt:15s} {arm:3s} {sel:3s} peak {d['peak']:+.3f}+-{d['err']:.3f} expected {d['expected']:+.3f} dev {d['dev']:+.3f} n {d['n']} {'PASS' if abs(d['dev']) < ESUM_ACC else 'FAIL'}")
    print("\n=== a' = dlnR/dlnE at E_ep ===")
    for rt, v in aprime.items():
        print(rt, " ".join(f"{n} {v[n][0]:+.4f}+-{v[n][1]:.4f}(E_ep {anchors[rt][n]:.0f})" for n in RINGS))


# ---------------------------------------------------------------------------- self test
def selftest():
    ok = True
    rt = "2p24GeV_H2"
    ge = geo_by_run(rt)
    geo = ge[min(ge)]
    mass = BM.pool_mass(rt)
    an = anchor(geo, mass)
    # test_anchor
    par = par_table({"I1": (-0.03, 0.01), "I2": (-0.05, 0.02), "I3": (-0.04, 0.0), "M": (-0.06, 0.015), "O": (-0.02, 0.005)})
    reg = np.arange(7)
    f_anchor = factor_local(an[reg], reg, an, par)                      # an E_rec equal to the anchor maps to itself
    d1 = float(np.max(np.abs(f_anchor - 1.0)))
    r_ratio = float(np.max(np.abs(rfun(an[:5], par[:5, 0], par[:5, 1]) / rfun(an[:5], par[:5, 0], par[:5, 1]) - 1.0)))
    t = d1 < 1e-9 and r_ratio < 1e-9 and bool(np.all(np.isfinite(an)))
    print(f"[test] test_anchor: R(E_ep)/R(E_ep) - 1 {r_ratio:.1e}; E_rec = E_ep maps to itself, max |f - 1| {d1:.1e} (1e-9); anchors finite {np.all(np.isfinite(an))} -> {'PASS' if t else 'FAIL'}")
    ok &= t
    okb, dd = check_bm_agree(geo, mass, par, np.linspace(250, 3400, 40), np.resize(np.arange(-1, 7), 40))
    print(f"[test] anchor_vs_BM: BM.nonlin_anchor / nonlin_factor present {okb}; max deviation {dd:g} -> {'PASS' if (not okb or dd < 1e-9) else 'FAIL'}" + ("" if okb else " (BM functions absent: local formula only)"))
    ok &= (not okb) or dd < 1e-9
    f = json.load(open(HERE / f"nonlin_v4_{STAMP}.json")) if (HERE / f"nonlin_v4_{STAMP}.json").exists() else None
    if f is None:
        print("[test] json missing: run the script first -> FAIL")
        return 1
    rings = {n: tuple(v) for n, v in f["rings"].items()}
    parf = par_table({n: v for n, v in rings.items() if n in RINGS})
    # test_oos_closure: odd-split, strict lower cluster, E_pred >= 300, per ring and energy
    runs = {r_: Run(r_) for r_ in (*FIT_RTS, TA_RT)}
    res = closure_tables(runs, parf, [])
    worst = []
    allok = True
    for r_ in FIT_RTS:
        for n, rows in res[r_, "v4", "low", 1].items():
            for b in rows:
                if b["lo"] >= E_ACC and b["n"] > N_FIT:
                    worst.append((abs(b["bias"]), r_, n, b["lo"], b["bias"], b["err"]))
    w = max(worst)
    t = w[0] < BIAS_ACC
    print(f"[test] test_oos_closure: odd-split v4 bias per ring, E_pred >= 300: worst |bias| {w[4]:+.2f} +- {w[5]:.2f} % ({w[1]} ring {w[2]} bin {w[3]:.0f}) of {len(worst)} bins -> {'PASS' if t else 'FAIL (rings listed in the run report)'}")
    allok &= t
    # test_esum
    es = esum_rows(runs, parf, [])
    t2 = True
    for r_ in FIT_RTS:
        d = es[r_, "v4", "odd"]
        t2 &= abs(d["dev"]) < ESUM_ACC
        print(f"[test] test_esum {r_}: E1+E2 v4 odd-split peak - expected {d['dev']:+.3f} +- {d['err']:.3f} % (v3 {es[r_, 'v3', 'odd']['dev']:+.3f}) n {d['n']}")
    print(f"[test] test_esum -> {'PASS' if t2 else 'FAIL'}")
    allok &= t2
    return 0 if (ok and allok) else 1


if __name__ == "__main__":
    main()
