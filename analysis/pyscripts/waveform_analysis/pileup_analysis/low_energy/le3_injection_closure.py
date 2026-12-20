#!/usr/bin/env python3
"""le3_injection_closure.py -- L3 of notes/plan_low_energy_reco_20261121.md: full-chain injection closure and threshold efficiency, per module and ring, 5-1000 MeV.

    source setup_env.sh; export MPLBACKEND=Agg
    python3 waveform_analysis/pileup_analysis/low_energy/le3_injection_closure.py --rt 2p24GeV_H2 [--n-per-point 100] [--jobs 8] [--no-secondary] [--rebuild]
    python3 .../le3_injection_closure.py --assemble          # all four caches -> L3_injection_closure_20261121.pdf / .tsv
    python3 .../le3_injection_closure.py --selftest

Method (D6-D8, extends linearity/linearity_s2_toy_injection.py from amplitude to energy and from pooled to per module):
  record = round(noise + A shape_m(t - t0)), noise = the S2 stitched real pedestal segments of the module (s2.noise_bank / stitch_noise), shape_m = bank template of the module (unit peak),
  t0 as S2 (population-weighted data tmain of the run type + U(-2, 2) ns), A = E_true / g_m with g_m = pileup_rates.module_gain = factor_m x I_m (MeV per unit-peak ADC amplitude),
  E_rec = A_main g_m after linearity_common.production_chain (default fit, bad flag, 8 ADC precut, A_main >= 10 keep).
  Grid: the 12 log-spaced energies 5-1000 MeV plus the acceptance anchors 30 and 100 MeV and 8 log-spaced points 6-16 MeV (22 points).  All 1152 PbWO4 modules are simulated: n_per_point
  injections per point for modules with >= 200 own noise segments (S2 'elig', flagged reliable = 1), --n-pooled (10) for the others, whose noise is the clean segments of their ring (each centred on
  its own module's median pedestal) added to the module's baseline (reliable = 0, TSV noise_source / baseline_source); the read-out and the chain's b_ref use that same baseline.
  Read-out emulation: max(sample) > module-median pipeline pedestal PM + TET (10 ADC), single sample (the criterion S2 validated against the real records, 98.5 %).
  Selected injection = read-out & ~bad & A_main >= 10 ADC & ~(chi2/dof > 4 & E_rec < 100 MeV) (standing chi2/E cut, linearity_s4s7_common.py:95).  The exotic flags f1-f4 do not apply to injections
  (they are properties of real waveforms: S4-S7 row flags in cache/exo_<rt>.npz); not applied.
  eps_m(E) = selected / injected (Wilson 68 %); E50_m from a binomial-likelihood logistic fit with free plateau to E <= 100 MeV in ln E (profile-likelihood 68 % interval, refined mu grid) with a model-independent log-interpolation cross-check.
  Bias = median of (E_rec - E_true)/E_true of the selected injections, sigma_E/E = half of the 16-84 % width of the same ratio (errors 1.2533 sigma/sqrt(n), sigma/sqrt(2(n-1))); the mean is in the TSV.
  Secondary variant (D8): 20 % of the injections (random flag) get one extra template pulse of the same module, amplitude drawn from the module's kept-record amplitude spectrum
  (linearity/cache/rec_<rt>.npz, module spectrum if >= 20 records else the run type's), dt = t_extra - t0 uniform in [-40, +60] ns.  The same noise record is used with and without the extra
  pulse (paired).  With a secondary the pulse of interest is the fitted pulse nearest in time to t0 (within 10 ns); 'main' (largest) is stored too.
  Cache l3_<rt>.npz keeps per-injection summaries only.  Seeds fixed; PbWO4 only; runs of linearity_common.RT_RUNS (24937 excluded, no glob).
"""
from __future__ import annotations

import os
import sys
import json
import time
import argparse
import textwrap
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIN = HERE.parent / "linearity"
sys.dont_write_bytecode = True
sys.path.insert(0, str(LIN))
import linearity_s2_toy_injection as s2                  # noqa: E402  (imports linearity_common: PILEUP_* switches at defaults)
import linearity_common as lc                            # noqa: E402
import numpy as np                                       # noqa: E402
import matplotlib                                        # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages     # noqa: E402

pr = lc.pr_module()
plt.rcdefaults()
plt.rcParams.update({"font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11, "legend.fontsize": 8.5, "xtick.labelsize": 10, "ytick.labelsize": 10})

STAMP = "20261121"
RTS, RT_LABEL, RT_RUNS = lc.RTS, lc.RT_LABEL, lc.RT_RUNS
CACHE = HERE / "cache"
NS, DT, TET = lc.NS, lc.DT, s2.TET
SEED = 20261121
ENERGIES = np.unique(np.round(np.concatenate([np.geomspace(5.0, 1000.0, 12), [30.0, 100.0], np.geomspace(6.0, 16.0, 8)]), 4))
NE = ENERGIES.size
I30, I100, I1000 = int(np.argmin(abs(ENERGIES - 30))), int(np.argmin(abs(ENERGIES - 100))), NE - 1
CHI2_CUT, E_CUT = 4.0, 100.0
SEC_FRAC, SEC_DT = 0.20, (-40.0, 60.0)
MATCH_NS = 10.0
JITTER_NS = s2.JITTER_NS
CHUNK = 1500
RING_NAMES = ("I1", "I2", "I3", "M", "O", "H", "T")
REGION_EDGES, EXCL_ROWCOL, TRANS_LAYERS = (120.0, 160.0, 200.0, 300.0), (15, 20, 15, 20), 2     # BM:121-124 (copied, BM is not imported)
WATCH = ("W335", "W613", "W307", "W457", "W398")
ABINS = np.geomspace(3.0, 1100.0, 13)
GL = {}
MIN_SEG = s2.MIN_SEG
N_POOL = 10                                              # injections per point for modules with ring-pooled noise


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------------------------------ statistics
def wilson(k, n, z=1.0):
    """(p, lower error, upper error) Wilson interval (68 % for z = 1) of k of n (arrays ok)."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    with np.errstate(all="ignore"):
        p = k / n
        d = 1 + z * z / n
        c = (p + z * z / (2 * n)) / d
        h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return p, np.clip(p - (c - h), 0, None), np.clip((c + h) - p, 0, None)


def robust(x):
    """(median, err, half 16-84 width, err, mean, n) of x."""
    x = x[np.isfinite(x)]
    n = x.size
    if n < 5:
        return (np.nan,) * 5 + (n,)
    q16, med, q84 = np.percentile(x, [16, 50, 84])
    hw = 0.5 * (q84 - q16)
    return med, 1.2533 * hw / np.sqrt(n), hw, hw / np.sqrt(2 * (n - 1)), float(x.mean()), n


# ------------------------------------------------------------------------------------------------------------ geometry, setup
def ring_codes(names):
    """Ring code (index into RING_NAMES; H, T, then radius edges 120/160/200/300 mm, as BM.module_regions) of PbWO4 module names, -1 otherwise; and (x, y)."""
    d = {m["n"]: m for m in json.load(open(pr.DB_DIR / "hycal_map.json"))}
    pw = np.array([d[str(n)]["t"] == "PbWO4" for n in names])
    x = np.array([d[str(n)]["geo"]["x"] for n in names])
    y = np.array([d[str(n)]["geo"]["y"] for n in names])
    row = np.array([d[str(n)]["geo"]["row"] for n in names])        # 1-based, as BM row + 1
    col = np.array([d[str(n)]["geo"]["col"] for n in names])
    code = np.digitize(np.hypot(x, y), REGION_EDGES)
    rl, rh, cl, ch = EXCL_ROWCOL
    h = (rl <= row) & (row <= rh) & (cl <= col) & (col <= ch)
    t = (row < row[pw].min() + TRANS_LAYERS) | (row > row[pw].max() - TRANS_LAYERS) | (col < col[pw].min() + TRANS_LAYERS) | (col > col[pw].max() - TRANS_LAYERS)
    return np.where(~pw, -1, np.where(h, 5, np.where(t, 6, code))), x, y


def setup_rt(rt):
    """Per run type state: S (rt_setup), noise bank extended by ring-pooled pseudo modules, g (MeV per unit-peak amplitude), rings, baselines, onset pool, secondary amplitude spectra.
    All PbWO4 modules with a gain are simulated.  Noise source: the module's own segments if it has >= 200 (S2 'reliable' set), else the clean segments of the modules of its ring, each centred on its own
    module's median pedestal (pool of the ring; all-ring pool if the ring has < 300 usable segments).  Baseline (read-out reference) of a pooled module: median pipeline pedestal of its own segments (>= 3),
    else of its records in rec_<rt> (>= 5), else the median of the ring."""
    run = RT_RUNS[rt][0]
    assert 24937 not in RT_RUNS[rt]
    S = lc.rt_setup(rt, run)
    nb = s2.noise_bank(rt, S)
    cfg = pr.run_config(run)
    g = pr.module_gain(cfg, rt, S["names"])
    names = S["names"]
    nmod = names.size
    ring, x, y = ring_codes(names)
    pw = ring >= 0
    mi, ped, ca = nb["mi"], nb["ped"], nb["cnt_all"]
    mm = np.full(nmod, np.nan)
    srt = np.argsort(mi, kind="stable")
    cut = np.cumsum(np.bincount(mi, minlength=nmod))
    for m in range(nmod):
        if ca[m] >= 3:
            mm[m] = np.median(ped[srt[cut[m] - ca[m]:cut[m]]])
    reliable = pw & np.isfinite(g) & (ca >= MIN_SEG) & (nb["cnt"] >= MIN_SEG // 2)
    c = mm[mi]
    order = nb["order"]
    seg_ok = np.isfinite(c[order]) & pw[mi[order]]
    allpool = order[seg_ok]
    x2 = nb["x"] - c[:, None]
    ped2 = ped - c
    pools, pcode = [], np.zeros(7, np.int8)
    for r in range(7):
        idx = order[seg_ok & (ring[mi[order]] == r)]
        if idx.size < 300:
            idx, pcode[r] = allpool, 2
        else:
            pcode[r] = 1
        pools.append(idx)
    nb2 = dict(nb)
    nb2["x"], nb2["ped"] = x2, ped2
    nb2["order"] = np.concatenate([order] + pools)
    sizes = np.array([p.size for p in pools])
    nb2["start"] = np.concatenate([nb["start"], len(order) + np.concatenate([[0], np.cumsum(sizes)[:-1]])])
    nb2["cnt"] = np.concatenate([nb["cnt"], sizes])
    sig_p = np.array([(x2[p] - ped2[p][:, None]).std() for p in pools])
    nb2["smean"] = np.concatenate([nb["smean"], sig_p * nb["ef"] / np.sqrt(30)])
    src = np.where(reliable, np.arange(nmod), nmod + np.maximum(ring, 0))
    noise_code = np.where(reliable, 0, pcode[np.maximum(ring, 0)]).astype(np.int8)       # 0 own segments, 1 ring pool, 2 all-ring pool
    rec = lc.load_cache("rec", rt)
    recped = pr.pedestal(rec["wf"]).astype(np.float64)
    rmi = rec["midx"].astype(np.int64)
    base = np.full(nmod, np.nan)
    bcode = np.full(nmod, -1, np.int8)
    for m in np.nonzero(pw)[0]:
        if ca[m] >= MIN_SEG:
            base[m], bcode[m] = mm[m], 0
        elif ca[m] >= 3:
            base[m], bcode[m] = mm[m], 1
        elif (rmi == m).sum() >= 5:
            base[m], bcode[m] = np.median(recped[rmi == m]), 2
    bref = S["b_ref"].astype(np.float64).copy()                      # b_ref handed to the chain (start of the baseline fit when the pedestal is > 3 sigma_ref away)
    for m in np.nonzero(pw & ~np.isfinite(base))[0]:
        if np.isfinite(bref[m]):
            base[m], bcode[m] = bref[m], 4                                # no own pedestal estimate: the module's b_ref is its baseline
    for r in range(7):
        s_ = (ring == r) & ~np.isfinite(base) & pw
        if s_.any():
            base[s_], bcode[s_] = np.nanmedian(base[ring == r]), 3
            bref[s_] = base[s_]                                           # chain and read-out use the same ring-median baseline
    elig = np.nonzero(pw & np.isfinite(g) & np.isfinite(base))[0]
    d = lc.load_cache("data", rt)
    w = lc.row_weights(rt, d)
    ok = np.isfinite(d["tmain"])
    am = rec["amain"].astype(np.float64)
    kp = rec["kept"] & (am >= 10.0)
    pooled = am[kp]
    spec = {}
    for m in elig:
        v = am[kp & (rmi == m)]
        spec[int(m)] = v if v.size >= 20 else pooled
    return dict(rt=rt, run=run, S=S, nb=nb, nb2=nb2, cfg=cfg, g=g, elig=elig, ring=ring, x=x, y=y, reliable=reliable, src=src, noise_code=noise_code, base=base, base_code=bcode, bref=bref,
                tpool=d["tmain"][ok].astype(np.float64), tp=w[ok] / w[ok].sum(), spec=spec, pooled=pooled)


def make_injections(G, n_pp, energies=ENERGIES, secondary=True, seed_off=0, n_pool=N_POOL):
    """Injection table in the order (energy, module, repeat); n_pp per point for the reliable modules (own noise), n_pool for the ring-pooled ones; E_true, A = E/g, t0, secondary flag / amplitude / dt."""
    rt = G["rt"]
    rng = np.random.default_rng(SEED + 1000 * RTS.index(rt) + seed_off)
    el = G["elig"]
    cn = np.where(G["reliable"][el], n_pp, n_pool)
    blk = np.repeat(el, cn)
    ie = np.repeat(np.arange(energies.size), blk.size)
    mod = np.tile(blk, energies.size)
    E = energies[ie]
    A = E / G["g"][mod]
    t0 = rng.choice(G["tpool"], E.size, p=G["tp"]) + rng.uniform(-JITTER_NS, JITTER_NS, E.size)
    sec = (rng.random(E.size) < SEC_FRAC) if secondary else np.zeros(E.size, bool)
    asec = np.zeros(E.size)
    o = np.argsort(mod, kind="stable")
    ms = mod[o]
    for m in el:
        lo, hi = np.searchsorted(ms, m, "left"), np.searchsorted(ms, m, "right")
        ix = o[lo:hi]
        ix = ix[sec[ix]]
        if ix.size:
            asec[ix] = rng.choice(G["spec"][int(m)], ix.size)
    dts = rng.uniform(SEC_DT[0], SEC_DT[1], E.size)
    return dict(ie=ie.astype(np.int8), mod=mod.astype(np.int16), E=E, A=A, t0=t0, sec=sec, asec=asec, dts=dts)


def arm_summary(G, Y, m, t0):
    """Per-record summaries of the read-out and the production chain for records Y of modules m with true onset t0."""
    S = G["S"]
    base = G["base"][m]
    m1 = Y.max(axis=1) - base
    ped = pr.pedestal(Y).astype(np.float64)
    o = lc.production_chain(S, Y, m, None, G["bref"][m].astype(np.float32))
    am, tm = s2.main_pulse(o["a"], o["t"])
    a, t = o["a"], o["t"]
    valid = (a > 0) & np.isfinite(t)
    dd = np.where(valid, np.abs(t - t0[:, None]), np.inf)
    j = np.argmin(dd, axis=1)
    ar = np.arange(Y.shape[0])
    mt = dd[ar, j] < MATCH_NS
    return dict(m1=m1.astype(np.float32), dped=(base - ped).astype(np.float32), bad=o["bad"], kept=o["kept"], k=o["k"].astype(np.int8), amain=am.astype(np.float32), tmain=tm.astype(np.float32),
                chi2=o["chi2"].astype(np.float32), amatch=np.where(mt, a[ar, j], 0.0).astype(np.float32), tmatch=np.where(mt, t[ar, j], np.nan).astype(np.float32))


def run_chunk(task):
    rt, lo, hi = task
    G = GL[rt]
    P = G["inj"]
    rng = np.random.default_rng(SEED + 7919 * (lo + 1) + 31 * RTS.index(rt))
    m, A, t0 = P["mod"][lo:hi].astype(np.int64), P["A"][lo:hi], P["t0"][lo:hi]
    noise = s2.stitch_noise(G["nb2"], G["src"][m], rng) + G["base"][m][:, None]
    row = G["S"]["bank"].row[m]
    tt = DT * np.arange(NS)[None, :]
    sh = G["S"]["bank"].shape(row[:, None], tt - t0[:, None], np.float64)
    Y = np.clip(np.rint(noise + A[:, None] * sh), 1, 4094).astype(np.int16)
    out = {"b_" + k: v for k, v in arm_summary(G, Y, m, t0).items()}
    s = np.nonzero(P["sec"][lo:hi])[0]
    if s.size:
        sh2 = G["S"]["bank"].shape(row[s][:, None], tt - (t0[s] + P["dts"][lo:hi][s])[:, None], np.float64)
        Ys = np.clip(np.rint(noise[s] + A[s, None] * sh[s] + P["asec"][lo:hi][s][:, None] * sh2), 1, 4094).astype(np.int16)
        out.update({"s_" + k: v for k, v in arm_summary(G, Ys, m[s], t0[s]).items()})
    out["isec"] = (s + lo).astype(np.int64)
    return out


def build_cache(rt, n_pp, jobs, secondary, energies=ENERGIES, G=None, seed_off=0, n_pool=N_POOL):
    """Run the injections of one run type; returns the cache dict (per-injection summaries)."""
    G = G or setup_rt(rt)
    G["inj"] = make_injections(G, n_pp, energies, secondary, seed_off, n_pool)
    GL[rt] = G
    n = G["inj"]["E"].size
    tasks = [(rt, lo, min(lo + CHUNK, n)) for lo in range(0, n, CHUNK)]
    t = time.time()
    with mp.get_context("fork").Pool(jobs) as pool:
        res = pool.map(run_chunk, tasks, chunksize=1)
    keys = list(res[0].keys())
    R = {k: np.concatenate([r[k] for r in res if k in r]) for k in keys}
    P = G["inj"]
    R.update({"inj_" + k: v for k, v in P.items()})
    R.update(energies=energies, n_pp=np.array(n_pp), n_pool=np.array(n_pool), gmod=G["g"].astype(np.float32), ringmod=G["ring"].astype(np.int8), names=G["S"]["names"].astype(str), elig=G["elig"],
             im=G["S"]["im"].astype(np.float32), sig_ref=G["S"]["sig_ref"].astype(np.float32), base=G["base"].astype(np.float32), base_code=G["base_code"], reliable=G["reliable"], noise_code=G["noise_code"],
             xm=G["x"].astype(np.float32), ym=G["y"].astype(np.float32), nseg=G["nb"]["cnt_all"], wall=np.array(time.time() - t), jobs=np.array(jobs), secondary=np.array(bool(secondary)), n_inj=np.array(n))
    log(f"[L3] {rt}: {n} injections ({int(P['sec'].sum())} with secondary), {G['elig'].size} modules ({int(G['reliable'][G['elig']].sum())} with own noise), fits wall {time.time() - t:.0f} s with {jobs} jobs")
    return R


def cache_path(rt):
    return CACHE / f"l3_{rt}.npz"


def get_cache(rt, n_pp, jobs, secondary, rebuild, n_pool=N_POOL):
    f = cache_path(rt)
    if f.exists() and not rebuild:
        z = np.load(f)
        if bool(z["secondary"]) != bool(secondary):
            log(f"[L3] refusing to overwrite {f}: stored secondary={bool(z['secondary'])} differs from requested {bool(secondary)} (pass --rebuild to replace it)")
            sys.exit(1)
        if int(z["n_pp"]) == n_pp and "n_pool" in z.files and int(z["n_pool"]) == n_pool and z["energies"].size == NE and np.allclose(z["energies"], ENERGIES) and bool(z["secondary"]) == bool(secondary):
            log(f"[L3] using {f.name}")
            return {k: z[k] for k in z.files}
    CACHE.mkdir(exist_ok=True)
    R = build_cache(rt, n_pp, jobs, secondary, n_pool=n_pool)
    np.savez_compressed(f, **R)
    log(f"[L3] wrote {f} ({f.stat().st_size / 1e6:.1f} MB)")
    return R


# ------------------------------------------------------------------------------------------------------------ per-injection quantities
def derived(R, arm="b", pulse="main"):
    """dict over the injections of an arm: idx (global injection index of each row), E (true), E_rec, ro, sel (selected), chi2, tdiff.  pulse 'main' = A_main, 'match' = nearest pulse to t0."""
    if arm == "b":
        idx = np.arange(R["inj_E"].size)
    else:
        idx = R["isec"]
    g = R["gmod"][R["inj_mod"][idx].astype(np.int64)].astype(np.float64)
    am = R[f"{arm}_amain" if pulse == "main" else f"{arm}_amatch"].astype(np.float64)
    tm = R[f"{arm}_tmain" if pulse == "main" else f"{arm}_tmatch"].astype(np.float64)
    Erec = am * g
    ro = R[f"{arm}_m1"] > TET
    chi = R[f"{arm}_chi2"].astype(np.float64)
    base = ro & ~R[f"{arm}_bad"] & (am >= 10.0)
    if pulse == "main":
        base &= R[f"{arm}_kept"]
    sel = base & ~((chi > CHI2_CUT) & (Erec < E_CUT))
    return dict(idx=idx, mod=R["inj_mod"][idx].astype(np.int64), ie=R["inj_ie"][idx].astype(np.int64), E=R["inj_E"][idx], A=R["inj_A"][idx], t0=R["inj_t0"][idx], Erec=Erec, ro=ro, base=base, sel=sel,
                chi2=chi, tdiff=tm - R["inj_t0"][idx], found=base & np.isfinite(am) & (am > 0), kfit=R[f"{arm}_k"].astype(np.int64), bad=R[f"{arm}_bad"], am=am)


def ring_of(R):
    return R["ringmod"].astype(np.int64)


# ------------------------------------------------------------------------------------------------------------ efficiency and logistic fit
MU_GRID = np.linspace(np.log(1.5), np.log(60.0), 200)
W_GRID = np.geomspace(0.02, 1.5, 40)
PMAX_GRID = np.linspace(0.90, 1.0, 21)
FIT_EMAX = 100.0                                         # the logistic fit uses E <= 100 MeV only (above, bad-waveform losses at early t0 bend the plateau)
MIN_SEG = s2.MIN_SEG
N_POOL = 10


_LL = {}


def logistic_fit(k, n, E):
    """Binomial-likelihood logistic fit with a free plateau, eps(E) = pmax / (1 + exp(-(ln E - mu) / w)), to the points E <= FIT_EMAX (k [nmod, nE] successes of n [nmod, 1] trials).
    E50 = exp(mu) is the energy at half the fitted plateau (eps = pmax/2, ~0.48 at Ta), which deviates from plan D7's eps = 0.5; the interpolated eps = 0.5 value is in the TSV.
    Returns [nmod, 6]: E50, lower err, upper err (profile likelihood over mu, max over w and pmax, delta lnL = 0.5), w, pmax, unresolved (1 if w sits at the
    grid edge).  nan row if the curve is flat or mu at the grid edge."""
    sel = E <= FIT_EMAX
    E = E[sel]
    k = np.atleast_2d(k)[:, sel].astype(float)
    n = np.broadcast_to(np.asarray(n, float).reshape(-1, 1), (k.shape[0], 1))[:, 0]
    key = E.tobytes()
    if key not in _LL:
        z = (np.log(E)[None, None, None, :] - MU_GRID[None, None, :, None]) / W_GRID[None, :, None, None]
        p = np.clip(PMAX_GRID[:, None, None, None] / (1.0 + np.exp(-z)), 1e-9, 1 - 1e-9)
        _LL[key] = (np.log(p), np.log1p(-p))
    lp, lq = _LL[key]
    out = np.full((k.shape[0], 6), np.nan)
    for i in range(k.shape[0]):
        if k[i].max() == 0 or k[i].min() == n[i]:
            continue
        ll = lp @ k[i] + lq @ (n[i] - k[i])                        # [npmax, nw, nmu]
        prof = ll.max(axis=(0, 1))
        j = int(np.argmax(prof))
        if j in (0, MU_GRID.size - 1):
            continue
        ip, iw = np.unravel_index(int(np.argmax(ll[:, :, j])), ll.shape[:2])
        ok = np.nonzero(prof >= prof[j] - 0.5)[0]
        lo_, hi_ = MU_GRID[ok.min()], MU_GRID[ok.max()]
        # refinement: fine mu grid around the maximum, plateau and width in the neighbourhood of the coarse optimum
        dmu = MU_GRID[1] - MU_GRID[0]
        muf = np.linspace(MU_GRID[j] - 8 * dmu, MU_GRID[j] + 8 * dmu, 1601)
        wi, pi_ = np.arange(max(iw - 3, 0), min(iw + 4, W_GRID.size)), np.arange(max(ip - 2, 0), min(ip + 3, PMAX_GRID.size))
        zf = (np.log(E)[None, None, None, :] - muf[None, None, :, None]) / W_GRID[wi][None, :, None, None]
        pf = np.clip(PMAX_GRID[pi_][:, None, None, None] / (1.0 + np.exp(-zf)), 1e-9, 1 - 1e-9)
        llf = np.log(pf) @ k[i] + np.log1p(-pf) @ (n[i] - k[i])
        pf_ = llf.max(axis=(0, 1))
        jf = int(np.argmax(pf_))
        okf = np.nonzero(pf_ >= pf_[jf] - 0.5)[0]
        ipf, iwf = np.unravel_index(int(np.argmax(llf[:, :, jf])), llf.shape[:2])
        lo_f = muf[okf.min()] if okf.min() > 0 else lo_
        hi_f = muf[okf.max()] if okf.max() < muf.size - 1 else hi_
        e50 = np.exp(muf[jf])
        out[i] = (e50, e50 - np.exp(lo_f), np.exp(hi_f) - e50, W_GRID[wi[iwf]], PMAX_GRID[pi_[ipf]], float(wi[iwf] in (0, W_GRID.size - 1)))
    return out


def interp_e50(eps, E):
    """Log-linear interpolation of eps = 0.5 on the first upward crossing (nan if none)."""
    lE = np.log(E)
    for j in range(1, eps.size):
        if eps[j - 1] < 0.5 <= eps[j]:
            f = (0.5 - eps[j - 1]) / (eps[j] - eps[j - 1])
            return float(np.exp(lE[j - 1] + f * (lE[j] - lE[j - 1])))
    return np.nan


# ------------------------------------------------------------------------------------------------------------ analysis of one cache
def analyse(R):
    """All per-run-type results from a cache dict."""
    E = R["energies"]
    nm = R["names"].size
    ring = ring_of(R)
    elig = R["elig"].astype(np.int64)
    relm = R["reliable"].astype(bool)
    rel = elig[relm[elig]]
    D = derived(R, "b", "main")
    res = dict(E=E, elig=elig, rel=rel, ring=ring, D=D, reliable=relm)
    cnt_sel = np.zeros((nm, E.size))
    cnt_inj = np.zeros((nm, E.size))
    np.add.at(cnt_inj, (D["mod"], D["ie"]), 1)
    np.add.at(cnt_sel, (D["mod"][D["sel"]], D["ie"][D["sel"]]), 1)
    res["cnt_inj"], res["cnt_sel"] = cnt_inj, cnt_sel
    ratio = (D["Erec"] - D["E"]) / D["E"]
    res["ratio"] = ratio
    groups = {RING_NAMES[r]: (ring[D["mod"]] == r) for r in range(len(RING_NAMES)) if (ring[elig] == r).any()}
    groups["all"] = np.ones(D["E"].size, bool)
    res["groups"] = list(groups)
    res["bias"] = {g_: [robust(np.where(D["sel"] & gm & (D["ie"] == i), ratio, np.nan)) for i in range(E.size)] for g_, gm in groups.items()}
    eff = {}
    for g_, gm in groups.items():
        kk = np.array([(D["sel"] & gm & (D["ie"] == i)).sum() for i in range(E.size)])
        nn = np.array([(gm & (D["ie"] == i)).sum() for i in range(E.size)])
        eff[g_] = (kk, nn) + wilson(kk, nn)
    res["eff"] = eff
    # per reliable module bias / sigma
    si = np.nonzero(D["sel"])[0]
    key = D["mod"][si] * E.size + D["ie"][si]
    o = np.argsort(key, kind="stable")
    ks, vals = key[o], ratio[si][o]
    res["mod_bias"] = {int(m): [robust(vals[np.searchsorted(ks, m * E.size + i, "left"):np.searchsorted(ks, m * E.size + i, "right")]) for i in range(E.size)] for m in rel}
    # E50 (free-plateau logistic fit, E <= 100 MeV) of every simulated module; acceptance uses the reliable ones
    nper = cnt_inj[elig][:, :1]
    fit = logistic_fit(cnt_sel[elig], nper, E)
    res["e50"] = fit
    res["e50_interp"] = np.array([interp_e50(cnt_sel[m] / cnt_inj[m], E) for m in elig])
    rp = np.nonzero(relm[elig])[0]
    res["relpos"] = rp
    res["e50_median"] = float(np.nanmedian(fit[rp, 0]))
    res["e50_range"] = (float(np.nanmin(fit[rp, 0])), float(np.nanmax(fit[rp, 0]))) if np.isfinite(fit[rp, 0]).any() else (np.nan, np.nan)
    res["n_unresolved"] = int(np.nansum(fit[rp, 5]))
    v_ = fit[rp, 0][np.isfinite(fit[rp, 0])]
    bs_ = np.median(v_[np.random.default_rng(5).integers(0, v_.size, (1000, v_.size))], axis=1)
    res["e50_median_err"] = float(bs_.std())
    # ring-pooled E50 and plateau
    rfit, rpl = {}, {}
    for g_ in res["groups"]:
        kk, nn = eff[g_][0], eff[g_][1]
        f_ = logistic_fit(kk[None, :], nn[:1], E)[0]
        rfit[g_] = f_
        if np.isfinite(f_[0]):
            s_ = E >= 3 * f_[0]
            p, lo, hi = wilson(kk[s_].sum(), nn[s_].sum())
            rpl[g_] = (float(p), float(lo), float(hi), int(nn[s_].sum()))
        else:
            rpl[g_] = (np.nan, np.nan, np.nan, 0)
    res["ring_e50"], res["ring_plateau"] = rfit, rpl
    # plateau criterion per reliable module: pooled eps over the grid points with E >= 3 E50
    plat = []
    for i in rp:
        m = int(elig[i])
        e50 = fit[i, 0]
        s_ = E >= 3 * e50 if np.isfinite(e50) else np.zeros(E.size, bool)
        if not s_.any():
            plat.append((m, np.nan, np.nan, np.nan, 0))
            continue
        p, lo, hi = wilson(cnt_sel[m][s_].sum(), cnt_inj[m][s_].sum())
        plat.append((m, float(p), float(lo), float(hi), int(cnt_inj[m][s_].sum())))
    res["plateau"] = plat
    e50m = np.full(nm, np.nan)
    e50m[elig[rp]] = fit[rp, 0]
    hi_e = (D["E"] >= 3 * e50m[D["mod"]]) & relm[D["mod"]]
    early = D["t0"] < 60.0
    cnt = lambda msk: int(msk.sum())
    res["plateau_t0"] = dict(k_all=cnt(D["sel"] & hi_e), n_all=cnt(hi_e), k_late=cnt(D["sel"] & hi_e & ~early), n_late=cnt(hi_e & ~early), n_early=cnt(hi_e & early), bad_early=cnt(D["bad"] & hi_e & early),
                             bad_late=cnt(D["bad"] & hi_e & ~early))
    # chi2/dof and t0 vs A (fit found a pulse, before the chi2/E cut)
    pop = D["ro"] & ~D["bad"] & R["b_kept"] & (D["kfit"] >= 1)
    ia = np.clip(np.searchsorted(ABINS, D["A"], side="right") - 1, -1, ABINS.size - 1)
    rows = []
    for b in range(ABINS.size - 1):
        s_ = pop & (ia == b)
        if s_.sum() < 5:
            rows.append((b, int(s_.sum()), np.nan, np.nan, np.nan, np.nan, np.nan, np.nan))
            continue
        c = D["chi2"][s_]
        q = np.percentile(D["tdiff"][s_], [16, 50, 84])
        rows.append((b, int(s_.sum()), float(np.median(D["A"][s_])), float(np.median(c)), float(1.2533 * 1.4826 * np.median(abs(c - np.median(c))) / np.sqrt(s_.sum())), float(q[1]), float(0.5 * (q[2] - q[0])),
                     float(0.5 * (q[2] - q[0]) / np.sqrt(2 * s_.sum()))))
    res["chi2t0"] = rows
    # secondary variant (paired: same noise record with and without the extra pulse)
    if bool(R["secondary"]) and R["isec"].size:
        isec = R["isec"]
        W = {"main": derived(R, "s", "main"), "match": derived(R, "s", "match")}
        Wo = {p: subset(derived(R, "b", p), isec) for p in ("main", "match")}
        sec = {}
        rg = {"all": np.ones(isec.size, bool)}
        for r in range(len(RING_NAMES)):
            if (ring[elig] == r).any():
                rg[RING_NAMES[r]] = ring[W["match"]["mod"]] == r
        for g_, gm in rg.items():
            rows = []
            for i in range(E.size):
                s_ = gm & (W["match"]["ie"] == i)
                row = dict(n=int(s_.sum()))
                for p in ("main", "match"):
                    for tag, DD in (("with", W[p]), ("without", Wo[p])):
                        row[f"k_{tag}_{p}"] = int(DD["sel"][s_].sum())
                        row[f"bias_{tag}_{p}"] = robust(np.where(DD["sel"][s_], (DD["Erec"][s_] - DD["E"][s_]) / DD["E"][s_], np.nan))
                rows.append(row)
            sec[g_] = rows
        res["secd"] = sec
    return res


def subset(D, idx):
    return {k: (v[idx] if isinstance(v, np.ndarray) and v.shape[:1] == D["E"].shape else v) for k, v in D.items()}


# ------------------------------------------------------------------------------------------------------------ pedestal proxy: effective TET in ADC
def tet_eff_data(rt, nm, min_rows=20, int_max=150.0):
    """TET + (PM_m - P30_m) per module from the S5 pedestals (linearity_s5_pedestal.pedestals on the stratified data rows with fitted integral < int_max, i.e. A_main up to ~25 ADC, the rows that
    sit near the read-out threshold): PM = module-median pipeline pedestal (the proxy of the online pedestal; no HyCal per-channel pedestal table exists in the DB), P30 = the row's pipeline pedestal.
    Returns (value [nm], n rows [nm]); nan where fewer than min_rows rows.  The proxy fixes only the offset between the module median and the first-30-sample pedestal of the rows that passed the
    selection (a selection-induced shift); the true online pedestal and its drift cannot be recovered locally."""
    import linearity_s5_pedestal as s5
    d = lc.load_cache("data", rt)
    P = s5.pedestals(d)
    diff = P["PM"] - P["P30"]
    low = np.isfinite(d["integral"]) & (d["integral"] < int_max)
    mi = d["midx"].astype(np.int64)
    val, n = np.full(nm, np.nan), np.zeros(nm, np.int64)
    for m in np.unique(mi[low]):
        s = low & (mi == m)
        n[m] = s.sum()
        if n[m] >= min_rows:
            val[m] = TET + float(np.median(diff[s]))
    return val, n


def tet_eff_toy(R, res, min_rows=20):
    """TET + median (PM - P30) of the read-out injections with E in [0.5, 2] E50_m (the toy analogue; P30 = pipeline pedestal of the injected record, PM = module-median of the noise segments)."""
    nm = R["names"].size
    D = res["D"]
    out = np.full(nm, np.nan)
    for i, m in enumerate(res["elig"]):
        e50 = res["e50"][i, 0]
        if not np.isfinite(e50) or not res["reliable"][m]:
            continue
        s = (D["mod"] == m) & D["ro"] & (D["E"] >= 0.5 * e50) & (D["E"] <= 2 * e50)
        if s.sum() >= min_rows:
            out[m] = TET + float(np.median(R["b_dped"][s]))
    return out


# ------------------------------------------------------------------------------------------------------------ acceptance
def pct(k, n):
    """'x.xx (-a +b) %' Wilson 68 % string of k of n."""
    if n <= 0:
        return "n/a"
    p, lo, hi = wilson(k, n)
    return f"{100 * p:.2f} (-{100 * lo:.2f} +{100 * hi:.2f}) %"


def disp(ok):
    return "PASS" if ok is True else ("FAIL" if ok is False else "NOT TESTED")


def acceptance(rt, R, res):
    """List of (name, passed [True / False / None = not tested], summary text) for one run type."""
    E = res["E"]
    out = []
    nm = R["names"]
    # A1 bias per ring (all simulated modules, ring-pooled); a ring or energy without >= 30 selected injections is not tested
    worst100, worst30, fails, ntest, untested = (0.0, ""), (0.0, ""), [], 0, []
    for r, rn in enumerate(RING_NAMES):
        if rn not in res["groups"]:
            untested.append(f"{rn} (no module)")
            continue
        for i, e in enumerate(E):
            if not (e >= 100 or i == I30):
                continue
            med, err, hw, hwe, mean, n = res["bias"][rn][i]
            if n < 30 or not np.isfinite(med):
                untested.append(f"{rn}@{e:.0f}")
                continue
            lim = 0.01 if e >= 100 else 0.03
            ntest += 1
            if abs(med) >= lim:
                fails.append(f"{rn}@{e:.0f}: {100 * med:+.2f}+-{100 * err:.2f} %")
            if e >= 100 and abs(med) > worst100[0]:
                worst100 = (abs(med), f"{rn}@{e:.0f} MeV {100 * med:+.2f}+-{100 * err:.2f} %")
            if i == I30 and abs(med) > worst30[0]:
                worst30 = (abs(med), f"{rn} {100 * med:+.2f}+-{100 * err:.2f} %")
    ok = False if fails else (None if untested else True)
    out.append(("bias", ok, f"|bias| < 1 % (E >= 100) and < 3 % (30 MeV) per ring over all simulated modules: {ntest - len(fails)}/{ntest} ring-points pass; worst E>=100: {worst100[1]}; worst 30 MeV: {worst30[1]}"
                + (f"; failing: {', '.join(fails)}" if fails else "") + (f"; not tested: {', '.join(untested)}" if untested else "")))
    # A2 plateau, reliable modules (>= 200 own noise segments)
    bad, nvalid, lowest = [], 0, (1.0, "")
    for m, p, lo, hi, n in res["plateau"]:
        if not np.isfinite(p):
            continue
        nvalid += 1
        if p < 0.99:
            bad.append((p, p + hi, str(nm[m])))
        if p < lowest[0]:
            lowest = (p, f"{nm[m]} {100 * p:.2f} (-{100 * lo:.2f} +{100 * hi:.2f}) %")
    cons = sum(1 for p, hu, _ in bad if hu >= 0.99)
    rp = res["relpos"]
    nonfit = int((~np.isfinite(res["e50"][rp, 0])).sum())
    t = res["plateau_t0"]
    rr = ", ".join(f"{g_} {res['ring_plateau'][g_][0] * 100:.2f}" for g_ in res["groups"] if g_ != "all" and np.isfinite(res["ring_plateau"][g_][0]))
    out.append(("plateau", (not bad and nonfit == 0), f"eps >= 0.99 at E >= 3 E50, {nvalid} reliable modules (>= 200 own segments): {nvalid - len(bad)} pass (point estimate; {cons} of the {len(bad)} failing are within 1 sigma Wilson of 0.99); "
                f"lowest {lowest[1]}; {nonfit} without a bracketed E50.  Pooled eps(E >= 3 E50) = {pct(t['k_all'], t['n_all'])}; for onset t0 >= 60 ns {pct(t['k_late'], t['n_late'])}; "
                f"fraction with t0 < 60 ns {pct(t['n_early'], t['n_all'])}; bad-waveform rate t0 < 60 ns {pct(t['bad_early'], t['n_early'])} vs t0 >= 60 ns {pct(t['bad_late'], t['n_late'])}.  Ring-pooled plateau (%): {rr}"
                + (f".  Failing: {', '.join(n for _, _, n in sorted(bad)[:12])}" if bad else "")))
    # A3 E50 map
    e50, med = res["e50"][:, 0], res["e50_median"]
    over = [(e50[i], str(nm[res["elig"][i]])) for i in rp if np.isfinite(e50[i]) and e50[i] > 2 * med]
    unwatched = [x for x in over if x[1] not in WATCH]
    wl = []
    for i, m in enumerate(res["elig"]):
        if str(nm[m]) in WATCH:
            wl.append(f"{nm[m]} {e50[i]:.1f}{'' if res['reliable'][m] else '*'}")
    rf = ", ".join(f"{g_} {res['ring_e50'][g_][0]:.1f}" for g_ in res["groups"] if g_ != "all")
    out.append(("e50", not unwatched, f"no reliable module E50 above 2 x median ({med:.2f} MeV -> {2 * med:.2f}): {len(unwatched)} unwatched, {len(over) - len(unwatched)} watch-listed above; {res['n_unresolved']} reliable fits unresolved (width at grid edge).  "
                f"Watch list (* = ring-pooled noise, 10 inj/point, not part of the test): {', '.join(wl) or 'none'}.  Ring-pooled E50 (MeV): {rf}"
                + (f".  Median {med:.2f} +- {res['e50_median_err']:.2f} (bootstrap); 2 x median {2 * med:.2f} +- {2 * res['e50_median_err']:.2f}.  Above: " + ", ".join(f"{n} {v:.2f} +{res['e50'][list(nm[res['elig']]).index(n), 2]:.2f} -{res['e50'][list(nm[res['elig']]).index(n), 1]:.2f}" for v, n in sorted(unwatched, reverse=True)[:10]) if unwatched else "")))
    # A4 secondary
    if "secd" in res:
        rows = res["secd"]["all"][I100]
        d = {}
        for p in ("match", "main"):
            a, b = rows[f"bias_with_{p}"], rows[f"bias_without_{p}"]
            d[p] = (a[0] - b[0], np.hypot(a[1], b[1]), a[5])
        cand = [(abs(r[I100]["bias_with_match"][0] - r[I100]["bias_without_match"][0]), g_) for g_, r in res["secd"].items() if g_ != "all" and r[I100]["bias_with_match"][5] >= 30]
        worst = max(cand, default=(np.nan, ""))
        out.append(("secondary", bool(abs(d["match"][0]) < 0.01 and (not cand or worst[0] < 0.01)), f"at 100 MeV the 20 % secondary subset changes the bias of the pulse of interest (nearest to t0) by {100 * d['match'][0]:+.2f}+-{100 * d['match'][1]:.2f} % pooled (n = {d['match'][2]}),"
                    f" worst ring {100 * worst[0]:.2f} % ({worst[1]}); largest-pulse (A_main) convention {100 * d['main'][0]:+.2f}+-{100 * d['main'][1]:.2f} %"))
    else:
        out.append(("secondary", None, "secondary variant not run"))
    # A5 chi2/dof
    ok_rows = [r for r in res["chi2t0"] if r[1] >= 50 and np.isfinite(r[3])]
    badb = [r for r in ok_rows if abs(r[3] - 1.0) > 0.3]
    lo_, hi_ = (min(r[3] for r in ok_rows), max(r[3] for r in ok_rows)) if ok_rows else (np.nan, np.nan)
    out.append(("chi2", not badb, f"median chi2/dof within 1.0 +- 0.3 in all A bins (n >= 50): {len(ok_rows) - len(badb)}/{len(ok_rows)}; range {lo_:.2f}-{hi_:.2f}"
                + (f"; outside at A = {', '.join(f'{r[2]:.0f} ({r[3]:.2f})' for r in badb)}" if badb else "")))
    return out


def headline(rt, R, res):
    """Printable per-run-type headline numbers."""
    rg = [g_ for g_ in res["groups"] if g_ != "all"]
    L = [f"== {rt}: {R['inj_E'].size} injections, {res['elig'].size} modules ({res['rel'].size} own noise), rings " + ", ".join(f"{g_}={int((res['ring'][res['elig']] == RING_NAMES.index(g_)).sum())}" for g_ in rg)]
    for i in (I30, I100, I1000):
        med, err, hw, hwe, mean, n = res["bias"]["all"][i]
        k, nn, p, lo, hi = (res["eff"]["all"][j][i] for j in range(5))
        L.append(f"   E = {res['E'][i]:>6.1f} MeV pooled: bias {100 * med:+.3f}+-{100 * err:.3f} %, sigma_E/E {100 * hw:.3f} %, eff {100 * p:.2f} %, n_sel {n}; per ring bias % " + ", ".join(f"{g_} {100 * res['bias'][g_][i][0]:+.2f}" for g_ in rg))
    L.append(f"   E50 (reliable) median {res['e50_median']:.2f} MeV, range {res['e50_range'][0]:.2f}-{res['e50_range'][1]:.2f}; ring-pooled E50: " + ", ".join(f"{g_} {res['ring_e50'][g_][0]:.2f}" for g_ in rg))
    for name, ok, txt in acceptance(rt, R, res):
        L.append(f"   [{disp(ok)}] {name}: {txt}")
    return L


# ------------------------------------------------------------------------------------------------------------ TSV
class TSV:
    def __init__(self):
        self.rows = []

    def add(self, table, rt, key, quantity, value, err=np.nan, n=0):
        self.rows.append((table, rt, key, quantity, value, err, int(n)))

    def write(self, path):
        def f(v):
            return "nan" if v is None or (isinstance(v, (float, np.floating)) and not np.isfinite(v)) else (f"{v:.6g}" if isinstance(v, (float, np.floating)) else str(v))
        with open(path, "w") as fh:
            fh.write("table\trun_type\tkey\tquantity\tvalue\tvalue_err\tn\n")
            for r in self.rows:
                fh.write("\t".join(f(v) for v in r) + "\n")


NOISE_SRC = {0: "own", 1: "ring-pool", 2: "all-ring-pool"}
BASE_SRC = {0: "own-segments(>=200)", 1: "own-segments(3-199)", 2: "records", 3: "ring-median", 4: "b_ref"}


def tsv_rt(T, rt, R, res, tet_d, tet_t):
    """Rows of one run type.  Per-module bias / eps rows only for the modules with >= 200 own noise segments ('reliable'); ring-pooled modules (10 injections per point) enter the ring rows and the
    e50_module table (flag reliable = 0, noise_source)."""
    E, nm = res["E"], R["names"]
    for g_ in res["groups"]:
        for i, e in enumerate(E):
            med, err, hw, hwe, mean, n = res["bias"][g_][i]
            key = f"{g_}|E={e:g}"
            T.add("bias_ring", rt, key, "bias_median", med, err, n)
            T.add("bias_ring", rt, key, "bias_mean", mean, hw / np.sqrt(max(n, 1)), n)
            T.add("bias_ring", rt, key, "sigma_over_E", hw, hwe, n)
            k, nn, p, lo, hi = (res["eff"][g_][j][i] for j in range(5))
            T.add("eff_ring", rt, key, "eps", p, 0.5 * (lo + hi), nn)
            T.add("eff_ring", rt, key, "eps_wilson_lo", p - lo, np.nan, nn)
            T.add("eff_ring", rt, key, "eps_wilson_hi", p + hi, np.nan, nn)
        f_ = res["ring_e50"][g_]
        T.add("e50_ring", rt, g_, "E50_MeV", f_[0], 0.5 * (f_[1] + f_[2]), int(res["eff"][g_][1][0]))
        T.add("e50_ring", rt, g_, "plateau_pmax", f_[4])
        T.add("e50_ring", rt, g_, "E50_unresolved", f_[5])
        pl = res["ring_plateau"][g_]
        T.add("e50_ring", rt, g_, "eps_ge_3E50", pl[0], 0.5 * (pl[1] + pl[2]), pl[3])
    for m in res["rel"]:
        for i, e in enumerate(E):
            med, err, hw, hwe, mean, n = res["mod_bias"][int(m)][i]
            key = f"{nm[m]}|E={e:g}"
            T.add("bias_module", rt, key, "bias_median", med, err, n)
            T.add("bias_module", rt, key, "sigma_over_E", hw, hwe, n)
            p, lo, hi = wilson(res["cnt_sel"][m, i], res["cnt_inj"][m, i])
            T.add("eff_module", rt, key, "eps", float(p), 0.5 * float(lo + hi), res["cnt_inj"][m, i])
            T.add("eff_module", rt, key, "eps_wilson_lo", float(p - lo), np.nan, res["cnt_inj"][m, i])
            T.add("eff_module", rt, key, "eps_wilson_hi", float(p + hi), np.nan, res["cnt_inj"][m, i])
    gm, sg = R["gmod"], R["sig_ref"]
    plat = {p[0]: p for p in res["plateau"]}
    for i, m in enumerate(res["elig"]):
        key = str(nm[m])
        e50 = res["e50"][i]
        nper = int(res["cnt_inj"][m, 0])
        T.add("e50_module", rt, key, "noise_source", NOISE_SRC[int(R["noise_code"][m])], np.nan, int(R["nseg"][m]))
        T.add("e50_module", rt, key, "baseline_source", BASE_SRC[int(R["base_code"][m])])
        T.add("e50_module", rt, key, "reliable", int(res["reliable"][m]), np.nan, nper)
        T.add("e50_module", rt, key, "E50_MeV", e50[0], 0.5 * (e50[1] + e50[2]), nper)
        T.add("e50_module", rt, key, "E50_width_lnE", e50[3])
        T.add("e50_module", rt, key, "E50_unresolved", e50[5])
        T.add("e50_module", rt, key, "plateau_pmax_fit", e50[4])
        T.add("e50_module", rt, key, "E50_interp_MeV", res["e50_interp"][i])
        T.add("e50_module", rt, key, "gain_MeV_per_ADC", float(gm[m]))
        T.add("e50_module", rt, key, "ring", RING_NAMES[res["ring"][m]] if res["ring"][m] >= 0 else "none")
        T.add("e50_module", rt, key, "tet_eff_adc_data_S5", tet_d[m])
        T.add("e50_module", rt, key, "tet_eff_adc_toy", tet_t[m])
        T.add("e50_module", rt, key, "tet_eff_MeV_data_S5", tet_d[m] * float(gm[m]) if np.isfinite(tet_d[m]) else np.nan)
        T.add("e50_module", rt, key, "e50_over_reliable_median", e50[0] / res["e50_median"])
        if int(m) in plat:
            pm = plat[int(m)]
            T.add("plateau_module", rt, key, "eps_ge_3E50", pm[1], 0.5 * (pm[2] + pm[3]) if np.isfinite(pm[2]) else np.nan, pm[4])
        T.add("sigma_ped", rt, key, "sigma_ped_MeV", float(sg[m] * gm[m]), np.nan, 0)
    T.add("e50_summary", rt, "reliable", "E50_median_MeV", res["e50_median"], np.nan, res["rel"].size)
    T.add("e50_summary", rt, "reliable", "E50_min_MeV", res["e50_range"][0])
    T.add("e50_summary", rt, "reliable", "E50_max_MeV", res["e50_range"][1])
    for r in range(len(RING_NAMES)):
        s = res["ring"][res["elig"]] == r
        if s.any():
            sr = s & res["reliable"][res["elig"]]
            if sr.any():
                T.add("e50_summary", rt, RING_NAMES[r], "E50_median_reliable_MeV", float(np.nanmedian(res["e50"][sr, 0])), np.nan, int(sr.sum()))
            sp = (sg * gm)[res["elig"][s]]
            T.add("sigma_ped", rt, RING_NAMES[r], "sigma_ped_MeV_median", float(np.median(sp)), np.nan, int(s.sum()))
            T.add("sigma_ped", rt, RING_NAMES[r], "sigma_ped_cluster9_quadrature_MeV_median", float(3 * np.median(sp)), np.nan, int(s.sum()))
    for b, n, am, c, ce, tmed, tsg, tse in res["chi2t0"]:
        key = f"A={ABINS[b]:.1f}-{ABINS[b + 1]:.1f}"
        T.add("chi2_t0", rt, key, "A_median", am, np.nan, n)
        T.add("chi2_t0", rt, key, "chi2_dof_median", c, ce, n)
        T.add("chi2_t0", rt, key, "t0_offset_ns", tmed, np.nan, n)
        T.add("chi2_t0", rt, key, "t0_sigma_ns", tsg, tse, n)
    t = res["plateau_t0"]
    for q, (k, n) in (("eps_all", (t["k_all"], t["n_all"])), ("eps_t0_ge_60", (t["k_late"], t["n_late"])), ("frac_t0_lt_60", (t["n_early"], t["n_all"])), ("bad_rate_t0_lt_60", (t["bad_early"], t["n_early"])),
                      ("bad_rate_t0_ge_60", (t["bad_late"], t["n_late"]))):
        p, lo, hi = wilson(k, n)
        T.add("plateau_diag", rt, "E>=3E50,reliable", q, float(p), 0.5 * float(lo + hi), n)
    if "secd" in res:
        for g_, rows in res["secd"].items():
            for i, e in enumerate(E):
                r = rows[i]
                key = f"{g_}|E={e:g}"
                for p in ("match", "main"):
                    for tag in ("with", "without"):
                        b = r[f"bias_{tag}_{p}"]
                        T.add("secondary", rt, key, f"bias_{tag}_{p}", b[0], b[1], b[5])
                        pe, lo, hi = wilson(r[f"k_{tag}_{p}"], r["n"])
                        T.add("secondary", rt, key, f"eps_{tag}_{p}", float(pe), 0.5 * float(lo + hi), r["n"])
                    a, b = r[f"bias_with_{p}"], r[f"bias_without_{p}"]
                    T.add("secondary", rt, key, f"dbias_{p}", a[0] - b[0], float(np.hypot(a[1], b[1])), a[5])
    for name, ok, txt in acceptance(rt, R, res):
        T.add("acceptance", rt, name, disp(ok), 1.0 if ok else 0.0, np.nan, 0)


# ------------------------------------------------------------------------------------------------------------ PDF
RCOL = {"I1": "tab:blue", "I2": "tab:orange", "I3": "tab:green", "M": "tab:red", "O": "tab:purple", "H": "tab:brown", "T": "tab:pink", "all": "k"}


def text_page(pdf, title, lines, fs=7.6):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.03, 0.97, title, fontsize=12, weight="bold", va="top")
    fig.text(0.03, 0.935, "\n".join(lines), fontsize=fs, family="monospace", va="top")
    pdf.savefig(fig)
    plt.close(fig)


def grid(rts, title, sharey=False):
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5), sharex=True, sharey=sharey)
    fig.suptitle(title, fontsize=11)
    return fig, axs.ravel()


def page_bias(pdf, A, key, ylabel, ylim, hlines=(), logy=False, title=""):
    fig, axs = grid(RTS, title)
    for ax, rt in zip(axs, RTS):
        R, res = A[rt]
        for gname in res["groups"]:
            v = np.array([res["bias"][gname][i][0 if key == "bias" else 2] for i in range(NE)]) * 100
            e = np.array([res["bias"][gname][i][1 if key == "bias" else 3] for i in range(NE)]) * 100
            ax.errorbar(res["E"], v, e, color=RCOL[gname], marker="o", ms=3, lw=1.2 if gname != "all" else 1.8, label=f"{gname} (n_mod {int((res['ring'][res['elig']] == RING_NAMES.index(gname)).sum()) if gname != 'all' else res['elig'].size})")
        for h in hlines:
            ax.axhline(h, color="gray", ls="--", lw=0.7)
        ax.set_xscale("log")
        if logy:
            ax.set_yscale("log")
        ax.set_ylim(*ylim)
        ax.set_title(RT_LABEL[rt])
        ax.grid(alpha=0.3)
        ax.legend(ncol=2)
    for ax in axs[2:]:
        ax.set_xlabel("E_true (MeV)")
    for ax in axs[::2]:
        ax.set_ylabel(ylabel)
    pdf.savefig(fig)
    plt.close(fig)


def page_eff(pdf, A):
    fig, axs = grid(RTS, "Efficiency eps_m(E): read-out & fit & A_main >= 10 ADC & chi2/E cut (grey: modules; colour: ring pools, Wilson 68 %)")
    for ax, rt in zip(axs, RTS):
        R, res = A[rt]
        for m in res["rel"]:
            ax.plot(res["E"], res["cnt_sel"][m] / res["cnt_inj"][m], color="0.8", lw=0.5)
        for gname in res["groups"]:
            k, n, p, lo, hi = res["eff"][gname]
            ax.errorbar(res["E"], p, [lo, hi], color=RCOL[gname], marker="o", ms=2.5, lw=1.0, label=gname)
        ax.axvline(res["e50_median"], color="k", ls=":", lw=0.8)
        ax.axhline(0.99, color="gray", ls="--", lw=0.6)
        ax.set_xscale("log")
        ax.set_title(f"{RT_LABEL[rt]}   median E50 {res['e50_median']:.1f} MeV")
        ax.grid(alpha=0.3)
        ax.legend(ncol=2)
    for ax in axs[2:]:
        ax.set_xlabel("E_true (MeV)")
    for ax in axs[::2]:
        ax.set_ylabel("eps")
    pdf.savefig(fig)
    plt.close(fig)


def page_e50map(pdf, A, TD):
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5))
    fig.suptitle("E50 map (logistic fit; PbWO4 large dots: >= 200 own noise segments, small squares: ring-pooled noise (10 inj/point); watch list circled)", fontsize=11)
    for ax, rt in zip(axs.ravel(), RTS):
        R, res = A[rt]
        e = res["elig"]
        v = res["e50"][:, 0]
        vr = v[res["relpos"]]
        vmin, vmax = np.nanpercentile(vr, 2), np.nanpercentile(vr, 98)
        rl = res["reliable"][e]
        ax.scatter(R["xm"][e][~rl], R["ym"][e][~rl], c=v[~rl], s=6, cmap="viridis", vmin=vmin, vmax=vmax, marker="s")
        sc_ = ax.scatter(R["xm"][e][rl], R["ym"][e][rl], c=v[rl], s=26, cmap="viridis", vmin=vmin, vmax=vmax)
        for i, m in enumerate(e):
            if str(R["names"][m]) in WATCH:
                ax.scatter([R["xm"][m]], [R["ym"][m]], s=90, facecolors="none", edgecolors="r")
                ax.annotate(str(R["names"][m]), (R["xm"][m], R["ym"][m]), fontsize=7, color="r")
        ax.set_aspect("equal")
        ax.set_title(f"{RT_LABEL[rt]}  reliable median {res['e50_median']:.2f} MeV, range {res['e50_range'][0]:.1f}-{res['e50_range'][1]:.1f}")
        plt.colorbar(sc_, ax=ax, label="E50 (MeV)")
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
    pdf.savefig(fig)
    plt.close(fig)


def page_e50stat(pdf, A, TD):
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5))
    fig.suptitle("E50 vs effective TET: ADC form TET + (PM - P30) from the S5 pedestals (data rows, A_main <~ 25) converted to MeV with g_m", fontsize=10)
    ax = axs[0, 0]
    for rt in RTS:
        R, res = A[rt]
        ax.hist(res["e50"][res["relpos"], 0] / res["e50_median"], bins=np.linspace(0.5, 2.5, 41), histtype="step", label=RT_LABEL[rt])
    ax.axvline(2.0, color="r", ls="--")
    ax.set_xlabel("E50 / run-type median")
    ax.set_ylabel("modules")
    ax.legend()
    ax = axs[0, 1]
    for rt in RTS:
        R, res = A[rt]
        e = res["rel"]
        ax.scatter(R["gmod"][e], res["e50"][res["relpos"], 0], s=8, label=RT_LABEL[rt])
    ax.set_xlabel("g_m = factor x I_m (MeV per ADC of peak amplitude)")
    ax.set_ylabel("E50 (MeV)")
    ax.legend()
    ax = axs[1, 0]
    for rt in RTS:
        R, res = A[rt]
        e = res["rel"]
        td = TD[rt][0][e]
        ax.scatter(td * R["gmod"][e], res["e50"][res["relpos"], 0], s=8, label=RT_LABEL[rt])
    lim = [0, ax.get_xlim()[1]]
    ax.plot(lim, lim, "k--", lw=0.7)
    ax.set_xlabel("[TET + (PM - P30)]_data x g_m (MeV)")
    ax.set_ylabel("E50 (MeV)")
    ax.legend()
    ax = axs[1, 1]
    for rt in RTS:
        R, res = A[rt]
        e = res["rel"]
        ax.hist(TD[rt][0][e][np.isfinite(TD[rt][0][e])], bins=np.linspace(6, 16, 41), histtype="step", label=f"{RT_LABEL[rt]} data")
        ax.hist(TD[rt][1][e][np.isfinite(TD[rt][1][e])], bins=np.linspace(6, 16, 41), histtype="step", ls=":", color=ax.lines[-1].get_color() if ax.lines else None)
    ax.set_xlabel("effective TET (ADC): solid data (S5 PM - P30), dotted toy")
    ax.set_ylabel("modules")
    ax.legend()
    pdf.savefig(fig)
    plt.close(fig)


def page_sec(pdf, A):
    fig, axs = grid(RTS, "Secondary pulse (20 % of injections, paired): bias of the pulse nearest to t0, pooled; with (red) vs without (blue)")
    for ax, rt in zip(axs, RTS):
        R, res = A[rt]
        if "secd" not in res:
            continue
        rows = res["secd"]["all"]
        for tag, c in (("without", "tab:blue"), ("with", "tab:red")):
            v = np.array([r[f"bias_{tag}_match"][0] for r in rows]) * 100
            e = np.array([r[f"bias_{tag}_match"][1] for r in rows]) * 100
            ax.errorbar(res["E"] * (1.02 if tag == "with" else 1.0), v, e, color=c, marker="o", ms=3, label=tag)
        ax.axhline(0, color="gray", lw=0.6)
        ax.set_xscale("log")
        ax.set_ylim(-15, 25)
        ax.set_title(RT_LABEL[rt])
        ax.grid(alpha=0.3)
        ax.legend()
    for ax in axs[2:]:
        ax.set_xlabel("E_true (MeV)")
    for ax in axs[::2]:
        ax.set_ylabel("bias (%)")
    pdf.savefig(fig)
    plt.close(fig)
    fig, axs = grid(RTS, "Secondary pulse: efficiency of the pulse of interest (matched within 10 ns, A >= 10, chi2/E cut), with vs without (paired subset, Wilson 68 %)")
    for ax, rt in zip(axs, RTS):
        R, res = A[rt]
        if "secd" not in res:
            continue
        rows = res["secd"]["all"]
        for tag, c in (("without", "tab:blue"), ("with", "tab:red")):
            k = np.array([r[f"k_{tag}_match"] for r in rows])
            n = np.array([r["n"] for r in rows])
            p, lo, hi = wilson(k, n)
            ax.errorbar(res["E"] * (1.02 if tag == "with" else 1.0), p, [lo, hi], color=c, marker="o", ms=3, label=tag)
        ax.set_xscale("log")
        ax.set_title(RT_LABEL[rt])
        ax.grid(alpha=0.3)
        ax.legend()
    for ax in axs[2:]:
        ax.set_xlabel("E_true (MeV)")
    for ax in axs[::2]:
        ax.set_ylabel("eps")
    pdf.savefig(fig)
    plt.close(fig)


def page_chi2t0(pdf, A):
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5))
    fig.suptitle("Add-on: fit chi2/dof median and onset resolution vs injected amplitude A (read-out & fit found a pulse & A_main >= 10, before the chi2/E cut)", fontsize=10)
    for rt in RTS:
        R, res = A[rt]
        rows = [r for r in res["chi2t0"] if r[1] >= 50 and np.isfinite(r[3])]
        a = np.array([r[2] for r in rows])
        ln = axs[0, 0].errorbar(a, [r[3] for r in rows], [r[4] for r in rows], marker="o", ms=3, label=RT_LABEL[rt] + " injections")
        dd = lc.load_cache("data", rt)
        cl = dd["clean"]
        xs, ys = [], []
        for lo, hi in zip(ABINS[:-1], ABINS[1:]):
            mm = cl & (dd["amain"] >= lo) & (dd["amain"] < hi)
            if mm.sum() >= 50:
                xs.append(np.sqrt(lo * hi))
                ys.append(np.median(dd["chi2"][mm]))
        axs[0, 0].plot(xs, ys, ls="--", color=ln[0].get_color(), label=RT_LABEL[rt] + " data (clean rows)")
        axs[0, 1].errorbar(a, [r[6] for r in rows], [r[7] for r in rows], marker="o", ms=3, label=RT_LABEL[rt])
        axs[1, 0].plot(a, [r[5] for r in rows], marker="o", ms=3, label=RT_LABEL[rt])
        axs[1, 1].plot(a, [r[1] for r in rows], marker="o", ms=3, label=RT_LABEL[rt])
    axs[0, 0].axhspan(0.7, 1.3, color="g", alpha=0.15)
    axs[0, 0].set_ylabel("median chi2/dof")
    axs[0, 1].set_ylabel("sigma(t_fit - t0_true) (ns), half 16-84 %")
    axs[0, 1].set_yscale("log")
    axs[1, 0].set_ylabel("median t_fit - t0_true (ns)")
    axs[1, 1].set_ylabel("injections in bin")
    axs[1, 1].set_yscale("log")
    for ax in axs.ravel():
        ax.set_xscale("log")
        ax.set_xlabel("A (ADC, unit-peak amplitude)")
        ax.grid(alpha=0.3)
        ax.legend()
    pdf.savefig(fig)
    plt.close(fig)


def page_sigped(pdf, A):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.8))
    fig.suptitle("Sigma sigma_ped per module in MeV = sig_ref_m x I_m x factor_m (one-sample pedestal rms x module gain)", fontsize=10)
    for rt in RTS:
        R, res = A[rt]
        e = res["elig"]
        sp = (R["sig_ref"] * R["gmod"])[e]
        r = np.hypot(R["xm"][e], R["ym"][e])
        axs[0].scatter(r, sp, s=8, label=RT_LABEL[rt])
        axs[1].hist(sp, bins=np.linspace(0, 3, 40), histtype="step", label=RT_LABEL[rt])
    axs[0].set_xlabel("module radius (mm)")
    axs[0].set_ylabel("sigma_ped (MeV)")
    axs[1].set_xlabel("sigma_ped (MeV)")
    axs[1].set_ylabel("modules")
    for ax in axs:
        ax.legend()
        ax.grid(alpha=0.3)
    pdf.savefig(fig)
    plt.close(fig)


def table_lines(rt, R, res):
    L = [f"{RT_LABEL[rt]}: pooled per ring, bias (median %) / sigma_E/E (%) / eps (%) at the grid energies (n_sel in brackets for bias)", ""]
    hdr = f"{'E (MeV)':>8}" + "".join(f"{g:>26}" for g in res["groups"])
    L.append(hdr)
    for i, e in enumerate(res["E"]):
        row = f"{e:>8.1f}"
        for g in res["groups"]:
            med, err, hw, hwe, mean, n = res["bias"][g][i]
            ef = res["eff"][g][2][i]
            row += f"  {100 * med:+6.2f}/{100 * hw:5.2f}/{100 * ef:5.1f}({n:>5})" if np.isfinite(med) else f"  {'-':>10}/{'-':>5}/{100 * ef:5.1f}({n:>5})"
        L.append(row)
    return L


# ------------------------------------------------------------------------------------------------------------ assemble
def assemble():
    A, TD = {}, {}
    T = TSV()
    for rt in RTS:
        z = np.load(cache_path(rt))
        R = {k: z[k] for k in z.files}
        res = analyse(R)
        A[rt] = (R, res)
        TD[rt] = (tet_eff_data(rt, R["names"].size)[0], tet_eff_toy(R, res))
        tsv_rt(T, rt, R, res, TD[rt][0], TD[rt][1])
        log("\n".join(headline(rt, R, res)))
    out = HERE / f"L3_injection_closure_{STAMP}"
    acc = {rt: acceptance(rt, *A[rt]) for rt in RTS}
    names = [a[0] for a in acc[RTS[0]]]
    with PdfPages(str(out) + ".pdf") as pdf:
        L = ["Acceptance (plan L3): ALL PbWO4 modules simulated (own noise if >= 200 segments, else ring-pooled noise), 22 energies 5-1000 MeV, production chain, standing chi2/E cut (chi2/dof > 4 & E < 100 MeV rejected).",
             "Plateau and E50 tests use the 'reliable' modules (>= 200 own noise segments); bias tests use every ring.  Exotic flags f1-f4 are NOT applied to injections (real-waveform flags).  Percentages: Wilson 68 % (-lo +hi).",
             "", f"{'criterion':<12}" + "".join(f"{RT_LABEL[rt]:>18}" for rt in RTS)]
        for j, nme in enumerate(names):
            L.append(f"{nme:<12}" + "".join(f"{disp(acc[rt][j][1]):>18}" for rt in RTS))
        L.append("")
        for rt in RTS:
            R, res = A[rt]
            rg = [g_ for g_ in res["groups"] if g_ != "all"]
            L.append(f"--- {RT_LABEL[rt]} ({res['elig'].size} modules simulated, {res['rel'].size} with own noise; rings: " + ", ".join(f"{g_} {int((res['ring'][res['elig']] == RING_NAMES.index(g_)).sum())}" for g_ in rg) + ")")
            for i in (I30, I100, I1000):
                med, err, hw, hwe, mean, n = res["bias"]["all"][i]
                ef, lo, hi = res["eff"]["all"][2][i], res["eff"]["all"][3][i], res["eff"]["all"][4][i]
                L.append(f"    pooled E = {res['E'][i]:>6.1f} MeV: bias {100 * med:+.3f} +- {100 * err:.3f} %, sigma_E/E {100 * hw:.3f} +- {100 * hwe:.3f} %, eps {100 * ef:.2f} (-{100 * lo:.2f} +{100 * hi:.2f}) %")
            L.append(f"    {'ring':<5}{'n_mod':>6}{'bias30 %':>10}{'bias100 %':>11}{'bias1000 %':>11}{'max|bias| E>=100 %':>20}{'E50_ring MeV':>14}{'eps(E>=3E50) %':>30}")
            for g_ in rg:
                bb = [res["bias"][g_][i] for i in (I30, I100, I1000)]
                mx = max((abs(res["bias"][g_][i][0]) for i in range(NE) if res["E"][i] >= 100 and np.isfinite(res["bias"][g_][i][0])), default=np.nan)
                pl = res["ring_plateau"][g_]
                L.append(f"    {g_:<5}{int((res['ring'][res['elig']] == RING_NAMES.index(g_)).sum()):>6}" + "".join(f"{100 * b_[0]:>+10.2f}" for b_ in bb) + f"{100 * mx:>20.2f}{res['ring_e50'][g_][0]:>14.2f}"
                         + f"{100 * pl[0]:>14.2f} (-{100 * pl[1]:.2f} +{100 * pl[2]:.2f})")
            L.append(f"    E50 (reliable) median {res['e50_median']:.2f} MeV, range {res['e50_range'][0]:.2f}-{res['e50_range'][1]:.2f}; effective TET (ADC, S5 data proxy) median "
                     f"{np.nanmedian(TD[rt][0][res['rel']]):.2f}, toy {np.nanmedian(TD[rt][1][res['rel']]):.2f}")
            for nme, ok, txt in acc[rt]:
                w = textwrap.wrap(txt, 175)
                L += [f"    [{disp(ok)}] {nme}: " + w[0]] + [f"        {x}" for x in w[1:]]
            L.append("")
        text_page(pdf, "L3 injection closure: verdict (2026-11-21)", L, fs=5.0)
        L = ["Definitions and limits", "",
             "  g_m = pileup_rates.module_gain(run_config(first run of RT_RUNS), rt, names) = factor_m x iint_wa_m (MeV per ADC of unit-peak amplitude); A = E_true / g_m; E_rec = A_main g_m.",
             "  Noise: S2 stitched real pedestal segments (30+30+30+10).  Modules with >= 200 own segments (reliable) use their own; all other PbWO4 modules use the clean segments of their ring (each centred on its own module's median pedestal; all-ring pool if the ring has < 300 usable segments), added to the module's own baseline; 10 injections per point instead of 100 (TSV: noise_source, baseline_source, reliable).",
             "  Energy grid: the 12 log-spaced points 5-1000 MeV plus the anchors 30 and 100 MeV and 8 log-spaced points 6-16 MeV (threshold region): 22 points.",
             "  Selected = read-out (sample > module median pedestal + 10 ADC) & ~bad waveform & A_main >= 10 ADC & ~(chi2/dof > 4 & E_rec < 100 MeV).  eps = selected / injected.  f1-f4 exotic flags not applied (real-waveform flags).",
             "  E50: binomial logistic fit with a free plateau pmax in ln E to the points E <= 100 MeV (E50 = half-plateau energy; profile-likelihood errors); interpolated E50 (eps = 0.5) in the TSV.  Fits with the width at the grid edge are flagged unresolved; flat curves or mu at the grid edge have no E50.",
             "  Effective TET (ADC) = TET + (PM_m - P30_m): PM_m = module-median pipeline pedestal (proxy of the online pedestal), P30 = pipeline pedestal of the row; from the S5 pedestal definitions on data rows with",
             "     integral < 150 (stratified sample, >= 20 rows per module) and, as toy analogue, from the injections near E50.  CAN: the selection-induced offset between the module median and the per-record pedestal.",
             "     CANNOT: the true online pedestal and its drift (no per-channel HyCal pedestal table in the DB, only GEM), the 4-sample NSAT criterion (S2: not what the data obey), per-channel TET variation.",
             "  Sigma sigma_ped = sig_ref_m x g_m (MeV): median-over-splits one-sample pedestal rms of the rawsum reference x the module gain; a cluster of n members adds in quadrature, n = 9 -> 3 x (TSV).",
             "  Secondary variant: 20 % of injections get one extra template pulse (module data amplitude spectrum, dt uniform in [-40, 60] ns); the same noise record with and without; pulse of interest = fitted pulse nearest to t0 within 10 ns.",
             "  Cannot conclude: shape scatter of real pulses (S7a 4.5-5 %), pile-up beyond one secondary, long-range noise correlation (stitched segments), per-module E50/plateau of ring-pooled modules (10 injections per point, ring-level only).",
             "  chi2/dof: ideal template pulses give a median far below 1 at large A (fit variance model includes amplitude-dependent shape-scatter terms that ideal pulses lack); real data medians are shown dashed on the add-on page.",
             "  eps below 1 at high E: pileup_rates.bad_waveform (any sample == 0 or < median(first 30 samples) - 20 ADC) rejects pulses with an early onset: a pulse with t0 < 60 ns raises the median of the first 30 samples, so the later baseline looks like an undershoot (bad rate 43-50 % for t0 < 60 ns, 0.00 % otherwise).",
             "  The toy draws t0 from the data onset pool, including early onsets, at every energy; the early-t0 share (about 8 % at Ta, under 1 % at H2) drives the Ta plateau FAIL.  It is not a template undershoot.",
             "  Bias errors 1.2533 sigma/sqrt(n); the 100 injections per module and point (reliable modules) give per-module sigma/E to ~7 % and bias to ~0.1 sigma/E."]
        text_page(pdf, "L3 definitions, proxies and limits", L, fs=7.6)
        page_bias(pdf, A, "bias", "bias (E_rec - E_true)/E_true (%)", (-6, 6), (-3, -1, 0, 1, 3), title="Bias vs E_true per ring (median, selected injections); dashed 0, +-1, +-3 %")
        page_bias(pdf, A, "bias", "bias (%)", (-1.5, 1.5), (-1, 0, 1), title="Bias vs E_true, zoom +-1.5 %")
        page_bias(pdf, A, "sigma", "sigma_E / E_true (%)", (0.03, 80), (), logy=True, title="Resolution sigma_E/E_true vs E_true per ring (half 16-84 % width, selected injections)")
        page_eff(pdf, A)
        page_e50map(pdf, A, TD)
        page_e50stat(pdf, A, TD)
        page_sec(pdf, A)
        page_chi2t0(pdf, A)
        page_sigped(pdf, A)
        for rt in RTS:
            text_page(pdf, f"L3 pooled per-ring table, {RT_LABEL[rt]}", table_lines(rt, *A[rt]), fs=6.5)
    T.write(str(out) + ".tsv")
    log(f"[L3] wrote {out}.pdf ({os.path.getsize(str(out) + '.pdf') / 1e3:.0f} kB) and .tsv ({os.path.getsize(str(out) + '.tsv') / 1e6:.2f} MB, {len(T.rows)} rows)")


# ------------------------------------------------------------------------------------------------------------ self tests
def selftest(jobs):
    ok_all = True

    def rep(name, ok, txt):
        nonlocal ok_all
        ok_all &= bool(ok)
        log(f"[selftest] {'PASS' if ok else 'FAIL'} {name}: {txt}")

    import linearity_s4s7_common as sc
    G = {rt: setup_rt(rt) for rt in RTS}
    # gain_roundtrip
    worst = 0.0
    for rt in RTS:
        g = G[rt]["g"][G[rt]["elig"]]
        for e in (5.0, 30.0, 100.0, 1000.0):
            A = e / g
            worst = max(worst, float(np.max(np.abs(A * g / e - 1))))
        # the chain's E_rec: the cache arithmetic Erec = A_main * gmod with A_main = A
        P = make_injections(G[rt], 2, np.array([30.0, 1000.0]), False, 0, 2)
        Erec = P["A"].astype(np.float64) * G[rt]["g"][P["mod"].astype(np.int64)]
        worst = max(worst, float(np.max(np.abs(Erec / P["E"] - 1))))
    rep("gain_roundtrip", worst < 1e-9, f"max |E_rec/E - 1| = {worst:.2e} (A_main = A)")
    rel = []
    for rt in RTS:
        f = sc.module_factor(RT_RUNS[rt][0], G[rt]["S"]["names"])
        e = G[rt]["elig"]
        rel.append(float(np.nanmax(np.abs(G[rt]["g"][e] / (f[e] * G[rt]["S"]["im"][e]) - 1))))
    log(f"[selftest] info: module_gain vs factor x load_iint I_m, max rel diff per rt: {', '.join(f'{r:.2e}' for r in rel)}")
    # noise_only
    for rt in RTS:
        R = build_cache(rt, 30, jobs, False, np.array([0.0]), G[rt], seed_off=77, n_pool=5)
        D = derived(R, "b", "main")
        k, n = int(D["sel"].sum()), D["sel"].size
        p, lo, hi = wilson(k, n)
        rep(f"noise_only[{rt}]", p < 0.02, f"eps = {100 * p:.3f} (+{100 * hi:.3f}) % ({k}/{n})")
    # high_energy_bias
    for rt in RTS:
        R = build_cache(rt, 30, jobs, False, np.array([1000.0]), G[rt], seed_off=88, n_pool=5)
        D = derived(R, "b", "main")
        med, err, hw, hwe, mean, n = robust(np.where(D["sel"], (D["Erec"] - D["E"]) / D["E"], np.nan))
        rep(f"high_energy_bias[{rt}]", abs(med) < 0.005, f"bias {100 * med:+.4f} +- {100 * err:.4f} % (mean {100 * mean:+.4f} %), sigma_E/E {100 * hw:.3f} %, n = {n}")
    # cache_size
    sizes = {rt: (cache_path(rt).stat().st_size / 1e6 if cache_path(rt).exists() else np.nan) for rt in RTS}
    rep("cache_size", all(np.isfinite(v) and v < 100 for v in sizes.values()), ", ".join(f"{rt} {v:.1f} MB" for rt, v in sizes.items()))
    log(f"[selftest] {'ALL PASS' if ok_all else 'SOME FAILED'}")
    return ok_all


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rt", choices=RTS)
    ap.add_argument("--n-per-point", type=int, default=100)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--no-secondary", dest="secondary", action="store_false", default=True, help="omit the secondary-pulse variant (default: included, 20 %% of the injections, paired)")
    ap.add_argument("--n-pooled", type=int, default=N_POOL, help="injections per point and module for modules with ring-pooled noise")
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--assemble", action="store_true", help="all four caches -> final PDF / TSV")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    jobs = min(a.jobs, 8)
    t = time.time()
    if a.selftest:
        sys.exit(0 if selftest(jobs) else 1)
    if a.rt:
        R = get_cache(a.rt, a.n_per_point, jobs, a.secondary, a.rebuild, a.n_pooled)
        res = analyse(R)
        log("\n".join(headline(a.rt, R, res)))
    if a.assemble:
        assemble()
    if not (a.rt or a.assemble):
        ap.error("give --rt, --assemble or --selftest")
    log(f"[L3] total wall {time.time() - t:.0f} s")


if __name__ == "__main__":
    main()
