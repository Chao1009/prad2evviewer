#!/usr/bin/env python3
"""linearity_s2_toy_injection.py -- S2 of the raw-peak vs fitted-integral linearity study (2026-11-19): template pulses of KNOWN amplitude injected into real noise,
run through the DAQ read-out criterion and the production chain, to separate raw-peak bias, fit bias and selection bias.

    source setup_env.sh
    python3 waveform_analysis/pileup_analysis/linearity/linearity_s2_toy_injection.py [--n-inj 30000] [--jobs 8] [--rebuild] [--replot]
    -> linearity_S2_20261119.pdf / .tsv next to this script; cache/s2_<rt>.npz (stitched real noise), cache/s2ar_<rt>.npz (Gauss-ACF cross-check arm)

Question: page (a) of integral_vs_rawsum_full_all_20261117.pdf (raw peak / fitted integral A I_m) bends up below integral ~100 (A ~ 10 ADC).  Is it the raw peak (noise max), the fit, the
DAQ zero suppression or the A >= 10 keep?
Inputs (cache/, built by linearity_common.py extract): noise_<rt> (first-30-sample pedestal segments of PbWO4 records), rec_<rt> (all records the DAQ sent in random events), data_<rt> (stratified
kept rows with waveforms; the data curve of the decisive test and the empirical onset distribution tmain), rt_setup(rt, first run of RT_RUNS[rt]) (bank, matched filter, I_m, sigma_ref, b_ref).
Method:
 1. Noise.  PbWO4 modules with >= 200 pedestal segments.  A 100-sample noise record = 4 real segments of the module stitched (30 + 30 + 30 + 10 samples): piece 1 as recorded (it fixes the pipeline
    pedestal exactly as in data), pieces 2-4 re-centred on their own pipeline pedestal and put on piece 1's level (continuous shift, one rounding of the final record) plus the mean error of an independent
    30-sample piece (sigma sqrt((1+rho1)/(1-rho1)) / sqrt(30) from the measured lag-1 correlation; piece 1's own mean error is removed by -e1).  Segments with any sample > 6 ADC from their median
    (pulse remnants, ~1.5 %) are not drawn.  Checks (page 1): lag-k autocorrelation of the segments, variance of 4-sample sums straddling a boundary vs inside a piece, and the whole chain on Gaussian
    noise instead (same injections; per-module sigma, the measured autocorrelation at lags 0-8, baseline wander) for one run type (--ar1-rt, default 2p24GeV_H2).
 2. Injection.  Per run type n_inj records: module drawn at random, A log-uniform in 5-300 ADC (peak amplitude of the unit-peak bank template), onset t0 drawn from the population-weighted
    empirical distribution of the data tmain (row_weights) plus a uniform +-2 ns jitter, record = round(noise + A shape(t - t0)) (integers like the digitiser; noise segments are already integers, so
    the final rounding adds 1/12 ADC^2 to the already quantised noise: sigma of the stitched noise is ~5 % above the real one, the Gaussian arm is built to the measured sigma)).  A, t0, module known.
 3. DAQ read-out.  Emulated by "a sample > online pedestal + TET (10 ADC)" with the online pedestal = module-median baseline (median of the pipeline pedestals of the module's segments).  Page 1 shows
    that the nominal NSAT = 4 consecutive samples is NOT what the data obey (only 76 % of the real records pass it, 98.5 % pass the single-sample variant with the module constant); the variants tested
    are the online pedestal = module constant / mean of the first 3 / first 4 samples / pipeline pedestal, with N = 1-4 consecutive samples.
 4. Chains per injection: truth (raw peak common.raw_peak, A, A I_m, noise-free sampled peak raw0); read-out flag; production chain (common.production_chain: bad, precut 8 ADC, default fit incl.
    the A/sigma_A >= 5 prune NSIGMA = 5 and MIN_AMP = 5, kept = A_main >= 10); 'relaxed' fit = the same MF with pileup_rates.NSIGMA = 2, MIN_AMP = 1 and common.PRECUT_ADC = -1e9 (no precut) set at run time
    and restored, no A >= 10 cut (only those thresholds are relaxed: RAW_NSIGMA = 5, candidate cut max(3 sigma, 3), PEAK_FRAC, BIC are unchanged).
 5. Results vs true A (log bins; medians with bootstrap errors via linearity_common.binned_median, 16/84 % bands); acceptance (Wilson 68 %); bias table; decisive test in the data plane (median raw / FITTED
    integral per integral stratum, same bins as the data; binning on the fitted value makes the injected-amplitude weighting irrelevant to first order, so the A^-1 / A^-2 / A^-3 reweightings show the
    residual coupling); cumulative decomposition of the bend.
Outputs: PDF (pages: setup + DAQ/noise validation, vs true A, acceptance, data-plane overlay / residual / decomposition, bias table, 40 examples) and TSV (table, run_type, bin, n, value columns with _err).
Seeds fixed; default fit configuration; PbWO4 only; run 24937 excluded (as the caches).
"""
from __future__ import annotations

import os
import sys
import time
import argparse
import textwrap
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import linearity_common as lc                            # noqa: E402  (sets env switches, sys.path)
import numpy as np                                       # noqa: E402
import matplotlib                                        # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages     # noqa: E402

pr = lc.pr_module()
plt.rcdefaults()
plt.rcParams.update({"font.size": 12, "axes.titlesize": 12, "axes.labelsize": 12, "legend.fontsize": 10, "xtick.labelsize": 11, "ytick.labelsize": 11})

STAMP = "20261119"
RTS = lc.RTS
COL = dict(zip(RTS, ["tab:blue", "tab:orange", "tab:green", "tab:red"]))
NS, DT = 100, 4.0
TET = 10.0                                               # DAQ threshold above the online pedestal (daq_config firmware TET)
SEED = 20261119 + 2
N_INJ, A_LO, A_HI, JITTER_NS = 30000, 5.0, 300.0, 2.0
N_DENSE, A_DENSE_HI = 200000, 60.0                       # dense low-amplitude arm (A log-uniform 5-60) for the data-plane tests only
WIN_EDGES = np.array([40.0, 57.0, 82.0, 120.0])           # integral windows of the decomposition table (page (a) style)
MIN_SEG, SEG_CLEAN_ADC, CHUNK, NLAG = 200, 6.0, 1500, 8
PIECES = (30, 30, 30, 10)
RELAX_NSIGMA, RELAX_MIN_AMP = 2.0, 1.0
ABINS = np.geomspace(A_LO, A_HI, 21)                     # plotting bins in true A
TAB_BINS = [(5, 8), (8, 10), (10, 12), (12, 15), (15, 20), (20, 30), (30, 60), (60, 300.001), (10, 15), (15, 30)]
DEDGES = np.concatenate([[10.0, 16.0, 25.0], lc.EDGES])  # fitted-integral bins: data strata (40 ...) plus toy-only bins below 40
FLAT_LO, FLAT_HI = 200.0, 1000.0                         # integral range defining the flat ratio
LOW_HI = 100.0                                           # 'integral < 100' excess region
SLOPES = (1.0, 2.0, 3.0)                                 # injected dN/dA ~ A^-s reweightings (injected: s = 1)
GL = {}                                                  # per-run-type state shared with forked workers


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------------------------------ small statistics
def wilson(k, n, z=1.0):
    """(p, lo err, hi err) Wilson interval (68 % for z = 1) of k of n."""
    n = np.asarray(n, float)
    k = np.asarray(k, float)
    with np.errstate(all="ignore"):
        p = k / n
        den = 1 + z * z / n
        c = (p + z * z / (2 * n)) / den
        h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, np.clip(p - (c - h), 0, None), np.clip((c + h) - p, 0, None)


def wmedian(y, w):
    o = np.argsort(y)
    cw = np.cumsum(w[o])
    return y[o][min(np.searchsorted(cw, 0.5 * cw[-1]), y.size - 1)]


def wbin(x, y, w, edges, min_n=20, nboot=100, seed=1):
    """Per x-bin weighted median of y with bootstrap error (resampling the bin's rows with their weights), n, xmed (weighted median of x), q16, q84.  w = None: unit weights."""
    nb = edges.size - 1
    out = {k: np.full(nb, np.nan) for k in ("xmed", "med", "err", "q16", "q84")}
    out["n"] = np.zeros(nb, np.int64)
    out["neff"] = np.zeros(nb)
    ok = np.isfinite(x) & np.isfinite(y)
    w = np.ones(x.size) if w is None else w
    ib = np.clip(np.searchsorted(edges, x, side="right") - 1, -1, nb)
    rng = np.random.default_rng(seed)
    for b in range(nb):
        s = np.nonzero((ib == b) & ok)[0]
        out["n"][b] = s.size
        if s.size == 0:
            continue
        ws = w[s]
        out["neff"][b] = ws.sum() ** 2 / (ws ** 2).sum()
        if s.size < min_n:
            continue
        ys = y[s]
        out["xmed"][b] = wmedian(x[s], ws)
        out["med"][b] = wmedian(ys, ws)
        bs = np.empty(nboot)
        for i in range(nboot):
            r = rng.integers(0, s.size, s.size)
            bs[i] = wmedian(ys[r], ws[r])
        out["err"][b] = bs.std()
        o = np.argsort(ys)
        cw = np.cumsum(ws[o]) / ws.sum()
        out["q16"][b], out["q84"][b] = ys[o][np.searchsorted(cw, 0.16)], ys[o][min(np.searchsorted(cw, 0.84), s.size - 1)]
    return out


def boot_stat(fn, nrow, nboot=150, seed=3):
    """(value, bootstrap std) of fn(row index array) over resampled rows."""
    v = fn(np.arange(nrow))
    rng = np.random.default_rng(seed)
    bs = np.array([fn(rng.integers(0, nrow, nrow)) for _ in range(nboot)])
    return v, (np.nanstd(bs) if np.isfinite(bs).sum() > 10 else np.nan)


def wmean(v, e):
    """inverse-variance mean and its error of the finite entries."""
    v, e = np.asarray(v, float), np.asarray(e, float)
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
    if not ok.any():
        return np.nan, np.nan
    w = 1.0 / e[ok] ** 2
    return float((w * v[ok]).sum() / w.sum()), float(1.0 / np.sqrt(w.sum()))


# ------------------------------------------------------------------------------------------------------------ noise bank
def noise_bank(rt, S):
    """Pedestal-segment bank of one run type: segments sorted by module with their clean subset indexed per module; per-module baseline modmed (median pipeline pedestal), noise sigma, baseline wander."""
    nz = lc.load_cache("noise", rt)
    x = nz["x"].astype(np.float64)
    mi = nz["midx"].astype(np.int64)
    ped = pr.pedestal(nz["x"]).astype(np.float64)
    med = np.median(x, axis=1)
    clean = np.abs(x - med[:, None]).max(axis=1) <= SEG_CLEAN_ADC
    res = x - ped[:, None]
    nmod = S["names"].size
    cnt_all = np.bincount(mi, minlength=nmod)
    c = np.nonzero(clean)[0]
    c = c[np.argsort(mi[c], kind="stable")]
    cnt = np.bincount(mi[c], minlength=nmod)
    start = np.concatenate([[0], np.cumsum(cnt)[:-1]])
    r = res[clean]
    acf = np.array([np.mean(r[:, k:] * r[:, :-k]) if k else np.mean(r * r) for k in range(NLAG + 1)])
    acf = acf / acf[0]
    rho = float(acf[1])
    modmed = np.full(nmod, np.nan)
    sig = np.full(nmod, np.nan)
    psd = np.full(nmod, np.nan)
    for m in np.nonzero(cnt_all >= MIN_SEG)[0]:
        s = mi == m
        modmed[m] = np.median(ped[s])
        sc = s & clean
        sig[m] = res[sc].std()
        psd[m] = ped[sc].std()
    elig = np.nonzero((cnt_all >= MIN_SEG) & S["pwo4"] & (cnt >= MIN_SEG // 2))[0]
    cov = np.zeros((NS, NS))
    for k in range(NLAG + 1):
        cov += acf[k] * (np.eye(NS, k=k) + (np.eye(NS, k=-k) if k else 0))
    ev, evec = np.linalg.eigh(cov)
    cov = (evec * np.clip(ev, 1e-3, None)) @ evec.T       # positive definite
    chol = np.linalg.cholesky(cov / np.mean(np.diag(cov)))
    ef = np.sqrt(cov[:30, :30].sum() / 30)               # std of a 30-sample segment mean relative to sigma / sqrt(30)
    smean = sig * ef / np.sqrt(30)
    wander = np.sqrt(np.clip(psd ** 2 - smean ** 2, 0, None))
    return dict(x=x, ped=ped, mi=mi, clean=clean, order=c, start=start, cnt=cnt, cnt_all=cnt_all, modmed=modmed, sig=sig, psd=psd, rho=rho, acf=acf, chol=chol, elig=elig, ef=ef, smean=smean, wander=wander,
                frac_clean=float(clean.mean()), nseg=int(x.shape[0]))


def stitch_noise(nb, m, rng):
    """[n, 100] integer-valued stitched noise records (and the level of piece 1) of modules m."""
    n = m.size
    idx = []
    for _ in PIECES:
        u = rng.random(n)
        idx.append(nb["order"][nb["start"][m] + np.minimum((u * nb["cnt"][m]).astype(np.int64), nb["cnt"][m] - 1)])
    x, ped = nb["x"], nb["ped"]
    e = rng.standard_normal((len(PIECES), n)) * nb["smean"][m][None, :]
    out = np.empty((n, NS))
    p0 = 0
    for k, (L, i) in enumerate(zip(PIECES, idx)):
        if k == 0:
            out[:, :L] = x[i, :L]
        else:
            sh = ped[idx[0]] - e[0] + e[k] - ped[i]
            out[:, p0:p0 + L] = x[i, :L] + sh[:, None]
        p0 += L
    return out


def ar1_noise(nb, m, rng):
    """[n, 100] Gaussian noise records (continuous) with the measured autocorrelation (lags 0-NLAG, Cholesky of the Toeplitz covariance), per-module sigma (digitiser quantisation taken out), module baseline
    modmed + wander."""
    n = m.size
    sg = np.sqrt(np.clip(nb["sig"][m] ** 2 - 1.0 / 12.0, 1e-4, None))
    e = rng.standard_normal((n, NS)) @ nb["chol"].T
    return nb["modmed"][m][:, None] + rng.standard_normal(n)[:, None] * nb["wander"][m][:, None] + sg[:, None] * e


# ------------------------------------------------------------------------------------------------------------ injections
def make_injections(rt, S, nb, n, ahi=A_HI, seed_off=0):
    rng = np.random.default_rng(SEED + 1000 * RTS.index(rt) + seed_off)
    d = lc.load_cache("data", rt)
    w = lc.row_weights(rt, d)
    ok = np.isfinite(d["tmain"])
    p = w[ok] / w[ok].sum()
    mod = rng.choice(nb["elig"], n)
    A = np.exp(rng.uniform(np.log(A_LO), np.log(ahi), n))
    t0 = rng.choice(d["tmain"][ok].astype(np.float64), n, p=p) + rng.uniform(-JITTER_NS, JITTER_NS, n)
    return dict(mod=mod.astype(np.int64), A=A, t0=t0, im=S["im"][mod].astype(np.float64))


def main_pulse(a, t):
    ar = np.arange(a.shape[0])
    j = np.argmax(a, axis=1)
    am = a[ar, j]
    return am, np.where(am > 0, t[ar, j], np.nan)


def run_chunk(task):
    rt, arm, lo, hi = task
    G = GL[rt]
    S, nb = G["S"], G["nb"]
    P = G["inj_dense"] if arm.startswith("dense") else G["inj"]
    rng = np.random.default_rng(SEED + 7919 * (lo + 1) + 31 * RTS.index(rt) + (0 if arm in ("stitch", "dense") else 17) + (100003 if arm.startswith("dense") else 0))
    m, A, t0 = P["mod"][lo:hi], P["A"][lo:hi], P["t0"][lo:hi]
    noise = stitch_noise(nb, m, rng) if arm in ("stitch", "dense") else ar1_noise(nb, m, rng)
    row = S["bank"].row[m]
    sh = S["bank"].shape(row[:, None], DT * np.arange(NS)[None, :] - t0[:, None], np.float64)
    Y = np.clip(np.rint(noise + A[:, None] * sh), 1, 4094).astype(np.int16)
    raw, rawarg, ped = lc.raw_peak(Y)
    out = dict(Y=Y, raw=raw.astype(np.float32), rawarg=rawarg.astype(np.int16), ped_pipe=ped.astype(np.float32), raw0=(A * sh.max(axis=1)).astype(np.float32),
               m1=(Y.max(axis=1) - nb["modmed"][m]).astype(np.float32))
    o = lc.production_chain(S, Y, m)
    am, tm = main_pulse(o["a"], o["t"])
    out.update(fitted=o["fitted"], kept=o["kept"], bad=o["bad"], k=o["k"].astype(np.int8), a=o["a"].astype(np.float32), t=o["t"].astype(np.float32), fped=o["ped"].astype(np.float32),
               amain=am.astype(np.float32), tmain=tm.astype(np.float32), trunc=o["trunc_main"], chi2=o["chi2"].astype(np.float32))
    old = (pr.NSIGMA, pr.MIN_AMP, lc.PRECUT_ADC)
    try:
        pr.NSIGMA, pr.MIN_AMP, lc.PRECUT_ADC = RELAX_NSIGMA, RELAX_MIN_AMP, -1e9
        o = lc.production_chain(S, Y, m)
    finally:
        pr.NSIGMA, pr.MIN_AMP, lc.PRECUT_ADC = old
    am, tm = main_pulse(o["a"], o["t"])
    out.update(k_r=o["k"].astype(np.int8), amain_r=am.astype(np.float32), tmain_r=tm.astype(np.float32), trunc_r=o["trunc_main"], bad_r=o["bad"])
    return out


def build_arm(rt, arm, n, jobs):
    G = GL[rt]
    tasks = [(rt, arm, lo, min(lo + CHUNK, n)) for lo in range(0, n, CHUNK)]
    with mp.get_context("fork").Pool(jobs) as pool:
        res = pool.map(run_chunk, tasks, chunksize=1)
    R = {k: np.concatenate([r[k] for r in res]) for k in res[0]}
    R.update({"inj_" + k: v[:n] for k, v in G["inj_dense" if arm.startswith("dense") else "inj"].items()})
    if arm.startswith("dense"):
        for k in ("Y", "a", "t"):
            R.pop(k)
    return R


def get_arm(rt, arm, n, jobs, rebuild):
    f = lc.CACHE / {"stitch": f"s2_{rt}.npz", "ar1": f"s2ar_{rt}.npz", "dense": f"s2d_{rt}.npz", "dense_ar1": f"s2dar_{rt}.npz"}[arm]
    if f.exists() and not rebuild:
        z = np.load(f)
        if z["inj_A"].size == n:
            return {k: z[k] for k in z.files}
    t = time.time()
    R = build_arm(rt, arm, n, jobs)
    np.savez_compressed(f, **R)
    log(f"[S2] built {f.name}: {n} injections, {time.time() - t:.0f} s")
    return R


# ------------------------------------------------------------------------------------------------------------ validation
def daq_validation(rt, S, nb):
    """Pass fractions of the real records of rec_<rt> for 'run of N consecutive samples > online pedestal + TET', online pedestal variants; plus the edge fractions."""
    r = lc.load_cache("rec", rt)
    Y = r["wf"].astype(np.float64)
    mi = r["midx"].astype(np.int64)
    P = {"module constant": nb["modmed"][mi], "mean of first 3": Y[:, :3].mean(1), "mean of first 4": Y[:, :4].mean(1), "pipeline pedestal": pr.pedestal(r["wf"]).astype(np.float64)}
    out = {}
    for N in (1, 2, 3, 4):
        w = np.stack([Y[:, i:NS - N + 1 + i] for i in range(N)], 0).min(0).max(1)
        for k, p in P.items():
            ok = np.isfinite(p)
            v = w[ok] - p[ok]
            out[(N, k)] = dict(n=int(ok.sum()), pass_=float((v > TET).mean()), p9=float(((v >= 9) & (v < 10)).mean()), p10=float(((v >= 10) & (v < 11)).mean()), lt5=float((v < 5).mean()), v=v if N == 1 else None)
    raw = lc.raw_peak(r["wf"])[0]
    out["raw_lt10"] = float((raw < 10).mean())
    out["n_rec"] = int(Y.shape[0])
    return out


def stitch_checks(nb, S, rng):
    """Boundary effect of the stitching (noise-only records): variance of 4-sample sums straddling a boundary / inside a piece, and the noise max of stitched vs Gauss-ACF records."""
    mods = rng.choice(nb["elig"], 20000)
    st = stitch_noise(nb, mods, rng)
    ar = ar1_noise(nb, mods, rng)
    out = {}
    for nm, X in (("stitched", st), ("Gauss-ACF", ar)):
        ped = pr.pedestal(X)
        s4 = np.stack([(X[:, i:i + 4] - ped[:, None]).sum(1) for i in range(NS - 3)], 1)
        v = s4.var(axis=0)
        bd = np.concatenate([np.arange(b - 3, b) for b in (30, 60, 90)])       # windows [i, i+4) straddling a boundary at b
        inn = np.setdiff1d(np.arange(NS - 3), np.concatenate([np.arange(b - 3, b) for b in (30, 60, 90)]))
        brng = np.random.default_rng(11)
        bsr = []
        for _ in range(100):
            vb = s4[brng.integers(0, s4.shape[0], s4.shape[0])].var(axis=0)
            bsr.append(vb[bd].mean() / vb[inn].mean())
        out[nm] = dict(ratio_err=float(np.std(bsr)), ratio=float(v[bd].mean() / v[inn].mean()), maxmed=float(np.median((X - ped[:, None]).max(1))), max16=float(np.percentile((X - ped[:, None]).max(1), 16)),
                       max84=float(np.percentile((X - ped[:, None]).max(1), 84)), sigma=float((X[:, 30:] - ped[:, None]).std()))
    out["real_sigma"] = float(np.sqrt(np.mean((nb["x"][nb["clean"]] - nb["ped"][nb["clean"]][:, None]) ** 2)))
    return out


def chain_check(S, rt):
    """production_chain on real data rows vs the stored fits."""
    d = lc.load_cache("data", rt)
    idx = np.random.default_rng(5).choice(d["wf"].shape[0], 4000, replace=False)
    o = lc.production_chain(S, d["wf"][idx], d["midx"][idx].astype(np.int64), d["sig_ref"][idx], d["b_ref"][idx])
    dA = o["a"].max(axis=1) - d["amain"][idx]
    return dict(n=idx.size, frac02=float((np.abs(dA) < 0.2).mean()), maxd=float(np.abs(dA).max()), frac_kept=float(o["kept"].mean()), med=float(np.median(dA)))


# ------------------------------------------------------------------------------------------------------------ analysis
def pops(R, tet=TET):
    """Boolean populations of one arm."""
    ro = R["m1"] > tet
    fit = R["k"] >= 1
    kept = ro & R["kept"] & ~R["bad"]
    rel = (R["k_r"] >= 1) & ~R["bad_r"]
    return dict(all=np.ones(ro.size, bool), ro=ro, fit=ro & fit, kept=kept, rel=rel, clean=kept & (R["k"] == 1) & ~R["trunc"], clean_r=rel & (R["k_r"] == 1) & ~R["trunc_r"])


def sel_median(R, mask, y, edges=ABINS, w=None):
    x = R["inj_A"][mask]
    return wbin(x, y[mask], None if w is None else w[mask], edges)


def data_curve(rt):
    d = lc.load_cache("data", rt)
    c = d["clean"] & np.isfinite(d["integral"])
    return binned_data(d["integral"][c], (d["raw"] / d["integral"])[c])


def binned_data(x, y):
    return lc.binned_median(x, y, lc.EDGES)


def flat_value(xmed, med, err, lo=FLAT_LO, hi=FLAT_HI):
    s = (xmed >= lo) & (xmed < hi)
    return wmean(med[s], err[s])


def toy_curve(R, mask, w=None, num="raw", edges=DEDGES, relaxed=False):
    """median num / fitted integral vs fitted integral; num = 'raw' (noisy raw peak) or 'raw0' (noise-free)."""
    am = R["amain_r"] if relaxed else R["amain"]
    integ = am.astype(np.float64) * R["inj_im"]
    with np.errstate(all="ignore"):
        y = R[num].astype(np.float64) / integ
    return wbin(integ[mask], y[mask], None if w is None else w[mask], edges)


def excess(tw, dw, ft, fd, popw):
    """Excess over each curve's own flat value (ft, fd = (value, err) from the 200-1000 strata) in the integral windows 40-57 and 57-82 (WIN_EDGES[:3]), toy tw and data dw binned in WIN_EDGES,
    and the fraction toy / data of it per window and pooled over the two windows weighted by popw (population rows of the data in each window: ratio of the population-mean excesses)."""
    rows = []
    for b in range(2):
        et, ed = tw["med"][b] - ft[0], dw["med"][b] - fd[0]
        errt, errd = np.hypot(tw["err"][b], ft[1]), np.hypot(dw["err"][b], fd[1])
        rows.append(dict(lo=WIN_EDGES[b], hi=WIN_EDGES[b + 1], ex_toy=et, ex_toy_err=errt, ex_data=ed, ex_data_err=errd, n_toy=int(tw["n"][b]), n_data=int(dw["n"][b]),
                         frac=et / ed, frac_err=abs(et / ed) * np.hypot(errt / et if et else np.nan, errd / ed)))
    W = np.asarray(popw[:2], float)
    mt = (W * np.array([r["ex_toy"] for r in rows])).sum() / W.sum()
    md = (W * np.array([r["ex_data"] for r in rows])).sum() / W.sum()
    et = np.sqrt(((W * np.array([r["ex_toy_err"] for r in rows])) ** 2).sum()) / W.sum()
    ed = np.sqrt(((W * np.array([r["ex_data_err"] for r in rows])) ** 2).sum()) / W.sum()
    f = mt / md
    return dict(flat_toy=ft, flat_data=fd, rows=rows, mt=mt, et=et, md=md, ed=ed, frac=f, frac_err=abs(f) * np.hypot(et / mt if mt else np.nan, ed / md), popw=W)


def bias_table(R, mask_bins):
    """Per true-A bin biases (fractions, x100 = %) with bootstrap errors.  R: arrays (possibly pooled over run types)."""
    A = R["inj_A"]
    P = pops(R)
    rows = []
    for lo, hi in TAB_BINS:
        ib = np.nonzero((A >= lo) & (A < hi))[0]
        row = dict(bin=f"{lo:g}-{min(hi, 300):g}", n=int(ib.size))
        raw, raw0, am, amr = R["raw"][ib].astype(float), R["raw0"][ib].astype(float), R["amain"][ib].astype(float), R["amain_r"][ib].astype(float)
        a = A[ib]
        ro, kept, rel, fit = P["ro"][ib], P["kept"][ib], P["rel"][ib], P["fit"][ib]

        def med(v, m):
            return np.median(v[m]) if m.sum() >= 20 else np.nan

        stats = dict(
            raw_bias=lambda r: med(raw[r] / a[r], np.ones(r.size, bool)) / np.median(raw0[r] / a[r]) - 1,
            fit_bias_all=lambda r: med(amr[r] / a[r], rel[r]) - 1,
            fit_bias_kept=lambda r: med(am[r] / a[r], kept[r]) - 1,
            sel_raw=lambda r: med(raw[r] / a[r], kept[r]) / np.median(raw[r] / a[r]) - 1,
            sel_fit=lambda r: (med(am[r] / a[r], kept[r]) / med(amr[r] / a[r], rel[r])) - 1,
            total=lambda r: med(raw[r] / np.maximum(am[r], 1e-9), kept[r]) / np.median(raw0[r] / a[r]) - 1,
            acc_ro=lambda r: ro[r].mean(), acc_kept=lambda r: kept[r].mean())
        with np.errstate(all="ignore"):
            for k, fn in stats.items():
                if ib.size < 20:
                    row[k], row[k + "_err"] = np.nan, np.nan
                else:
                    row[k], row[k + "_err"] = boot_stat(fn, ib.size, nboot=100)
        row["n_ro"], row["n_kept"] = int(ro.sum()), int(kept.sum())
        rows.append(row)
    return rows


def combine(Rm, Rd):
    """Main (A log-uniform 5-300) and dense (5-60) arms of one run type as one set with base weights w0 = 1 / (injection density per ln A), so that weight A^(1-s) w0 gives dN/dA ~ A^-s everywhere."""
    keys = [k for k in Rm if k not in ("Y", "a", "t")]
    C = {k: np.concatenate([Rm[k], Rd[k]]) for k in keys}
    n1, n2 = Rm["inj_A"].size, Rd["inj_A"].size
    dens = n1 / np.log(A_HI / A_LO) + n2 / np.log(A_DENSE_HI / A_LO) * (C["inj_A"] < A_DENSE_HI)
    C["w0"] = 1.0 / dens
    return C


def win_table(C, dat_x, dat_y, dat_w, prior_s):
    """Medians of raw / fitted integral in the integral windows WIN_EDGES for the data and the cumulative toy arms a-d (clean rows)."""
    P = pops(C)
    w = C["inj_A"] ** (1.0 - prior_s) * C["w0"]
    out = {"data": wbin(dat_x, dat_y, dat_w, WIN_EDGES)}
    for key, mask, num, rel in (("a", P["clean_r"], "raw0", True), ("b", P["clean_r"], "raw", True), ("c", P["clean_r"] & P["ro"], "raw", True), ("d", P["clean"], "raw", False)):
        out[key] = toy_curve(C, mask, w, num, WIN_EDGES, rel)
    return out


def pool(Rs):
    keys = [k for k in Rs[0] if k not in ("Y", "a", "t")]
    return {k: np.concatenate([R[k] for R in Rs]) for k in keys}


# ------------------------------------------------------------------------------------------------------------ plotting
def text_page(pdf, title, lines, fs=9.5):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.04, 0.965, title, fontsize=14, weight="bold", va="top")
    wrapped = []
    for l in lines:
        ind = len(l) - len(l.lstrip())
        wrapped += textwrap.wrap(l, width=int(150 * 7.5 / fs), subsequent_indent=" " * (ind + 4), replace_whitespace=False, drop_whitespace=False) or [""]
    fig.text(0.03, 0.93, "\n".join(wrapped), fontsize=fs, family="monospace", va="top")
    pdf.savefig(fig)
    plt.close(fig)


def band(ax, c, label, col, ls="-", band_=True):
    ok = np.isfinite(c["med"])
    ax.errorbar(c["xmed"][ok], c["med"][ok], yerr=c["err"][ok], fmt="o" if ls == "-" else "s", ms=3.5, color=col, ls="none", capsize=0)
    ax.plot(c["xmed"][ok], c["med"][ok], ls=ls, color=col, lw=1.2, label=label)
    if band_:
        ax.fill_between(c["xmed"][ok], c["q16"][ok], c["q84"][ok], color=col, alpha=0.12, lw=0)


def page_vs_A(pdf, RR, S_im):
    fig, axs = plt.subplots(4, 3, figsize=(15, 17), sharex=True)
    cols = dict(all="0.3", ro="tab:blue", kept="tab:green", rel="tab:red")
    lab = dict(all="all injections", ro="DAQ read-out passed", kept="read-out + production kept", rel="relaxed-prune fit (k >= 1)")
    for i, rt in enumerate(RTS):
        R = RR[rt]
        P = pops(R)
        A = R["inj_A"]
        im = R["inj_im"]
        y = [R["raw"] / A, R["amain"] / A, R["raw"] / (A * im)]
        for j, (ax, yy) in enumerate(zip(axs[i], y)):
            for key in ("all", "ro", "kept", "rel"):
                if j == 0 and key == "rel":
                    yv, mask = yy, P["rel"]
                elif j == 1:
                    yv, mask = (R["amain_r"] / A if key == "rel" else yy), (P["rel"] if key == "rel" else (P[key] & (R["k"] >= 1)))
                else:
                    yv, mask = yy, P[key]
                band(ax, sel_median(R, mask, yv.astype(float)), lab[key], cols[key])
            ax.set_xscale("log")
            ax.axhline(1.0 if j == 1 else np.nan, color="k", lw=0.6)
            ax.set_title(f"{lc.RT_LABEL[rt]}: " + ["raw peak / A", "fitted A / A  (= fitted integral / (A I_m))", "raw peak / true integral A I_m"][j])
            ax.set_ylim([(0.95, 1.8), (0.9, 1.6), (0.125, 0.25)][j])
            ax.grid(alpha=0.3)
            if i == 3:
                ax.set_xlabel("true amplitude A (ADC)")
    axs[0, 0].legend(loc="upper right")
    fig.suptitle("S2: median and 16-84 % band (shaded) vs true injected amplitude; bin errors on the median", fontsize=14, y=0.995)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_acc(pdf, RR):
    fig, axs = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
    for ax, rt in zip(axs.ravel(), RTS):
        R = RR[rt]
        P = pops(R)
        A = R["inj_A"]
        ib = np.clip(np.searchsorted(ABINS, A, side="right") - 1, 0, ABINS.size - 2)
        xm = np.sqrt(ABINS[:-1] * ABINS[1:])
        for key, mask, lab, col in (("ro", P["ro"], "DAQ read-out", "tab:blue"), ("fit", P["fit"], "read-out and fit found a pulse (k >= 1)", "tab:orange"), ("kept", P["kept"], "read-out and kept (A_main >= 10, default prune)", "tab:green")):
            n = np.bincount(ib, minlength=ABINS.size - 1)
            k = np.bincount(ib[mask], minlength=ABINS.size - 1)
            p, lo, hi = wilson(k, n)
            ax.errorbar(xm, p, yerr=[lo, hi], fmt="o-", ms=4, color=col, label=lab, capsize=2)
        nk = np.bincount(ib[P["kept"]], minlength=ABINS.size - 1)
        k2 = np.bincount(ib[P["kept"] & (R["k"] >= 2)], minlength=ABINS.size - 1)
        p, lo, hi = wilson(k2, nk)
        ax.errorbar(xm, p, yerr=[lo, hi], fmt="s--", ms=4, color="tab:red", label="fraction of kept with k >= 2 (spurious pulses)", capsize=2)
        ax.set_xscale("log")
        ax.set_ylim(-0.02, 1.05)
        ax.set_title(lc.RT_LABEL[rt] + f"  (n = {A.size})")
        ax.grid(alpha=0.3)
        ax.set_xlabel("true amplitude A (ADC)")
        ax.set_ylabel("fraction of injections (Wilson 68 %)")
    axs[0, 0].legend(loc="center right", fontsize=9)
    fig.suptitle("S2: acceptance vs true amplitude", fontsize=14)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def dataplane_all(CC, ACC, DAT, prior_s):
    """All curves of the decisive test, per run type."""
    out = {}
    for rt in RTS:
        R = CC[rt]
        P = pops(R)
        c = {}
        c["data"] = DAT[rt]
        for s in SLOPES:
            w = R["inj_A"] ** (1.0 - s) * R["w0"]
            c[f"toy_s{s:g}"] = toy_curve(R, P["clean"], w)
        if rt in ACC:
            Pa = pops(ACC[rt])
            c["ar1"] = toy_curve(ACC[rt], Pa["clean"], ACC[rt]["inj_A"] ** (1.0 - prior_s) * ACC[rt]["w0"])
        w = R["inj_A"] ** (1.0 - prior_s) * R["w0"]
        okr = P["rel"]
        c["a_nonoise"] = toy_curve(R, P["clean_r"], w, "raw0", relaxed=True)
        c["b_noisemax"] = toy_curve(R, P["clean_r"], w, "raw", relaxed=True)
        c["c_readout"] = toy_curve(R, P["clean_r"] & P["ro"], w, "raw", relaxed=True)
        c["d_fitsel"] = toy_curve(R, P["clean"], w)
        out[rt] = c
    return out


def page_dataplane(pdf, DP, prior_s):
    stl = {"toy_s1": ("-", "toy A^-1 (as injected)"), "toy_s2": ("--", "toy reweighted A^-2"), "toy_s3": (":", "toy reweighted A^-3")}
    # overlay
    fig, axs = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
    for ax, rt in zip(axs.ravel(), RTS):
        c = DP[rt]
        d = c["data"]
        ok = np.isfinite(d["med"])
        ax.errorbar(d["xmed"][ok], d["med"][ok], yerr=d["err"][ok], fmt="ko", ms=4, capsize=2, label="data (clean rows)")
        for key, (ls, lab) in stl.items():
            t = c[key]
            ok = np.isfinite(t["med"])
            ax.errorbar(t["xmed"][ok], t["med"][ok], yerr=t["err"][ok], fmt="s" if ls == "-" else "none", color=COL[rt], ls=ls, ms=3.5, lw=1.3, capsize=0, label=lab)
        if "ar1" in c:
            t = c["ar1"]
            ok = np.isfinite(t["med"])
            ax.plot(t["xmed"][ok], t["med"][ok], "^-.", color="m", ms=4, lw=1, label=f"toy, Gauss-ACF noise (A^-{prior_s:g})")
        ax.axhline(0.141, color="0.5", lw=0.7)
        ax.set_xscale("log")
        ax.set_ylim(0.125, 0.24)
        ax.set_xlim(40, 1500)
        ax.set_title(lc.RT_LABEL[rt])
        ax.set_xlabel("fitted integral A I_m (ADC samples)")
        ax.set_ylabel("median raw peak / fitted integral")
        ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=9, loc="upper right")
    fig.suptitle("S2 decisive test: DAQ read-out + production chain, binned on the FITTED integral (data strata); data = cache rows k = 1, no clip, not truncated", fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)
    # residual
    fig, axs = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
    for ax, rt in zip(axs.ravel(), RTS):
        c = DP[rt]
        d = c["data"]
        for key, (ls, lab) in stl.items():
            t = c[key]
            res = t["med"][3:3 + d["med"].size] - d["med"]
            err = np.hypot(t["err"][3:3 + d["med"].size], d["err"])
            ok = np.isfinite(res)
            ax.errorbar(d["xmed"][ok], res[ok], yerr=err[ok], fmt="o" if ls == "-" else "s", ls=ls, color=COL[rt], ms=4, alpha=1 if ls == "-" else 0.6, capsize=2, label=lab)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_xscale("log")
        ax.set_xlim(40, 1500)
        ax.set_ylim(-0.05, 0.05)
        ax.set_title(lc.RT_LABEL[rt])
        ax.set_xlabel("fitted integral A I_m")
        ax.set_ylabel("toy - data  (median raw / integral)")
        ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=9)
    fig.suptitle("S2 decisive test: residual toy - data", fontsize=13)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)
    # decomposition
    fig, axs = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
    arms = [("a_nonoise", "a: no noise in raw peak (all injections, relaxed-fit integral)", "tab:gray", "o-"), ("b_noisemax", "b: + noise max", "tab:blue", "s-"),
            ("c_readout", "c: + DAQ read-out", "tab:orange", "^-"), ("d_fitsel", "d: + fit selection (production kept; production integral)", "tab:green", "D-")]
    for ax, rt in zip(axs.ravel(), RTS):
        c = DP[rt]
        for key, lab, col, fm in arms:
            t = c[key]
            ok = np.isfinite(t["med"])
            ax.errorbar(t["xmed"][ok], t["med"][ok], yerr=t["err"][ok], fmt=fm, color=col, ms=4, capsize=2, label=lab)
        d = c["data"]
        ok = np.isfinite(d["med"])
        ax.errorbar(d["xmed"][ok], d["med"][ok], yerr=d["err"][ok], fmt="k*", ms=7, capsize=2, label="data")
        ax.set_xscale("log")
        ax.set_xlim(10, 1500)
        ax.set_ylim(0.1, 0.4)
        ax.set_title(lc.RT_LABEL[rt])
        ax.set_xlabel("fitted integral A I_m")
        ax.set_ylabel("median raw peak / fitted integral")
        ax.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=8.5, loc="upper right")
    fig.suptitle(f"S2: cumulative decomposition of the low-integral bend (clean rows, injected A weighted to A^-{prior_s:g})", fontsize=13)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def fmt_pct(v, e):
    return "n/a" if not np.isfinite(v) else f"{100 * v:+.2f}+-{100 * e:.2f}"


def table_lines(rows, title):
    hd = f"{'A bin':>7} {'n':>6} {'raw bias %':>14} {'fit bias all %':>15} {'fit bias kept %':>15} {'sel raw %':>14} {'sel fit %':>14} {'total %':>14} {'readout %':>12} {'kept %':>12}"
    out = [title, hd]
    for r in rows:
        out.append(f"{r['bin']:>7} {r['n']:>6} {fmt_pct(r['raw_bias'], r['raw_bias_err']):>14} {fmt_pct(r['fit_bias_all'], r['fit_bias_all_err']):>15} {fmt_pct(r['fit_bias_kept'], r['fit_bias_kept_err']):>15} "
                   f"{fmt_pct(r['sel_raw'], r['sel_raw_err']):>14} {fmt_pct(r['sel_fit'], r['sel_fit_err']):>14} {fmt_pct(r['total'], r['total_err']):>14} "
                   f"{100 * r['acc_ro']:>5.1f}+-{100 * r['acc_ro_err']:<5.2f} {100 * r['acc_kept']:>5.1f}+-{100 * r['acc_kept_err']:<5.2f}")
    return out


def draw_example(ax, R, i, S, rt):
    tt = DT * np.arange(NS)
    y = R["Y"][i].astype(float)
    ped = float(R["ped_pipe"][i])
    m = int(R["inj_mod"][i])
    row = S["bank"].row[m]
    sh = S["bank"].shape(np.array([row]), tt - R["inj_t0"][i], np.float64)
    ax.plot(tt, y, "k.", ms=3.5)
    ax.axhline(ped, color="0.6", lw=0.8)
    ax.plot(tt, ped + R["inj_A"][i] * sh, "-", color="tab:blue", lw=1, label="injected")
    if R["k"][i] >= 1:
        mod = ped * 0 + float(R["fped"][i])
        for k in range(int(R["k"][i])):
            mod = mod + R["a"][i, k] * S["bank"].shape(np.array([row]), tt - R["t"][i, k], np.float64)
        ax.plot(tt, mod, "r-", lw=1, label="fit")
    j = int(R["rawarg"][i])
    ax.plot(tt[j], y[j], "o", mfc="none", mec="tab:orange", ms=9, mew=1.5)
    ro = R["m1"][i] > TET
    st = ("kept" if (ro and R["kept"][i] and not R["bad"][i]) else ("read out, not kept" if ro else "NOT read out"))
    ax.set_title(f"{S['names'][m]}  A={R['inj_A'][i]:.1f}  fit A={R['amain'][i]:.1f}  raw={R['raw'][i]:.1f}\nk={int(R['k'][i])}  {st}", fontsize=9.5)
    ax.set_xlim(0, 400)
    lo, hi = min(y.min(), ped) - 2, max(y.max(), ped + R["inj_A"][i]) + 4
    ax.set_ylim(lo, hi)
    ax.tick_params(labelsize=9)


def pages_examples(pdf, RR, SS):
    for rt in RTS:
        R, S = RR[rt], SS[rt]
        P = pops(R)
        rng = np.random.default_rng(SEED + 77 + RTS.index(rt))
        lowA = (R["inj_A"] >= 8) & (R["inj_A"] < 40)
        picks = []
        for mask, k in ((lowA & ~P["ro"], 3), (lowA & P["ro"] & ~P["kept"], 3), (lowA & P["kept"], 4)):
            ix = np.nonzero(mask)[0]
            picks += list(rng.choice(ix, min(k, ix.size), replace=False))
        if len(picks) < 10:
            rest = np.setdiff1d(np.nonzero(lowA)[0], picks)
            picks += list(rng.choice(rest, 10 - len(picks), replace=False))
        picks = sorted(picks, key=lambda i: R["inj_A"][i])
        fig, axs = plt.subplots(5, 2, figsize=(11, 14))
        for ax, i in zip(axs.ravel(), picks):
            draw_example(ax, R, i, S, rt)
        axs[0, 0].legend(fontsize=8, loc="upper left")
        for ax in axs[-1]:
            ax.set_xlabel("t (ns)")
        fig.suptitle(f"S2 examples, {lc.RT_LABEL[rt]}: injected A = 8-40 ADC; black = record, blue = injected pulse, red = production fit, orange circle = raw max", fontsize=11)
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        pdf.savefig(fig)
        plt.close(fig)


def page_validation(pdf, DV, NBs, SCK, RR, ARR, prior_s):
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    ax = axs[0, 0]
    rt = RTS[0]
    for (N, k), col in (((1, "module constant"), "tab:blue"), ((1, "pipeline pedestal"), "tab:green"), ((4, "module constant"), "tab:red")):
        v = DV[rt][(N, k)]["v"] if N == 1 else None
        if v is not None:
            ax.hist(v, bins=np.arange(5, 25, 0.5), histtype="step", color=col, label=f"N=1, ped = {k}")
    ax.axvline(TET, color="k", lw=0.8)
    ax.set_yscale("log")
    ax.set_xlabel("max sample - online pedestal (ADC)")
    ax.set_title(f"real records {lc.RT_LABEL[rt]}: single-sample criterion edge")
    ax.legend(fontsize=9)
    ax = axs[0, 1]
    for rt in RTS:
        ax.plot(range(NLAG + 1), NBs[rt]["acf"], "o-", color=COL[rt], label=lc.RT_LABEL[rt])
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel("lag (samples)")
    ax.set_ylabel("autocorrelation of segment residuals")
    ax.set_title("pedestal-segment noise autocorrelation (clean segments)")
    ax.legend(fontsize=9)
    ax = axs[1, 0]
    for rt in RTS:
        R = RR[rt]
        w = R["inj_A"] ** (1.0 - prior_s)
        ro = R["m1"] > TET
        raw = R["raw"]
        h, e = np.histogram(raw[ro], bins=np.arange(6, 20, 0.5), weights=w[ro])
        ax.step(e[:-1], h / h.sum(), where="post", color=COL[rt])
        r = lc.load_cache("rec", rt)
        rr = lc.raw_peak(r["wf"])[0]
        h2, _ = np.histogram(rr, bins=e)
        ax.step(e[:-1], h2 / h2.sum(), where="post", color=COL[rt], ls=":")
    ax.set_xlabel("raw peak (ADC), 6-20")
    ax.set_title(f"raw peak near threshold: toy read-out (solid, A^-{prior_s:g})\nvs real records (dotted); normalised in 6-20")
    ax = axs[1, 1]
    ax.axis("off")
    ax.text(0, 1, "Stitching boundary check (noise-only records)\n" + "\n".join(
        f"{rt[:10]:>10}: var(4-sum) straddling/inside  stitched {SCK[rt]['stitched']['ratio']:.3f}+-{SCK[rt]['stitched']['ratio_err']:.3f}, Gauss-ACF {SCK[rt]['Gauss-ACF']['ratio']:.3f}+-{SCK[rt]['Gauss-ACF']['ratio_err']:.3f}; noise max med {SCK[rt]['stitched']['maxmed']:.2f} vs {SCK[rt]['Gauss-ACF']['maxmed']:.2f}" for rt in RTS),
            va="top", fontsize=9, family="monospace")
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------------------ TSV
class Tsv:
    def __init__(self):
        self.rows = []
        self.cols = ["table", "run_type", "bin", "n"]

    def add(self, table, rt, bin_, n, **vals):
        for k in vals:
            if k not in self.cols:
                self.cols.append(k)
        self.rows.append(dict(table=table, run_type=rt, bin=bin_, n=n, **vals))

    def write(self, path):
        with open(path, "w") as f:
            f.write("\t".join(self.cols) + "\n")
            for r in self.rows:
                f.write("\t".join("" if r.get(c) is None else (f"{r[c]:.5g}" if isinstance(r[c], (float, np.floating)) else str(r[c])) for c in self.cols) + "\n")


# ------------------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog="see the module docstring for the method")
    ap.add_argument("--n-inj", type=int, default=N_INJ, help="injections per run type (default 30000)")
    ap.add_argument("--n-dense", type=int, default=N_DENSE, help="injections per run type of the dense low-amplitude arm (A 5-60) used for the data-plane tests (default 200000)")
    ap.add_argument("--jobs", type=int, default=8, help="processes (fork)")
    ap.add_argument("--rebuild", action="store_true", help="rebuild cache/s2_*.npz even when present")
    ap.add_argument("--ar1-rt", default="2p24GeV_H2", help="run type of the Gauss-ACF noise cross-check arm ('' = none)")
    ap.add_argument("--out", default=str(HERE / f"linearity_S2_{STAMP}"), help="output stem (.pdf / .tsv added)")
    a = ap.parse_args()
    t_all = time.time()
    tsv = Tsv()
    SS, NBs, RR, ARR, DR, ADR, DV, SCK, CK = {}, {}, {}, {}, {}, {}, {}, {}, {}
    rng = np.random.default_rng(SEED)
    for rt in RTS:
        S = lc.rt_setup(rt, lc.RT_RUNS[rt][0])
        nb = noise_bank(rt, S)
        GL[rt] = dict(S=S, nb=nb, inj=make_injections(rt, S, nb, a.n_inj), inj_dense=make_injections(rt, S, nb, a.n_dense, A_DENSE_HI, 555))
        SS[rt], NBs[rt] = S, nb
        log(f"[S2] {rt}: {nb['nseg']} noise segments ({100 * nb['frac_clean']:.1f} % clean), {nb['elig'].size} modules, rho1 = {nb['rho']:.3f}, median sigma {np.nanmedian(nb['sig'][nb['elig']]):.2f}, "
            f"median ped spread {np.nanmedian(nb['psd'][nb['elig']]):.2f}, wander {np.nanmedian(nb['wander'][nb['elig']]):.2f}")
        DV[rt] = daq_validation(rt, S, nb)
        SCK[rt] = stitch_checks(nb, S, rng)
        CK[rt] = chain_check(S, rt)
        log(f"[S2] {rt}: production_chain vs stored fits on {CK[rt]['n']} data rows: |dA| < 0.2 ADC {100 * CK[rt]['frac02']:.2f} %, max |dA| {CK[rt]['maxd']:.2f}, median dA {CK[rt]['med']:+.3f}")
        d = DV[rt]
        log(f"[S2] {rt}: DAQ criterion on {d['n_rec']} real records (pass > 10): " + "; ".join(f"N={N} {k}: {100 * d[(N, k)]['pass_']:.1f} %" for N in (1, 4) for k in ("module constant", "mean of first 3", "pipeline pedestal")) + f"; raw<10: {100 * d['raw_lt10']:.2f} %")
    for rt in RTS:
        RR[rt] = get_arm(rt, "stitch", a.n_inj, a.jobs, a.rebuild)
        DR[rt] = get_arm(rt, "dense", a.n_dense, a.jobs, a.rebuild)
        if rt == a.ar1_rt:
            ARR[rt] = get_arm(rt, "ar1", a.n_inj, a.jobs, a.rebuild)
            ADR[rt] = get_arm(rt, "dense_ar1", a.n_dense, a.jobs, a.rebuild)
        log(f"[S2] {rt}: arm ready, wall so far {time.time() - t_all:.0f} s")

    # ---- sanity checks
    log("[S2] SANITY (a): A > 240 fit A / A (production chain, read-out passed):")
    for rt in RTS:
        R = RR[rt]
        s = (R["inj_A"] > 240) & (R["m1"] > TET) & (R["k"] >= 1)
        v = R["amain"][s] / R["inj_A"][s]
        log(f"   {rt}: n {s.sum()}, median {np.median(v):.4f} +- {1.2533 * 1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(s.sum()):.4f}, rms {v.std():.4f}")
    log("[S2] SANITY (c): high-A (A > 150) median raw / true integral vs noise-free sampled-template expectation and data flat value:")
    DAT = {rt: data_curve(rt) for rt in RTS}
    for rt in RTS:
        R = RR[rt]
        s = R["inj_A"] > 150
        r1 = R["raw"][s] / (R["inj_A"][s] * R["inj_im"][s])
        r0 = R["raw0"][s] / (R["inj_A"][s] * R["inj_im"][s])
        f = flat_value(DAT[rt]["xmed"], DAT[rt]["med"], DAT[rt]["err"])
        log(f"   {rt}: toy raw/(A I_m) {np.median(r1):.4f}, noise-free {np.median(r0):.4f}  (1/I_m median {np.median(1 / R['inj_im'][s]):.4f}), data flat 200-1000 {f[0]:.4f} +- {f[1]:.4f}")

    # ---- slope of the data amplitude distribution (population weighted), to choose the primary prior
    slopes = {}
    for rt in RTS:
        d = lc.load_cache("data", rt)
        w = lc.row_weights(rt, d)
        e = np.geomspace(15, 60, 8)
        h, _ = np.histogram(d["amain"], bins=e, weights=w)
        cnt, _ = np.histogram(d["amain"], bins=e)
        dn = h / np.diff(e)
        xm = np.sqrt(e[:-1] * e[1:])
        ok = cnt > 20
        sl = np.polyfit(np.log(xm[ok]), np.log(dn[ok]), 1, w=np.sqrt(cnt[ok]))[0]
        slopes[rt] = -sl
    sdat = float(np.mean(list(slopes.values())))
    prior_s = min(SLOPES, key=lambda s: abs(s - sdat))
    log(f"[S2] data dN/dA slope (15-60 ADC fitted A, population weighted): " + ", ".join(f"{rt} {v:.2f}" for rt, v in slopes.items()) + f"; mean {sdat:.2f} -> primary prior A^-{prior_s:g}")

    # ---- decisive test
    CC = {rt: combine(RR[rt], DR[rt]) for rt in RTS}
    ACC = {rt: combine(ARR[rt], ADR[rt]) for rt in ARR}
    DP = dataplane_all(CC, ACC, DAT, prior_s)
    log("[S2] DECISIVE TEST: fraction of the data excess (integral 40-82, population-weighted over the windows 40-57 and 57-82) reproduced by the toy (own flat values of each curve)")
    EX, DW, DWU, POPW = {}, {}, {}, {}
    for rt in RTS:
        d = lc.load_cache("data", rt)
        cm = d["clean"] & np.isfinite(d["integral"])
        wr = lc.row_weights(rt, d)[cm]
        DW[rt] = wbin(d["integral"][cm], (d["raw"] / d["integral"])[cm], wr, WIN_EDGES)
        DWU[rt] = wbin(d["integral"][cm], (d["raw"] / d["integral"])[cm], None, WIN_EDGES)
        POPW[rt] = np.array([wr[(d["integral"][cm] >= WIN_EDGES[b]) & (d["integral"][cm] < WIN_EDGES[b + 1])].sum() for b in range(WIN_EDGES.size - 1)])
    for rt in RTS:
        for key in ("toy_s1", "toy_s2", "toy_s3", "ar1"):
            if key not in DP[rt]:
                continue
            C = ACC[rt] if key == "ar1" else CC[rt]
            sv = prior_s if key == "ar1" else float(key[-1])
            tw = toy_curve(C, pops(C)["clean"], C["inj_A"] ** (1.0 - sv) * C["w0"], "raw", WIN_EDGES)
            e = excess(tw, DW[rt], flat_value(DP[rt][key]["xmed"], DP[rt][key]["med"], DP[rt][key]["err"]), flat_value(DAT[rt]["xmed"], DAT[rt]["med"], DAT[rt]["err"]), POPW[rt])
            EX[(rt, key)] = e
            log(f"   {rt:>15} {key:>7}: flat toy {e['flat_toy'][0]:.4f}, data {e['flat_data'][0]:.4f}; excess data {e['md']:+.4f}+-{e['ed']:.4f}, toy {e['mt']:+.4f}+-{e['et']:.4f}; fraction {100 * e['frac']:.0f} +- {100 * e['frac_err']:.0f} %")
            tsv.add("excess_fraction", rt, key, 0, flat_toy=e["flat_toy"][0], flat_toy_err=e["flat_toy"][1], flat_data=e["flat_data"][0], flat_data_err=e["flat_data"][1], excess_data=e["md"], excess_data_err=e["ed"],
                    excess_toy=e["mt"], excess_toy_err=e["et"], fraction=e["frac"], fraction_err=e["frac_err"])
            for r in e["rows"]:
                log(f"{'':>26}window {r['lo']:g}-{r['hi']:g}: excess data {r['ex_data']:+.4f}+-{r['ex_data_err']:.4f}, toy {r['ex_toy']:+.4f}+-{r['ex_toy_err']:.4f} (n toy {r['n_toy']}, n data {r['n_data']}): fraction {100 * r['frac']:.0f} +- {100 * r['frac_err']:.0f} %")
                tsv.add("excess_fraction", rt, f"{key}|{r['lo']:g}-{r['hi']:g}", r["n_toy"], excess_data=r["ex_data"], excess_data_err=r["ex_data_err"], excess_toy=r["ex_toy"], excess_toy_err=r["ex_toy_err"],
                        fraction=r["frac"], fraction_err=r["frac_err"])
    log("[S2] same, but with the data windows as UNWEIGHTED medians of the stratified sample (biased: equal rows per stratum, not the population; reproduces the 0.164 / 0.206 quoted for the page-(a) windows):")
    for rt in RTS:
        C = CC[rt]
        tw = toy_curve(C, pops(C)["clean"], C["inj_A"] ** (1.0 - prior_s) * C["w0"], "raw", WIN_EDGES)
        e = excess(tw, DWU[rt], flat_value(DP[rt]["toy_s%g" % prior_s]["xmed"], DP[rt]["toy_s%g" % prior_s]["med"], DP[rt]["toy_s%g" % prior_s]["err"]), flat_value(DAT[rt]["xmed"], DAT[rt]["med"], DAT[rt]["err"]), POPW[rt])
        log(f"   {rt:>15}: data window medians {DWU[rt]['med'][0]:.4f} / {DWU[rt]['med'][1]:.4f} (weighted {DW[rt]['med'][0]:.4f} / {DW[rt]['med'][1]:.4f}); windows 40-57: {100 * e['rows'][0]['frac']:.0f} +- {100 * e['rows'][0]['frac_err']:.0f} %, 57-82: {100 * e['rows'][1]['frac']:.0f} +- {100 * e['rows'][1]['frac_err']:.0f} %; pooled {100 * e['frac']:.0f} +- {100 * e['frac_err']:.0f} %")
        for r in e["rows"]:
            tsv.add("excess_fraction", rt, f"toy_s{prior_s:g}_unweighted_data|{r['lo']:g}-{r['hi']:g}", r["n_toy"], excess_data=r["ex_data"], excess_data_err=r["ex_data_err"], excess_toy=r["ex_toy"], excess_toy_err=r["ex_toy_err"], fraction=r["frac"], fraction_err=r["frac_err"])
    for key in ("toy_s1", "toy_s2", "toy_s3"):
        m, er = wmean([EX[(rt, key)]["frac"] for rt in RTS], [EX[(rt, key)]["frac_err"] for rt in RTS])
        log(f"   pooled over run types, {key}: fraction {100 * m:.0f} +- {100 * er:.0f} %")
        tsv.add("excess_fraction", "pooled", key, 0, fraction=m, fraction_err=er)
    # curves into the tsv
    for rt in RTS:
        for key, c in DP[rt].items():
            if key == "data":
                for b in range(c["med"].size):
                    tsv.add("dataplane_ratio", rt, f"data|{lc.EDGES[b]:.1f}-{lc.EDGES[b + 1]:.1f}", int(c["n"][b]), xmed=c["xmed"][b], ratio=c["med"][b], ratio_err=c["err"][b], q16=c["q16"][b], q84=c["q84"][b])
            else:
                for b in range(c["med"].size):
                    tsv.add("dataplane_ratio", rt, f"{key}|{DEDGES[b]:.1f}-{DEDGES[b + 1]:.1f}", int(c["n"][b]), xmed=c["xmed"][b], ratio=c["med"][b], ratio_err=c["err"][b], q16=c["q16"][b], q84=c["q84"][b])
    log("[S2] DECOMPOSITION: median raw / fitted integral in integral windows (clean rows; a no noise, b + noise max, c + read-out, d + production fit selection; x = relaxed-fit integral for a-c, production integral for d):")
    WT = {}
    for rt in RTS:
        d = lc.load_cache("data", rt)
        cm = d["clean"] & np.isfinite(d["integral"])
        WT[rt] = win_table(CC[rt], d["integral"][cm], (d["raw"] / d["integral"])[cm], lc.row_weights(rt, d)[cm], prior_s)
        for b in range(WIN_EDGES.size - 1):
            wt = WT[rt]
            log(f"   {rt:>15} {WIN_EDGES[b]:g}-{WIN_EDGES[b + 1]:g}: " + "; ".join(f"{k} {wt[k]['med'][b]:.4f}+-{wt[k]['err'][b]:.4f} (n {wt[k]['n'][b]})" for k in ("a", "b", "c", "d")) + f"; data {wt['data']['med'][b]:.4f}+-{wt['data']['err'][b]:.4f} (n {wt['data']['n'][b]})")
            if b < 2:
                ft, fd = flat_value(DP[rt]["toy_s%g" % prior_s]["xmed"], DP[rt]["toy_s%g" % prior_s]["med"], DP[rt]["toy_s%g" % prior_s]["err"]), flat_value(DAT[rt]["xmed"], DAT[rt]["med"], DAT[rt]["err"])
                et_, ed_ = wt["d"]["med"][b] - ft[0], wt["data"]["med"][b] - fd[0]
                fe = abs(et_ / ed_) * np.hypot(np.hypot(wt["d"]["err"][b], ft[1]) / et_, np.hypot(wt["data"]["err"][b], fd[1]) / ed_)
                log(f"{'':>20}window excess fraction (d vs data, own flat values {ft[0]:.4f} / {fd[0]:.4f}): {100 * et_ / ed_:.0f} +- {100 * fe:.0f} %")
                tsv.add("decomposition", rt, f"excess_fraction|{WIN_EDGES[b]:g}-{WIN_EDGES[b + 1]:g}", int(wt["d"]["n"][b]), fraction=et_ / ed_, fraction_err=fe)
            for k in ("a", "b", "c", "d", "data"):
                tsv.add("decomposition", rt, f"{k}|{WIN_EDGES[b]:g}-{WIN_EDGES[b + 1]:g}", int(wt[k]["n"][b]), ratio=wt[k]["med"][b], ratio_err=wt[k]["err"][b])

    # ---- tables vs true A
    tabs = {rt: bias_table(RR[rt], None) for rt in RTS}
    pooled = bias_table(pool([RR[rt] for rt in RTS]), None)
    for rt, rows in list(tabs.items()) + [("pooled", pooled)]:
        for r in rows:
            tsv.add("bias_table", rt, r["bin"], r["n"], **{k: v for k, v in r.items() if k not in ("bin", "n")})
    log("[S2] BIAS TABLE (pooled over run types):")
    for l in table_lines(pooled, ""):
        log("   " + l)
    # curves vs true A into tsv
    for rt in RTS:
        R = RR[rt]
        P = pops(R)
        A = R["inj_A"]
        for pk in ("all", "ro", "kept", "rel"):
            for nm, yv, mask in (("raw_over_A", R["raw"] / A, P[pk]), ("fitA_over_A", (R["amain_r"] if pk == "rel" else R["amain"]) / A, P[pk] & ((R["k_r"] if pk == "rel" else R["k"]) >= 1)),
                                 ("raw_over_trueintegral", R["raw"] / (A * R["inj_im"]), P[pk])):
                c = sel_median(R, mask, yv.astype(float))
                for b in range(c["med"].size):
                    tsv.add("vs_trueA", rt, f"{pk}|{nm}|{ABINS[b]:.2f}-{ABINS[b + 1]:.2f}", int(c["n"][b]), xmed=c["xmed"][b], median=c["med"][b], median_err=c["err"][b], q16=c["q16"][b], q84=c["q84"][b])
        ib_ = np.clip(np.searchsorted(ABINS, A, side="right") - 1, 0, ABINS.size - 2)
        n = np.bincount(ib_, minlength=ABINS.size - 1)
        for key, mask in (("readout", P["ro"]), ("fit_found", P["fit"]), ("kept", P["kept"])):
            p, lo, hi = wilson(np.bincount(ib_[mask], minlength=ABINS.size - 1), n)
            for b in range(n.size):
                tsv.add("acceptance", rt, f"{key}|{ABINS[b]:.2f}-{ABINS[b + 1]:.2f}", int(n[b]), frac=p[b], frac_err=0.5 * (lo[b] + hi[b]))
        nk = np.bincount(ib_[P["kept"]], minlength=ABINS.size - 1)
        p, lo, hi = wilson(np.bincount(ib_[P["kept"] & (R["k"] >= 2)], minlength=ABINS.size - 1), nk)
        for b in range(n.size):
            tsv.add("acceptance", rt, f"kept_k2|{ABINS[b]:.2f}-{ABINS[b + 1]:.2f}", int(nk[b]), frac=p[b], frac_err=0.5 * (lo[b] + hi[b]))
    for rt in RTS:
        for (N, k), v in ((key, val) for key, val in DV[rt].items() if isinstance(key, tuple)):
            tsv.add("daq_validation", rt, f"N={N}|{k}", DV[rt]["n_rec"], pass_frac=v["pass_"], pass_frac_err=np.sqrt(v["pass_"] * (1 - v["pass_"]) / v["n"]), frac_9_10=v["p9"], frac_10_11=v["p10"])
    for rt in RTS:
        for nm in ("stitched", "Gauss-ACF"):
            tsv.add("stitch_check", rt, nm, 0, var_ratio=SCK[rt][nm]["ratio"], var_ratio_err=SCK[rt][nm]["ratio_err"], noise_max_median=SCK[rt][nm]["maxmed"], noise_sigma=SCK[rt][nm]["sigma"])
    for rt in RTS:
        P = pops(RR[rt])
        R = RR[rt]
        w = R["inj_A"] ** (1.0 - prior_s)
        ro = P["ro"]
        lt10 = (w[ro] * (R["raw"][ro] < 10)).sum() / w[ro].sum()
        log(f"[S2] {rt}: toy read-out passed with raw < 10 (A^-{prior_s:g} weights): {100 * lt10:.2f} % (real records: {100 * DV[rt]['raw_lt10']:.2f} %); stitched max/ratio {SCK[rt]['stitched']['ratio']:.3f}+-{SCK[rt]['stitched']['ratio_err']:.3f} vs Gauss-ACF {SCK[rt]['Gauss-ACF']['ratio']:.3f}+-{SCK[rt]['Gauss-ACF']['ratio_err']:.3f}")

    # ---- PDF
    out = a.out
    with PdfPages(out + ".pdf") as pdf:
        L = ["Setup", f"  run types: {', '.join(lc.RT_LABEL[r] for r in RTS)}; PbWO4 only; run 24937 excluded; default fit configuration; n_inj = {a.n_inj} per run type; seed {SEED}",
             f"  noise: real pedestal segments (first 30 samples) of each run type's PbWO4 records (noise_<rt> cache = production pedestal regions of the rawsum sample; NOT run 24578), stitched 30+30+30+10;",
             f"         segments with a sample > {SEG_CLEAN_ADC:g} ADC from their median (pulse remnants) not drawn; modules with >= {MIN_SEG} segments; piece 2-4 re-centred on their own pedestal, shifted to piece 1's level",
             f"  injection: A log-uniform {A_LO:g}-{A_HI:g} ADC (peak of the unit-peak bank template), t0 = population-weighted empirical data tmain + U(-{JITTER_NS:g}, {JITTER_NS:g}) ns, record = round(noise + A shape(t - t0))",
             f"  read-out: sample > module-median baseline + {TET:g} ADC (single sample; see validation); production chain = common.production_chain; relaxed fit = NSIGMA {RELAX_NSIGMA:g}, MIN_AMP {RELAX_MIN_AMP:g}, no precut, no A >= 10 cut",
             f"  decisive-test prior: data dN/dA slope {sdat:.2f} (15-60 ADC) -> primary A^-{prior_s:g}; also shown A^-1 (as injected), A^-2, A^-3", "",
             "Noise-stitching check (clean segments)"]
        for rt in RTS:
            nb = NBs[rt]
            L.append(f"  {rt:>15}: {nb['nseg']} segs, {100 * nb['frac_clean']:.1f} % clean, acf lag1..3 = {nb['acf'][1]:+.2f} {nb['acf'][2]:+.2f} {nb['acf'][3]:+.2f}, sigma {SCK[rt]['real_sigma']:.2f}; "
                     f"var(4-sum) straddle/inside: stitched {SCK[rt]['stitched']['ratio']:.3f}+-{SCK[rt]['stitched']['ratio_err']:.3f}, Gauss-ACF {SCK[rt]['Gauss-ACF']['ratio']:.3f}+-{SCK[rt]['Gauss-ACF']['ratio_err']:.3f}; noise sigma stitched {SCK[rt]['stitched']['sigma']:.2f} Gauss-ACF {SCK[rt]['Gauss-ACF']['sigma']:.2f}")
        L += ["", "DAQ criterion on real records (pass fraction, run of N consecutive samples > online pedestal + 10 ADC); the right criterion passes ~100 %:",
              f"  {'N':>2} {'online pedestal':<19} " + " ".join(f"{rt[:10]:>11}" for rt in RTS) + "   frac in [9,10) / [10,11) (first run type)"]
        for N in (1, 2, 3, 4):
            for k in ("module constant", "mean of first 3", "mean of first 4", "pipeline pedestal"):
                L.append(f"  {N:>2} {k:<19} " + " ".join(f"{100 * DV[rt][(N, k)]['pass_']:>10.1f}%" for rt in RTS) + f"   {100 * DV[RTS[0]][(N, k)]['p9']:.1f}% / {100 * DV[RTS[0]][(N, k)]['p10']:.1f}%")
        L += ["  (statistical error on every percentage <= 0.5 %: n = " + ", ".join(str(DV[rt]['n_rec']) for rt in RTS) + " records)",
              "  real records with raw peak (pipeline pedestal) < 10: " + ", ".join(f"{rt[:10]} {100 * DV[rt]['raw_lt10']:.2f}%" for rt in RTS),
              "  => the nominal NSAT = 4 is not what the DAQ delivered; a single sample above the module's pedestal + TET reproduces the records (~98.5 %), the remainder is likely (untested) the offset between the true online pedestal and the offline module median.",
              "", "Sanity: production_chain on real rows vs stored fits (|dA| < 0.2 ADC): " + ", ".join(f"{rt[:10]} {100 * CK[rt]['frac02']:.2f}% (max {CK[rt]['maxd']:.1f})" for rt in RTS)]
        text_page(pdf, "S2 toy injection: setup, noise source, DAQ validation", L, fs=7.5)
        page_validation(pdf, DV, NBs, SCK, RR, ARR, prior_s)
        page_vs_A(pdf, RR, None)
        page_acc(pdf, RR)
        page_dataplane(pdf, DP, prior_s)
        L = [f"Cumulative decomposition: median raw peak / fitted integral in integral windows (clean rows, injected A weighted to A^-{prior_s:g}); a no noise, b + noise max, c + DAQ read-out, d + production fit selection", ""]
        for rt in RTS:
            L.append(lc.RT_LABEL[rt])
            for b in range(WIN_EDGES.size - 1):
                L.append(f"  integral {WIN_EDGES[b]:g}-{WIN_EDGES[b + 1]:g}: " + "  ".join(f"{k} {WT[rt][k]['med'][b]:.4f}+-{WT[rt][k]['err'][b]:.4f}" for k in ("a", "b", "c", "d")) + f"   data {WT[rt]['data']['med'][b]:.4f}+-{WT[rt]['data']['err'][b]:.4f}")
            L.append("")
        L.append("Excess fraction over the flat value (each curve's own, 200-1000), windows 40-57 / 57-82 and pooled 40-82 (population weighted):")
        for rt in RTS:
            for key in ("toy_s1", "toy_s2", "toy_s3", "ar1"):
                if (rt, key) in EX:
                    e = EX[(rt, key)]
                    L.append(f"  {lc.RT_LABEL[rt]:>16} {key:>7}: pooled 40-82 data excess {e['md']:+.4f}+-{e['ed']:.4f}, toy {e['mt']:+.4f}+-{e['et']:.4f}, fraction {100 * e['frac']:.0f} +- {100 * e['frac_err']:.0f} %; windows " + ", ".join(f"{r['lo']:g}-{r['hi']:g}: {100 * r['frac']:.0f} +- {100 * r['frac_err']:.0f} %" for r in e["rows"]))
        text_page(pdf, "S2 decomposition and excess fraction", L, fs=8)
        L = []
        L += table_lines(pooled, "POOLED over the four run types (bootstrap errors); biases = median ratio - 1 in the true-A bin")
        L += ["", "raw bias   = median(raw peak / A, all injections) / median(noise-free sampled peak / A) - 1 (noise max)",
              "fit bias   = median(fitted A / A) - 1: 'all' relaxed-prune fit of injections where it found a pulse; 'kept' production fit of read-out + kept",
              "sel raw    = median(raw / A | read-out + kept) / median(raw / A | all) - 1;  sel fit = (1 + fit bias kept) / (1 + fit bias all) - 1",
              "total      = median(raw / fitted A | read-out + kept) / median(noise-free raw / A) - 1 : bias of the plotted ratio at fixed TRUE A",
              "readout, kept: acceptance fraction of the bin (Wilson-equivalent binomial error)"]
        text_page(pdf, "S2 bias decomposition table (true-A bins)", L, fs=6.6)
        for rt in RTS:
            sub = [r for r in tabs[rt]]
            text_page(pdf, f"S2 bias decomposition, {lc.RT_LABEL[rt]}", table_lines(sub, "per run type"), fs=6.6)
        pages_examples(pdf, RR, SS)
    tsv.write(out + ".tsv")
    log(f"[S2] wrote {out}.pdf / .tsv; total wall {time.time() - t_all:.0f} s")


if __name__ == "__main__":
    main()
