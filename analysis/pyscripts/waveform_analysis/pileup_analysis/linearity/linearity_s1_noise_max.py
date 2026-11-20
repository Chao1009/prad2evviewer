#!/usr/bin/env python3
"""linearity_s1_noise_max.py -- S1 of the raw-peak vs fitted-integral linearity study: is the upward bend of raw peak / integral at low integral the expected maximum of the noise?

    source setup_env.sh
    python3 waveform_analysis/pileup_analysis/linearity/linearity_s1_noise_max.py [--nrep 8] [--max-rows 100000] [--out <dir>]
    ->  linearity_S1_20261119.pdf / .tsv  and  cache/s1_mean_max_noise.npz / .tsv  (read by stage S3), cache/s1_*.npz

Inputs (linearity/cache, built by linearity_common.py extract): data_<rt> (stratified kept PbWO4 rows with waveforms, fit results, raw peak), noise_<rt> (first 30 samples of production records),
rec_24578 (random-trigger run).  PbWO4 (W*) modules only; run 24937 is not in the caches; default fit configuration only.
Raw peak = max over the WHOLE record (N = 100 samples) of (sample - pipeline pedestal), pedestal = pileup_rates.pedestal (clipped mean of the first 30 samples).  Integral = A_main I_m.

A. Noise, from the pedestal region (first 30 samples, the only unbiased noise window: the DAQ is zero suppressed, TET = 10 ADC above the per-channel pedestal, NSAT = 4 consecutive samples, NPED = 3, so
   every 100-sample record carries something above threshold).  Per run type and module: residual r = x - pedestal(record); a segment with any |r| > 5 sigma0 (sigma0 = module 1.4826 MAD, or the run-type
   value for modules with < 30 segments) is a pulse in the pedestal window: excluded and counted.  sigma(std) = sqrt(sum r^2 / (29 n_seg)) (29 = 30 samples minus the pedestal degree of freedom),
   sigma(MAD) = 1.4826 MAD(r) sqrt(30/29), lag-1/2 autocorrelations (sum r_i r_{i+k} / (30 - k)) / (sum r^2 / 30), excess kurtosis of r.  Same for the first 30 samples of run 24578.  Compared to the fit's sigma_ref.
   Errors: bootstrap over segments (200 draws).
B. <max r> over exactly N = 30 samples (data, with the pedestal taken from the same samples) vs  sigma sqrt(2 ln N),  the exact Gaussian expectation (iid N(0,1), pipeline pedestal on the first 30 samples,
   Monte Carlo) and the model (AR(1) with the measured sigma per module and the run-type lag-1 correlation, input rho tuned so that the simulated pedestal-subtracted segments reproduce the measured
   lag-1; ADC rounding with a random baseline fraction, sigma_continuous^2 = sigma^2 - 1/12) and the data-driven variants (block: records built from 3 measured 30-sample residual segments of the module + 10 samples of a fourth, keeps autocorrelation and tails, N=30 equals the measurement by construction; iid: single samples resampled, inflated by sqrt(30/29),
   modules with >= 200 segments; else the run-type standardised residuals x sigma_module).  The same simulated records give N = 100 (whole record).  The weights are the segment counts (random production records).
   Modules with < 30 clean segments use the run-type pooled sigma.  Error of a run-type scalar: Monte-Carlo error and the relative sigma error in quadrature.
C. Prediction of the raw peak: clean data rows (per integral stratum at most `cap` rows, cap chosen so that the total <= --max-rows, i.e. stratified like the data), each with --nrep independent noise
   realisations: record = A_main shape_m(4 i - t0_main) + AR(1) noise (module sigma, run-type rho), rounded, pipeline pedestal on the first 30 samples, predicted raw peak = max_i (record_i - ped).
   Also noise-free  max_i A shape(4 i - t0)  (phase dependent) and naive  A tpl_max + <max noise N=100> (data-driven run-type value).  Median ratio raw/integral per integral stratum (EDGES) for data (all clean
   rows), simulation, noise-free, naive; residual = data - simulation with the errors in quadrature; the fraction of the low-integral excess over the plateau (integral >= 200) reproduced by the simulation.
   CAVEAT: the fitted A is treated as the true amplitude: this ignores the correlation between the noise that raised the raw maximum and the fitted A (S2 tests it with toy injections) and the DAQ
   readout threshold selection; the residual is all that can be claimed.
D. Tables: .tsv (long format: table, run_type, key, quantity, value, value_err, n) and a text page.  PDF: 1 noise, 2 noise maximum, 3 page (a) overlay, 4 ratio curves and residuals, 5 table text,
   6-9 examples (10 low-integral clean hits per run type, fixed seed).
Seeds are fixed; the run takes about 10 minutes.
"""
from __future__ import annotations

import sys
import time
import argparse
import textwrap
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import linearity_common as C                            # noqa: E402  (sets the PILEUP_* switches to their defaults)
import numpy as np                                      # noqa: E402
import matplotlib                                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                         # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages    # noqa: E402
from matplotlib.colors import LogNorm                   # noqa: E402
from scipy.signal import lfilter                        # noqa: E402
from scipy.ndimage import gaussian_filter               # noqa: E402

pr = C.pr_module()
plt.rcdefaults()
RTS, EDGES, CACHE = C.RTS, C.EDGES, C.CACHE
STAMP = "20261119"
SEED = 20261119
NS, NPED = 100, 30
MIN_SEG_MOD = 30                                         # modules with >= this many clean segments get their own sigma
MIN_SEG_POOL = 200                                       # ... and their own residual pool (data-driven variant)
NSIM_MOD, NSIM_REST = 1500, 20000                        # simulated records per sigma group
NSIGMA_CUT = 5.0
PLATEAU = 200.0
LOWPOOL = 100.0
MIN_BIN = 20
COL = dict(zip(RTS, ["tab:blue", "tab:orange", "tab:green", "tab:red"]))
ROWS = []                                                # long-format table rows (table, run_type, key, quantity, value, err, n)


def add(table, rt, key, quantity, value, err=np.nan, n=0):
    ROWS.append((table, rt, str(key), quantity, float(value), float(err), int(n)))


# ------------------------------------------------------------------------------------------------------------ noise statistics
def resid(x):
    x = np.asarray(x)
    return x.astype(np.float32) - pr.pedestal(x)[:, None]


def seg_sums(r):
    """per-segment sums [n, 5]: sum r^2, sum r^4, sum r_i r_{i+1}, sum r_i r_{i+2}, and the sample count"""
    return np.stack([(r * r).sum(1), (r ** 4).sum(1), (r[:, 1:] * r[:, :-1]).sum(1), (r[:, 2:] * r[:, :-2]).sum(1)], axis=1).astype(np.float64)


def stats_from_sums(s, n):
    """(sigma_std, rho1, rho2, excess kurtosis) from the summed seg_sums s and the number of segments n"""
    v = s[0] / (NPED * n)
    return np.array([np.sqrt(s[0] / ((NPED - 1) * n)), (s[2] / ((NPED - 1) * n)) / v, (s[3] / ((NPED - 2) * n)) / v, (s[1] / (NPED * n)) / v ** 2 - 3.0])


def noise_stats(r, nboot=200, seed=3):
    """dict of value / error arrays [sigma_std, rho1, rho2, kurt] of residual segments r [n, 30] (segment bootstrap) and the MAD sigma with its error"""
    n = r.shape[0]
    ss = seg_sums(r)
    val = stats_from_sums(ss.sum(0), n)
    rng = np.random.default_rng(seed)
    bs = np.array([stats_from_sums(ss[rng.integers(0, n, n)].sum(0), n) for _ in range(nboot)])
    a = np.abs(r).ravel()
    med, merr = C.median_err(a, seed=seed)
    f = 1.4826 * np.sqrt(NPED / (NPED - 1.0))
    return dict(val=val, err=bs.std(0), mad=f * med, mad_err=f * merr, n=n)


def analyse_noise(x, mi, pw):
    """x [n, 30] pedestal-region samples of records of modules mi.  Returns dict(r clean residuals, mi clean, n_all, n_contaminated, sigma_rt_mad, per-module sigma arrays)"""
    r = resid(x)
    mi = mi.astype(np.int64)
    sig_rt = 1.4826 * np.median(np.abs(r)) * np.sqrt(NPED / (NPED - 1.0))
    nm = pw.size
    cnt = np.bincount(mi, minlength=nm)
    s0 = np.full(nm, sig_rt)
    for m in np.nonzero(cnt >= MIN_SEG_MOD)[0]:
        s0[m] = 1.4826 * np.median(np.abs(r[mi == m])) * np.sqrt(NPED / (NPED - 1.0))
    contam = (np.abs(r) > NSIGMA_CUT * s0[mi][:, None]).any(1)
    return dict(r=r[~contam], mi=mi[~contam], n_all=int(r.shape[0]), n_contam=int(contam.sum()), sig_rt_mad=sig_rt, s0=s0)


def module_sigma(r, mi, nm):
    """(count, sigma_std) per module from clean residual segments; sigma nan below MIN_SEG_MOD segments"""
    cnt = np.bincount(mi, minlength=nm)
    s2 = np.bincount(mi, weights=(r * r).sum(1), minlength=nm)
    with np.errstate(all="ignore"):
        sg = np.where(cnt >= MIN_SEG_MOD, np.sqrt(s2 / ((NPED - 1) * np.maximum(cnt, 1))), np.nan)
    return cnt, sg


# ------------------------------------------------------------------------------------------------------------ noise simulation
def ar1_unit(n, ns, rho, rng):
    """unit-variance AR(1) Gaussian noise [n, ns] (stationary start)"""
    e = rng.standard_normal((n, ns))
    if rho == 0.0:
        return e
    s = np.sqrt(1.0 - rho * rho)
    e[:, 0] /= s
    return lfilter([s], [1.0, -rho], e, axis=1)


def sim_noise(sig, rho, rng, ns=NS, rounding=True, pool=None, pulse=None):
    """Simulated records [n, ns] (float, ADC) for sigma per record sig [n]: baseline 100 + U(0,1), AR(1) Gaussian noise (rho) or iid draws from `pool` [n] (per-record pool not supported: one pool for all),
    optional pulse [n, ns] added, rounded to integers when rounding (sigma_continuous^2 = sigma^2 - 1/12)."""
    n = sig.shape[0]
    sc = np.sqrt(np.maximum(sig ** 2 - (1.0 / 12.0 if rounding else 0.0), 0.04)) if pool is None else np.ones(n)
    z = ar1_unit(n, ns, rho, rng) if pool is None else pool[rng.integers(0, pool.size, (n, ns))] * (np.sqrt(NPED / (NPED - 1.0)))
    y = 100.0 + rng.random((n, 1)) + sc[:, None] * z if pool is None else 100.0 + rng.random((n, 1)) + z
    if pulse is not None:
        y = y + pulse
    return np.round(y) if rounding else y


def peak_max(y):
    """(max over the first 30 samples, max over all samples) of y - pipeline pedestal"""
    r = y - pr.pedestal(y)[:, None]
    return r[:, :NPED].max(1), r.max(1)


def tune_rho(sig, rho_meas, rho2_meas, rng, n=40000):
    """input AR(1) rho so that the simulated, pedestal-subtracted, rounded 30-sample segments reproduce the measured lag-1 estimate (secant-free fixed-point steps); returns (rho_in, sim rho1, sim rho2)"""
    rho = rho_meas
    for _ in range(6):
        y = sim_noise(np.full(n, sig), rho, rng, ns=NPED)
        s = stats_from_sums(seg_sums(resid(y)).sum(0), n)
        rho = float(np.clip(rho + (rho_meas - s[1]), -0.9, 0.9))
    return rho, s[1], s[2]


# ------------------------------------------------------------------------------------------------------------ B: noise maximum
def noise_max_block(rt, an, pw, rho_in, rng):
    """Everything of part B for one run type; returns dict"""
    nm = pw.size
    r, mi = an["r"], an["mi"]
    cnt, sgm = module_sigma(r, mi, nm)
    nclean = r.shape[0]
    sig_rt = float(np.sqrt((r * r).sum() / ((NPED - 1) * nclean)))
    sig_eff = np.where(np.isfinite(sgm), sgm, sig_rt)
    own = np.nonzero(cnt >= MIN_SEG_MOD)[0]
    rest = int(cnt[~np.isin(np.arange(nm), own)].sum())
    # standardised pool of the run type (residual / its module sigma_eff)
    zpool = (r / sig_eff[mi][:, None]).ravel()
    zseg = (r / sig_eff[mi][:, None])[rng.integers(0, r.shape[0], min(r.shape[0], 100000))]      # standardised segments for block resampling
    zpool = zpool[rng.integers(0, zpool.size, min(zpool.size, 600000))]
    groups = [(int(m), float(sgm[m]), int(cnt[m])) for m in own] + [(-1, sig_rt, rest)]
    W = np.array([g[2] for g in groups], float)
    W /= W.sum()
    res = dict(groups=groups, W=W)
    for name in ("ar1", "dd", "ddi"):
        res[name] = np.zeros((len(groups), 4))          # mean max30, err, mean max100, err
    for gi, (m, sg, c) in enumerate(groups):
        nsim = NSIM_REST if m < 0 else NSIM_MOD
        y = sim_noise(np.full(nsim, sg), rho_in, rng)
        a, b = peak_max(y)
        res["ar1"][gi] = [a.mean(), a.std() / np.sqrt(nsim), b.mean(), b.std() / np.sqrt(nsim)]
        if m >= 0 and c >= MIN_SEG_POOL:
            pool = r[mi == m].ravel().astype(np.float64)
        else:
            pool = zpool * sg
        y = sim_noise(np.full(nsim, sg), 0.0, rng, rounding=False, pool=pool)
        a, b = peak_max(y)
        res["ddi"][gi] = [a.mean(), a.std() / np.sqrt(nsim), b.mean(), b.std() / np.sqrt(nsim)]
        # block resampling (keeps autocorrelation and tails): record = segment 1 as measured (pedestal-subtracted) + 2 more segments + 10 samples of a fourth (inflated by sqrt(30/29))
        seg = r[mi == m].astype(np.float64) if (m >= 0 and c >= MIN_SEG_POOL) else zseg.astype(np.float64) * sg
        ix = rng.integers(0, seg.shape[0], (nsim, 4))
        infl = np.sqrt(NPED / (NPED - 1.0))
        a = seg[ix[:, 0]].max(1)
        b = np.maximum(a, np.maximum(infl * seg[ix[:, 1]].max(1), np.maximum(infl * seg[ix[:, 2]].max(1), infl * seg[ix[:, 3], :10].max(1))))
        res["dd"][gi] = [a.mean(), a.std() / np.sqrt(nsim), b.mean(), b.std() / np.sqrt(nsim)]
    sigw = float((W * np.array([g[1] for g in groups])).sum())
    res.update(sig_pool=sig_rt, sig_w=sigw, cnt=cnt, sgm=sgm, sig_eff=sig_eff)
    # measured N = 30
    m30 = r.max(1)
    res["meas30"] = (float(m30.mean()), float(m30.std() / np.sqrt(m30.size)), m30.size)
    res["m30_seg"], res["mi_seg"] = m30, mi
    res["zseg"] = zseg
    return res


def gauss_exact(rng, n=400000):
    """exact iid Gaussian: mean max over first 30 / over 100 samples after the pipeline pedestal, per unit sigma (sigma = 1.0; the pedestal clipping is scale free for sigma >~ 0.5)"""
    y = rng.standard_normal((n, NS)) * 1.0 + 100.0
    a, b = peak_max(y)
    return (a.mean(), a.std() / np.sqrt(n)), (b.mean(), b.std() / np.sqrt(n))


def wsum(res, key, col):
    return float((res["W"] * res[key][:, col]).sum()), float(np.sqrt((res["W"] ** 2 * res[key][:, col + 1] ** 2).sum()))


# ------------------------------------------------------------------------------------------------------------ C: prediction
def stratified_pick(clean_idx, stratum, maxrows, rng):
    """rows of clean_idx with at most `cap` per stratum, total <= maxrows"""
    cnt = np.bincount(stratum[clean_idx], minlength=EDGES.size - 1)
    lo, hi = 1, int(cnt.max())
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if np.minimum(cnt, mid).sum() <= maxrows:
            lo = mid
        else:
            hi = mid - 1
    cap = lo
    out = []
    for b in range(EDGES.size - 1):
        ix = clean_idx[stratum[clean_idx] == b]
        out.append(ix if ix.size <= cap else rng.choice(ix, cap, replace=False))
    return np.sort(np.concatenate(out)), cap


def predict_rows(S, d, rows, sig_row, rho_in, nrep, mm_dd, zseg, rng, chunk=20000):
    """raw peak simulation for data rows `rows`: returns dict(sim [n, nrep], nofree [n], naive [n], tplmax [n])"""
    bank = S["bank"]
    n = rows.size
    sim = np.zeros((n, nrep), np.float32)
    simdd = np.zeros((n, nrep), np.float32)
    infl = np.sqrt(NPED / (NPED - 1.0))
    nofree = np.zeros(n, np.float32)
    tplmax = np.zeros(n, np.float32)
    tt = DT_NS * np.arange(NS, dtype=np.float64)
    for s in range(0, n, chunk):
        ix = rows[s:s + chunk]
        rowb = bank.row[d["midx"][ix].astype(np.int64)]
        shp = bank.shape(rowb[:, None], tt[None, :] - d["tmain"][ix].astype(np.float64)[:, None], np.float64)
        pulse = d["amain"][ix][:, None] * shp
        nofree[s:s + chunk] = pulse.max(1)
        lut = bank.lut.reshape(-1, bank.n)
        tplmax[s:s + chunk] = d["amain"][ix] * lut[rowb].max(1)
        for k in range(nrep):
            y = sim_noise(sig_row[s:s + chunk], rho_in, rng, pulse=pulse)
            sim[s:s + chunk, k] = (y - pr.pedestal(y)[:, None]).max(1)
            # variant: noise = measured pedestal-subtracted segments (run-type standardised x sigma_row), blocks 30 + 30 + 30 + 10 samples, added to the pulse, no rounding / pedestal step
            ix = rng.integers(0, zseg.shape[0], (pulse.shape[0], 4))
            nz = np.concatenate([zseg[ix[:, 0]], infl * zseg[ix[:, 1]], infl * zseg[ix[:, 2]], infl * zseg[ix[:, 3], :10]], axis=1) * sig_row[s:s + chunk, None]
            simdd[s:s + chunk, k] = (pulse + nz).max(1)
    naive = tplmax + mm_dd
    return dict(sim=sim, simdd=simdd, nofree=nofree, naive=naive.astype(np.float32), tplmax=tplmax)


DT_NS = 4.0


def med_rep(x, V, edges, min_n=MIN_BIN, nboot=100, seed=5):
    """per bin of x: median of the pooled replicated values V [n, R] and the bootstrap (over rows) error"""
    nb = edges.size - 1
    med, err, n = np.full(nb, np.nan), np.full(nb, np.nan), np.zeros(nb, np.int64)
    ib = np.clip(np.searchsorted(edges, x, side="right") - 1, -1, nb)
    rng = np.random.default_rng(seed)
    for b in range(nb):
        v = V[ib == b]
        n[b] = v.shape[0]
        if v.shape[0] >= min_n:
            med[b] = np.median(v)
            idx = rng.integers(0, v.shape[0], (nboot, v.shape[0]))
            err[b] = np.median(v[idx].reshape(nboot, -1), axis=1).std()
    return med, err, n


def wmedian(v, w):
    o = np.argsort(v)
    cw = np.cumsum(w[o])
    return float(v[o][np.searchsorted(cw, 0.5 * cw[-1])])


def wmedian_strat(strat, V, w, nboot=200, seed=8):
    """population-weighted median of V [n, R] (rows with weights w [n], strata strat [n]; each replica carries its row's weight) and its stratified bootstrap error (rows resampled within strata)"""
    R_ = V.shape[1]
    v0 = V.ravel()
    med = wmedian(v0, np.repeat(w, R_))
    rng = np.random.default_rng(seed)
    groups = [np.nonzero(strat == b)[0] for b in np.unique(strat)]
    bs = []
    for _ in range(nboot):
        ix = np.concatenate([g[rng.integers(0, g.size, g.size)] for g in groups])
        bs.append(wmedian(V[ix].ravel(), np.repeat(w[ix], R_)))
    return med, float(np.std(bs))


def single_median(x, V, lo, hi, nboot=100, seed=6):
    sel = (x >= lo) & (x < hi)
    v = V[sel]
    if v.shape[0] < MIN_BIN:
        return np.nan, np.nan, int(v.shape[0])
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, v.shape[0], (nboot, v.shape[0]))
    return float(np.median(v)), float(np.median(v[idx].reshape(nboot, -1), axis=1).std()), int(v.shape[0])


# ------------------------------------------------------------------------------------------------------------ pages
PNG = []


def save(pdf, fig):
    pdf.savefig(fig)
    if PNG:
        fig.savefig(f"{PNG[0]}/page_{len(list(Path(PNG[0]).glob('page_*.png'))):02d}.png", dpi=70)


def fmt(v, e, p=3):
    return f"{v:.{p}f} +- {e:.{p}f}"


def page_text(pdf, title, lines, size=7.5):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.04, 0.965, title, fontsize=12, weight="bold", va="top")
    fig.text(0.04, 0.93, "\n".join(lines), fontsize=size, family="monospace", va="top")
    save(pdf, fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nrep", type=int, default=8, help="independent noise realisations per data row (default 8)")
    ap.add_argument("--max-rows", type=int, default=100000, help="maximum clean data rows per run type for the simulation (stratified)")
    ap.add_argument("--out", default=str(HERE), help="output directory of the pdf / tsv")
    ap.add_argument("--no-examples", action="store_true")
    ap.add_argument("--png", default="", help="also write each page as a low-resolution png into this directory (checking)")
    args = ap.parse_args()
    out = Path(args.out)
    if args.png:
        PNG.append(args.png)
    t_start = time.time()
    rng = np.random.default_rng(SEED)

    S0 = {rt: C.rt_setup(rt, C.RT_RUNS[rt][0]) for rt in RTS}
    pw = S0[RTS[0]]["pwo4"]
    names = S0[RTS[0]]["names"]
    for rt in RTS:
        assert np.array_equal(S0[rt]["pwo4"], pw)
    nm = pw.size
    pw_idx = np.nonzero(pw)[0]
    print(f"[S1] setup done, {pw_idx.size} PbWO4 modules, {time.time() - t_start:.0f} s", flush=True)

    # ---------------------------------------------------------------- A, B
    NA, NB = {}, {}
    gx = gauss_exact(rng)
    print(f"[S1] exact Gaussian unit sigma: <max30> {gx[0][0]:.4f} +- {gx[0][1]:.4f}, <max100> {gx[1][0]:.4f} +- {gx[1][1]:.4f}", flush=True)
    for rt in RTS:
        nz = C.load_cache("noise", rt)
        pwm = pw[nz["midx"].astype(np.int64)]
        an = analyse_noise(nz["x"][pwm], nz["midx"][pwm], pw)
        st = noise_stats(an["r"])
        an["stats"] = st
        rho_in, sr1, sr2 = tune_rho(float(st["val"][0]), float(st["val"][1]), float(st["val"][2]), rng)
        an.update(rho_in=rho_in, sim_rho1=sr1, sim_rho2=sr2)
        NA[rt] = an
        NB[rt] = noise_max_block(rt, an, pw, rho_in, rng)
        sref = S0[rt]["sig_ref"]
        an["sig_ref_w"] = float(np.mean(sref[an["mi"]]))
        print(f"[S1] {rt}: {an['n_all']} seg, contaminated {an['n_contam']}, sigma std {st['val'][0]:.4f} mad {st['mad']:.4f} sigma_ref {an['sig_ref_w']:.4f} rho1 {st['val'][1]:.3f} rho_in {rho_in:.3f} "
              f"max30 meas {NB[rt]['meas30'][0]:.3f} ar1 {wsum(NB[rt], 'ar1', 0)[0]:.3f} dd {wsum(NB[rt], 'dd', 0)[0]:.3f} {time.time() - t_start:.0f} s", flush=True)

    # run 24578
    z = C.load_cache("rec_24578")
    m578 = pw[z["midx"].astype(np.int64)]
    A578 = {}
    for lab, sel in (("bits0", m578 & (z["bits"] == 0)), ("all", m578)):
        a = analyse_noise(z["wf"][sel][:, :NPED], z["midx"][sel], pw)
        a["stats"] = noise_stats(a["r"])
        m30 = a["r"].max(1)
        a["max30"] = (float(m30.mean()), float(m30.std() / np.sqrt(m30.size)))
        A578[lab] = a
        print(f"[S1] 24578 {lab}: {a['n_all']} seg, contaminated {a['n_contam']}, sigma {a['stats']['val'][0]:.4f}, rho1 {a['stats']['val'][1]:.3f}, max30 {a['max30'][0]:.3f}", flush=True)

    # tables A, B and the stage-S3 file
    sig_form = {N: np.sqrt(2.0 * np.log(N)) for N in (30, 100)}
    mm = {}
    for rt in RTS:
        an, nb, st = NA[rt], NB[rt], NA[rt]["stats"]
        n = st["n"]
        for i, q in enumerate(("sigma_std", "rho1", "rho2", "excess_kurtosis")):
            add("noise_pooled", rt, "all", q, st["val"][i], st["err"][i], n)
        add("noise_pooled", rt, "all", "sigma_mad", st["mad"], st["mad_err"], n)
        add("noise_pooled", rt, "all", "sigma_ref_fit", an["sig_ref_w"], 0.0, n)
        add("noise_pooled", rt, "all", "contaminated_fraction", an["n_contam"] / an["n_all"], np.sqrt(an["n_contam"] / an["n_all"] * (1 - an["n_contam"] / an["n_all"]) / an["n_all"]), an["n_all"])
        add("noise_pooled", rt, "all", "rho_in_ar1", an["rho_in"], 0.0, n)
        add("noise_pooled", rt, "all", "sim_rho1", an["sim_rho1"], 0.0, n)
        for gi, (m, sg, c) in enumerate(nb["groups"]):
            if m >= 0:
                add("noise_module", rt, names[m], "sigma_std", sg, sg / np.sqrt(2.0 * (NPED - 1) * c), c)
                add("noise_module", rt, names[m], "sigma_ref_fit", S0[rt]["sig_ref"][m], 0.0, c)
                mk = nb["mi_seg"] == m
                add("max_N30_module", rt, names[m], "measured", nb["m30_seg"][mk].mean(), nb["m30_seg"][mk].std() / np.sqrt(mk.sum()), mk.sum())
                add("max_N30_module", rt, names[m], "model_ar1", nb["ar1"][gi, 0], nb["ar1"][gi, 1], c)
        # N = 30, 100 versions
        sw, sw_err = nb["sig_w"], nb["sig_w"] * (st["err"][0] / st["val"][0])
        vals = {}
        for N, ci in ((30, 0), (100, 2)):
            ge = gx[0] if N == 30 else gx[1]
            vals[N] = {"formula": (sw * sig_form[N], sw_err * sig_form[N]), "gauss_exact": (sw * ge[0], np.hypot(sw * ge[1], sw_err * ge[0])),
                       "ar1": wsum(nb, "ar1", ci), "datadriven": wsum(nb, "dd", ci), "datadriven_iid": wsum(nb, "ddi", ci)}
            for k in ("ar1", "datadriven", "datadriven_iid"):
                v, e = vals[N][k]
                vals[N][k] = (v, np.hypot(e, v * st["err"][0] / st["val"][0]))
            for k, (v, e) in vals[N].items():
                add(f"max_N{N}", rt, "pooled", k, v, e, nb["meas30"][2])
        add("max_N30", rt, "pooled", "measured", nb["meas30"][0], nb["meas30"][1], nb["meas30"][2])
        mm[rt] = vals
    sref_ratio = {}
    for lab, a in A578.items():
        st = a["stats"]
        for i, q in enumerate(("sigma_std", "rho1", "rho2", "excess_kurtosis")):
            add("noise_24578", lab, "all", q, st["val"][i], st["err"][i], st["n"])
        add("noise_24578", lab, "all", "sigma_mad", st["mad"], st["mad_err"], st["n"])
        add("noise_24578", lab, "all", "contaminated_fraction", a["n_contam"] / a["n_all"], np.sqrt(a["n_contam"] / a["n_all"] * (1 - a["n_contam"] / a["n_all"]) / a["n_all"]), a["n_all"])
        add("noise_24578", lab, "all", "mean_max30", a["max30"][0], a["max30"][1], st["n"])

    # stage S3 file: modules = PbWO4 midx
    rts_arr = np.array(RTS)
    sigma_mod = np.full((len(RTS), pw_idx.size), np.nan)
    nseg_mod = np.zeros((len(RTS), pw_idx.size), np.int64)
    mmod = np.zeros((len(RTS), pw_idx.size))
    mrt, mrt_err = np.zeros(len(RTS)), np.zeros(len(RTS))
    sig_pool_rt = np.zeros(len(RTS))
    for ri, rt in enumerate(RTS):
        nb = NB[rt]
        mrt[ri], mrt_err[ri] = mm[rt][100]["datadriven"]
        sig_pool_rt[ri] = nb["sig_pool"]
        sigma_mod[ri] = nb["sgm"][pw_idx]
        nseg_mod[ri] = nb["cnt"][pw_idx]
        mmod[ri] = mrt[ri]
        for gi, (m, sg, c) in enumerate(nb["groups"]):
            if m >= 0 and c >= MIN_SEG_POOL:
                mmod[ri, np.searchsorted(pw_idx, m)] = nb["dd"][gi, 2]
    np.savez_compressed(CACHE / "s1_mean_max_noise.npz", rts=rts_arr, midx=pw_idx.astype(np.int32), names=names[pw_idx].astype(str), sigma_module=sigma_mod, n_seg_module=nseg_mod,
                        mean_max_N100_module=mmod, mean_max_N100_rt=mrt, mean_max_N100_rt_err=mrt_err, sigma_pooled_rt=sig_pool_rt,
                        mean_max_N100_rt_gauss_exact=np.array([mm[rt][100]["gauss_exact"][0] for rt in RTS]), mean_max_N100_rt_formula=np.array([mm[rt][100]["formula"][0] for rt in RTS]),
                        mean_max_N100_rt_ar1=np.array([mm[rt][100]["ar1"][0] for rt in RTS]))
    with open(CACHE / "s1_mean_max_noise.tsv", "w") as f:
        f.write("run_type\tscope\tvalue\terr\tn\n")
        for ri, rt in enumerate(RTS):
            f.write(f"{rt}\tsigma_pooled\t{sig_pool_rt[ri]:.5f}\t{NA[rt]['stats']['err'][0]:.5f}\t{NA[rt]['stats']['n']}\n")
            for k in ("formula", "gauss_exact", "ar1", "datadriven", "datadriven_iid"):
                f.write(f"{rt}\trt_N100_{k}\t{mm[rt][100][k][0]:.5f}\t{mm[rt][100][k][1]:.5f}\t{NA[rt]['stats']['n']}\n")
            for j, m in enumerate(pw_idx):
                if nseg_mod[ri, j] >= MIN_SEG_MOD:
                    f.write(f"{rt}\tmodule:{names[m]}\t{mmod[ri, j]:.5f}\t{np.nan if nseg_mod[ri, j] < MIN_SEG_POOL else NB[rt]['dd'][[g[0] for g in NB[rt]['groups']].index(int(m)), 3]:.5f}\t{nseg_mod[ri, j]}\n")

    # ---------------------------------------------------------------- C
    CR = {}
    for rt in RTS:
        d = C.load_cache("data", rt)
        S = S0[rt]
        w = C.row_weights(rt, d)
        clean = d["clean"]
        rows, cap = stratified_pick(np.nonzero(clean)[0], d["stratum"].astype(np.int64), args.max_rows, rng)
        sig_row = np.where(np.isfinite(NB[rt]["sgm"][d["midx"][rows].astype(np.int64)]), NB[rt]["sgm"][d["midx"][rows].astype(np.int64)], NB[rt]["sig_pool"])
        P = predict_rows(S, d, rows, sig_row, NA[rt]["rho_in"], args.nrep, mm[rt][100]["datadriven"][0], NB[rt]["zseg"], rng)
        integ = d["integral"][rows]
        im = d["im"][rows].astype(np.float64)
        R = dict(d=d, w=w, rows=rows, cap=cap, P=P, S=S)
        ci = np.nonzero(clean)[0]
        xi = d["integral"][ci]
        R["data"] = C.binned_median(xi, d["raw"][ci] / xi, EDGES, MIN_BIN)
        for k, V in (("sim", P["sim"] / integ[:, None]), ("simdd", P["simdd"] / integ[:, None]), ("nofree", (P["nofree"] / integ)[:, None]), ("naive", (P["naive"] / integ)[:, None])):
            R[k] = med_rep(integ, V, EDGES)
        R["integ_sub"] = integ
        # identity check: noise-free ratio x I_m = max_i shape
        chk = np.abs((P["nofree"] / integ) * im - P["nofree"] / d["amain"][rows]).max()
        R["id_check"] = float(chk)
        # plateau and low pool
        R["plat"] = dict(data=C.median_err(d["raw"][ci][xi >= PLATEAU] / xi[xi >= PLATEAU], seed=2),
                         sim=single_median(integ, P["sim"] / integ[:, None], PLATEAU, 1e9)[:2], simdd=single_median(integ, P["simdd"] / integ[:, None], PLATEAU, 1e9)[:2], nofree=single_median(integ, (P["nofree"] / integ)[:, None], PLATEAU, 1e9)[:2])
        # integral < LOWPOOL pool, population weighted: data rows by row_weights (population rows / sampled rows of their stratum), simulation rows by population clean rows / simulated rows per stratum
        sel = xi < LOWPOOL
        st_d = d["stratum"][ci][sel].astype(int)
        tot_clean = np.load(CACHE / f"strata_{rt}.npz")["tot"].sum(axis=0)[0]
        st_s = d["stratum"][rows].astype(int)
        w_s = tot_clean[st_s] / np.maximum(np.bincount(st_s, minlength=tot_clean.size)[st_s], 1)
        ss = integ < LOWPOOL
        R["low"] = dict(data=wmedian_strat(st_d, (d["raw"][ci][sel] / xi[sel])[:, None], w[ci][sel]),
                        sim=wmedian_strat(st_s[ss], (P["sim"] / integ[:, None])[ss], w_s[ss]), simdd=wmedian_strat(st_s[ss], (P["simdd"] / integ[:, None])[ss], w_s[ss]),
                        nofree=wmedian_strat(st_s[ss], (P["nofree"] / integ)[ss][:, None], w_s[ss]))
        CR[rt] = R
        print(f"[S1] {rt}: {ci.size} clean rows, sim on {rows.size} rows (cap {cap}/stratum) x {args.nrep}, id check {chk:.2e}, {time.time() - t_start:.0f} s", flush=True)

    # table rows C, explained fraction
    summary = {}
    for rt in RTS:
        R = CR[rt]
        dm, de = R["data"]["med"], R["data"]["err"]
        for b in range(EDGES.size - 1):
            n = int(R["data"]["n"][b])
            key = f"{b:02d}:{EDGES[b]:.0f}-{EDGES[b + 1]:.0f}"
            add("bins", rt, key, "n_clean_rows", n, 0, n)
            if not np.isfinite(dm[b]):
                continue
            add("bins", rt, key, "integral_median", R["data"]["xmed"][b], 0, n)
            selb = R["d"]["clean"] & (R["d"]["stratum"] == b)
            add("bins", rt, key, "Im_median", *C.median_err(R["d"]["im"][selb], seed=4), int(selb.sum()))
            add("bins", rt, key, "ratio_data", dm[b], de[b], n)
            if np.isfinite(R["sim"][0][b]):
                add("bins", rt, key, "ratio_sim", R["sim"][0][b], R["sim"][1][b], int(R["sim"][2][b]))
                add("bins", rt, key, "ratio_simdd", R["simdd"][0][b], R["simdd"][1][b], int(R["simdd"][2][b]))
                add("bins", rt, key, "residual_data_minus_simdd", dm[b] - R["simdd"][0][b], np.hypot(de[b], R["simdd"][1][b]), n)
                add("bins", rt, key, "ratio_nofree", R["nofree"][0][b], R["nofree"][1][b], int(R["nofree"][2][b]))
                add("bins", rt, key, "ratio_naive", R["naive"][0][b], R["naive"][1][b], int(R["naive"][2][b]))
                add("bins", rt, key, "residual_data_minus_sim", dm[b] - R["sim"][0][b], np.hypot(de[b], R["sim"][1][b]), n)
        pl = R["plat"]
        add("plateau", rt, f">={PLATEAU:.0f}", "ratio_data", *pl["data"])
        add("plateau", rt, f">={PLATEAU:.0f}", "ratio_sim", *pl["sim"])
        add("plateau", rt, f">={PLATEAU:.0f}", "ratio_nofree", *pl["nofree"])
        add("plateau", rt, f">={PLATEAU:.0f}", "ratio_simdd", *pl["simdd"])
        add("plateau", rt, f"<{LOWPOOL:.0f} pop-weighted", "ratio_simdd", *R["low"]["simdd"])
        add("plateau", rt, f"<{LOWPOOL:.0f} pop-weighted", "ratio_data", *R["low"]["data"])
        add("plateau", rt, f"<{LOWPOOL:.0f} pop-weighted", "ratio_sim", *R["low"]["sim"])
        add("plateau", rt, f"<{LOWPOOL:.0f} pop-weighted", "ratio_nofree", *R["low"]["nofree"])
        # fraction of the excess explained (variant nofree: module/phase mix only, no noise; sim: AR(1) noise; simdd: measured-segment noise)
        fr = []
        valid = np.nonzero(np.isfinite(dm) & np.isfinite(R["sim"][0]))[0]
        for var in ("nofree", "sim", "simdd"):
            labs = [(f"{var} bin{b:02d}:{EDGES[b]:.0f}-{EDGES[b + 1]:.0f}", dm[b], de[b], R[var][0][b], R[var][1][b]) for b in valid[:2]]
            labs.append((f"{var} integral<{LOWPOOL:.0f} pop-weighted", *R["low"]["data"], *R["low"][var]))
            for lab, dv, dE, sv, sE in labs:
                ex_d = dv - pl["data"][0]
                ex_s = sv - pl[var][0]
                e_d = np.hypot(dE, pl["data"][1])
                e_s = np.hypot(sE, pl[var][1])
                if np.isfinite(ex_d) and abs(ex_d) > 0:
                    f = ex_s / ex_d
                    fe = abs(f) * np.hypot(e_s / ex_s if ex_s != 0 else 0, e_d / ex_d)
                else:
                    f, fe = np.nan, np.nan
                add("explained", rt, lab, "excess_data", ex_d, e_d)
                add("explained", rt, lab, "excess_sim", ex_s, e_s)
                add("explained", rt, lab, "fraction_explained", f, fe)
                fr.append((lab, ex_d, e_d, ex_s, e_s, f, fe))
        summary[rt] = fr

    # ---------------------------------------------------------------- TSV
    with open(out / f"linearity_S1_{STAMP}.tsv", "w") as f:
        f.write("table\trun_type\tkey\tquantity\tvalue\tvalue_err\tn\n")
        for r in ROWS:
            f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.6g}\t{r[5]:.6g}\t{r[6]}\n")

    # ---------------------------------------------------------------- PDF
    pdf = PdfPages(out / f"linearity_S1_{STAMP}.pdf")
    # page 1: noise
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.04, 0.97, "S1 (1): measured noise in the pedestal region (PbWO4)", fontsize=12, weight="bold", va="top")
    txt = ("Raw peak = max over the WHOLE record, N = 100 samples, of (sample - pedestal); pedestal = clipped mean of the first 30 samples.\n"
           "The DAQ is zero suppressed (daq_config fadc250_waveform.firmware: TET = 10 ADC above the per-channel pedestal, NSAT = 4 consecutive samples, NPED = 3):\n"
           "every record in production data and in the random-trigger run 24578 contains something above threshold (97.6 % of the 24578 events are empty), so no unbiased pulse-free\n"
           "100-sample record exists.  The first 30 samples of each record are the only unbiased noise window; the noise maximum is measured there (N = 30) and extrapolated to N = 100 by simulation.\n"
           f"Segments with any |r| > {NSIGMA_CUT:.0f} sigma0 (pulse in the pedestal window) are excluded and counted.  Errors: segment bootstrap.")
    fig.text(0.04, 0.935, txt, fontsize=7.5, va="top")
    ax = fig.add_axes([0.07, 0.48, 0.42, 0.30])
    bins = np.linspace(0.8, 1.4, 49)
    for rt in RTS:
        s = NB[rt]["sgm"]
        s = s[np.isfinite(s)]
        ax.hist(np.clip(s, bins[0], bins[-1] - 1e-6), bins=bins, histtype="step", color=COL[rt], label=f"{C.RT_LABEL[rt]} ({s.size} mod)")
        ax.axvline(NA[rt]["sig_ref_w"], color=COL[rt], ls=":", lw=1)
    ax.set_xlabel("module sigma (std of r, ADC; >= 30 segments)\ndotted: pooled fit sigma_ref", fontsize=8)
    ax.set_ylabel("modules")
    ax.legend(fontsize=7)
    ax2 = fig.add_axes([0.56, 0.48, 0.40, 0.30])
    for rt in RTS:
        cnt, sg = NB[rt]["cnt"], NB[rt]["sgm"]
        ok = np.isfinite(sg)
        ax2.scatter(S0[rt]["sig_ref"][ok], sg[ok], s=6, color=COL[rt], alpha=0.6)
    ax2.plot([0.9, 1.4], [0.9, 1.4], "k--", lw=0.8)
    ax2.set_xlabel("fit sigma_ref (ADC)")
    ax2.set_ylabel("measured sigma (std)")
    L = [f"{'run type':<17s}{'n_seg':>7s}  {'contam. fraction':<16s}  {'sigma_std':<15s}  {'sigma_MAD':<15s}  {'fit sigma_ref':<13s}  {'rho1':<14s}  {'rho2':<14s}  excess kurtosis"]
    for rt in RTS:
        an, st = NA[rt], NA[rt]["stats"]
        cf = an["n_contam"] / an["n_all"]
        L.append(f"{C.RT_LABEL[rt]:<17s}{an['n_all']:>7d}  {cf:.4f}+-{np.sqrt(cf * (1 - cf) / an['n_all']):.4f}  {st['val'][0]:.4f}+-{st['err'][0]:.4f}  {st['mad']:.4f}+-{st['mad_err']:.4f}  {an['sig_ref_w']:.4f}         "
                 f"{st['val'][1]:.3f}+-{st['err'][1]:.3f}  {st['val'][2]:.3f}+-{st['err'][2]:.3f}  {st['val'][3]:.2f}+-{st['err'][3]:.2f}")
    for lab, a in A578.items():
        st = a["stats"]
        cf = a["n_contam"] / a["n_all"]
        L.append(f"{'24578 ' + lab:<17s}{a['n_all']:>7d}  {cf:.4f}+-{np.sqrt(cf * (1 - cf) / a['n_all']):.4f}  {st['val'][0]:.4f}+-{st['err'][0]:.4f}  {st['mad']:.4f}+-{st['mad_err']:.4f}  {'':<13s}   "
                 f"{st['val'][1]:.3f}+-{st['err'][1]:.3f}  {st['val'][2]:.3f}+-{st['err'][2]:.3f}  {st['val'][3]:.2f}+-{st['err'][3]:.2f}")
    L.append("")
    L.append("sigma_MAD is the same for all run types because the data are integer ADC counts (median |r| is quantised).  sigma_std = sqrt(sum r^2 / (29 n)); sigma_MAD = 1.4826 MAD sqrt(30/29); fit sigma_ref = mean over the same segments of the module's sigma_ref (most modules carry the median fallback of the others).")
    L.append("Lag correlations of the pedestal-subtracted residuals (estimator in the docstring); the AR(1) input rho of the simulation is tuned to reproduce the measured lag-1:")
    for rt in RTS:
        L.append(f"  {C.RT_LABEL[rt]:<16s} input rho {NA[rt]['rho_in']:.3f}, simulated lag-1 {NA[rt]['sim_rho1']:.3f}, simulated lag-2 {NA[rt]['sim_rho2']:.3f} (measured lag-2 {NA[rt]['stats']['val'][2]:.3f})")
    fig.text(0.04, 0.42, "\n".join(L), fontsize=6.0, family="monospace", va="top")
    save(pdf, fig)
    plt.close(fig)

    # page 2: noise maximum
    fig, axs = plt.subplots(1, 2, figsize=(11, 8.5 * 0.75))
    fig.suptitle("S1 (2): <max noise> over the window, ADC (pedestal from the first 30 samples of the window)", fontsize=11)
    keys = [("formula", "sigma sqrt(2 ln N)", "tab:gray", "s"), ("gauss_exact", "exact Gaussian iid", "tab:blue", "o"), ("ar1", "AR(1)+rounding model", "tab:green", "^"), ("datadriven", "data-driven block resampling", "tab:orange", "v"), ("datadriven_iid", "data-driven iid resampling", "tab:red", "x")]
    for ai, N in enumerate((30, 100)):
        ax = axs[ai]
        for ki, (k, lab, c, mk) in enumerate(keys):
            ax.errorbar(np.arange(4) + 0.10 * (ki - 2.5), [mm[rt][N][k][0] for rt in RTS], [mm[rt][N][k][1] for rt in RTS], fmt=mk, color=c, label=lab, capsize=2)
        if N == 30:
            ax.errorbar(np.arange(4) + 0.10 * 3, [NB[rt]["meas30"][0] for rt in RTS], [NB[rt]["meas30"][1] for rt in RTS], fmt="*", color="k", ms=9, label="measured (data, N = 30)", capsize=2)
        ax.set_xticks(range(4))
        ax.set_xticklabels([C.RT_LABEL[rt] for rt in RTS], rotation=15, fontsize=8)
        ax.set_ylabel(f"<max r>, N = {N} (ADC)")
        ax.set_title(f"N = {N}" + (" (measurable: the pedestal window)" if N == 30 else " (whole record, simulated)"), fontsize=9)
        ax.legend(fontsize=7)
    fig.tight_layout(rect=[0, 0.30, 1, 0.95])
    L = ["run type          meas N=30           sigma sqrt(2lnN) N=30   exact Gauss N=30    AR1 N=30           data-driven N=30"]
    for rt in RTS:
        v = mm[rt][30]
        L.append(f"{C.RT_LABEL[rt]:<17s} {fmt(*NB[rt]['meas30'][:2]):<19s} {fmt(*v['formula']):<23s} {fmt(*v['gauss_exact']):<19s} {fmt(*v['ar1']):<18s} {fmt(*v['datadriven'])} / iid {fmt(*v['datadriven_iid'])}")
    L.append("")
    L.append("run type          sigma pooled (w)    sigma sqrt(2lnN) N=100  exact Gauss N=100   AR1 N=100          data-driven N=100")
    for rt in RTS:
        v = mm[rt][100]
        L.append(f"{C.RT_LABEL[rt]:<17s} {NB[rt]['sig_w']:.4f}              {fmt(*v['formula']):<23s} {fmt(*v['gauss_exact']):<19s} {fmt(*v['ar1']):<18s} {fmt(*v['datadriven'])} / iid {fmt(*v['datadriven_iid'])}")
    L.append("")
    L.append("Validation (N = 30, model / measured - 1): " + "; ".join(f"{C.RT_LABEL[rt]} AR1 {100 * (mm[rt][30]['ar1'][0] / NB[rt]['meas30'][0] - 1):+.1f} +- {100 * np.hypot(mm[rt][30]['ar1'][1], NB[rt]['meas30'][1]) / NB[rt]['meas30'][0]:.1f} %, iid {100 * (mm[rt][30]['datadriven_iid'][0] / NB[rt]['meas30'][0] - 1):+.1f} %" for rt in RTS))
    L = L[:-1] + textwrap.wrap(L[-1], 150) + [""]
    L += textwrap.wrap("sigma sqrt(2 ln N) overestimates the maximum of N samples (exact Gaussian is lower); negative lag-1 correlation lowers it further.  Weights: segment counts; modules < 30 segments use the run-type sigma.", 150)
    fig.text(0.04, 0.28, "\n".join(L), fontsize=6.6, family="monospace", va="top")
    save(pdf, fig)
    plt.close(fig)

    # page 3: overlay (a)
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5), sharex=True, sharey=True)
    fig.suptitle("S1 (3): raw peak vs fitted integral (page (a) style) with the simulated prediction", fontsize=11)
    xb = np.geomspace(40, 3e4, 111)
    yb = np.geomspace(5, 5e3, 111)
    for ax, rt in zip(axs.ravel(), RTS):
        R = CR[rt]
        d = R["d"]
        H, _, _ = np.histogram2d(d["integral"], np.maximum(d["raw"], 5.0), bins=[xb, yb], weights=R["w"])
        ax.pcolormesh(xb, yb, H.T, norm=LogNorm(vmin=max(H[H > 0].min(), 1e-1), vmax=H.max()), cmap="viridis", rasterized=True)
        k2 = (~d["clean"]) & (d["k"] >= 2)
        H2, _, _ = np.histogram2d(d["integral"][k2], np.maximum(d["raw"][k2], 5.0), bins=[xb, yb], weights=R["w"][k2])
        H2 = gaussian_filter(H2, 1.0)
        if H2.max() > 0:
            ax.contour(0.5 * (xb[1:] + xb[:-1]), 0.5 * (yb[1:] + yb[:-1]), H2.T, levels=[0.03 * H2.max(), 0.3 * H2.max()], colors="white", linewidths=0.7)
        dd = R["data"]
        v = np.isfinite(dd["med"])
        ax.plot(dd["xmed"][v], dd["med"][v] * dd["xmed"][v], "r-", lw=1.4, label="data median (clean)")
        s = R["sim"][0]
        v2 = np.isfinite(s) & np.isfinite(dd["xmed"])
        ax.plot(dd["xmed"][v2], s[v2] * dd["xmed"][v2], "w--", lw=1.4, label="simulated median")
        ax.plot(dd["xmed"][v2], R["simdd"][0][v2] * dd["xmed"][v2], "m-.", lw=1.2, label="simulated, measured-segment noise")
        nf = R["nofree"][0]
        ax.plot(dd["xmed"][v2], nf[v2] * dd["xmed"][v2], color="orange", ls=":", lw=1.4, label="noise-free")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(C.RT_LABEL[rt], fontsize=9)
        ax.legend(fontsize=6.5, loc="upper left")
        ax.set_xlim(40, 3e4)
        ax.set_ylim(5, 5e3)
    for ax in axs[1]:
        ax.set_xlabel("fitted integral A I_m")
    for ax in axs[:, 0]:
        ax.set_ylabel("raw peak (ADC)")
    fig.text(0.5, 0.005, "weighted 2D density of kept rows (population weights); white contours: k >= 2 hits; median lines drawn at the median integral of each stratum", ha="center", fontsize=7)
    fig.tight_layout(rect=[0, 0.02, 1, 0.96])
    save(pdf, fig)
    plt.close(fig)

    # page 4: ratio curves and residuals
    fig, axs = plt.subplots(2, 4, figsize=(11, 8.5), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
    fig.suptitle("S1 (4): median raw peak / integral per integral stratum and residual (data - simulation)", fontsize=11)
    for j, rt in enumerate(RTS):
        R = CR[rt]
        dd = R["data"]
        x = dd["xmed"]
        ax = axs[0, j]
        ax.errorbar(x, dd["med"], dd["err"], fmt="ko", ms=3, lw=0.8, label="data (clean)")
        ax.errorbar(x, R["sim"][0], R["sim"][1], fmt="r-s", ms=2.5, lw=0.8, label="simulation")
        ax.errorbar(x, R["simdd"][0], R["simdd"][1], fmt="m-d", ms=2.5, lw=0.8, label="simulation, measured-segment noise")
        ax.plot(x, R["nofree"][0], "b--", lw=1, label="noise-free")
        ax.plot(x, R["naive"][0], "g:", lw=1.2, label="naive A tpl_max + <max noise>")
        ax.set_xscale("log")
        ax.set_title(C.RT_LABEL[rt], fontsize=9)
        ax.set_ylim(0.12, 0.27)
        if j == 0:
            ax.set_ylabel("median raw / integral")
            ax.legend(fontsize=6)
        ax = axs[1, j]
        res = dd["med"] - R["sim"][0]
        ax.errorbar(x, res, np.hypot(dd["err"], R["sim"][1]), fmt="ko", ms=3, lw=0.8, label="data - sim (AR1)")
        ax.errorbar(x, dd["med"] - R["simdd"][0], np.hypot(dd["err"], R["simdd"][1]), fmt="md", ms=3, lw=0.8, label="data - sim (measured segments)")
        ax.axhline(0, color="gray", lw=0.7)
        ax.set_xscale("log")
        ax.set_ylim(-0.03, 0.03)
        ax.set_xlabel("integral A I_m")
        if j == 0:
            ax.set_ylabel("data - simulation")
            ax.legend(fontsize=5.5)
    fig.text(0.5, 0.005, "Caveat: the fitted A is taken as the true amplitude; the correlation of the fit with the noise that raised the raw maximum (S2) and the DAQ threshold selection are not modelled.", ha="center", fontsize=7)
    fig.tight_layout(rect=[0, 0.02, 1, 0.96])
    save(pdf, fig)
    plt.close(fig)

    # page 5: table text
    blocks = []
    for rt in RTS:
        R = CR[rt]
        dd = R["data"]
        B = [f"{C.RT_LABEL[rt]}  (simulation rows {R['rows'].size}, <= {R['cap']} per stratum, x{args.nrep} realisations; clean data rows {int(dd['n'].sum())})",
             "  bin integral    n      data            sim(AR1)       sim(segments)  noise-free      naive           data-sim(AR1)   data-sim(seg)"]
        for b in range(EDGES.size - 1):
            if np.isfinite(dd["med"][b]) and np.isfinite(R["sim"][0][b]):
                B.append(f"  {b:02d} {dd['xmed'][b]:>8.1f} {int(dd['n'][b]):>6d}  {dd['med'][b]:.4f}+-{dd['err'][b]:.4f} {R['sim'][0][b]:.4f}+-{R['sim'][1][b]:.4f} {R['simdd'][0][b]:.4f}+-{R['simdd'][1][b]:.4f} "
                         f"{R['nofree'][0][b]:.4f}+-{R['nofree'][1][b]:.4f} {R['naive'][0][b]:.4f}+-{R['naive'][1][b]:.4f} {dd['med'][b] - R['sim'][0][b]:+.4f}+-{np.hypot(dd['err'][b], R['sim'][1][b]):.4f} "
                         f"{dd['med'][b] - R['simdd'][0][b]:+.4f}+-{np.hypot(dd['err'][b], R['simdd'][1][b]):.4f}")
        B.append("")
        blocks.append(B)
    page_text(pdf, "S1 (5): median raw/integral per integral stratum (all numbers in linearity_S1_20261119.tsv)", blocks[0] + blocks[1], 6.2)
    L2 = blocks[2] + blocks[3]
    page_text(pdf, "S1 (5b): table continued", L2, 6.2)
    L3 = [f"fraction of the low-integral excess over the plateau (integral >= {PLATEAU:.0f}) reproduced by the simulation (nofree: no noise, module mix only; sim: AR(1) noise, simdd: measured-segment noise); errors from the medians' bootstrap (the integral<100 pool is population weighted with a stratified bootstrap), data and simulation",
          "treated as independent:"]
    for rt in RTS:
        for lab, ex_d, e_d, ex_s, e_s, f, fe in summary[rt]:
            L3.append(f"  {C.RT_LABEL[rt]:<16s} {lab:<26s} excess data {ex_d:+.4f}+-{e_d:.4f}  excess sim {ex_s:+.4f}+-{e_s:.4f}  fraction {f:.2f}+-{fe:.2f}")
        L3.append("")
    L3.append("Caveat: the simulation takes the fitted A as the true amplitude; it does not model the correlation between the noise that raised the raw maximum and the fitted A (S2), nor the DAQ threshold selection.")
    page_text(pdf, "S1 (5c): fraction of the excess explained", L3, 6.5)

    # examples
    if not args.no_examples:
        for rt in RTS:
            R = CR[rt]
            d, S = R["d"], R["S"]
            bank = S["bank"]
            rr = np.random.default_rng(SEED + 7)
            cand = np.nonzero(d["clean"] & (d["integral"] >= 60) & (d["integral"] < 150))[0]
            pick = rr.choice(cand, 10, replace=False)
            fig, axs = plt.subplots(2, 5, figsize=(11, 8.5))
            fig.suptitle(f"S1 examples: {C.RT_LABEL[rt]}, clean hits with integral 60-150 (random, seed {SEED + 7}); black: sample - pedestal, red: A shape(t - t0), "
                         "blue square: raw max, green diamond: sample at t0 + template peak offset", fontsize=7.5)
            for ax, i in zip(axs.ravel(), pick):
                m = int(d["midx"][i])
                row = bank.row[m]
                y = d["wf"][i].astype(np.float64) - d["ped_pipe"][i]
                t0, A = float(d["tmain"][i]), float(d["amain"][i])
                tg = np.arange(0, 400.5, 1.0)
                ax.plot(DT_NS * np.arange(NS), y, "k.-", lw=0.6, ms=3)
                ax.plot(tg, A * bank.shape(row, tg - t0, np.float64), "r-", lw=1)
                ja = int(d["rawarg"][i])
                ax.plot(DT_NS * ja, y[ja], "bs", ms=6, mfc="none")
                jp = int(np.clip(np.round((t0 + bank.t_pk[row]) / DT_NS), 0, NS - 1))
                ax.plot(DT_NS * jp, y[jp], "gD", ms=6, mfc="none")
                ax.set_xlim(60, 300)
                ax.set_title(f"run {int(d['run'][i])} {names[m]} ev {int(d['evn'][i])}\nA {A:.1f} I {d['integral'][i]:.0f} raw {d['raw'][i]:.1f}@{ja} pk {y[jp]:.1f}@{jp}\nraw/I {d['raw'][i] / d['integral'][i]:.3f}", fontsize=6)
                ax.tick_params(labelsize=6)
            fig.tight_layout(rect=[0, 0, 1, 0.95])
            save(pdf, fig)
            plt.close(fig)
    pdf.close()

    # ---------------------------------------------------------------- console summary
    print("\n[S1] KEY NUMBERS")
    for rt in RTS:
        an, nb, R = NA[rt], NB[rt], CR[rt]
        print(f" {rt}: sigma std {an['stats']['val'][0]:.4f}+-{an['stats']['err'][0]:.4f} mad {an['stats']['mad']:.4f} sigma_ref {an['sig_ref_w']:.4f}; rho1 {an['stats']['val'][1]:.3f} contam {an['n_contam']}/{an['n_all']}")
        print(f"   N=30 meas {fmt(*nb['meas30'][:2])} formula {fmt(*mm[rt][30]['formula'])} gauss {fmt(*mm[rt][30]['gauss_exact'])} ar1 {fmt(*mm[rt][30]['ar1'])} dd {fmt(*mm[rt][30]['datadriven'])} ddiid {fmt(*mm[rt][30]['datadriven_iid'])}")
        print(f"   N=100 formula {fmt(*mm[rt][100]['formula'])} gauss {fmt(*mm[rt][100]['gauss_exact'])} ar1 {fmt(*mm[rt][100]['ar1'])} dd {fmt(*mm[rt][100]['datadriven'])} ddiid {fmt(*mm[rt][100]['datadriven_iid'])}")
        dd = R["data"]
        valid = np.nonzero(np.isfinite(dd["med"]) & np.isfinite(R["sim"][0]))[0]
        for b in list(valid[:2]):
            print(f"   bin {b} ({EDGES[b]:.0f}-{EDGES[b + 1]:.0f}, n {int(dd['n'][b])}): data {dd['med'][b]:.4f}+-{dd['err'][b]:.4f} sim {R['sim'][0][b]:.4f}+-{R['sim'][1][b]:.4f} nofree {R['nofree'][0][b]:.4f} naive {R['naive'][0][b]:.4f} res {dd['med'][b] - R['sim'][0][b]:+.4f}+-{np.hypot(dd['err'][b], R['sim'][1][b]):.4f}")
        print(f"   plateau>=200: data {fmt(*R['plat']['data'], 4)} sim {fmt(*R['plat']['sim'], 4)} nofree {fmt(*R['plat']['nofree'], 4)}; <100: data {fmt(*R['low']['data'], 4)} sim {fmt(*R['low']['sim'], 4)}")
        for lab, ex_d, e_d, ex_s, e_s, f, fe in summary[rt]:
            print(f"   explained {lab}: excess data {ex_d:+.4f}+-{e_d:.4f} sim {ex_s:+.4f}+-{e_s:.4f} fraction {f:.2f}+-{fe:.2f}")
        hi = valid[dd["xmed"][valid] > 200]
        rs = (dd["med"][hi] - R["sim"][0][hi])
        print(f"   above 200: mean residual {rs.mean():+.4f} (max |res| {np.abs(rs).max():.4f}); id check {R['id_check']:.1e}")
    for rt in RTS:
        assert all(np.isfinite(v) for v in (NB[rt]["meas30"][0], mm[rt][100]["datadriven"][0], CR[rt]["plat"]["data"][0]))
    print(f"[S1] done in {time.time() - t_start:.0f} s")


if __name__ == "__main__":
    main()
