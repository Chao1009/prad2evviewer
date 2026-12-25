#!/usr/bin/env python3
"""linearity_s7a_shape_scatter.py -- S7a of the raw-peak vs fitted-integral linearity study (2026-11-19): pulse-shape scatter as the explanation of the 30-45 % of the low-integral
excess that the S2 toy (template pulses in real noise through read-out + production chain, 63 +- 1 % of the 40-82 excess) left unexplained.

    export PRAD2_DATABASE_DIR=.../database
    python3 waveform_analysis/pileup_analysis/linearity/linearity_s7a_shape_scatter.py [--jobs 6] [--nboot 100] [--rebuild]
    -> linearity_S7a_20261119.pdf / .tsv next to this script; cache/s7a_<variant>[d]_<rt>.npz (toy arms with shape scatter; 'd' = dense low-amplitude arm)

Idea: real pulses differ from the module template.  At fixed integral the peak height then scatters; the DAQ read-out (sample > pedestal + 10 ADC) and the offline A >= 10 cut select
upward-scattered peaks near threshold and push the median raw / integral up.  The S2 toy had template pulses only.
Data selection of the data plane: the standing selection of S4-S7 (linearity_s4s7_common, mode 'both': chi2/dof > 4 & E < 100 MeV removed, exotic f1-f4 removed), clean rows (k = 1, no clip,
main fit window complete), population weights lc.row_weights.  Toy fits get the SAME chi2 cut (chi2/dof > 4 & E < 100 MeV, E = fitted integral x run-type median calibration factor =
median over the PbWO4 modules of the factor of the first run of RT_RUNS[rt]).  The exotic flags need cluster information and cannot be applied to toy fits; the exo cut removes only
~0.1-1 % of the data rows (s4s7_common).  PbWO4 only; run 24937 excluded; seeds fixed.
Part 1 -- MEASURED shape scatter (data, no toy needed).  Clean selected rows, population weighted, per fitted-integral bin.  rho_i = (raw_i / integral_i) / pred_i with
  pred_i = max_j shape(4 j - t_i) / I_m : the ratio the module template predicts at the row's FITTED onset phase (bank.shape; the pure sampling-phase dependence of the sampled peak).  The
  spread of raw / integral has three parts: sampling phase (spread of pred), noise, and the residual = true shape scatter.  Noise term of rho per row (relative variance):
  n2_i = (sigma_ref / raw_i)^2 (1 + 1/30 - s_pk^2 / sum s^2): raw peak sample noise, pipeline-pedestal error (1/30), minus the part common with the fitted amplitude (A = sum s y / sum s^2;
  s the sampled unit template at the fitted onset).  sigma_shape = sqrt( var_w(rho) / median_w(rho)^2 - <n2>_w ), uncertainty = std of 100 bootstrap replicates (rows resampled within their
  strata).  Robust variant: rhw = 0.5 (q84 - q16) / median in place of the standard deviation.  Cross-check: the same estimator applied to the S2 no-scatter toy rows (noise + phase only,
  chi2 cut applied) gives sigma_toy; 'gap' = sqrt(rhw_data^2 - rhw_toy^2).  RESULT (see the pages): sigma_shape is NOT amplitude independent -- it falls from ~5-6 % near integral 100 to ~2 %
  above 800, sigma_shape^2 ~ c0^2 + c1^2 / integral (photo-statistics-like); the fit of c0, c1 uses the bins above integral 170 only (where read-out / A >= 10 selection is negligible).
Part 2 -- TOY WITH SCATTER.  The S2 injections (same modules, A, t0 and noise records, drawn with the same seeds: the arm 'none' IS the cached S2 arm, rows paired) are repeated with a
  multiplicative shape scatter of the injected pulse that keeps the integral A I_m and changes the peak:
   'str'  time stretch: shape_w(t) = shape(t / w) / w, w ~ N(1, sigma_w(I)) (clipped 0.5-1.5, normal clipped at 3.5 sigma): same integral, peak ~ 1/w;
   'pk'   peak only: shape(t) (1 + eps exp(-(t - t_pk)^2 / 2 tau^2)), eps ~ N(0, sigma_e(I)), tau = 4 ns (a local bump at the template peak; the integral changes by ~ 0.36 eps).
  sigma_inj(I) (I = A I_m the injected integral) = piecewise power law through 4 anchors at the data bin medians of the bins 170-250, 250-400, 400-800, 800-3000, each anchor tuned by
  closure: sigma_b <- sigma_b sqrt((rhw_data^2 - rhw_none^2) / (rhw_toy^2 - rhw_none^2)), 10 damped fixed-point iterations on the main arm (rhw = weighted robust half width of rho of the toy, chi2
  cut, same estimator as for the data; rhw_none = the no-scatter toy), start = data sigma_shape / response guess.  (A constant response factor from the c0, c1 fit did not close the curve:
  the data fall as I^-1/2 and the toy response to sigma_w depends on amplitude; the fit of c0, c1 is kept as the measured description.)  Below the lowest anchor the power law of the two
  lowest anchors is continued: the bins below 170 are NOT calibrated (extrapolation test, page 'closure').  The stretch variant needs a LARGE sigma_w (the fit follows the stretch: onset and
  amplitude re-adjust), see the anchors in the TSV / summary.  Arms: main (30000 injections, A 5-300 log-uniform) and dense (200000, A 5-60) as in S2, combined with the S2 weights
  A^(1-s) w0 (s = the nearest of 1, 2, 3 to the data dN/dA slope, 15-60 ADC, as S2).
Part 3 -- data plane (decisive test).  Median raw / FITTED integral per fitted-integral bin (DEDGES of S2) and the range medians 40-57, 57-82, 82-118; high-integral level = median over
  200-3000.  excess(range) = median(range) / median(200-3000) - 1 for each curve (own level).  Fraction explained = excess_toy / excess_data (per range; pooled 40-82 as in S2 = mean weighted
  by the data population of the windows 40-57 and 57-82; pooled 40-118 over the three).  Errors: 100 bootstrap replicates in which the injections are resampled (the same resampling for the
  arms none / str / pk: paired) and the data rows are resampled within their strata; the fraction is formed per replicate.  Pooled over run types: inverse-variance mean.  The S2
  comparison ('check', selection 'none' on both sides: no chi2 cut on the toy, data with no cut) is computed with the same code and quoted next to S2's published fractions.
Part 4 -- noise tails: tail fractions beyond 3, 4, 5 sigma_module of the pedestal-region samples (pipeline pedestal subtracted; sigma from the clean segments): all segments (data),
  the clean segments (the S2 noise bank), stitched toy records, vs a Gaussian.

TSV (columns): table, run_type, variant, quantity, lo, hi, n, value, err, note
  table: shape_scatter (quantity: sigma_shape_var | sigma_shape_rob | rhw_total | rhw_phase | rhw_resid | noise | sigma_toy_rob | gap | median_rho; variant data|toy_none|toy_str|toy_pk; lo, hi = integral bin),
         shape_fit (c0, c1 of the data fit; sigma_inj anchors of the toy scatter, lo = hi = integral of the anchor; eps_rms), phase (phase bins, ns), module_spread, plane (quantity median_ratio; variant data|toy_none|toy_str|toy_pk; lo, hi integral bin),
         excess (quantity excess_pct / fraction_pct, lo, hi = range; run_type may be 'pooled'), check_s2 (same as excess with selection none and S2's published values),
         noise_tails (quantity tail fraction beyond k sigma; variant all|clean|stitched|gauss; lo = k).  Percentages are in percent, ratios dimensionless; 'err' = 68 % statistical.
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
import linearity_s4s7_common as c4                       # noqa: E402  (sets env, imports lc)
import linearity_s2_toy_injection as s2                  # noqa: E402
lc = c4.lc
import numpy as np                                       # noqa: E402
import matplotlib                                        # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages     # noqa: E402

pr = lc.pr_module()
plt.rcdefaults()
plt.rcParams.update({"font.size": 12, "axes.titlesize": 12, "axes.labelsize": 12, "legend.fontsize": 10, "xtick.labelsize": 11, "ytick.labelsize": 11})

STAMP = c4.STAMP
RTS = lc.RTS
COL = dict(zip(RTS, ["tab:blue", "tab:orange", "tab:green", "tab:red"]))
VCOL = {"data": "k", "none": "tab:gray", "str": "tab:blue", "pk": "tab:red"}
VLAB = {"data": "data", "none": "toy, no scatter (S2)", "str": "toy + stretch scatter", "pk": "toy + peak-only scatter"}
NS, DT = 100, 4.0
SEED7 = 20261119 + 7
SB = np.array([57.0, 82.0, 118.0, 170.0, 250.0, 400.0, 800.0, 3000.0])      # integral bins of the measured scatter / closure plots
SB_HIGH = [(200.0, 400.0), (400.0, 800.0), (800.0, 3000.0), (200.0, 3000.0)]
FIT_LO = 170.0                                                           # bins above this feed the sigma(I) fit and the closure calibration
CAL_BINS = SB[3:]
RANGES3 = [(40.0, 57.0), (57.0, 82.0), (82.0, 118.0)]
HI = (200.0, 3000.0)
KSCAN = (0.0, 0.6, 1.0, 1.4)
TAU_PK = 4.0
VARIANTS = ("str", "pk")
GL = {}                                                  # per-run-type state shared with forked workers


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------------------------------ statistics
def wq(x, w, qs):
    o = np.argsort(x)
    xs, cw = x[o], np.cumsum(w[o])
    return np.interp(np.asarray(qs) * cw[-1], cw - 0.5 * w[o], xs)


class Resampler:
    """Bootstrap indices of n rows; within strata st (None: plain)."""

    def __init__(self, n, st=None):
        self.n = n
        if st is None:
            self.order = None
        else:
            self.order = np.argsort(st, kind="stable")
            u, first, cnt = np.unique(st[self.order], return_index=True, return_counts=True)
            self.start, self.count = np.repeat(first, cnt), np.repeat(cnt, cnt)

    def draw(self, rng):
        if self.order is None:
            return rng.integers(0, self.n, self.n)
        return self.order[self.start + np.minimum((rng.random(self.n) * self.count).astype(np.int64), self.count - 1)]


def boot(fn, n, st, nb, rng):
    """fn(index array) -> dict of floats; returns {key: (value, bootstrap std)}."""
    v = fn(np.arange(n))
    rs = Resampler(n, st)
    reps = [fn(rs.draw(rng)) for _ in range(nb)]
    return {k: (v[k], float(np.nanstd([r[k] for r in reps]))) for k in v}


def rho_stats(rho, w, n2, pred=None, r0=None):
    """Weighted statistics of rho (and the sampling-phase part from pred, raw / integral from r0)."""
    q16, med, q84 = wq(rho, w, [0.16, 0.5, 0.84])
    mean = np.average(rho, weights=w)
    var = np.average((rho - mean) ** 2, weights=w) / med ** 2
    nn = float(np.average(n2, weights=w))
    o = dict(med=med, rhw=0.5 * (q84 - q16) / med, std=np.sqrt(var), noise=np.sqrt(nn), sig_var=np.sqrt(max(var - nn, 0.0)),
             sig_rob=np.sqrt(max((0.5 * (q84 - q16) / med) ** 2 - nn, 0.0)))
    if pred is not None:
        a, m, b = wq(pred, w, [0.16, 0.5, 0.84])
        o["rhw_phase"] = 0.5 * (b - a) / m
        a, m, b = wq(r0, w, [0.16, 0.5, 0.84])
        o["rhw_total"] = 0.5 * (b - a) / m
    return o


def fmt(v, e, d=2, pct=True):
    f = 100 if pct else 1
    return "n/a" if not np.isfinite(v) else f"{f * v:.{d}f} +- {f * e:.{d}f}"


# ------------------------------------------------------------------------------------------------------------ rows: template prediction per row
def template_rows(S, midx, t_on, im, chunk=40000):
    """Per row (module index, fitted onset ns): predicted peak / integral (template sampled at the row's phase) and (peak, sum of squares) of the sampled unit template."""
    bank = S["bank"]
    n = midx.size
    pred, pk, ssq = np.empty(n), np.empty(n), np.empty(n)
    tt = DT * np.arange(NS)[None, :]
    for lo in range(0, n, chunk):
        s = slice(lo, lo + chunk)
        sh = bank.shape(bank.row[midx[s].astype(np.int64)][:, None], tt - t_on[s].astype(np.float64)[:, None], np.float64)
        pk[s] = sh.max(1)
        ssq[s] = (sh ** 2).sum(1)
    pred = pk / im
    return pred, pk, ssq


def noise2_rows(sig, raw, pk, ssq):
    with np.errstate(all="ignore"):
        return (sig / raw) ** 2 * np.clip(1.0 + 1.0 / 30.0 - pk ** 2 / ssq, 0.05, None)


def data_rows(rt, S, d):
    """Selected clean data rows (standing selection) with rho, pred, n2 etc."""
    k = d["keep"]["both"] & d["clean"] & np.isfinite(d["integral"]) & np.isfinite(d["tmain"]) & (d["integral"] >= SB[0])
    ix = np.nonzero(k)[0]
    pred, pk, ssq = template_rows(S, d["midx"][ix], d["tmain"][ix], d["im"][ix].astype(np.float64))
    I = d["integral"][ix].astype(np.float64)
    raw = d["raw"][ix].astype(np.float64)
    r0 = raw / I
    return dict(ix=ix, I=I, w=d["w"][ix], st=d["stratum"][ix].astype(np.int64), r0=r0, pred=pred, rho=r0 / pred, n2=noise2_rows(d["sig_ref"][ix].astype(np.float64), raw, pk, ssq),
                midx=d["midx"][ix].astype(np.int64), t=d["tmain"][ix].astype(np.float64))


def toy_fac(S, rt):
    """Toy calibration factor: median of the first run only (differs from S6, which uses the mean of both runs' medians; the difference is documented here, numbers unchanged)."""
    f = c4.module_factor(lc.RT_RUNS[rt][0], S["names"])
    return float(np.median(f[S["pwo4"] & (f > 0)]))


def toy_base(R, fac, chi2cut=True):
    """Clean toy rows passing read-out (S2 'clean' population), + the chi2/dof > 4 & E < 100 MeV cut."""
    m = (R["m1"] > s2.TET) & R["kept"] & ~R["bad"] & (R["k"] == 1) & ~R["trunc"]            # = s2.pops(R)["clean"]
    if chi2cut:
        E = R["amain"].astype(np.float64) * R["inj_im"] * fac
        m &= ~((R["chi2"] > c4.CHI2_CUT) & (E < c4.E_CUT_MEV))
    return m


def toy_rows(R, S, base, fac_unused=None):
    ix = np.nonzero(base & np.isfinite(R["tmain"]))[0]
    mod = R["inj_mod"][ix]
    im = R["inj_im"][ix]
    I = R["amain"][ix].astype(np.float64) * im
    pred, pk, ssq = template_rows(S, mod, R["tmain"][ix], im)
    raw = R["raw"][ix].astype(np.float64)
    return dict(ix=ix, I=I, r0=raw / I, pred=pred, rho=raw / I / pred, n2=noise2_rows(S["sig_ref"][mod].astype(np.float64), raw, pk, ssq), midx=mod)


# ------------------------------------------------------------------------------------------------------------ toy with scatter
def sigma_inj(I, G):
    """Injected scatter sigma(I) of the true integral I: piecewise power law through the anchors (G['lnodes'], G['lsig'] = ln I, ln sigma), the end segments extended with their own slope
    (limited to -1 .. 0)."""
    x = np.log(I)
    ln, ls = G["lnodes"], G["lsig"]
    y = np.interp(x, ln, ls)
    s0 = np.clip((ls[1] - ls[0]) / (ln[1] - ln[0]), -1.0, 0.0)
    s1 = np.clip((ls[-1] - ls[-2]) / (ln[-1] - ln[-2]), -1.0, 0.0)
    y = np.where(x < ln[0], ls[0] + s0 * (x - ln[0]), y)
    y = np.where(x > ln[-1], ls[-1] + s1 * (x - ln[-1]), y)
    return np.exp(y)


def run_chunk7(task):
    rt, arm, var, lo, hi = task
    G = GL[rt]
    S, nb = G["S"], G["nb"]
    P = G["inj_dense"] if arm == "dense" else G["inj"]
    rng = np.random.default_rng(s2.SEED + 7919 * (lo + 1) + 31 * RTS.index(rt) + (100003 if arm == "dense" else 0))     # identical to s2.run_chunk (stitch / dense arms)
    m, A, t0, im = P["mod"][lo:hi], P["A"][lo:hi], P["t0"][lo:hi], P["im"][lo:hi]
    noise = s2.stitch_noise(nb, m, rng)
    bank = S["bank"]
    row = bank.row[m]
    tt = DT * np.arange(NS)[None, :] - t0[:, None]
    n = m.size
    eps = np.zeros(n)
    if var == "none":
        sh = bank.shape(row[:, None], tt, np.float64)
    else:
        r2 = np.random.default_rng(SEED7 + 7919 * (lo + 1) + 31 * RTS.index(rt) + (100003 if arm == "dense" else 0))
        sg = sigma_inj(A * im, G)
        eps = np.clip(r2.standard_normal(n), -3.5, 3.5) * sg
        if var == "str":
            w = np.clip(1.0 + eps, 0.5, 1.5)
            sh = bank.shape(row[:, None], tt / w[:, None], np.float64) / w[:, None]
        else:
            sh0 = bank.shape(row[:, None], tt, np.float64)
            tpk = pr.LUT_DT * np.argmax(bank.lut.reshape(-1, bank.n), axis=1)
            sh = sh0 * (1.0 + eps[:, None] * np.exp(-(tt - tpk[row][:, None]) ** 2 / (2 * TAU_PK ** 2)))
    Y = np.clip(np.rint(noise + A[:, None] * sh), 1, 4094).astype(np.int16)
    raw, _, _ = lc.raw_peak(Y)
    o = lc.production_chain(S, Y, m)
    am, tm = s2.main_pulse(o["a"], o["t"])
    return dict(raw=raw.astype(np.float32), m1=(Y.max(axis=1) - nb["modmed"][m]).astype(np.float32), kept=o["kept"], bad=o["bad"], k=o["k"].astype(np.int8), amain=am.astype(np.float32),
                tmain=tm.astype(np.float32), trunc=o["trunc_main"], chi2=o["chi2"].astype(np.float32), eps=eps.astype(np.float32))


def build7(rt, arm, var, n, jobs, serial=False):
    tasks = [(rt, arm, var, lo, min(lo + s2.CHUNK, n)) for lo in range(0, n, s2.CHUNK)]
    if serial or jobs <= 1:
        res = [run_chunk7(t) for t in tasks]
    else:
        with mp.get_context("fork").Pool(jobs) as pool:
            res = pool.map(run_chunk7, tasks, chunksize=1)
    R = {k: np.concatenate([r[k] for r in res]) for k in res[0]}
    P = GL[rt]["inj_dense" if arm == "dense" else "inj"]
    R.update({"inj_" + k: v[:n] for k, v in P.items()})
    return R


def get7(rt, arm, var, n, jobs, rebuild):
    G = GL[rt]
    f = lc.CACHE / f"s7a_{var}{'d' if arm == 'dense' else ''}_{rt}.npz"
    par = np.concatenate([G["lsig"], [n]]).astype(float)
    if f.exists() and not rebuild:
        z = np.load(f)
        if z["par"].shape == par.shape and np.allclose(z["par"], par, rtol=1e-9, atol=0):
            return {k: z[k] for k in z.files if k != "par"}
    t = time.time()
    R = build7(rt, arm, var, n, jobs)
    np.savez_compressed(f, par=par, **R)
    log(f"[S7a] built {f.name}: {n} injections, {time.time() - t:.0f} s, {f.stat().st_size / 1e6:.1f} MB")
    return R


def s2_arm(rt, arm):
    z = np.load(lc.CACHE / (f"s2_{rt}.npz" if arm == "stitch" else f"s2d_{rt}.npz"))
    return {k: z[k] for k in z.files if k not in ("Y", "a", "t")}


# ------------------------------------------------------------------------------------------------------------ analysis helpers
def fit_sigma_curve(bins, val, err, xmed):
    """sigma^2 = c0^2 + c1^2 / I on the bins with lo >= FIT_LO (weighted LS in sigma^2 against 1/I, both coefficients >= 0)."""
    s = np.array([lo >= FIT_LO for lo, hi in bins]) & np.isfinite(val)
    y = val[s] ** 2
    e = np.maximum(2 * val[s] * err[s], 1e-6)
    X = np.stack([np.ones(s.sum()), 1.0 / xmed[s]], 1)
    W = 1.0 / e ** 2
    beta = np.linalg.solve((X * W[:, None]).T @ X, (X * W[:, None]).T @ y)
    if beta[1] < 0:
        beta = np.array([np.average(y, weights=W), 0.0])
    if beta[0] < 0:
        beta = np.array([0.0, (X[:, 1] * W * y).sum() / (X[:, 1] ** 2 * W).sum()])
    cov = np.linalg.inv((X * W[:, None]).T @ X)
    return np.sqrt(max(beta[0], 0)), np.sqrt(max(beta[1], 0)), cov


def binned_rho(rows, w, nb, rng, with_phase=False, st=None):
    """Per SB bin: boot stats of rho for the rows dict (weights w; strata st or None)."""
    out = []
    for lo, hi in list(zip(SB[:-1], SB[1:])) + SB_HIGH:
        m = (rows["I"] >= lo) & (rows["I"] < hi)
        n = int(m.sum())
        if n < 50:
            out.append(dict(lo=lo, hi=hi, n=n, ok=False))
            continue
        ww = w[m]
        sub = {k: rows[k][m] for k in ("rho", "n2", "pred", "r0", "I")}
        s_ = None if st is None else st[m]
        fn = lambda ix: rho_stats(sub["rho"][ix], ww[ix], sub["n2"][ix], sub["pred"][ix], sub["r0"][ix])
        b = boot(fn, n, s_, nb, rng)
        b.update(lo=lo, hi=hi, n=n, ok=True, imed=float(wq(sub["I"], ww, [0.5])[0]), neff=float(ww.sum() ** 2 / (ww ** 2).sum()))
        out.append(b)
    return out


def gap_of(bd, bt):
    """sqrt(rhw_data^2 - rhw_toy^2) and its error."""
    a, ea = bd["rhw"]
    b, eb = bt["rhw"]
    g = np.sqrt(max(a * a - b * b, 0))
    return g, (np.sqrt((a * ea) ** 2 + (b * eb) ** 2) / g if g > 0 else np.nan)


def calibrate(rt, var, DB, prior_s, fac, S, gain0, nit=10):
    """Closure of the robust half width rho_hw of rho in the CAL_BINS: anchors of sigma_inj at the data bin medians of the CAL_BINS, sigma_b <- sigma_b sqrt((rhw_data^2 - rhw_none^2) /
    (rhw_toy^2 - rhw_none^2)) on the main arm (30000 injections; fixed seeds, A^(1-s) weights), starting from the data sigma_shape / gain0.  Returns ln sigma at the anchors, the final
    toy half widths, the data's, and the no-scatter ones."""
    G = GL[rt]
    ib = [i for i, (lo, hi) in enumerate(zip(SB[:-1], SB[1:])) if lo >= FIT_LO]
    rd = np.array([DB[i]["rhw"][0] for i in ib])
    G["lnodes"] = np.log([DB[i]["imed"] for i in ib])
    G["lsig"] = np.log(np.array([DB[i]["sig_var"][0] for i in ib]) / gain0)

    def measure():
        R = build7(rt, "stitch", var, G["n_main"], 1, serial=True)
        tr = toy_rows(R, S, toy_base(R, fac))
        w = R["inj_A"][tr["ix"]] ** (1.0 - prior_s)
        v = []
        for lo, hi in zip(CAL_BINS[:-1], CAL_BINS[1:]):
            m = (tr["I"] >= lo) & (tr["I"] < hi)
            a, md, b = wq(tr["rho"][m], w[m], [0.16, 0.5, 0.84])
            v.append(0.5 * (b - a) / md)
        return np.array(v)
    save = G["lsig"].copy()
    G["lsig"] = np.full(save.size, np.log(1e-9))
    rn = measure()                                           # no scatter
    G["lsig"] = save
    for it in range(nit):
        rtoy = measure()
        f = np.sqrt(np.clip(rd ** 2 - rn ** 2, 1e-8, None) / np.clip(rtoy ** 2 - rn ** 2, 1e-8, None))
        G["lsig"] = G["lsig"] + 0.7 * np.log(np.clip(f, 0.5, 2.0))                  # damped fixed-point step
    rtoy = measure()
    return G["lsig"].copy(), rtoy, rd, rn


def wmed_sorted(r, w, cnt):
    cw = np.cumsum(w * cnt)
    return r[min(np.searchsorted(cw, 0.5 * cw[-1]), r.size - 1)]


class Curve:
    """Rows of one curve (data or a toy arm) prepared for the paired bootstrap of the range medians: per range, rows sorted by ratio with their weights and row ids."""

    def __init__(self, I, r, w, ids, ranges):
        self.part = {}
        for rg in ranges:
            m = (I >= rg[0]) & (I < rg[1])
            ix = np.nonzero(m)[0]
            o = ix[np.argsort(r[ix], kind="stable")]
            self.part[rg] = (r[o], w[o], ids[o], int(m.sum()))

    def med(self, rg, counts):
        r, w, ids, _ = self.part[rg]
        return wmed_sorted(r, w, counts[ids])

    def n(self, rg):
        return self.part[rg][3]


def excess_table(rt, curves, dstrata, nboot, rng, ntoy, ndata, popw):
    """curves: dict name -> Curve ('data' has ids = row index in data rows, the others ids = injection index).  Returns dict name -> {range: (excess, err)} plus fractions for the toys.
    Replicate 0 = the full sample."""
    ranges = RANGES3 + [HI]
    rs_d = Resampler(ndata, dstrata)
    rs_t = Resampler(ntoy, None)
    names = list(curves)
    res = {n: {rg: [] for rg in ranges} for n in names}
    for b in range(nboot + 1):
        if b == 0:
            cd, ct = np.ones(ndata), np.ones(ntoy)
        else:
            cd, ct = np.bincount(rs_d.draw(rng), minlength=ndata).astype(float), np.bincount(rs_t.draw(rng), minlength=ntoy).astype(float)
        for n in names:
            cn = cd if n == "data" else ct
            for rg in ranges:
                res[n][rg].append(curves[n].med(rg, cn))
    out = {}
    W = np.array([popw[rg] for rg in RANGES3])
    for n in names:
        med = {rg: np.array(res[n][rg]) for rg in ranges}
        ex = {rg: med[rg] / med[HI] - 1.0 for rg in RANGES3}
        ex["40-82"] = (W[0] * ex[RANGES3[0]] + W[1] * ex[RANGES3[1]]) / (W[0] + W[1])
        ex["40-118"] = (W[0] * ex[RANGES3[0]] + W[1] * ex[RANGES3[1]] + W[2] * ex[RANGES3[2]]) / W.sum()
        out[n] = dict(ex=ex, med=med)
    keys = RANGES3 + ["40-82", "40-118"]
    for n in names:
        o = out[n]
        o["exv"] = {k: (o["ex"][k][0], float(np.std(o["ex"][k][1:]))) for k in keys}
        o["medv"] = {rg: (o["med"][rg][0], float(np.std(o["med"][rg][1:]))) for rg in ranges}
        if n != "data":
            o["frac"] = {k: (o["ex"][k][0] / out["data"]["ex"][k][0], float(np.std(o["ex"][k][1:] / out["data"]["ex"][k][1:]))) for k in keys}
    return out


def plane_curves(rt, S, d, arms, fac, prior_s, sel, w_arms):
    """Prepare data curve and toy curves (selection sel in 'both' | 'none'); arms: name -> combined toy dict.  Returns dict of Curves, data strata, sizes, popw, toy plane medians."""
    km = d["keep"][sel] & d["clean"] & np.isfinite(d["integral"])
    ixd = np.nonzero(km)[0]
    Id, rd, wd, sd = d["integral"][ixd].astype(np.float64), (d["raw"] / d["integral"])[ixd].astype(np.float64), d["w"][ixd], d["stratum"][ixd].astype(np.int64)
    ranges = RANGES3 + [HI]
    cur = {"data": Curve(Id, rd, wd, np.arange(ixd.size), ranges)}
    plane = {"data": (Id, rd, wd)}
    ntoy = None
    for n, R in arms.items():
        base = toy_base(R, fac, chi2cut=(sel == "both"))
        I = R["amain"].astype(np.float64) * R["inj_im"]
        with np.errstate(all="ignore"):
            r = R["raw"].astype(np.float64) / I
        ntoy = I.size
        m = base & np.isfinite(r)
        ids = np.arange(ntoy)
        cur[n] = Curve(I[m], r[m], w_arms[n][m], ids[m], ranges)
        plane[n] = (I[m], r[m], w_arms[n][m])
    popw = {rg: float(wd[(Id >= rg[0]) & (Id < rg[1])].sum()) for rg in RANGES3}
    return cur, sd, ixd.size, ntoy, popw, plane


def plane_bins(plane, edges, nboot, rng):
    """Weighted median per bin (no bootstrap error unless needed): value, err from the Kish n_eff asymptotics (1.2533 sigma_MAD / sqrt(n_eff))."""
    out = {}
    for n, (I, r, w) in plane.items():
        v = {k: np.full(edges.size - 1, np.nan) for k in ("med", "err", "x")}
        ib = np.searchsorted(edges, I, side="right") - 1
        for b in range(edges.size - 1):
            m = ib == b
            if m.sum() < 20:
                continue
            q = wq(r[m], w[m], [0.16, 0.5, 0.84])
            ne = w[m].sum() ** 2 / (w[m] ** 2).sum()
            v["med"][b] = q[1]
            v["err"][b] = 1.2533 * 0.5 * (q[2] - q[0]) / np.sqrt(ne)
            v["x"][b] = wq(I[m], w[m], [0.5])[0]
        out[n] = v
    return out


def chi2_diag(chi2, I, w, bins=((57, 118), (118, 170), (170, 250), (250, 400), (400, 800))):
    """Weighted median chi2/dof and fraction chi2/dof > 4 per integral bin (rows before the chi2 cut)."""
    out = []
    for lo, hi in bins:
        m = (I >= lo) & (I < hi) & np.isfinite(chi2)
        if m.sum() < 50:
            out.append((lo, hi, int(m.sum()), np.nan, np.nan, np.nan))
            continue
        ne = w[m].sum() ** 2 / (w[m] ** 2).sum()
        f = float(w[m & (chi2 > c4.CHI2_CUT)].sum() / w[m].sum())
        out.append((lo, hi, int(m.sum()), float(wq(chi2[m], w[m], [0.5])[0]), 100 * f, 100 * float(np.sqrt(f * (1 - f) / ne))))
    return out


# ------------------------------------------------------------------------------------------------------------ noise tails
def noise_tails(rt, S, nb, rng):
    """Tail fractions beyond k sigma_module of pedestal-subtracted pedestal-region samples: all segments, clean segments (the S2 bank), stitched records; Gaussian reference."""
    x, ped, mi = nb["x"], nb["ped"], nb["mi"]
    sg = nb["sig"][mi]
    ok = np.isfinite(sg)
    res = (x - ped[:, None]) / sg[:, None]
    out = {}
    for name, m in (("all", ok), ("clean", ok & nb["clean"])):
        r = res[m]
        n = r.size
        out[name] = {kk: (float((np.abs(r) > kk).mean()), n) for kk in (3, 4, 5)}
        out[name]["n_seg"] = int(m.sum())
    mods = rng.choice(nb["elig"], 20000)
    st = s2.stitch_noise(nb, mods, rng)
    rs = (st - pr.pedestal(st)[:, None]) / nb["sig"][mods][:, None]
    out["stitched"] = {kk: (float((np.abs(rs) > kk).mean()), rs.size) for kk in (3, 4, 5)}
    from math import erfc, sqrt
    out["gauss"] = {kk: (erfc(kk / sqrt(2)), 10 ** 9) for kk in (3, 4, 5)}
    out["frac_unclean"] = float((ok & ~nb["clean"]).sum() / ok.sum())
    return out


# ------------------------------------------------------------------------------------------------------------ plotting
def text_page(pdf, title, lines, fs=9):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.04, 0.965, title, fontsize=14, weight="bold", va="top")
    wrapped = []
    for l in lines:
        ind = len(l) - len(l.lstrip())
        wrapped += textwrap.wrap(l, width=int(128 * 7.5 / fs), subsequent_indent=" " * (ind + 4), replace_whitespace=False, drop_whitespace=False) or [""]
    fig.text(0.03, 0.93, "\n".join(wrapped), fontsize=fs, family="monospace", va="top")
    pdf.savefig(fig)
    plt.close(fig)


class Tsv:
    cols = ["table", "run_type", "variant", "quantity", "lo", "hi", "n", "value", "err", "note"]

    def __init__(self):
        self.rows = []

    def add(self, table, rt, variant, quantity, lo, hi, n, value, err, note=""):
        self.rows.append((table, rt, variant, quantity, lo, hi, n, value, err, note))

    def write(self, path):
        c4.write_tsv(path, self.rows, self.cols)


def page_scatter(pdf, M):
    fig, axs = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
    for ax, rt in zip(axs.ravel(), RTS):
        m = M[rt]
        bd = [b for b in m["data"] if b["ok"]][: len(SB) - 1]
        bt = [b for b in m["none"] if b["ok"]][: len(SB) - 1]
        x = np.array([b["imed"] for b in bd])
        for key, lab, col, mk in (("rhw_total", "data raw/integral (total)", "k", "o"), ("rhw_phase", "template phase part (pred at fitted t)", "tab:green", "s"), ("rhw", "data residual rho (phase removed)", "tab:blue", "D"),
                                  ("noise", "noise term (sigma_ref)", "tab:gray", "x"), ("sig_var", "sigma_shape (variance; noise removed)", "tab:red", "*")):
            v = np.array([b[key][0] for b in bd])
            e = np.array([b[key][1] for b in bd])
            ax.errorbar(x, 100 * v, yerr=100 * e, fmt=mk + "-", color=col, ms=6 if mk != "*" else 10, capsize=2, lw=1, label=lab)
        ax.plot(np.array([b["imed"] for b in bt]), [100 * b["rhw"][0] for b in bt], "v--", color="tab:orange", ms=5, lw=1, label="toy no scatter: residual rho")
        xs = np.geomspace(60, 3000, 60)
        ax.plot(xs, 100 * np.sqrt(m["c0"] ** 2 + m["c1"] ** 2 / xs), "r:", lw=1.5, label=f"fit c0 = {100 * m['c0']:.2f} %, c1 = {100 * m['c1']:.2f} % (I^-1/2)")
        ax.axvline(FIT_LO, color="0.6", lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.3, 12)
        ax.set_title(lc.RT_LABEL[rt])
        ax.set_xlabel("fitted integral A I_m (bin median)")
        ax.set_ylabel("relative spread (%)")
        ax.grid(alpha=0.3, which="both")
    axs[0, 0].legend(fontsize=8)
    fig.suptitle("S7a measured shape scatter (curves: half 16-84 % width; sigma_shape: std, noise removed); clean selected rows, population weighted; left of the grey line = selection-affected, not fitted", fontsize=10)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_phase(pdf, PH):
    fig, axs = plt.subplots(1, 3, figsize=(15, 5.5))
    for rt in RTS:
        p = PH[rt]
        axs[0].errorbar(p["x"], p["med_r0"], yerr=p["err_r0"], fmt="o", color=COL[rt], ms=4, capsize=2, label=f"data {lc.RT_LABEL[rt]}")
        axs[0].plot(p["x"], p["med_pred"], "-", color=COL[rt], lw=1.5)
        axs[1].errorbar(p["x"], p["med_rho"], yerr=p["err_rho"], fmt="o-", color=COL[rt], ms=4, capsize=2, lw=0.8, label=lc.RT_LABEL[rt])
        axs[2].errorbar(p["x"], 100 * p["sig"], yerr=100 * p["sig_err"], fmt="o-", color=COL[rt], ms=4, capsize=2, lw=0.8, label=lc.RT_LABEL[rt])
    axs[0].set_ylabel("median raw peak / fitted integral")
    axs[0].set_title("sampling-phase dependence (integral 400-3000):\npoints data, lines = template prediction at the fitted phase")
    axs[1].set_ylabel("median rho = (raw/integral)/pred")
    axs[1].set_title("residual after the phase prediction")
    axs[1].axhline(1, color="k", lw=0.6)
    axs[2].set_ylabel("sigma_shape (variance, noise removed) (%)")
    axs[2].set_title("true shape scatter vs fitted phase")
    for ax in axs:
        ax.set_xlabel("fitted onset phase t mod 4 ns")
        ax.grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    fig.suptitle("S7a source: pure sampling-phase part (template) vs residual shape scatter", fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_modules(pdf, MS):
    fig, axs = plt.subplots(1, 2, figsize=(13, 5.5))
    for rt in RTS:
        s = MS[rt]
        axs[0].hist(100 * s["vals"], bins=np.linspace(0, 8, 41), histtype="step", color=COL[rt], lw=1.5, label=f"{lc.RT_LABEL[rt]}: {s['n_mod']} modules, median {100 * np.median(s['vals']):.2f} %")
    axs[0].set_xlabel("per-module sigma_shape, integral 400-3000 (%)")
    axs[0].set_ylabel("modules")
    axs[0].legend(fontsize=8)
    axs[0].set_title("module-to-module distribution (modules with >= 100 rows)")
    for rt in RTS:
        s = MS[rt]
        axs[1].plot(s["imed_mod"], 100 * s["vals"], ".", color=COL[rt], ms=3, alpha=0.5)
    axs[1].set_xlabel("module I_m")
    axs[1].set_ylabel("sigma_shape (%)")
    axs[1].set_title("vs the module's template integral I_m")
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_closure(pdf, CL):
    fig, axs = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
    for ax, rt in zip(axs.ravel(), RTS):
        for v in ("data", "none", "str", "pk"):
            b = [x for x in CL[rt][v] if x["ok"]][: len(SB) - 1]
            ax.errorbar([x["imed"] for x in b], [100 * x["rhw"][0] for x in b], yerr=[100 * x["rhw"][1] for x in b], fmt="o-" if v == "data" else "s--", color=VCOL[v], ms=5, capsize=2, lw=1, label=VLAB[v])
        ax.axvline(FIT_LO, color="0.6", lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.4, 15)
        ax.set_title(lc.RT_LABEL[rt])
        ax.set_xlabel("fitted integral")
        ax.set_ylabel("residual rho half width (%): data vs toys")
        ax.grid(alpha=0.3, which="both")
    axs[0, 0].legend(fontsize=9)
    fig.suptitle("S7a closure: toy scatter anchors tuned on the bins right of the grey line (170-3000); left of it = extrapolation test", fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_plane(pdf, PL, edges):
    fig, axs = plt.subplots(2, 4, figsize=(20, 9), sharex=True, gridspec_kw=dict(height_ratios=[2.2, 1]))
    for j, rt in enumerate(RTS):
        ax, ar = axs[0, j], axs[1, j]
        P = PL[rt]
        for v in ("data", "none", "str", "pk"):
            p = P[v]
            ok = np.isfinite(p["med"])
            ax.errorbar(p["x"][ok], p["med"][ok], yerr=p["err"][ok], fmt="o" if v == "data" else "s", ms=4 if v == "data" else 3.5, color=VCOL[v], capsize=2 if v == "data" else 0, ls="-" if v != "data" else "none", lw=1, label=VLAB[v])
            if v != "data":
                d = P["data"]
                r = p["med"] / d["med"]
                er = r * np.hypot(p["err"] / p["med"], d["err"] / d["med"])
                ok = np.isfinite(r)
                ar.errorbar(p["x"][ok], r[ok], yerr=er[ok], fmt="s-", color=VCOL[v], ms=3.5, lw=1, capsize=0)
        ax.set_xscale("log")
        ax.set_ylim(0.125, 0.30)
        ax.set_xlim(12, 2500)
        ax.set_title(lc.RT_LABEL[rt])
        ax.set_ylabel("median raw peak / fitted integral")
        ax.grid(alpha=0.3)
        ar.axhline(1, color="k", lw=0.8)
        ar.set_ylim(0.9, 1.15)
        ar.set_xlabel("fitted integral A I_m")
        ar.set_ylabel("toy / data")
        ar.grid(alpha=0.3)
    axs[0, 0].legend(fontsize=8, loc="upper right")
    fig.suptitle("S7a data plane: median raw / FITTED integral per fitted-integral bin; data = standing selection (both cuts); toys with the chi2 cut (toy bins below 40 are toy-only)", fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_excess(pdf, EXR):
    fig, axs = plt.subplots(1, 4, figsize=(19, 5.5), sharey=True)
    keys = RANGES3 + ["40-82"]
    labs = [f"{int(a)}-{int(b)}" for a, b in RANGES3] + ["pooled 40-82"]
    for ax, rt in zip(axs, RTS):
        E = EXR[rt]
        x = np.arange(len(keys))
        for i, v in enumerate(("data", "none", "str", "pk")):
            vals = [100 * E[v]["exv"][k][0] for k in keys]
            errs = [100 * E[v]["exv"][k][1] for k in keys]
            ax.bar(x + (i - 1.5) * 0.2, vals, 0.2, yerr=errs, color=VCOL[v], label=VLAB[v], capsize=2)
        ax.set_xticks(x)
        ax.set_xticklabels(labs, rotation=20)
        ax.set_title(lc.RT_LABEL[rt])
        ax.grid(alpha=0.3, axis="y")
    axs[0].set_ylabel("excess of the median raw/integral over the 200-3000 level (%)")
    axs[0].legend(fontsize=8)
    fig.suptitle("S7a excess over the high-integral level (own level per curve), 68 % bootstrap errors", fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog="see the module docstring")
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--nboot", type=int, default=100)
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--out", default=str(HERE / f"linearity_S7a_{STAMP}"))
    a = ap.parse_args()
    t_all = time.time()
    tsv = Tsv()
    rng = np.random.default_rng(SEED7)
    # prior slope (as S2)
    S_, NB_, DAT, D = {}, {}, {}, {}
    slopes = {}
    for rt in RTS:
        S_[rt] = lc.rt_setup(rt, lc.RT_RUNS[rt][0])
        NB_[rt] = s2.noise_bank(rt, S_[rt])
        D[rt] = c4.load_data(rt)
        dd = lc.load_cache("data", rt)
        w = lc.row_weights(rt, dd)
        e = np.geomspace(15, 60, 8)
        h, _ = np.histogram(dd["amain"], bins=e, weights=w)
        cnt, _ = np.histogram(dd["amain"], bins=e)
        xm = np.sqrt(e[:-1] * e[1:])
        ok = cnt > 20
        slopes[rt] = -np.polyfit(np.log(xm[ok]), np.log(h[ok] / np.diff(e)[ok]), 1, w=np.sqrt(cnt[ok]))[0]
    sdat = float(np.mean(list(slopes.values())))
    prior_s = min(s2.SLOPES, key=lambda s: abs(s - sdat))
    log(f"[S7a] data dN/dA slope {sdat:.2f} -> prior A^-{prior_s:g}")
    FAC = {rt: toy_fac(S_[rt], rt) for rt in RTS}

    # ---- Part 1: measured shape scatter
    M, DR, CLd = {}, {}, {}
    for rt in RTS:
        dr = data_rows(rt, S_[rt], D[rt])
        DR[rt] = dr
        bd = binned_rho(dr, dr["w"], a.nboot, rng, st=dr["st"])
        M[rt] = dict(data=bd)
        # toy no scatter (S2 arms, paired) with the chi2 cut
        arm = {"stitch": s2_arm(rt, "stitch"), "dense": s2_arm(rt, "dense")}
        C0 = s2.combine(arm["stitch"], arm["dense"])
        tr = toy_rows(C0, S_[rt], toy_base(C0, FAC[rt]))
        wt = C0["inj_A"][tr["ix"]] ** (1.0 - prior_s) * C0["w0"][tr["ix"]]
        M[rt]["none"] = binned_rho(tr, wt, a.nboot, rng)
        bins = [(b["lo"], b["hi"]) for b in bd[: len(SB) - 1]]
        val = np.array([b["sig_var"][0] if b["ok"] else np.nan for b in bd[: len(SB) - 1]])
        err = np.array([b["sig_var"][1] if b["ok"] else np.nan for b in bd[: len(SB) - 1]])
        xmed = np.array([b["imed"] if b["ok"] else np.nan for b in bd[: len(SB) - 1]])
        c0, c1, cov = fit_sigma_curve(bins, val, err, xmed)
        M[rt].update(c0=c0, c1=c1)
        log(f"[S7a] {rt}: sigma_shape(I) fit: c0 = {100 * c0:.2f} %, c1 = {100 * c1:.2f} % (sigma^2 = c0^2 + c1^2/I); bins " + "; ".join(f"{b['lo']:g}-{b['hi']:g}: {100 * b['sig_var'][0]:.2f}+-{100 * b['sig_var'][1]:.2f}" for b in bd if b["ok"]))
        for tag, bl in (("data", bd), ("toy_none", M[rt]["none"])):
            seen = set()
            for b in bl:
                if not b["ok"] or (b["lo"], b["hi"]) in seen:
                    continue
                seen.add((b["lo"], b["hi"]))
                for q, key in (("sigma_shape_var", "sig_var"), ("sigma_shape_rob", "sig_rob"), ("rhw_resid", "rhw"), ("noise", "noise"), ("rhw_phase", "rhw_phase"), ("rhw_total", "rhw_total"), ("median_rho", "med")):
                    note = "population weighted; bins below 170 are selection-affected" if tag == "data" else "toy, paired S2 injections, chi2 cut, A^-%g weights" % prior_s
                    tsv.add("shape_scatter", rt, tag, q, b["lo"], b["hi"], b["n"], b[key][0], b[key][1], note)
        seen = set()
        for b, t in zip(bd, M[rt]["none"]):
            if b["ok"] and t["ok"] and (b["lo"], b["hi"]) not in seen:
                seen.add((b["lo"], b["hi"]))
                g, ge = gap_of(b, t)
                tsv.add("shape_scatter", rt, "data_vs_toy_none", "gap", b["lo"], b["hi"], b["n"], g, ge, "sqrt(rhw_data^2 - rhw_toy_noscatter^2)")
        tsv.add("shape_fit", rt, "data", "c0", FIT_LO, 3000, 0, c0, np.sqrt(max(cov[0, 0], 0)) / (2 * max(c0, 1e-9)) if c0 > 0 else np.nan, "sigma^2 = c0^2 + c1^2/I; err from the LS covariance of (c0^2, c1^2)")
        tsv.add("shape_fit", rt, "data", "c1", FIT_LO, 3000, 0, c1, np.sqrt(max(cov[1, 1], 0)) / (2 * max(c1, 1e-9)) if c1 > 0 else np.nan, "")
        # amplitude independence summary
        hi = [b for b in bd if b["ok"]][-4:]
        for b in hi:
            log(f"   {rt} integral {b['lo']:g}-{b['hi']:g}: n {b['n']} sigma_shape {fmt(*b['sig_var'])} % (robust {fmt(*b['sig_rob'])} %), noise {fmt(*b['noise'])} %, phase part {fmt(*b['rhw_phase'])} %, total {fmt(*b['rhw_total'])} %")
    # ---- phase / source and module spread
    PH, MS = {}, {}
    for rt in RTS:
        dr = DR[rt]
        m = (dr["I"] >= 400) & (dr["I"] < 3000)
        ph = np.mod(dr["t"][m], DT)
        edges = np.linspace(0, DT, 9)
        ib = np.clip(np.searchsorted(edges, ph, side="right") - 1, 0, 7)
        p = dict(x=0.5 * (edges[:-1] + edges[1:]), med_r0=np.zeros(8), err_r0=np.zeros(8), med_pred=np.zeros(8), med_rho=np.zeros(8), err_rho=np.zeros(8), sig=np.zeros(8), sig_err=np.zeros(8))
        for b in range(8):
            s = ib == b
            w, r0, pr_, rho, n2, st = dr["w"][m][s], dr["r0"][m][s], dr["pred"][m][s], dr["rho"][m][s], dr["n2"][m][s], dr["st"][m][s]
            fn = lambda ix: dict(r0=wq(r0[ix], w[ix], [0.5])[0], pred=wq(pr_[ix], w[ix], [0.5])[0], rho=wq(rho[ix], w[ix], [0.5])[0], sig=rho_stats(rho[ix], w[ix], n2[ix])["sig_var"])
            bs = boot(fn, int(s.sum()), st, 40, rng)
            p["med_r0"][b], p["err_r0"][b] = bs["r0"]
            p["med_pred"][b] = bs["pred"][0]
            p["med_rho"][b], p["err_rho"][b] = bs["rho"]
            p["sig"][b], p["sig_err"][b] = bs["sig"]
            tsv.add("phase", rt, "data", "sigma_shape_var", edges[b], edges[b + 1], int(s.sum()), bs["sig"][0], bs["sig"][1], "integral 400-3000; phase = fitted t mod 4 ns")
            tsv.add("phase", rt, "data", "median_ratio", edges[b], edges[b + 1], int(s.sum()), bs["r0"][0], bs["r0"][1], "raw/integral")
            tsv.add("phase", rt, "template", "median_pred", edges[b], edges[b + 1], int(s.sum()), bs["pred"][0], 0.0, "max_j shape(4j-t)/I_m")
        PH[rt] = p
        mm = dr["midx"][m]
        um, cn = np.unique(mm, return_counts=True)
        vals, ims, errs = [], [], []
        for u in um[cn >= 100]:
            s = mm == u
            v = rho_stats(dr["rho"][m][s], dr["w"][m][s], dr["n2"][m][s])["sig_var"]
            vals.append(v)
            ims.append(float(D[rt]["im"][dr["ix"][m][s]].mean()))
            errs.append(v / np.sqrt(2 * s.sum()))
        vals, ims, errs = np.array(vals), np.array(ims), np.array(errs)
        spread = np.sqrt(max(vals.std() ** 2 - np.mean(errs ** 2), 0))
        MS[rt] = dict(vals=vals, imed_mod=ims, n_mod=vals.size)
        tsv.add("module_spread", rt, "data", "sigma_shape_median", 400, 3000, vals.size, float(np.median(vals)), float(1.2533 * vals.std() / np.sqrt(vals.size)), "median over modules with >= 100 rows")
        tsv.add("module_spread", rt, "data", "sigma_shape_module_sd_intrinsic", 400, 3000, vals.size, float(spread), float(vals.std() / np.sqrt(2 * vals.size)), "sd across modules minus the expected statistical sd (sigma/sqrt(2n))")
        log(f"   {rt}: per-module sigma_shape (400-3000, {vals.size} modules): median {100 * np.median(vals):.2f} %, sd across modules {100 * vals.std():.2f} % (expected stat {100 * np.sqrt(np.mean(errs ** 2)):.2f} %; intrinsic {100 * spread:.2f} %)")

    # ---- Part 2: toy with scatter
    ARMS = {}
    CL = {}
    for rt in RTS:
        S, nb = S_[rt], NB_[rt]
        GL[rt] = dict(S=S, nb=nb, inj=s2.make_injections(rt, S, nb, s2.N_INJ), inj_dense=s2.make_injections(rt, S, nb, s2.N_DENSE, s2.A_DENSE_HI, 555), n_main=s2.N_INJ,
                      lnodes=np.log([100.0, 200.0, 400.0, 800.0]), lsig=np.log(np.full(4, 0.01)))
        # sanity: the 'none' variant reproduces the cached S2 chunk exactly
        o = run_chunk7((rt, "stitch", "none", 0, 1500))
        z = s2_arm(rt, "stitch")
        assert np.array_equal(o["raw"], z["raw"][:1500]) and np.array_equal(o["amain"], z["amain"][:1500]), "S2 pairing broken"
    GAIN0 = {"str": 3.5, "pk": 2.3}
    LSIG = {}
    for rt in RTS:
        DB = M[rt]["data"]
        for var in VARIANTS:
            t = time.time()
            ls, rtoy, rd, rn = calibrate(rt, var, DB, prior_s, FAC[rt], S_[rt], GAIN0[var])
            LSIG[(rt, var)] = (ls, GL[rt]["lnodes"].copy())
            log(f"[S7a] {rt} {var}: closure on the main arm, half width rho (%) in bins {CAL_BINS[:-1].tolist()}: data {np.round(100 * rd, 2).tolist()}, toy {np.round(100 * rtoy, 2).tolist()}, no scatter {np.round(100 * rn, 2).tolist()}; "
                f"sigma_inj (%) at I = {np.round(np.exp(GL[rt]['lnodes'])).astype(int).tolist()}: {np.round(100 * np.exp(ls), 2).tolist()}, {time.time() - t:.0f} s")
            for j in range(ls.size):
                tsv.add("shape_fit", rt, var, "sigma_inj", float(np.exp(GL[rt]["lnodes"][j])), float(np.exp(GL[rt]["lnodes"][j])), 0, float(np.exp(ls[j])), np.nan, "injected scatter (w - 1 for str, eps for pk) at the anchor integral; closure on the main arm")
    for rt in RTS:
        G = GL[rt]
        ARMS[rt] = {"none": s2.combine(s2_arm(rt, "stitch"), s2_arm(rt, "dense"))}
        for var in VARIANTS:
            G["lsig"], G["lnodes"] = LSIG[(rt, var)]
            Rm = get7(rt, "stitch", var, s2.N_INJ, a.jobs, a.rebuild)
            Rd = get7(rt, "dense", var, s2.N_DENSE, a.jobs, a.rebuild)
            ARMS[rt][var] = s2.combine(Rm, Rd)
            e = ARMS[rt][var]["eps"]
            tsv.add("shape_fit", rt, var, "eps_rms", 0, 0, int(e.size), float(e.std()), np.nan, "rms of the injected scatter variable (w - 1 or eps) over all injections (A^-1 injected, unweighted)")
        log(f"[S7a] {rt}: scatter arms ready, wall {time.time() - t_all:.0f} s")
    # closure on the combined arms
    for rt in RTS:
        CL[rt] = {"data": M[rt]["data"], "none": M[rt]["none"]}
        for var in VARIANTS:
            R = ARMS[rt][var]
            tr = toy_rows(R, S_[rt], toy_base(R, FAC[rt]))
            wt = R["inj_A"][tr["ix"]] ** (1.0 - prior_s) * R["w0"][tr["ix"]]
            CL[rt][var] = binned_rho(tr, wt, a.nboot, rng)
            seen = set()
            for b in CL[rt][var]:
                if b["ok"] and (b["lo"], b["hi"]) not in seen:
                    seen.add((b["lo"], b["hi"]))
                    for q, key in (("sigma_shape_var", "sig_var"), ("rhw_resid", "rhw"), ("noise", "noise")):
                        tsv.add("shape_scatter", rt, f"toy_{var}", q, b["lo"], b["hi"], b["n"], b[key][0], b[key][1], "toy with scatter, chi2 cut")
            log(f"   {rt} {var} closure (rhw data / toy), %: " + "; ".join(f"{bd['lo']:g}-{bd['hi']:g}: {100 * bd['rhw'][0]:.2f} / {100 * bt['rhw'][0]:.2f}" for bd, bt in zip(CL[rt]["data"], CL[rt][var]) if bd["ok"] and bt["ok"]))

    # chi2 consistency of the toys with the data (before the chi2 cut)
    CH2 = {}
    for rt in RTS:
        dm = D[rt]["keep"]["exo"] & D[rt]["clean"] & np.isfinite(D[rt]["integral"])
        CH2[(rt, "data")] = chi2_diag(D[rt]["chi2"][dm], D[rt]["integral"][dm].astype(np.float64), D[rt]["w"][dm])
        for v in ("none",) + VARIANTS:
            R = ARMS[rt][v]
            m = toy_base(R, FAC[rt], chi2cut=False)
            CH2[(rt, v)] = chi2_diag(R["chi2"][m], (R["amain"].astype(np.float64) * R["inj_im"])[m], (R["inj_A"] ** (1.0 - prior_s) * R["w0"])[m])
        for v in ("data", "none") + VARIANTS:
            for (lo, hi, n, med_, f, fe) in CH2[(rt, v)]:
                tsv.add("chi2_diag", rt, v if v == "data" else f"toy_{v}", "median_chi2", lo, hi, n, med_, np.nan, "clean rows before the chi2 cut (data: exo cut applied)")
                tsv.add("chi2_diag", rt, v if v == "data" else f"toy_{v}", "frac_chi2_gt4_pct", lo, hi, n, f, fe, "percent of rows with chi2/dof > 4")
        log(f"[S7a] {rt} chi2/dof: fraction > 4 (%) in bins 118-170/170-250/250-400/400-800: " + "; ".join(f"{v}: " + "/".join(f"{x[4]:.1f}" for x in CH2[(rt, v)][1:]) for v in ("data", "none") + VARIANTS) + " ; median: " + "; ".join(f"{v}: " + "/".join(f"{x[3]:.2f}" for x in CH2[(rt, v)][1:]) for v in ("data", "none") + VARIANTS))

    # ---- Part 3: data plane
    EXR, PL, CHK = {}, {}, {}
    edges = s2.DEDGES
    for sel, names in (("both", ("data", "none", "str", "pk")), ("none", ("data", "none"))):
        for rt in RTS:
            arms = {n: ARMS[rt][n] for n in names if n != "data"}
            w_arms = {n: R["inj_A"] ** (1.0 - prior_s) * R["w0"] for n, R in arms.items()}
            cur, sd, nd, nt, popw, plane = plane_curves(rt, S_[rt], D[rt], arms, FAC[rt], prior_s, sel, w_arms)
            E = excess_table(rt, cur, sd, a.nboot, np.random.default_rng(SEED7 + 11 * RTS.index(rt)), nt, nd, popw)
            (EXR if sel == "both" else CHK)[rt] = E
            if sel == "both":
                PL[rt] = plane_bins(plane, edges, a.nboot, rng)
                for v in PL[rt]:
                    pb = PL[rt][v]
                    ed = lc.EDGES if v == "data" else edges
                    for b in range(pb["med"].size):
                        if np.isfinite(pb["med"][b]):
                            tsv.add("plane", rt, v if v == "data" else f"toy_{v}", "median_ratio", edges[b], edges[b + 1], 0, pb["med"][b], pb["err"][b], "weighted median raw/fitted integral; err 1.2533 rhw/sqrt(n_eff)")
            tb = "excess" if sel == "both" else "check_s2"
            for n in E:
                for k in RANGES3 + ["40-82", "40-118"]:
                    lo, hi = (k if isinstance(k, tuple) else tuple(float(x) for x in k.split("-")))
                    tsv.add(tb, rt, n if n == "data" else f"toy_{n}", "excess_pct", lo, hi, nd if n == "data" else nt, 100 * E[n]["exv"][k][0], 100 * E[n]["exv"][k][1], f"sel {sel}; excess of the range median over the own 200-3000 median")
                    if n != "data":
                        tsv.add(tb, rt, f"toy_{n}", "fraction_pct", lo, hi, nt, 100 * E[n]["frac"][k][0], 100 * E[n]["frac"][k][1], f"sel {sel}; excess_toy / excess_data")
            for n in E:
                tsv.add("plane_level", rt, n if n == "data" else f"toy_{n}", f"median_200_3000_sel_{sel}", HI[0], HI[1], 0, E[n]["medv"][HI][0], E[n]["medv"][HI][1], "high-integral level (median raw/integral)")
            log(f"[S7a] {rt} sel {sel}: data excess (%): " + "; ".join(f"{k if isinstance(k, str) else '%g-%g' % k}: {fmt(*E['data']['exv'][k])}" for k in RANGES3 + ['40-82', '40-118']))
            for n in E:
                if n != "data":
                    log(f"      toy {n}: excess " + "; ".join(f"{k if isinstance(k, str) else '%g-%g' % k}: {fmt(*E[n]['exv'][k])}" for k in RANGES3 + ['40-82']) + " | fraction % " + "; ".join(f"{k if isinstance(k, str) else '%g-%g' % k}: {fmt(*E[n]['frac'][k])}" for k in RANGES3 + ['40-82', '40-118']))
    # pooled over run types
    POOL = {}
    for sel, EE in (("both", EXR), ("none", CHK)):
        for n in EE[RTS[0]]:
            if n == "data":
                continue
            for k in RANGES3 + ["40-82", "40-118"]:
                v = np.array([EE[rt][n]["frac"][k][0] for rt in RTS])
                e = np.array([EE[rt][n]["frac"][k][1] for rt in RTS])
                w = 1.0 / e ** 2
                mu = float((w * v).sum() / w.sum())
                chi2dof = float((w * (v - mu) ** 2).sum() / max(len(v) - 1, 1))          # run types disagree: scale the error by sqrt(max(1, chi2/dof)) (as S6's wmean_scaled)
                POOL[(sel, n, k)] = (mu, float(np.sqrt(max(1.0, chi2dof) / w.sum())))
                lo, hi = (k if isinstance(k, tuple) else tuple(float(x) for x in k.split("-")))
                tsv.add("excess" if sel == "both" else "check_s2", "pooled", f"toy_{n}", "fraction_pct", lo, hi, 0, 100 * POOL[(sel, n, k)][0], 100 * POOL[(sel, n, k)][1], f"sel {sel}; inverse-variance mean over the four run types, error scaled by sqrt(max(1, chi2/dof)) for the run-type disagreement")
    # S2 published values
    S2PUB = {}
    for line in open(HERE / "linearity_S2_20261119.tsv").read().split("\n")[1:]:
        f = line.split("\t")
        if len(f) > 13 and f[0] == "excess_fraction" and f[2] == f"toy_s{prior_s:g}" and f[3] == "0":
            S2PUB[f[1]] = (float(f[12]), float(f[13]))
        elif len(f) > 13 and f[0] == "excess_fraction" and f[1] == "pooled" and f[2] == f"toy_s{prior_s:g}":
            S2PUB["pooled"] = (float(f[12]), float(f[13]))
    for rt, v in S2PUB.items():
        tsv.add("check_s2", rt, "S2_published", "fraction_pct", 40, 82, 0, 100 * v[0], 100 * v[1], f"linearity_S2_20261119.tsv excess_fraction toy_s{prior_s:g}, no selection, absolute excess over flat 200-1000")
    log("[S7a] CHECK vs S2 (selection none both sides; fraction % pooled 40-82): " + "; ".join(f"{rt}: mine {fmt(*CHK[rt]['none']['frac']['40-82'], d=1)} (S2 {100 * S2PUB[rt][0]:.1f} +- {100 * S2PUB[rt][1]:.1f})" for rt in RTS) + f"; pooled mine {100 * POOL[('none', 'none', '40-82')][0]:.1f} +- {100 * POOL[('none', 'none', '40-82')][1]:.1f} (S2 {100 * S2PUB['pooled'][0]:.1f} +- {100 * S2PUB['pooled'][1]:.1f})")

    # S2's own code path on the same inputs (selection none, absolute excess over the flat 200-1000 value, windows 40-57 / 57-82 / 82-120)
    S2DEF = {}
    for rt in RTS:
        d = lc.load_cache("data", rt)
        cm = d["clean"] & np.isfinite(d["integral"])
        wr = lc.row_weights(rt, d)[cm]
        DW = s2.wbin(d["integral"][cm], (d["raw"] / d["integral"])[cm], wr, s2.WIN_EDGES)
        POPW = np.array([wr[(d["integral"][cm] >= s2.WIN_EDGES[i]) & (d["integral"][cm] < s2.WIN_EDGES[i + 1])].sum() for i in range(3)])
        DATc = s2.data_curve(rt)
        C = ARMS[rt]["none"]
        msk = toy_base(C, FAC[rt], chi2cut=False)
        w = C["inj_A"] ** (1.0 - prior_s) * C["w0"]
        tc = s2.toy_curve(C, msk, w)
        tw = s2.toy_curve(C, msk, w, "raw", s2.WIN_EDGES)
        e = s2.excess(tw, DW, s2.flat_value(tc["xmed"], tc["med"], tc["err"]), s2.flat_value(DATc["xmed"], DATc["med"], DATc["err"]), POPW)
        S2DEF[rt] = (e["frac"], e["frac_err"])
        tsv.add("check_s2", rt, "toy_none_S2code", "fraction_pct", 40, 82, 0, 100 * e["frac"], 100 * e["frac_err"], f"s2.excess on the same arms (selection none; prior A^-{prior_s:g}); error = S2's propagated one")
    log("[S7a] CHECK with S2's own code on these arms: " + "; ".join(f"{rt}: {100 * S2DEF[rt][0]:.1f} +- {100 * S2DEF[rt][1]:.1f}" for rt in RTS))

    # ---- Part 4: noise tails
    NT = {}
    for rt in RTS:
        NT[rt] = noise_tails(rt, S_[rt], NB_[rt], rng)
        for v in ("all", "clean", "stitched", "gauss"):
            for kk in (3, 4, 5):
                f, n = NT[rt][v][kk]
                p, lo_, hi_ = c4.wilson(f * n, n) if n < 1e8 else (f, 0, 0)
                tsv.add("noise_tails", rt, v, "tail_fraction", kk, kk, int(n) if n < 1e8 else 0, f, 0.5 * (lo_ + hi_), "fraction of pedestal-region samples with |x - ped| > k sigma_module")
        tl = {v: [NT[rt][v][k][0] for k in (3, 4, 5)] for v in ("all", "clean", "stitched", "gauss")}
        log(f"[S7a] {rt}: noise tails > 3/4/5 sigma: all {[f'{x:.2e}' for x in tl['all']]}, clean {[f'{x:.2e}' for x in tl['clean']]}, stitched {[f'{x:.2e}' for x in tl['stitched']]}, Gauss {[f'{x:.1e}' for x in tl['gauss']]}; unclean segments {100 * NT[rt]['frac_unclean']:.2f} %")

    # ---- PDF
    with PdfPages(a.out + ".pdf") as pdf:
        L = ["Question", "  S2 (template pulses injected into real noise, read-out + production chain) reproduces 63 +- 1 % of the 40-82 excess of the median raw peak / fitted integral over its high-integral level.",
             "  Test of one candidate for the rest: real pulses differ from the module template (pulse-shape scatter): at fixed integral the peak scatters, and the DAQ threshold (sample > ped + 10 ADC) and the A >= 10 cut select upward-scattered peaks.", "",
             "Method (details: module docstring)",
             "  1. MEASURE the scatter in data: clean selected rows (standing selection 'both'), population weighted (row_weights).  rho = (raw/integral) / pred, pred = template peak/integral at the row's fitted phase.",
             "     sigma_shape = sqrt(var_w(rho)/median^2 - <n2>), n2 = (sigma_ref/raw)^2 (1 + 1/30 - s_pk^2/sum s^2); bootstrap errors (rows within strata).  Robust variant and toy-matched 'gap' in the TSV.",
             "  2. TOY: the S2 injections (same modules, A, t0, noise: the arm 'none' is the cached S2 arm) repeated with a shape scatter that keeps the integral: 'str' time stretch w ~ N(1, sigma_w(I)), 'pk' local peak bump (tau 4 ns).",
             f"     sigma_inj(I): piecewise power law through 4 anchors (the bins above integral {FIT_LO:g}), each tuned by closure of the half width of rho of the toy to the data's (10 damped fixed-point iterations on the 30000-injection main arm); below the lowest anchor the power law of the two lowest anchors is continued: the bins < {FIT_LO:g} are the extrapolation test.",
             f"     Production chain + read-out + chi2/dof > 4 & E < 100 MeV cut (E = integral x run-type median factor: " + ", ".join(f"{rt[:9]} {FAC[rt]:.4f}" for rt in RTS) + " MeV/unit) on every toy arm; arms weighted A^-%g w0 (data slope %.2f)." % (prior_s, sdat),
             "  3. DATA PLANE: median raw/FITTED integral per fitted-integral bin; excess of the range medians (40-57, 57-82, 82-118) over the own 200-3000 median; fraction explained = toy excess / data excess; paired bootstrap",
             f"     ({a.nboot} replicates: injections resampled jointly for the arms, data rows within strata).  Figure of merit: population-weighted medians only.", "",
             "Caveats", "  - Exotic f1-f4 flags need cluster information: applied to the data side only (they remove ~0.1-1 % of the rows); the toy has no flags.",
             "  - The toy modules are drawn uniformly from the eligible modules, not by rate; at fixed fitted-integral bin the module-I_m mix differs from the data (S2 caveat); the 40-57 bin of the toy is populated only by low-I_m modules (few rows).",
             "  - sigma_shape is not amplitude independent: the injected-scatter anchors (closure) and their power-law interpolation are assumptions; the extrapolation to integral < 170 is tested, not fitted.",
             "  - The shape scatter models are two crude parametrisations (stretch, local peak bump) of an unknown pulse-to-pulse variation; both are calibrated to the same measured peak/integral scatter.",
             "  - The scatter measured here includes anything that makes the fitted integral and the raw peak disagree beyond phase and noise (PMT photo-statistics, pile-up tails not flagged, fit-template mismatch).", ""]
        L.append("Run-type factors / priors: " + ", ".join(f"{rt} slope {slopes[rt]:.2f}" for rt in RTS))
        text_page(pdf, "S7a shape scatter: question, method, caveats", L, fs=8.5)
        page_scatter(pdf, M)
        page_phase(pdf, PH)
        page_modules(pdf, MS)
        L = ["Measured sigma_shape (variance based, noise removed), population weighted, % +- bootstrap", "  bins: fitted integral; the scatter is NOT amplitude independent (falls ~ I^-1/2 and levels at c0)", ""]
        L.append(f"{'bin':>10} " + " ".join(f"{rt[:12]:>16}" for rt in RTS))
        for i in range(len(SB_HIGH) + len(SB) - 1):
            row = []
            for rt in RTS:
                b = M[rt]["data"][i]
                row.append(fmt(*b["sig_var"]) if b["ok"] else "n/a")
            b0 = M[RTS[0]]["data"][i]
            L.append(f"{b0['lo']:>5g}-{b0['hi']:<5g} " + " ".join(f"{r:>16}" for r in row))
        L += ["", "rows: standing selection, clean.  Robust variant (half 16-84 % width, noise removed), noise term and phase part: see TSV.", "", "Fit sigma^2 = c0^2 + c1^2 / I (bins >= 170):"]
        for rt in RTS:
            L.append(f"  {lc.RT_LABEL[rt]:>16}: c0 = {100 * M[rt]['c0']:.2f} %, c1 = {100 * M[rt]['c1']:.2f} %; injected sigma at I = 170-250 / 800-3000: str {100 * np.exp(LSIG[(rt, 'str')][0][0]):.1f} / {100 * np.exp(LSIG[(rt, 'str')][0][-1]):.1f} %, pk {100 * np.exp(LSIG[(rt, 'pk')][0][0]):.1f} / {100 * np.exp(LSIG[(rt, 'pk')][0][-1]):.1f} %")
        L += ["", "Components at integral 200-3000 (population weighted): total spread of raw/integral, sampling-phase part (template), residual rho, noise, sigma_shape (var)"]
        for rt in RTS:
            b = M[rt]["data"][-1]
            L.append(f"  {lc.RT_LABEL[rt]:>16}: total {fmt(*b['rhw_total'])} %, phase {fmt(*b['rhw_phase'])} %, residual {fmt(*b['rhw'])} %, noise {fmt(*b['noise'])} %, sigma_shape {fmt(*b['sig_var'])} % (robust {fmt(*b['sig_rob'])} %)")
        L += ["", "Per-module (400-3000, modules with >= 100 rows): median sigma_shape and intrinsic module-to-module spread:"]
        for rt in RTS:
            s = MS[rt]
            L.append(f"  {lc.RT_LABEL[rt]:>16}: {s['n_mod']} modules, median {100 * np.median(s['vals']):.2f} %, sd {100 * s['vals'].std():.2f} %")
        text_page(pdf, "S7a measured shape scatter: table", L, fs=8.5)
        page_closure(pdf, CL)
        page_plane(pdf, PL, edges)
        page_excess(pdf, EXR)
        L = ["Fraction of the data excess (median raw/fitted integral over the own 200-3000 level) reproduced by the toy, 68 % bootstrap errors (injections paired across arms, data rows within strata)", "",
             f"{'run type':>16} {'range':>8} {'data excess %':>15} | " + " | ".join(f"{VLAB[v][:24]:>24}" for v in ("none", "str", "pk")) + "      (excess % / fraction %)"]
        for rt in RTS + ["pooled"]:
            for k in RANGES3 + ["40-82", "40-118"]:
                kn = k if isinstance(k, str) else "%g-%g" % k
                if rt == "pooled":
                    L.append(f"{'pooled':>16} {kn:>8} {'':>15} | " + " | ".join(f"{'':>11}{fmt(*POOL[('both', v, k)], d=0):>13}" for v in ("none", "str", "pk")))
                else:
                    E = EXR[rt]
                    L.append(f"{lc.RT_LABEL[rt]:>16} {kn:>8} {fmt(*E['data']['exv'][k]):>15} | " + " | ".join(f"{fmt(*E[v]['exv'][k], d=1):>11}{fmt(*E[v]['frac'][k], d=0):>13}" for v in ("none", "str", "pk")))
            L.append("")
        L += ["Check against S2 (no selection on either side, same code): fraction % pooled 40-82:"]
        for rt in RTS + ["pooled"]:
            m = fmt(*(CHK[rt]["none"]["frac"]["40-82"] if rt != "pooled" else POOL[("none", "none", "40-82")]), d=1)
            L.append(f"  {rt:>16}: this script {m}   S2's code on these arms " + (f"{100 * S2DEF[rt][0]:.1f} +- {100 * S2DEF[rt][1]:.1f}" if rt in S2DEF else "n/a") + f"   S2 published {100 * S2PUB[rt][0]:.1f} +- {100 * S2PUB[rt][1]:.1f}")
        L += ["", "chi2/dof > 4 fraction (%), integral bins 118-170 / 170-250 / 250-400 / 400-800 (clean rows before the chi2 cut): data / toy none / str / pk"]
        for rt in RTS:
            L.append(f"  {lc.RT_LABEL[rt]:>16}: " + " | ".join(f"{v}: " + "/".join(f"{x[4]:.1f}" for x in CH2[(rt, v)][1:]) for v in ("data", "none") + VARIANTS))
        L += ["", "Noise tails (fraction of pedestal-region samples beyond k sigma_module): all segments / clean (S2 bank) / stitched toy / Gaussian"]
        for rt in RTS:
            L.append(f"  {lc.RT_LABEL[rt]:>16}: " + "; ".join(f">{kk}s: {NT[rt]['all'][kk][0]:.1e} / {NT[rt]['clean'][kk][0]:.1e} / {NT[rt]['stitched'][kk][0]:.1e} / {NT[rt]['gauss'][kk][0]:.1e}" for kk in (3, 4, 5)) + f"; unclean {100 * NT[rt]['frac_unclean']:.2f} %")
        text_page(pdf, "S7a summary: fraction of the data excess explained", L, fs=7.5)
    tsv.write(a.out + ".tsv")
    log(f"[S7a] wrote {a.out}.pdf / .tsv; wall {time.time() - t_all:.0f} s")


if __name__ == "__main__":
    main()
