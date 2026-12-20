#!/usr/bin/env python3
"""linearity_s5_pedestal.py -- S5 of the raw-peak vs fitted-integral linearity study (2026-11-19): pedestal vs fit baseline, online NPED = 3 pedestal, baseline slope at low A.

    export PRAD2_DATABASE_DIR=/Users/L00338853/work/PRad/prad2evviewer/database
    python3 waveform_analysis/pileup_analysis/linearity/linearity_s5_pedestal.py [--jobs 4] [--stamp 20261119] [--out DIR]
    -> linearity_S5_<stamp>.pdf / .tsv next to this script (no new cache).

Question: does the choice of pedestal move the raw-peak linearity (the upward bend of raw / integral below integral ~100), and does the DAQ's pedestal handling (NPED = 3) or a baseline
slope at low amplitude matter?
Inputs: cache/data_<rt>.npz (stratified kept PbWO4 rows with waveforms), exo_<rt>.npz, noise_<rt>.npz (control), S3 TSV linearity_S3_<stamp>.tsv (validation); 4 run types, run 24937 excluded.
Selection: STANDING selection of S4-S7 = mode 'both' of linearity_s4s7_common (chi2/dof > 4 & E < 100 MeV removed, exotic f1-f4 removed) on CLEAN rows (k = 1, no overflow sample, main fit
window complete), as S3.  Validation (mode 'none', clean rows) must reproduce the S3 'bins'/'range' estimator-0 medians (P30 = the pipeline pedestal of S3).
DAQ parameters (database/daq_config.json, key fadc250_waveform.firmware, read at run time; emulator prad2dec/src/Fadc250FwAnalyzer.cpp): TET 10 ADC, NSB 8, NSA 56, NPEAK 1, NSAT 4, NPED 3, MAXPED 1.
Emulator logic (checked in the source): the TET comparison runs on s' = max(0, raw - PED) with PED a PROGRAMMABLE FIXED PER-CHANNEL pedestal (not per event); NPED / MAXPED define Vnoise =
mean of the first NPED samples of s' with samples s' > MAXPED dropped (fallback: unfiltered mean), a PER-EVENT quantity used as Vmin (pulse start / integration baseline), not as the TET reference.
So the data obey a single-sample criterion with the module constant (S2: 98 % pass) because the reference is PED; the NPED = 3 jitter enters only Vnoise.
Pedestals per row (all in ADC, raw units):
  P30 = ped_pipe (pileup_rates.pedestal, clipped mean of the first 30 samples; the pipeline pedestal of S1-S4)
  PF  = ped_fit (baseline fitted by the template fit; the pipeline may pin it via b_ref)
  P3  = plain mean of the first 3 samples
  P3c = firmware-style Vnoise: PED + mean of {max(0, Y_i - PED), i < 3, kept if <= MAXPED = 1}, PED = rint(PM) (the true PED is unknown; PM is its proxy)
  PM  = module constant: median of ped_pipe over the sample rows of the same (run, module)
Raw peak with pedestal P: max(Y - P) over the 100-sample record (= max(Y) - P); P = P30 reproduces the cached 'raw'.
Figures of merit: ratio r_P = raw_P / integral (integral = A_main I_m).  POPULATION-WEIGHTED median (lc.row_weights; S3 wquant convention, quantiles by interpolation of the cumulative
weight) per EDGES bin and per range; errors = std of 100 bootstrap replicates resampling rows within their integral strata.  Bend(P, range) = median(range) /
median(200-3000) - 1 with the reference of the same pedestal; shift = bend(P) - bend(P30); the replicate index is shared across pedestals for a range and for the reference (the same rows
are resampled for every pedestal), so the shift error is the paired error; the reference and range rows are independent.  Significance = shift / err.  No unweighted means are used.
Ranges: 40-57, 57-82, 82-118, 120-250, reference 200-3000 (S3).  A bin needs >= 20 rows.
Margin / DAQ page: the cached rows are DAQ-accepted.  margin_N(P) = max over samples of the N-consecutive-sample minimum (N = 1: max Y; N = 4: NSAT) minus P minus TET.  fail = margin < 0
(the criterion with that pedestal would NOT have accepted the row), near = margin < 2 ADC.  Fractions are population-weighted with 68 % Wilson errors from the Kish n_eff (linearity_s4s7_common.wfrac).
Under the true DAQ reference fail would be 0 (for the criterion the DAQ applies; the true reference is the integer PED, P3 / P3c only enter Vnoise).
Slope: least-squares slope of the samples versus sample index, in ADC per 100 ns (25 samples): (a) first 30 samples; (b) samples outside the pulse window = samples where the fitted
A_main shape(t_i - tmain) <= 0.5 ADC, need >= 20 (clean rows k = 1, so no second pulse).  Noise-only sigma of the slope for a row: 25 sigma_ref / sqrt(Sxx), Sxx = sum (i - mean i)^2 of
the used samples (white noise).  Fraction with |slope| > 3 sigma_slope with Wilson errors; control = the same fraction on the first 30 samples of noise_<rt> segments (unbiased noise records, same
sigma_ref per run and module; includes pulse remnants).  Effect on the fit: weighted Pearson correlation (Kish n_eff Fisher error) and weighted OLS coefficient (bootstrap error) of PF - P30
against the first-30 slope per bin / range.  No refit with a fixed baseline was done (the fit is not re-run); the effect on the fitted integral is bounded by the baseline offset
PF - P30 relative to A_main, shown on the pedestal-difference page.
Noise-only expectations on the pedestal-difference pages: P3 - P30 (P3 a subset of the 30 samples, white noise): half width sigma sqrt(1/3 - 1/30) = 0.548 sigma, brief value sigma / sqrt(3) = 0.577 sigma
(P3 alone); sigma = weighted median sigma_ref of the bin.
TSV (document): columns table, run_type, quantity, lo, hi, n, value, err, note.  Tables:
  check_s3     P30 weighted median per bin / range of mode none vs S3 (quantity ratio_P30_bin / ratio_P30_range; value = |ours - S3| / S3 err, err = S3 err; note carries both medians)
  ped_diff     quantity <A>-<B>_med / _q16 / _q84 / _hw (half width of 16/84) per bin (lo, hi = EDGES) and range with bootstrap errors; PF-P30_relA = (PF - P30) / A_main in percent; noise_exp_*: expectations
  ratio        quantity ratio_<P> (weighted median of raw_P / integral), dev_<P> (dev from the same-pedestal reference), shiftdev_<P>-P30 (paired), per EDGES bin (table ratio) and range (ratio_range)
  bend         quantity bend_<P> (percent), shift_<P>-P30 (percentage points; note: significance) per run type and range
  margin       quantity fail_N<n>_<P> / near_N<n>_<P> (percent; err = mean of the Wilson lo / hi, note has lo hi n_eff) per bin and range
  slope        quantity slope30_{med,q16,q84}, slopeout_{...}, frac3s_30, frac3s_out (percent; Wilson), noise_ctl_frac3s_30 (percent, lo = hi = 0), corr_PFmP30_slope30, ols_PFmP30_slope30
  n is the row count of the selected rows in the bin / range.
"""
from __future__ import annotations

import os
os.environ.setdefault("PRAD2_DATABASE_DIR", "/Users/L00338853/work/PRad/prad2evviewer/database")
import sys
import json
import time
import argparse
import textwrap
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import linearity_s4s7_common as sc                       # noqa: E402
import linearity_common as lc                            # noqa: E402
import numpy as np                                       # noqa: E402
import matplotlib                                        # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages     # noqa: E402

plt.rcdefaults()
RTS, RT_LABEL, EDGES = lc.RTS, lc.RT_LABEL, lc.EDGES
NB = EDGES.size - 1
HI = (200.0, 3000.0)
RANGES = [(40.0, 57.0), (57.0, 82.0), (82.0, 118.0), (120.0, 250.0), HI]
MIN_N = 20
PEDS = ["P30", "PF", "P3", "P3c", "PM"]
PCOL = {"P30": "k", "PF": "tab:red", "P3": "tab:blue", "P3c": "tab:cyan", "PM": "tab:green"}
DIFFS = ["PF-P30", "P3-P30", "P3c-P30", "PM-P30"]
QS = (0.16, 0.5, 0.84)
TET, MARGIN_NEAR = 10.0, 2.0
CFG_FILE = Path(os.environ["PRAD2_DATABASE_DIR"]) / "daq_config.json"
S3_TSV = HERE / "linearity_S3_20261119.tsv"
SLOPE_UNIT = 25.0                                        # samples per 100 ns


def k0(lo, hi):
    """key of a bin / range edge pair (S3 TSV carries 6 significant digits)."""
    return (round(float(lo), 0), round(float(hi), 0))


# ------------------------------------------------------------------------------------------------------------ statistics
def wquant(x, w, qs):
    """Weighted quantiles (same convention as linearity_s3_estimators.wquant)."""
    o = np.argsort(x)
    xs, cw = x[o], np.cumsum(w[o])
    return np.interp(np.asarray(qs) * cw[-1], cw - 0.5 * w[o], xs)


def _strata(st):
    u, first, cnt = np.unique(st, return_index=True, return_counts=True)
    return np.repeat(first, cnt), np.repeat(cnt, cnt)


def wstats(cols, w, st, seed=7, reps=False):
    """cols: dict name -> array (finite).  Per column: n, q16, med, q84 and bootstrap errors e16, err, e84 (std over replicates that resample rows within their strata st, the
    weights stay with the rows).  reps=True also returns R[name] = array [nb, 3] of replicate (q16, med, q84).  nan below MIN_N rows."""
    names = list(cols)
    n = w.size
    nan = dict(n=n, q16=np.nan, med=np.nan, q84=np.nan, e16=np.nan, err=np.nan, e84=np.nan)
    if n < MIN_N:
        return ({k: dict(nan) for k in names}, {k: None for k in names}) if reps else {k: dict(nan) for k in names}
    srt = np.argsort(st, kind="stable")
    w, st = w[srt], st[srt]
    X = {k: np.asarray(cols[k], float)[srt] for k in names}
    start, count = _strata(st)
    nb = 100
    rng = np.random.default_rng(seed)
    R = {k: np.empty((nb, 3)) for k in names}
    for b in range(nb):
        ix = start + np.minimum((rng.random(n) * count).astype(np.int64), count - 1)
        for k in names:
            R[k][b] = wquant(X[k][ix], w[ix], QS)
    out = {}
    for k in names:
        a, m, c = wquant(X[k], w, QS)
        s = R[k].std(axis=0)
        out[k] = dict(n=n, q16=a, med=m, q84=c, e16=s[0], err=s[1], e84=s[2])
    return (out, R) if reps else out


def wcorr(x, y, w):
    """(weighted Pearson r, OLS coefficient of y on x)."""
    mx, my = np.average(x, weights=w), np.average(y, weights=w)
    cxy = np.average((x - mx) * (y - my), weights=w)
    vx, vy = np.average((x - mx) ** 2, weights=w), np.average((y - my) ** 2, weights=w)
    return cxy / np.sqrt(vx * vy), cxy / vx


def wols_boot(x, y, w, st, nb=100, seed=11):
    """(weighted Pearson r, Fisher error with Kish n_eff, OLS coefficient y on x, bootstrap error of the coefficient); nan below MIN_N rows."""
    if x.size < MIN_N:
        return (np.nan,) * 4
    r, b = wcorr(x, y, w)
    srt = np.argsort(st, kind="stable")
    x, y, w, st = x[srt], y[srt], w[srt], st[srt]
    start, count = _strata(st)
    rng = np.random.default_rng(seed)
    bs = np.empty(nb)
    for i in range(nb):
        ix = start + np.minimum((rng.random(x.size) * count).astype(np.int64), count - 1)
        bs[i] = wcorr(x[ix], y[ix], w[ix])[1]
    return r, (1 - r * r) / np.sqrt(max(sc.kish(w) - 3, 1.0)), b, float(bs.std())


def bin_masks(x):
    """[(lo, hi, mask)] of the EDGES bins."""
    return [(EDGES[b], EDGES[b + 1], (x >= EDGES[b]) & ((x < EDGES[b + 1]) if b < NB - 1 else (x <= EDGES[b + 1]))) for b in range(NB)]


def range_masks(x):
    return [(lo, hi, (x >= lo) & (x < hi)) for lo, hi in RANGES]


# ------------------------------------------------------------------------------------------------------------ per-row quantities
def pedestals(d):
    """dict P -> [n] float64 per-row pedestals (see the module docstring)."""
    wf3 = d["wf"][:, :3].astype(np.float64)
    P = {"P30": d["ped_pipe"].astype(np.float64), "PF": d["ped_fit"].astype(np.float64), "P3": wf3.mean(axis=1)}
    key = d["run"].astype(np.int64) * 4096 + d["midx"].astype(np.int64)
    u, inv = np.unique(key, return_inverse=True)
    o = np.argsort(inv, kind="stable")
    cut = np.cumsum(np.bincount(inv))[:-1]
    med = np.array([np.median(g) for g in np.split(P["P30"][o], cut)])
    P["PM"] = med[inv]
    ped = np.rint(P["PM"])
    sp = np.maximum(0.0, wf3 - ped[:, None])
    keep = sp <= 1.0                                     # MAXPED = 1
    cnt = keep.sum(axis=1)
    v = np.where(cnt > 0, (sp * keep).sum(axis=1) / np.maximum(cnt, 1), sp.mean(axis=1))
    P["P3c"] = ped + v
    return P


def slopes(d, S):
    """(slope30, slopeout, sig30, sigout): LSQ slopes in ADC per 100 ns of the first 30 samples and of the samples outside the pulse window, and their noise-only sigmas (nan if < 20 samples)."""
    n = d["integral"].size
    i = np.arange(lc.NS, dtype=np.float64)
    res = [np.empty(n) for _ in range(4)]
    for a in range(0, n, 40000):
        sl = slice(a, min(a + 40000, n))
        Y = d["wf"][sl].astype(np.float64)
        row = S["bank"].row[d["midx"][sl].astype(np.int64)]
        sh = S["bank"].shape(row[:, None], lc.DT * i[None, :] - d["tmain"][sl].astype(np.float64)[:, None], np.float64)
        inpulse = d["amain"][sl].astype(np.float64)[:, None] * sh > 0.5
        sig = d["sig_ref"][sl].astype(np.float64)

        def lsq(mask):
            m = mask.astype(np.float64)
            cn = m.sum(axis=1)
            xb = (m * i).sum(axis=1) / np.maximum(cn, 1)
            dx = (i[None, :] - xb[:, None]) * m
            sxx = (dx * (i[None, :] - xb[:, None])).sum(axis=1)
            yb = (m * Y).sum(axis=1) / np.maximum(cn, 1)
            s = (dx * (Y - yb[:, None])).sum(axis=1) / np.maximum(sxx, 1e-9)
            ok = cn >= 20
            return np.where(ok, SLOPE_UNIT * s, np.nan), np.where(ok, SLOPE_UNIT * sig / np.sqrt(np.maximum(sxx, 1e-9)), np.nan)
        m30 = np.zeros(Y.shape, bool)
        m30[:, :30] = True
        for r, v in zip(res, lsq(m30) + lsq(~inpulse)):
            r[sl] = v
    return res[0], res[2], res[1], res[3]


def noise_slope_control(rt, Ss):
    """(k, n): segments of noise_<rt> (first 30 samples) with |slope| > 3 sigma_noise (sigma_ref of the segment's run and module)."""
    z = lc.load_cache("noise", rt)
    x = z["x"].astype(np.float64)
    i = np.arange(30, dtype=np.float64)
    dx = i - i.mean()
    sxx = (dx * dx).sum()
    sl = SLOPE_UNIT * ((x - x.mean(axis=1, keepdims=True)) * dx[None, :]).sum(axis=1) / sxx
    sig = np.array([Ss[int(r)]["sig_ref"][int(m)] for r, m in zip(z["run"], z["midx"])], float)
    return int((np.abs(sl) > 3 * SLOPE_UNIT * sig / np.sqrt(sxx)).sum()), int(sl.size)


def margins(wf, P, nsat):
    """margin (ADC) of every row over pedestal P for an N = nsat consecutive-sample criterion: max_i min(Y_i..Y_i+N-1) - P - TET."""
    if nsat == 1:
        m = wf.max(axis=1)
    else:
        m = np.lib.stride_tricks.sliding_window_view(wf, nsat, axis=1).min(axis=2).max(axis=1)
    return m.astype(np.float64) - P - TET


# ------------------------------------------------------------------------------------------------------------ analysis of one run type
def analyse_rt(rt):
    t0 = time.time()
    d = sc.load_data(rt)
    S = {r: lc.rt_setup(rt, r) for r in lc.RT_RUNS[rt]}
    S1 = S[lc.RT_RUNS[rt][0]]
    for r in lc.RT_RUNS[rt]:
        assert np.array_equal(S[r]["names"], S1["names"])
    P = pedestals(d)
    x, w, st = d["integral"], d["w"], d["stratum"]
    wf = d["wf"]
    wmax = wf.max(axis=1).astype(np.float64)
    raw = {p: wmax - P[p] for p in PEDS}
    ratio = {p: raw[p] / x for p in PEDS}
    s30, sout, g30, gout = slopes(d, S1)
    clean = d["clean"]
    sel = {"both": clean & d["keep"]["both"], "none": clean}
    selm = sel["both"]
    out = dict(rt=rt, n=int(x.size), n_clean=int(clean.sum()), n_sel=int(selm.sum()), t_raw_check=float(np.max(np.abs(raw["P30"] - d["raw"].astype(np.float64))[clean])))
    bm, rm = bin_masks(x), range_masks(x)

    # (1) pedestal differences
    diffs = {f"{a}-{b}": P[a] - P[b] for a, b in (s.split("-") for s in DIFFS)}
    diffs["PF-P30_relA"] = 100 * (P["PF"] - P["P30"]) / d["amain"].astype(np.float64)
    sg = d["sig_ref"].astype(np.float64)
    dd = []
    for lo, hi, m in bm + rm:
        mm = m & selm
        o = wstats({k: v[mm] for k, v in diffs.items()}, w[mm], st[mm])
        sgm = float(wquant(sg[mm], w[mm], [0.5])[0]) if mm.sum() >= MIN_N else np.nan
        dd.append((lo, hi, int(mm.sum()), o, sgm))
    out["ped_diff"] = dd

    # (2) raw peak linearity per pedestal
    def ratio_tab(sel_mask):
        ms = sel_mask & (x >= HI[0]) & (x < HI[1])
        ref, refR = wstats({p: ratio[p][ms] for p in PEDS}, w[ms], st[ms], seed=3, reps=True)
        rows = []
        for lo, hi, m in bm + rm:
            mm = m & sel_mask
            o, R = wstats({p: ratio[p][mm] for p in PEDS}, w[mm], st[mm], seed=5, reps=True)
            rows.append((lo, hi, int(mm.sum()), o, R))
        return ref, refR, rows
    ref, refR, rows = ratio_tab(selm)
    res = []
    for lo, hi, n, o, R in rows:
        dev, derr, sh, sherr = {}, {}, {}, {}
        ok = R["P30"] is not None
        for p in PEDS:
            dev[p] = o[p]["med"] / ref[p]["med"] - 1 if ok else np.nan
            derr[p] = float(np.std(R[p][:, 1] / refR[p][:, 1])) if ok else np.nan
        for p in PEDS:
            sh[p] = dev[p] - dev["P30"]
            sherr[p] = float(np.std(R[p][:, 1] / refR[p][:, 1] - R["P30"][:, 1] / refR["P30"][:, 1])) if ok else np.nan
        res.append((lo, hi, n, o, dev, derr, sh, sherr))
    out["ratio"] = res
    out["ref"] = {p: (ref[p]["med"], ref[p]["err"]) for p in PEDS}
    _, _, rown = ratio_tab(sel["none"])                  # validation vs S3: mode none
    out["ratio_none_P30"] = [(lo, hi, n, o["P30"]["med"], o["P30"]["err"]) for lo, hi, n, o, _ in rown]

    # (3) DAQ criterion margins
    mg, hist = [], {}
    hist_edges = np.arange(-12, 31, 1.0)
    for nsat in (1, 4):
        M = {p: margins(wf, P[p], nsat) for p in PEDS}
        for lo, hi, m in bm + rm:
            base = m & selm
            for p in PEDS:
                mg.append((nsat, p, lo, hi, sc.wfrac(M[p] < 0, w, base), sc.wfrac(M[p] < MARGIN_NEAR, w, base)))
        if nsat == 1:
            for lo, hi in ((40.0, 57.0), (57.0, 82.0), (82.0, 118.0), (200.0, 3000.0)):
                base = selm & (x >= lo) & (x < hi)
                for p in PEDS:
                    h, _ = np.histogram(M[p][base], bins=hist_edges, weights=w[base])
                    hist[(lo, hi, p)] = h / max(h.sum(), 1e-300)
        out[f"fail_overall_N{nsat}"] = {p: sc.wfrac(M[p] < 0, w, selm & (x >= 40)) for p in PEDS}
    out["margin"], out["hist"], out["hist_edges"] = mg, hist, hist_edges

    # (4) slopes
    sl = []
    for lo, hi, m in bm + rm:
        mm = m & selm
        mo = mm & np.isfinite(sout)
        o30 = wstats({"s": s30[mm]}, w[mm], st[mm])["s"]
        oo = wstats({"s": sout[mo]}, w[mo], st[mo])["s"]
        f30 = sc.wfrac(np.abs(s30) > 3 * g30, w, mm)
        fo = sc.wfrac(np.abs(np.nan_to_num(sout)) > 3 * np.nan_to_num(gout, nan=np.inf), w, mo)
        cr = wols_boot(s30[mm], (P["PF"] - P["P30"])[mm], w[mm], st[mm])
        sl.append((lo, hi, int(mm.sum()), o30, oo, f30, fo, cr, int(mo.sum())))
    out["slope"] = sl
    out["noise_ctl"] = noise_slope_control(rt, S)
    out["wall"] = time.time() - t0
    print(f"[s5] {rt}: n {x.size}, clean {clean.sum()}, standing {selm.sum()}, {out['wall']:.0f} s", flush=True)
    return out


# ------------------------------------------------------------------------------------------------------------ TSV
def tsv_rows(R):
    rows = []
    for rt, o in R.items():
        for lo, hi, n, med, err in o["ratio_none_P30"]:
            s3 = o["s3"].get(k0(lo, hi))
            if s3 is None or not np.isfinite(med):
                continue
            rows.append(("check_s3", rt, "ratio_P30_" + ("range" if (lo, hi) in RANGES else "bin"), lo, hi, n, abs(med - s3[0]) / s3[1] if s3[1] > 0 else np.nan, s3[1],
                         f"ours {med:.6g}+-{err:.3g} vs S3 {s3[0]:.6g}; value = |diff| / S3 err; bins: ours weighted (constant stratum weight), S3 unweighted; mode none, clean rows"))
        for lo, hi, n, ds, sgm in o["ped_diff"]:
            for k, v in ds.items():
                for s, e, nm in (("med", "err", "med"), ("q16", "e16", "q16"), ("q84", "e84", "q84")):
                    rows.append(("ped_diff", rt, f"{k}_{nm}", lo, hi, n, v[s], v[e], ""))
                rows.append(("ped_diff", rt, f"{k}_hw", lo, hi, n, 0.5 * (v["q84"] - v["q16"]), 0.5 * np.hypot(v["e16"], v["e84"]), "half width of 16/84 %"))
            rows.append(("ped_diff", rt, "noise_exp_hw_P3-P30_exact", lo, hi, n, 0.5477226 * sgm, np.nan, "sigma_ref x sqrt(1/3-1/30), white noise; sigma_ref = weighted median of the bin"))
            rows.append(("ped_diff", rt, "noise_exp_hw_P3_sigma_over_sqrt3", lo, hi, n, sgm / np.sqrt(3), np.nan, "sigma_ref / sqrt(3)"))
        for p in PEDS:
            rows.append(("ratio_range", rt, f"ref_{p}", HI[0], HI[1], 0, o["ref"][p][0], o["ref"][p][1], "reference weighted median raw_P / integral, 200-3000"))
        for lo, hi, n, ob, dev, derr, sh, sherr in o["ratio"]:
            isr = (lo, hi) in RANGES
            tb = "ratio_range" if isr else "ratio"
            for p in PEDS:
                rows.append((tb, rt, f"ratio_{p}", lo, hi, n, ob[p]["med"], ob[p]["err"], ""))
                rows.append((tb, rt, f"dev_{p}", lo, hi, n, dev[p], derr[p], ""))
                if p != "P30":
                    rows.append((tb, rt, f"shiftdev_{p}-P30", lo, hi, n, sh[p], sherr[p], f"paired, significance {sh[p] / sherr[p]:.2f}" if sherr[p] > 0 else ""))
            if isr and (lo, hi) != HI:
                for p in PEDS:
                    rows.append(("bend", rt, f"bend_{p}", lo, hi, n, 100 * dev[p], 100 * derr[p], "percent, normalised to 200-3000 of the same pedestal"))
                    if p != "P30":
                        rows.append(("bend", rt, f"shift_{p}-P30", lo, hi, n, 100 * sh[p], 100 * sherr[p], f"percentage points, paired, significance {sh[p] / sherr[p]:.2f}" if sherr[p] > 0 else ""))
        for nsat, p, lo, hi, f, nr in o["margin"]:
            for nm, v in (("fail", f), ("near", nr)):
                rows.append(("margin", rt, f"{nm}_N{nsat}_{p}", lo, hi, v[3], v[0], 0.5 * (v[1] + v[2]), f"percent, Wilson lo {v[1]:.3g} hi {v[2]:.3g}, n_eff {v[4]:.0f}"))
        for lo, hi, n, o30, oo, f30, fo, cr, nout in o["slope"]:
            for nm, v, nn in (("slope30", o30, n), ("slopeout", oo, nout)):
                for s, e, q in (("med", "err", "med"), ("q16", "e16", "q16"), ("q84", "e84", "q84")):
                    rows.append(("slope", rt, f"{nm}_{q}", lo, hi, nn, v[s], v[e], "ADC per 100 ns"))
            for nm, v in (("frac3s_30", f30), ("frac3s_out", fo)):
                rows.append(("slope", rt, nm, lo, hi, v[3], v[0], 0.5 * (v[1] + v[2]), f"percent |slope| > 3 sigma_noise, Wilson lo {v[1]:.3g} hi {v[2]:.3g}, n_eff {v[4]:.0f}"))
            rows.append(("slope", rt, "corr_PFmP30_slope30", lo, hi, n, cr[0], cr[1], "weighted Pearson r"))
            rows.append(("slope", rt, "ols_PFmP30_slope30", lo, hi, n, cr[2], cr[3], "ADC per (ADC per 100 ns)"))
        k, nn = o["noise_ctl"]
        p_, lo_, hi_ = sc.wilson(k, nn)
        rows.append(("slope", rt, "noise_ctl_frac3s_30", 0.0, 0.0, nn, 100 * p_, 100 * 0.5 * (lo_ + hi_), f"percent of noise segments with |slope| > 3 sigma, k {k}"))
    return rows


# ------------------------------------------------------------------------------------------------------------ pages
def draw_text(pdf, title, lines, size=7.4):
    fig = plt.figure(figsize=(16.5, 8.5))
    fig.text(0.02, 0.975, title, fontsize=12, weight="bold", va="top")
    body = "\n".join(textwrap.fill(l, 200, subsequent_indent="    ") if not l.startswith(" ") and len(l) > 200 else l for l in lines)
    fig.text(0.02, 0.94, body, fontsize=size, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


def cl(v):
    """error array clipped to >= 0 (Wilson errors at p = 0 can come out as -1e-17 / nan)."""
    return np.clip(np.nan_to_num(np.asarray(v, float)), 0, None)


def mid(lo, hi):
    return np.sqrt(np.asarray(lo, float) * np.asarray(hi, float))


def band_plot(ax, o_list, key, color, label, xs):
    g = lambda f: np.array([o[key][f] for o in o_list])
    ax.fill_between(xs, g("q16"), g("q84"), color=color, alpha=0.18, lw=0)
    ax.errorbar(xs, g("med"), g("err"), color=color, marker="o", ms=3, lw=1, label=label)


def ped_pages(pdf, R):
    pages = (("S5 pedestal differences (standing selection, clean rows): median +- error, band = 16/84 %, dashed = +-sigma_ref/sqrt(3), dotted = +-0.548 sigma_ref (noise-only expectation, white)",
              [("PF-P30", "PF - P30 (ADC)", 3), ("P3-P30", "P3 - P30 (ADC)", 3)]),
             ("S5 pedestal differences: P3c - P30 (firmware Vnoise emulation), PM - P30 (module constant), and (PF - P30) / A_main (pulse leak into the fit baseline relative to the amplitude)",
              [("P3c-P30", "P3c - P30 (ADC)", 3), ("PM-P30", "PM - P30 (ADC)", 3), ("PF-P30_relA", "(PF - P30) / A_main (%)", 15)]))
    for title, keys in pages:
        fig, axs = plt.subplots(len(keys), 4, figsize=(16.5, 3.1 * len(keys) + 1.2), squeeze=False, sharex=True)
        for j, rt in enumerate(RTS):
            dd = R[rt]["ped_diff"][:NB]
            xs = mid([a[0] for a in dd], [a[1] for a in dd])
            sg = np.array([a[4] for a in dd])
            for i, (k, lab, yl) in enumerate(keys):
                ax = axs[i, j]
                band_plot(ax, [a[3] for a in dd], k, "tab:blue", k, xs)
                if k == "P3-P30":
                    for c, ls in ((1 / np.sqrt(3), "--"), (0.5477, ":")):
                        ax.plot(xs, c * sg, "k" + ls, lw=0.8)
                        ax.plot(xs, -c * sg, "k" + ls, lw=0.8)
                ax.axhline(0, color="gray", lw=0.6)
                ax.set_xscale("log")
                ax.set_ylim(-yl, yl)
                ax.grid(alpha=0.3)
                ax.set_ylabel(lab)
                if i == 0:
                    ax.set_title(RT_LABEL[rt])
                if i == len(keys) - 1:
                    ax.set_xlabel("integral A I_m")
        fig.suptitle(title, fontsize=9)
        fig.tight_layout(rect=(0, 0, 1, 0.94))
        pdf.savefig(fig)
        plt.close(fig)


def ratio_page(pdf, R):
    fig, axs = plt.subplots(2, 4, figsize=(16.5, 8.5), sharex=True)
    for j, rt in enumerate(RTS):
        rr = R[rt]["ratio"][:NB]
        xs = mid([a[0] for a in rr], [a[1] for a in rr])
        for q, p in enumerate(PEDS):
            f = 1 + 0.012 * q
            axs[0, j].errorbar(xs * f, 100 * np.array([a[4][p] for a in rr]), 100 * np.array([a[5][p] for a in rr]), color=PCOL[p], marker="o", ms=2.5, lw=0.8, label=p)
            if p != "P30":
                axs[1, j].errorbar(xs * f, 100 * np.array([a[6][p] for a in rr]), 100 * np.array([a[7][p] for a in rr]), color=PCOL[p], marker="o", ms=2.5, lw=0.8, label=p + " - P30")
        axs[0, j].set_title(RT_LABEL[rt])
        axs[0, j].set_xscale("log")
        axs[0, j].set_yscale("symlog", linthresh=5)
        axs[0, j].set_ylim(-5, 120)
        axs[1, j].set_ylim(-6, 6)
        axs[1, j].set_xlabel("integral A I_m")
        for a in axs[:, j]:
            a.grid(alpha=0.3)
            a.axhline(0, color="gray", lw=0.6)
    axs[0, 0].set_ylabel("dev = median(raw_P / integral) / ref - 1 (%)")
    axs[1, 0].set_ylabel("paired shift of dev vs P30 (percentage points)")
    axs[0, 0].legend(fontsize=7)
    axs[1, 0].legend(fontsize=7)
    fig.suptitle("S5 raw peak max(Y - P) / integral per pedestal: population-weighted medians per integral bin, normalised to each pedestal's own 200-3000 reference (standing selection)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    pdf.savefig(fig)
    plt.close(fig)


def bend_text(R):
    L = ["Bend of raw_P / integral = median(range) / median(200-3000) - 1 in percent (population-weighted, standing selection, clean rows) and paired shift vs P30 in percentage points [significance].", ""]
    for rt in RTS:
        L.append(f"{RT_LABEL[rt]}   references (raw_P/integral, 200-3000): " + "  ".join(f"{p} {R[rt]['ref'][p][0]:.4f}+-{R[rt]['ref'][p][1]:.4f}" for p in PEDS))
        L.append("  range        n    " + "".join(f"{p:>21}" for p in PEDS))
        for lo, hi, n, ob, dev, derr, sh, sherr in R[rt]["ratio"][NB:]:
            if (lo, hi) == HI:
                continue
            L.append(f"  {lo:3.0f}-{hi:<4.0f} {n:7d}  " + "".join(f"{100 * dev[p]:>+10.2f}+-{100 * derr[p]:<8.2f}" if np.isfinite(dev[p]) else f"{'nan':>21}" for p in PEDS))
            L.append("   shift vs P30         " + "".join((f"{'-':>21}" if p == "P30" else f"{100 * sh[p]:>+8.2f}+-{100 * sherr[p]:<4.2f}[{sh[p] / sherr[p]:+5.1f}]") for p in PEDS))
        L.append("")
    return L


def margin_pages(pdf, R):
    for nsat in (1, 4):
        fig, axs = plt.subplots(2, 4, figsize=(16.5, 8.0), sharex=True)
        for j, rt in enumerate(RTS):
            for i, (idx, lab) in enumerate(((4, "fail: margin < 0 (%)"), (5, "near: margin < 2 ADC (%)"))):
                ax = axs[i, j]
                for q, p in enumerate(PEDS):
                    rows = [m for m in R[rt]["margin"] if m[0] == nsat and m[1] == p][:NB]
                    xs = mid([m[2] for m in rows], [m[3] for m in rows])
                    ax.errorbar(xs * (1 + 0.012 * q), [m[idx][0] for m in rows], [cl([m[idx][1] for m in rows]), cl([m[idx][2] for m in rows])], color=PCOL[p], marker="o", ms=2.5, lw=0.8, label=p)
                ax.set_xscale("log")
                ax.set_yscale("symlog", linthresh=1)
                ax.set_ylim(0, 100)
                ax.grid(alpha=0.3)
                ax.set_ylabel(lab)
                if i == 0:
                    ax.set_title(RT_LABEL[rt])
                else:
                    ax.set_xlabel("integral A I_m")
        axs[0, 0].legend(fontsize=7)
        fig.suptitle(f"S5 DAQ criterion check on accepted rows, N = {nsat} consecutive sample(s) > P + 10 ADC; fraction (population-weighted, 68 % Wilson) per integral bin", fontsize=10)
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        pdf.savefig(fig)
        plt.close(fig)
    fig, axs = plt.subplots(3, 4, figsize=(16.5, 9.0), sharex=True)
    xs = 0.5 * (R[RTS[0]]["hist_edges"][1:] + R[RTS[0]]["hist_edges"][:-1])
    for j, rt in enumerate(RTS):
        for i, (lo, hi) in enumerate(((40.0, 57.0), (57.0, 82.0), (200.0, 3000.0))):
            ax = axs[i, j]
            for p in PEDS:
                ax.step(xs, 100 * R[rt]["hist"][(lo, hi, p)], where="mid", color=PCOL[p], lw=1, label=p)
            ax.axvline(0, color="gray", lw=0.7)
            ax.set_yscale("log")
            ax.set_ylim(0.01, 60)
            ax.grid(alpha=0.3)
            ax.set_title(f"{RT_LABEL[rt]}  integral {lo:.0f}-{hi:.0f}", fontsize=8)
            if i == 2:
                ax.set_xlabel("margin of max Y over P + 10 (ADC)")
            if j == 0:
                ax.set_ylabel("% of rows per ADC")
    axs[0, 0].legend(fontsize=7)
    fig.suptitle("S5 margin distribution, N = 1, per pedestal (population-weighted); negative = row would fail the criterion", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    pdf.savefig(fig)
    plt.close(fig)


def slope_pages(pdf, R):
    fig, axs = plt.subplots(3, 4, figsize=(16.5, 9.5), sharex=True)
    for j, rt in enumerate(RTS):
        sl = R[rt]["slope"][:NB]
        xs = mid([a[0] for a in sl], [a[1] for a in sl])
        for i, idx, lab in ((0, 3, "slope of first 30 samples (ADC / 100 ns)"), (1, 4, "slope outside pulse window (ADC / 100 ns)")):
            ax = axs[i, j]
            band_plot(ax, [{"s": a[idx]} for a in sl], "s", "tab:blue", "median, 16/84", xs)
            ax.axhline(0, color="gray", lw=0.6)
            ax.set_ylim(-3, 3)
            ax.set_xscale("log")
            ax.grid(alpha=0.3)
            ax.set_ylabel(lab, fontsize=8)
            if i == 0:
                ax.set_title(RT_LABEL[rt])
        ax = axs[2, j]
        for idx, c, lab in ((5, "tab:blue", "first 30"), (6, "tab:orange", "outside pulse")):
            ax.errorbar(xs, [a[idx][0] for a in sl], [cl([a[idx][1] for a in sl]), cl([a[idx][2] for a in sl])], color=c, marker="o", ms=2.5, lw=0.8, label=lab)
        k, n = R[rt]["noise_ctl"]
        p_, lo_, hi_ = sc.wilson(k, n)
        ax.axhline(100 * p_, color="k", ls="--", lw=0.8, label=f"noise segments {100 * p_:.2f}%")
        ax.axhspan(100 * (p_ - lo_), 100 * (p_ + hi_), color="gray", alpha=0.2)
        ax.axhline(0.27, color="r", ls=":", lw=0.8, label="white Gaussian 0.27%")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.05, 100)
        ax.grid(alpha=0.3)
        ax.set_xlabel("integral A I_m")
        ax.set_ylabel("% rows |slope| > 3 sigma_noise", fontsize=8)
        if j == 0:
            ax.legend(fontsize=6)
    fig.suptitle("S5 baseline slope vs integral (standing selection, clean rows; population-weighted; bands 16/84 %)", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    pdf.savefig(fig)
    plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(16.5, 5.0))
    for j, rt in enumerate(RTS):
        sl = R[rt]["slope"][:NB]
        xs = mid([a[0] for a in sl], [a[1] for a in sl]) * (1 + 0.01 * j)
        axs[0].errorbar(xs, [a[7][0] for a in sl], [a[7][1] for a in sl], marker="o", ms=3, lw=0.8, label=RT_LABEL[rt])
        axs[1].errorbar(xs, [a[7][2] for a in sl], [a[7][3] for a in sl], marker="o", ms=3, lw=0.8, label=RT_LABEL[rt])
    axs[0].set_ylabel("weighted Pearson r of (PF - P30) with first-30 slope")
    axs[1].set_ylabel("OLS d(PF - P30) / d slope (ADC per ADC/100 ns)")
    for a in axs:
        a.set_xscale("log")
        a.axhline(0, color="gray", lw=0.6)
        a.grid(alpha=0.3)
        a.set_xlabel("integral A I_m")
    axs[0].legend(fontsize=7)
    fig.suptitle("S5 fit baseline offset vs pedestal-region slope", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    pdf.savefig(fig)
    plt.close(fig)


def summary_lines(R):
    cfg = json.load(open(CFG_FILE))["fadc250_waveform"]["firmware"]
    L = ["S5  pedestal vs fit baseline, online NPED = 3 pedestal, baseline slope at low A   (2026-11-19, PbWO4, 4 run types, run 24937 excluded)", "",
         f"DAQ parameters read from {CFG_FILE} key fadc250_waveform.firmware: " + ", ".join(f"{k} {v}" for k, v in cfg.items() if not k.startswith("_")),
         "Emulator prad2dec/src/Fadc250FwAnalyzer.cpp: s' = max(0, raw - PED) with PED a programmable FIXED per-channel pedestal; TET compares s' (the TET reference is the channel constant PED, not a per-event",
         "quantity); Vnoise = mean of the first NPED = 3 samples of s' with s' > MAXPED = 1 dropped is PER EVENT and serves as Vmin (pulse start / integration baseline), not as the TET reference.  Consistent with S2",
         "(98 % pass a single-sample criterion with the module constant).  The nominal NSAT = 4 consecutive-sample requirement is not what S2 found in the data (76 % pass); see the margin page N = 4.", "",
         "Pedestals: P30 = ped_pipe (clipped mean of the first 30 samples), PF = fitted baseline, P3 = mean of the first 3 samples, P3c = PED + firmware Vnoise (PED = rint(PM)), PM = per (run, module) median of P30.",
         "Raw peak recomputed as max(Y - P).  Selection: standing mode 'both' (chi2/dof > 4 & E < 100 MeV and exotic f1-f4 removed), clean rows.  Medians population-weighted; errors bootstrap (rows resampled in strata);",
         "bend = median(range) / median(200-3000) - 1 of the same pedestal; shift vs P30 is the paired difference.  Fractions: Wilson 68 % from the Kish n_eff.  Full definitions: script docstring.", "",
         "VALIDATION  P30, mode none, clean rows vs S3 estimator-0 medians (bins: S3 = unweighted per-stratum median, ours weighted with constant stratum weight; ranges weighted in both):"]
    for rt in RTS:
        z, rel = [], []
        for lo, hi, n, m, e in R[rt]["ratio_none_P30"]:
            s3 = R[rt]["s3"].get(k0(lo, hi))
            if s3 is not None and np.isfinite(m):
                z.append(abs(m - s3[0]) / s3[1])
                rel.append(abs(m - s3[0]) / s3[0])
        L.append(f"  {RT_LABEL[rt]:18s} {len(z)} bins/ranges compared, max |diff| = {max(z):.2f} S3 sigma, max relative diff {100 * max(rel):.3g} %;  cached raw vs max(Y - P30): max |diff| {R[rt]['t_raw_check']:.2g} ADC")
    L += ["", "HEADLINE  bend (percent) of P30 and shift vs P30 (percentage points, paired error; significance), ranges 57-82 and 82-118:"]
    for rt in RTS:
        for lo, hi, n, ob, dev, derr, sh, sherr in R[rt]["ratio"][NB:]:
            if (lo, hi) in ((57.0, 82.0), (82.0, 118.0)):
                L.append(f"  {RT_LABEL[rt]:18s} {lo:3.0f}-{hi:<3.0f} P30 {100 * dev['P30']:+.2f}+-{100 * derr['P30']:.2f}   " + "   ".join(f"{p} {100 * sh[p]:+.2f}+-{100 * sherr[p]:.2f} ({sh[p] / sherr[p]:+.1f} sig)" for p in PEDS[1:]))
    L += ["", "Fraction (percent, Wilson 68 %) of accepted rows (standing selection, integral >= 40) that FAIL margin < 0 for each pedestal:"]
    for nsat in (1, 4):
        for rt in RTS:
            fo = R[rt][f"fail_overall_N{nsat}"]
            L.append(f"  N = {nsat}  {RT_LABEL[rt]:18s} " + "   ".join(f"{p} {fo[p][0]:.2f} (+{fo[p][2]:.2f} -{fo[p][1]:.2f})" for p in PEDS))
    return L


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--stamp", default="20261119")
    ap.add_argument("--out", default=str(HERE))
    a = ap.parse_args()
    t0 = time.time()
    out = Path(a.out)
    with mp.get_context("fork").Pool(min(a.jobs, 4)) as pool:
        res = pool.map(analyse_rt, RTS, chunksize=1)
    R = dict(zip(RTS, res))
    s3 = {}
    for ln in open(S3_TSV).read().splitlines()[1:]:
        f = ln.split("\t")
        if f[2] == "0" and f[0] in ("bins", "range") and f[6] != "nan" and f[7] != "nan":
            s3.setdefault(f[1], {})[k0(f[3], f[4])] = (float(f[6]), float(f[7]))
    for rt in RTS:
        R[rt]["s3"] = s3[rt]
    rows = tsv_rows(R)
    sc.write_tsv(out / f"linearity_S5_{a.stamp}.tsv", rows, ("table", "run_type", "quantity", "lo", "hi", "n", "value", "err", "note"))
    with PdfPages(out / f"linearity_S5_{a.stamp}.pdf") as pdf:
        draw_text(pdf, "S5 pedestal study: definitions, DAQ parameters, headline", summary_lines(R))
        ped_pages(pdf, R)
        ratio_page(pdf, R)
        draw_text(pdf, "S5 bend table per pedestal", bend_text(R), size=7.0)
        margin_pages(pdf, R)
        slope_pages(pdf, R)
    print(f"[s5] wrote {out / f'linearity_S5_{a.stamp}.pdf'} and .tsv, {len(rows)} TSV rows, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
