#!/usr/bin/env python3
"""linearity_s6_module_bend.py -- S6 of the raw-peak vs fitted-integral linearity study (2026-11-19): per-module bend amplitude vs the module's noise sigma_ref.

    export PRAD2_DATABASE_DIR=/Users/L00338853/work/PRad/prad2evviewer/database
    python3 waveform_analysis/pileup_analysis/linearity/linearity_s6_module_bend.py [--jobs 4] [--nboot 150]
    -> linearity_S6_20261119.pdf / .tsv next to this script (no new cache files)

Question: the low-integral bend of raw peak / fitted integral is expected to grow with the noise maximum of the record (~ sigma sqrt(2 ln N), 2.5 sigma for N = 100), so it should
increase with the module's sigma_ref.  Per module, and in the toy injections of S2, the bend is measured and regressed on sigma_ref.
Definitions (PbWO4 only, run 24937 excluded, run types kept separate, the two runs of a type pooled):
 * bend_m (DATA) = M_win / M_ref - 1, M = POPULATION-WEIGHTED median (lc.row_weights, linearity_s3 wquant convention) of raw peak / fitted integral of the module's rows in the fitted-integral window
   'win' (57-82, and 40-100) resp. in the reference window 200-3000; rows = standing selection 'both' (linearity_s4s7_common: chi2/dof > 4 & E < 100 MeV removed, exotic f1-f4 removed) and clean (k = 1,
   no clipped sample, main window complete).  Modules need >= 30 selected sampled rows in win and in ref.  Error = std of a joint bootstrap (150 replicates; rows resampled within their integral
   strata of the module, weights stay with the rows).  Never the unweighted per-bin mean.
 * sigma_ref of a module = mean of the two runs' lc.rt_setup sig_ref (each the median over the file's splits).  sigma_meas = 3-sigma-clipped core std of the module's first-30-sample pedestal segments
   about each record's median (cache noise_<rt>; the Ta type has sigma_ref 1.15 vs measured 1.06: both are reported).  pred_max = the S1 per-module data-driven <max of 100 samples>
   (cache s1_mean_max_noise.npz mean_max_N100_module; modules without S1 value: nan); gauss_max = 2.5076 sigma_ref (exact E[max of 100 N(0,1)] x sigma_ref).
 * Regression: bend vs x (x = sigma_ref, sigma_meas, pred_max) over the modules, weighted least squares with 1 / err^2, slope error scaled by sqrt(chi2/dof) when chi2/dof > 1; Pearson and
   Spearman over the modules (unweighted, with p-values).  Binned: equal-count x bins (8) of the modules, inverse-variance weighted mean bend per bin (error scaled likewise).
 * TOY (S2 arms cache/s2_<rt>, s2d_<rt>: 30000 + 200000 injections per run type, module drawn at random, A log-uniform; no new injections: >= 30 rows per module and window in every arm used).
   Selection: DAQ read-out flag (m1 > TET = 10 ADC), production-chain kept (A_main >= 10), chi2 cut A (chi2/dof > 4 & E < 100 MeV removed; E = A_main I_m x median calibration factor of the
   run type's two runs), clean (k = 1, not truncated).  The exotic flags f1-f4 CANNOT be applied to toys (they need the neighbour / cluster information of real events).
   (a) toy data-plane bend: as in data, weighted median of raw / fitted integral in the same fitted-integral windows, weights A^(1-s) w0 (S2 combine(): injection density corrected to dN/dA ~ A^-s,
       s = nearest of 1,2,3 to the mean data slope of the 15-60 ADC fitted A, as S2), normalised to the module's own 200-3000 median; the quantity directly comparable with the data bend.
   (b) bend at FIXED TRUE AMPLITUDE A0 in {10, 15, 20, 30, 50} ADC (rows with |ln A/A0| < 0.113, no weights): median raw / A (true peak amplitude; and raw / fitted integral) of the module
       normalised to its own median at A in 100-300 (>= 30 rows each); stages 'ro' (read-out only) and 'full' (all cuts above) for raw / A; independent of the amplitude prior.
 * Groups: modules of the data window 57-82 sorted by sigma_ref into 8 equal-count groups (per run type); group value = inverse-variance weighted mean of the module bends (errors scaled), data and
   toy side by side for the modules present in both; toy / data slope ratio = fraction of the data slope the toy reproduces (per-module version of the S2 63 % explained fraction), error by propagation.
Statistical errors everywhere; percentages are bend in percent.
TSV columns: table, run_type, group, quantity, lo, hi, n, value, err, note.
  table 'module': group = module index; quantity bend_data / bend_toy_dp (percent, window lo-hi) / bend_toy_rawA_A<A0>_full etc. (lo = hi = A0 for the fixed-A ones), n = rows in the window (data: sampled rows),
         note = module name, sigma_ref, sigma_meas, pred_max; also quantities sigma_ref, sigma_meas, pred_max (value = value, no err).
  table 'group': group = sigma group 1-8, quantity bend_data / bend_toy_dp / bend_toy_rawA_A<A0>_full ..., value = weighted mean percent, n = modules, note = mean sigma_ref of the group.
  table 'fit': quantity slope / intercept / pearson_r / pearson_p / spearman_rho / spearman_p of 'bend_<kind>' vs x (note: x name, n modules, chi2/dof); lo, hi = window; value in percent per ADC of x.
  table 'ratio': quantity slope_toy_over_data, value = slope_toy / slope_data (modules common to both).
  table 'check': module-pooled / population-weighted comparisons with S3 (note says which).
"""
from __future__ import annotations

import sys
import time
import argparse
import textwrap
import multiprocessing as mp
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import linearity_s4s7_common as c4                       # noqa: E402  (sets env, imports linearity_common)
import linearity_s2_toy_injection as s2                  # noqa: E402
import numpy as np                                       # noqa: E402
from scipy import stats                                  # noqa: E402
import matplotlib                                        # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                          # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages     # noqa: E402

lc = c4.lc
RTS, RT_LABEL, STAMP = lc.RTS, lc.RT_LABEL, c4.STAMP
COL = dict(zip(RTS, ["tab:blue", "tab:orange", "tab:green", "tab:red"]))
WINS = [(57.0, 82.0), (40.0, 100.0)]
REF = (200.0, 3000.0)
MIN_ROWS, NGRP, SEED = 30, 8, 20261119 + 6
A0S = (10.0, 15.0, 20.0, 30.0, 50.0)
HW = 0.113                                               # half width in ln A of the fixed-A bins
AREF = (100.0, 300.0)
G100 = 2.5076                                            # E[max of 100 N(0,1)]
NBOOT = 150
S1F = lc.CACHE / "s1_mean_max_noise.npz"
XS = ("sigma_ref", "sigma_meas", "pred_max")
XLAB = {"sigma_ref": "module sigma_ref (ADC)", "sigma_meas": "module measured core sigma (ADC)", "pred_max": "S1 predicted noise maximum, module (ADC)"}


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------------------------------ statistics
def wq(x, w, q=0.5):
    """weighted quantile, midpoint interpolation of the cumulative weight (as linearity_s3 wquant)."""
    o = np.argsort(x)
    xs, cw = x[o], np.cumsum(w[o])
    return float(np.interp(q * cw[-1], cw - 0.5 * w[o], xs))


def bend_boot(r, w, st, inwin, inref, nboot, rng):
    """(bend, err, n_win, n_ref) = weighted median ratio win / ref - 1, bootstrap with rows resampled within strata st (zeros: plain bootstrap)."""
    rows = inwin | inref
    r, w, st, inwin, inref = r[rows], w[rows], st[rows], inwin[rows], inref[rows]
    nw, nr = int(inwin.sum()), int(inref.sum())
    if nw < MIN_ROWS or nr < MIN_ROWS:
        return np.nan, np.nan, nw, nr
    b0 = wq(r[inwin], w[inwin]) / wq(r[inref], w[inref]) - 1.0
    o = np.argsort(st, kind="stable")
    r, w, st, inwin, inref = r[o], w[o], st[o], inwin[o], inref[o]
    u, first, cnt = np.unique(st, return_index=True, return_counts=True)
    start, count = np.repeat(first, cnt), np.repeat(cnt, cnt)
    bs = np.full(nboot, np.nan)
    for i in range(nboot):
        ix = start + np.minimum((rng.random(r.size) * count).astype(np.int64), count - 1)
        mw, mr = inwin[ix], inref[ix]
        if mw.sum() == 0 or mr.sum() == 0:
            continue
        bs[i] = wq(r[ix][mw], w[ix][mw]) / wq(r[ix][mr], w[ix][mr]) - 1.0
    return b0, float(np.nanstd(bs)), nw, nr


def med_ratio_boot(y, yref, nboot, rng):
    """(median y / median yref - 1, bootstrap error) with iid resampling of both samples (unweighted)."""
    b0 = np.median(y) / np.median(yref) - 1.0
    a = np.median(y[rng.integers(0, y.size, (nboot, y.size))], axis=1)
    b = np.median(yref[rng.integers(0, yref.size, (nboot, yref.size))], axis=1)
    return float(b0), float(np.std(a / b))


def wfit(x, y, e):
    """Weighted least squares y = a + b x with weights 1/e^2; returns dict slope, slope_err (scaled by sqrt(chi2/dof) if > 1), slope_err_raw, intercept, chi2dof, n."""
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(e) & (e > 0)
    x, y, e = x[ok], y[ok], e[ok]
    out = dict(n=int(x.size), slope=np.nan, slope_err=np.nan, slope_err_raw=np.nan, intercept=np.nan, chi2dof=np.nan, pr=np.nan, pp=np.nan, sr=np.nan, sp=np.nan)
    if x.size < 4:
        return out
    X = np.stack([np.ones_like(x), x], 1)
    W = 1.0 / e ** 2
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    beta = cov @ (X.T @ (W * y))
    chi2 = float((W * (y - X @ beta) ** 2).sum())
    dof = max(x.size - 2, 1)
    sc = max(1.0, chi2 / dof)
    out.update(slope=float(beta[1]), slope_err=float(np.sqrt(cov[1, 1] * sc)), slope_err_raw=float(np.sqrt(cov[1, 1])), intercept=float(beta[0]), chi2dof=chi2 / dof)
    out["pr"], out["pp"] = stats.pearsonr(x, y)
    out["sr"], out["sp"] = stats.spearmanr(x, y)
    return out


def wmean_scaled(v, e):
    """inverse-variance mean, error scaled by sqrt(max(1, chi2/dof)); (nan, nan) if empty."""
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
    if not ok.any():
        return np.nan, np.nan
    v, e = v[ok], e[ok]
    W = 1 / e ** 2
    m = (W * v).sum() / W.sum()
    chi2 = (W * (v - m) ** 2).sum()
    return float(m), float(np.sqrt(1 / W.sum() * max(1.0, chi2 / max(v.size - 1, 1))))


def groups_of(x, ngrp=NGRP):
    """equal-count group index (0..ngrp-1) by x."""
    o = np.argsort(x, kind="stable")
    g = np.empty(x.size, int)
    g[o] = np.minimum((np.arange(x.size) * ngrp) // x.size, ngrp - 1)
    return g


# ------------------------------------------------------------------------------------------------------------ per-run-type work
def sigma_meas(rt, nmod):
    """3-sigma clipped core std of the pedestal segments per module (residual about each record's median)."""
    nz = lc.load_cache("noise", rt)
    x = nz["x"].astype(np.float64)
    x = x - np.median(x, axis=1, keepdims=True)
    mi = nz["midx"].astype(int)
    out = np.full(nmod, np.nan)
    for m in np.unique(mi):
        r = x[mi == m].ravel()
        if r.size < 1500:
            continue
        s = r.std()
        for _ in range(6):
            s = r[np.abs(r) < 3 * s].std()
        out[m] = s
    return out


def toy_arrays(rt, S, prior_s):
    """Combined S2 arms with selection masks and weights."""
    Rm, Rd = s2.get_arm(rt, "stitch", s2.N_INJ, 1, False), s2.get_arm(rt, "dense", s2.N_DENSE, 1, False)
    C = s2.combine(Rm, Rd)
    P = s2.pops(C)
    # toy calibration factor: mean of both runs' medians (differs from S7a, which uses the first run's median only; the difference is documented here, numbers unchanged)
    facs = []
    for run in lc.RT_RUNS[rt]:
        f = c4.module_factor(run, S["names"])
        facs.append(np.median(f[f > 0]))
    fac = float(np.mean(facs))
    integ = C["amain"].astype(np.float64) * C["inj_im"]
    with np.errstate(all="ignore"):
        rej = (C["chi2"] > c4.CHI2_CUT) & (integ * fac < c4.E_CUT_MEV)
    full = P["clean"] & ~rej
    A = C["inj_A"]
    return dict(C=C, P=P, integ=integ, full=full, ro=P["ro"], fac=fac, mod=C["inj_mod"].astype(int), A=A, w=A ** (1.0 - prior_s) * C["w0"], raw=C["raw"].astype(np.float64),
                n_all=int(A.size), f_ro=float(P["ro"].mean()), f_kept=float(P["kept"].mean()), f_rej=float(rej[P["kept"]].mean()), f_full=float(full.mean()))


def work(task):
    rt, prior_s, nboot = task
    t0 = time.time()
    rng = np.random.default_rng(SEED + 31 * RTS.index(rt))
    Ss = [lc.rt_setup(rt, r) for r in lc.RT_RUNS[rt]]
    S = Ss[0]
    nmod = S["names"].size
    sig = np.nanmean(np.stack([s["sig_ref"] for s in Ss]), axis=0).astype(np.float64)
    smeas = sigma_meas(rt, nmod)
    z = np.load(S1F, allow_pickle=True)
    pm = np.full(nmod, np.nan)                               # the S1 file lists the PbWO4 modules by global module index
    pm[z["midx"].astype(int)] = np.asarray(z["mean_max_N100_module"], float)[[str(v) for v in z["rts"]].index(rt)]
    assert np.array_equal(S["names"][z["midx"].astype(int)], z["names"])
    X = dict(sigma_ref=sig, sigma_meas=smeas, pred_max=pm)
    d = c4.load_data(rt)
    x, rr = d["integral"], d["raw"].astype(np.float64) / d["integral"]
    w, st, mi = d["w"], d["stratum"].astype(int), d["midx"].astype(int)
    res = dict(rt=rt, X=X, names=S["names"], pwo4=S["pwo4"], data={}, check={})
    # --- data bend per module and window
    for mode in ("both", "none"):
        base = d["keep"][mode] & d["clean"]
        inref = base & (x >= REF[0]) & (x < REF[1])
        for win in WINS:
            inwin = base & (x >= win[0]) & (x < win[1])
            if mode == "none":                               # module-pooled (all modules together) check vs S3
                b, e, nw, nr = bend_boot(rr, w, st, inwin, inref, nboot, rng)
                res["check"][("pooled_none", win)] = (b, e, nw, nr)
                continue
            out = np.full((nmod, 4), np.nan)
            ordr = np.argsort(mi, kind="stable")
            for m in np.unique(mi[inwin]):
                s = (mi == m) & (inwin | inref)
                b, e, nw, nr = bend_boot(rr[s], w[s], st[s], inwin[s], inref[s], nboot, rng)
                out[m] = (b, e, nw, nr)
            res["data"][win] = out
            b, e, nw, nr = bend_boot(rr, w, st, inwin, inref, nboot, rng)
            res["check"][("pooled_both", win)] = (b, e, nw, nr)
            ok = np.isfinite(out[:, 0])
            wwin = np.array([w[inwin & (mi == m)].sum() for m in range(nmod)])
            res["check"][("popmean_modules", win)] = (float((wwin[ok] * out[ok, 0]).sum() / wwin[ok].sum()), float(np.sqrt(((wwin[ok] * out[ok, 1]) ** 2).sum()) / wwin[ok].sum()), int(ok.sum()), 0)
    log(f"[S6] {rt}: data bends done ({time.time() - t0:.0f} s)")
    # --- toy
    T = toy_arrays(rt, S, prior_s)
    res["toy_info"] = {k: T[k] for k in ("fac", "n_all", "f_ro", "f_kept", "f_rej", "f_full")}
    mod, ful, ro, A, rawt = T["mod"], T["full"], T["ro"], T["A"], T["raw"]
    with np.errstate(all="ignore"):
        rtoy = rawt / T["integ"]
    res["toy_dp"] = {}
    for win in WINS:
        inref = ful & (T["integ"] >= REF[0]) & (T["integ"] < REF[1])
        inwin = ful & (T["integ"] >= win[0]) & (T["integ"] < win[1])
        out = np.full((nmod, 4), np.nan)
        for m in np.unique(mod[inwin]):
            s = (mod == m) & (inwin | inref)
            out[m] = bend_boot(rtoy[s], T["w"][s], np.zeros(int(s.sum()), int), inwin[s], inref[s], nboot, rng)
        res["toy_dp"][win] = out
    log(f"[S6] {rt}: toy data-plane bends done ({time.time() - t0:.0f} s)")
    res["toy_fix"] = {}
    for stage, sel in (("ro", ro & np.isfinite(rawt)), ("full", ful)):
        for qn, y in (("rawA", rawt / A), ("rawI", rtoy)):
            if qn == "rawI" and stage == "ro":
                continue
            ref = sel & (A >= AREF[0]) & (A < AREF[1])
            for a0 in A0S:
                inb = sel & (np.abs(np.log(A / a0)) < HW)
                out = np.full((nmod, 3), np.nan)
                for m in np.unique(mod[inb]):
                    yb, yr = y[inb & (mod == m)], y[ref & (mod == m)]
                    if yb.size >= MIN_ROWS and yr.size >= MIN_ROWS:
                        b, e = med_ratio_boot(yb, yr, nboot, rng)
                        out[m] = (b, e, yb.size)
                res["toy_fix"][(stage, qn, a0)] = out
    log(f"[S6] {rt}: toy fixed-A bends done ({time.time() - t0:.0f} s)")
    res["wall"] = time.time() - t0
    return res


# ------------------------------------------------------------------------------------------------------------ analysis
def s3_ref(rt, win):
    """(dev, err) of estimator 0 in the S3 range row of linearity_S3_20261119.tsv, population-weighted."""
    for ln in open(HERE / "linearity_S3_20261119.tsv"):
        f = ln.rstrip("\n").split("\t")
        if f[0] == "range" and f[1] == rt and f[2] == "0" and float(f[3]) == win[0] and float(f[4]) == win[1]:
            return float(f[8]), float(f[9])
    return np.nan, np.nan


def analyse(R, tab):
    """Add fits, groups and ratios to R (dict per rt); append TSV rows to tab."""
    rt = R["rt"]
    X = R["X"]
    R["fit"], R["grp"] = {}, {}
    for win in WINS:
        dat, toy = R["data"][win], R["toy_dp"][win]
        okd = np.isfinite(dat[:, 0])
        okc = okd & np.isfinite(toy[:, 0])
        R["okd", win], R["okc", win] = okd, okc
        for m in np.nonzero(okd)[0]:
            note = f"{R['names'][m]};sigma_ref={X['sigma_ref'][m]:.4g};sigma_meas={X['sigma_meas'][m]:.4g};pred_max={X['pred_max'][m]:.4g}"
            tab.append(("module", rt, int(m), "bend_data", win[0], win[1], int(dat[m, 2]), 100 * dat[m, 0], 100 * dat[m, 1], note))
        for m in np.nonzero(np.isfinite(toy[:, 0]))[0]:
            tab.append(("module", rt, int(m), "bend_toy_dp", win[0], win[1], int(toy[m, 2]), 100 * toy[m, 0], 100 * toy[m, 1], f"{R['names'][m]};sigma_ref={X['sigma_ref'][m]:.4g}"))
        for xn in XS:
            xv = X[xn]
            for kind, arr, ok in (("data", dat, okd), ("toy_dp", toy, okc), ("toy_dp_alldata", toy, okd & np.isfinite(toy[:, 0]))):
                f = wfit(xv[ok], 100 * arr[ok, 0], 100 * arr[ok, 1])
                R["fit"][(win, xn, kind)] = f
                note = f"x={xn};n_mod={f['n']};chi2/dof={f['chi2dof']:.3g}"
                for q, v, e in (("slope", f["slope"], f["slope_err"]), ("slope_unscaled_err", f["slope"], f["slope_err_raw"]), ("intercept", f["intercept"], np.nan), ("pearson_r", f["pr"], np.nan),
                                ("pearson_p", f["pp"], np.nan), ("spearman_rho", f["sr"], np.nan), ("spearman_p", f["sp"], np.nan)):
                    tab.append(("fit", rt, "", f"{q}:bend_{kind}", win[0], win[1], f["n"], v, e, note))
        f1, f2 = R["fit"][(win, "sigma_ref", "data")], R["fit"][(win, "sigma_ref", "toy_dp")]
        ratio = f2["slope"] / f1["slope"] if f1["slope"] else np.nan
        err = abs(ratio) * np.hypot(f2["slope_err"] / f2["slope"], f1["slope_err"] / f1["slope"]) if np.isfinite(ratio) and f2["slope"] else np.nan
        R["ratio", win] = (ratio, err)
        tab.append(("ratio", rt, "", "slope_toy_over_data:sigma_ref", win[0], win[1], f1["n"], ratio, err, "toy data-plane bend slope / data bend slope, modules common to both"))
        # groups: equal-count in sigma_ref of the data modules
        idx = np.nonzero(okd)[0]
        g = groups_of(X["sigma_ref"][idx])
        gr = []
        for k in range(NGRP):
            ms = idx[g == k]
            md, ed = wmean_scaled(100 * dat[ms, 0], 100 * dat[ms, 1])
            mc = ms[np.isfinite(toy[ms, 0])]
            md2, ed2 = wmean_scaled(100 * dat[mc, 0], 100 * dat[mc, 1])
            mt, et = wmean_scaled(100 * toy[mc, 0], 100 * toy[mc, 1])
            fx = {}
            for key, arr in R["toy_fix"].items():
                mf = ms[np.isfinite(arr[ms, 0])]
                fx[key] = wmean_scaled(100 * arr[mf, 0], 100 * arr[mf, 1]) + (mf.size,)
            sg = float(X["sigma_ref"][ms].mean())
            gr.append(dict(sig=sg, n=ms.size, nc=mc.size, data=(md, ed), data_c=(md2, ed2), toy=(mt, et), fix=fx))
            tab.append(("group", rt, k + 1, "bend_data", win[0], win[1], ms.size, md, ed, f"mean sigma_ref={sg:.4g}"))
            tab.append(("group", rt, k + 1, "bend_data_common", win[0], win[1], mc.size, md2, ed2, f"mean sigma_ref={sg:.4g};modules also in toy"))
            tab.append(("group", rt, k + 1, "bend_toy_dp", win[0], win[1], mc.size, mt, et, f"mean sigma_ref={sg:.4g}"))
        R["grp"][win] = gr
    # fixed-A tables (data modules of the main window and all toy modules)
    win0 = WINS[0]
    okd = R["okd", win0]
    for key, arr in R["toy_fix"].items():
        stage, qn, a0 = key
        for m in np.nonzero(np.isfinite(arr[:, 0]))[0]:
            tab.append(("module", rt, int(m), f"bend_toy_{qn}_{stage}", a0, a0, int(arr[m, 2]), 100 * arr[m, 0], 100 * arr[m, 1], f"{R['names'][m]};sigma_ref={R['X']['sigma_ref'][m]:.4g}"))
        ok = np.isfinite(arr[:, 0])
        for sub, okk in (("allmod", ok), ("datamod", ok & okd)):
            f = wfit(R["X"]["sigma_ref"][okk], 100 * arr[okk, 0], 100 * arr[okk, 1])
            R["fit"][(key, sub)] = f
            note = f"x=sigma_ref;modules={sub};n_mod={f['n']};chi2/dof={f['chi2dof']:.3g}"
            for q, v, e in (("slope", f["slope"], f["slope_err"]), ("intercept", f["intercept"], np.nan), ("pearson_r", f["pr"], np.nan), ("pearson_p", f["pp"], np.nan),
                            ("spearman_rho", f["sr"], np.nan), ("spearman_p", f["sp"], np.nan)):
                tab.append(("fit", rt, "", f"{q}:bend_toy_{qn}_{stage}", a0, a0, f["n"], v, e, note))
    # S3 cross-check
    for win in WINS:
        b, e, nw, nr = R["check"][("pooled_none", win)]
        d3, e3 = s3_ref(rt, win)
        tab.append(("check", rt, "", "pooled_bend_selection_none", win[0], win[1], nw, 100 * b, 100 * e, f"this script, all modules, clean, weighted median; S3 range row: {100 * d3:.3f} +- {100 * e3:.3f} %"))
        b2, e2, nw2, _ = R["check"][("pooled_both", win)]
        tab.append(("check", rt, "", "pooled_bend_selection_both", win[0], win[1], nw2, 100 * b2, 100 * e2, "standing selection, all modules pooled"))
        pm, pe_, nm, _ = R["check"][("popmean_modules", win)]
        tab.append(("check", rt, "", "popweighted_mean_of_module_bends_both", win[0], win[1], nm, 100 * pm, 100 * pe_, "mean of module bends weighted by the module's population weight in the window"))
        R["s3", win] = (d3, e3)


# ------------------------------------------------------------------------------------------------------------ plotting
def text_page(pdf, title, lines, fs=8.6):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.04, 0.965, title, fontsize=14, weight="bold", va="top")
    wrapped = []
    for l in lines:
        wrapped += textwrap.wrap(l, 150, subsequent_indent="    ") or [""]
    fig.text(0.04, 0.925, "\n".join(wrapped), fontsize=fs, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


def scatter_page(pdf, RR, win, xn, kind="data", title=""):
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    for ax, rt in zip(axs.ravel(), RTS):
        R = RR[rt]
        arr = R["data"][win] if kind == "data" else R["toy_dp"][win]
        ok = R["okd", win] if kind == "data" else (R["okd", win] & np.isfinite(R["toy_dp"][win][:, 0]))
        x = R["X"][xn]
        ok = ok & np.isfinite(x)
        ax.errorbar(x[ok], 100 * arr[ok, 0], yerr=100 * arr[ok, 1], fmt="o", ms=3, color="0.6", ecolor="0.8", lw=0.8, label=f"modules (n = {ok.sum()})")
        idx = np.nonzero(ok)[0]
        g = groups_of(x[idx])
        bx, by, be = [], [], []
        for k in range(NGRP):
            ms = idx[g == k]
            m, e = wmean_scaled(100 * arr[ms, 0], 100 * arr[ms, 1])
            bx.append(x[ms].mean()), by.append(m), be.append(e)
        ax.errorbar(bx, by, yerr=be, fmt="s", color=COL[rt], ms=7, capsize=3, label="equal-count bins, weighted mean")
        f = wfit(x[ok], 100 * arr[ok, 0], 100 * arr[ok, 1])
        xx = np.linspace(x[ok].min(), x[ok].max(), 20)
        ax.plot(xx, f["intercept"] + f["slope"] * xx, "-", color=COL[rt], lw=1.5,
                label=f"fit slope {f['slope']:.1f} +- {f['slope_err']:.1f} % / ADC\nPearson {f['pr']:.2f} (p {f['pp']:.1g}), Spearman {f['sr']:.2f} (p {f['sp']:.1g})")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel(XLAB[xn])
        ax.set_ylabel(f"bend {win[0]:g}-{win[1]:g} (%)")
        ax.set_title(RT_LABEL[rt] + (" DATA" if kind == "data" else " TOY (data-plane)"))
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5, loc="upper left")
    fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def group_page(pdf, RR, win):
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    for ax, rt in zip(axs.ravel(), RTS):
        gr = RR[rt]["grp"][win]
        sg = np.array([g["sig"] for g in gr])
        ax.errorbar(sg - 0.002, [g["data_c"][0] for g in gr], yerr=[g["data_c"][1] for g in gr], fmt="ko", capsize=3, label="data (modules common to toy)")
        ax.errorbar(sg + 0.002, [g["toy"][0] for g in gr], yerr=[g["toy"][1] for g in gr], fmt="s", color=COL[rt], capsize=3, label="toy, data-plane (readout, kept, chi2 cut A, clean)")
        fd, ft = RR[rt]["fit"][(win, "sigma_ref", "data")], RR[rt]["fit"][(win, "sigma_ref", "toy_dp")]
        rat, rerr = RR[rt]["ratio", win]
        ax.set_title(f"{RT_LABEL[rt]}: slope data {fd['slope']:.1f} +- {fd['slope_err']:.1f}, toy {ft['slope']:.1f} +- {ft['slope_err']:.1f} % / ADC; toy/data {rat:.2f} +- {rerr:.2f}", fontsize=10)
        ax.set_xlabel("mean sigma_ref of the group (ADC)")
        ax.set_ylabel(f"bend {win[0]:g}-{win[1]:g} (%), weighted mean of modules")
        ax.axhline(0, color="k", lw=0.5)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5, loc="upper left")
    fig.suptitle(f"S6: toy vs data per sigma_ref group (8 equal-count groups of data modules), window {win[0]:g}-{win[1]:g}", fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def fixed_page(pdf, RR, stage, qn, ylab):
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    cm = plt.cm.viridis(np.linspace(0, 0.9, len(A0S)))
    for ax, rt in zip(axs.ravel(), RTS):
        R = RR[rt]
        x = R["X"]["sigma_ref"]
        for a0, col in zip(A0S, cm):
            arr = R["toy_fix"][(stage, qn, a0)]
            ok = np.isfinite(arr[:, 0])
            idx = np.nonzero(ok)[0]
            if idx.size < 16:
                continue
            g = groups_of(x[idx])
            bx = [x[idx[g == k]].mean() for k in range(NGRP)]
            bm = [wmean_scaled(100 * arr[idx[g == k], 0], 100 * arr[idx[g == k], 1]) for k in range(NGRP)]
            f = R["fit"][((stage, qn, a0), "allmod")]
            ax.errorbar(bx, [b[0] for b in bm], yerr=[b[1] for b in bm], fmt="o-", ms=4, color=col, capsize=2, lw=1, label=f"A = {a0:g}: slope {f['slope']:.1f} +- {f['slope_err']:.1f} (n {f['n']})")
        ax.axhline(0, color="k", lw=0.5)
        ax.set_xlabel("module sigma_ref (ADC), equal-count bins of all toy modules")
        ax.set_ylabel(ylab)
        ax.set_title(RT_LABEL[rt])
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8.5, loc="upper left")
    fig.suptitle(f"S6 toy at fixed true amplitude, stage '{stage}': {ylab}", fontsize=12)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def table_page(pdf, RR):
    lines = ["Linear fits of the per-module bend (percent) vs x; slope in percent per ADC of x; Pearson r / Spearman rho over modules with p-values.  d = data, t = toy data-plane (same modules).", ""]
    hdr = f"{'run type':16s} {'win':7s} {'x':10s} {'kind':6s} {'n':>4s} {'slope +- err':>16s} {'Pearson r (p)':>18s} {'Spearman (p)':>18s} {'chi2/dof':>8s}"
    lines.append(hdr)
    for win in WINS:
        for rt in RTS:
            for xn in XS:
                for kind, kl in (("data", "d"), ("toy_dp", "t")):
                    f = RR[rt]["fit"][(win, xn, kind)]
                    lines.append(f"{rt:16s} {win[0]:3g}-{win[1]:<3g} {xn:10s} {kl:6s} {f['n']:4d} {f['slope']:7.2f} +- {f['slope_err']:5.2f}   {f['pr']:6.2f} ({f['pp']:8.1g})   {f['sr']:6.2f} ({f['sp']:8.1g}) {f['chi2dof']:8.2f}")
            rat, rerr = RR[rt]["ratio", win]
            lines.append(f"{'':16s} {'':7s} toy slope / data slope (sigma_ref) = {rat:.2f} +- {rerr:.2f}")
    text_page(pdf, "S6 slopes and correlations", lines, fs=6.6)
    lines = ["Fixed true amplitude (toy, all toy modules with >= 30 rows): slope of bend vs sigma_ref (percent per ADC), stage full (read-out, kept, chi2 cut A, clean).", ""]
    lines.append(f"{'run type':16s} {'quantity':8s} " + " ".join(f"{'A=' + format(a, 'g'):>16s}" for a in A0S))
    for rt in RTS:
        for qn in ("rawA", "rawI"):
            lines.append(f"{rt:16s} {qn:8s} " + " ".join(f"{RR[rt]['fit'][(('full', qn, a), 'allmod')]['slope']:7.1f}+-{RR[rt]['fit'][(('full', qn, a), 'allmod')]['slope_err']:5.1f}   " for a in A0S))
        lines.append(f"{rt:16s} {'rawA ro':8s} " + " ".join(f"{RR[rt]['fit'][(('ro', 'rawA', a), 'allmod')]['slope']:7.1f}+-{RR[rt]['fit'][(('ro', 'rawA', a), 'allmod')]['slope_err']:5.1f}   " for a in A0S))
    lines += ["", "Module-pooled bend (percent, win 57-82): this script (selection none, all modules pooled) vs the S3 population-weighted range row (estimator 0); standing selection both; mean of module bends.", ""]
    lines.append(f"{'run type':16s} {'win':7s} {'none (here)':>16s} {'S3':>16s} {'diff/sigma':>10s} {'both pooled':>16s} {'pop-mean of modules':>22s}")
    for win in WINS:
        for rt in RTS:
            b, e, _, _ = RR[rt]["check"][("pooled_none", win)]
            d3, e3 = RR[rt]["s3", win]
            b2, e2, _, _ = RR[rt]["check"][("pooled_both", win)]
            pm, pe_, nm, _ = RR[rt]["check"][("popmean_modules", win)]
            lines.append(f"{rt:16s} {win[0]:3g}-{win[1]:<3g} {100 * b:7.2f} +- {100 * e:4.2f}  {100 * d3:7.2f} +- {100 * e3:4.2f}  {(b - d3) / np.hypot(e, e3):10.2f} {100 * b2:7.2f} +- {100 * e2:4.2f}  {100 * pm:7.2f} +- {100 * pe_:4.2f} (n {nm})")
    text_page(pdf, "S6 fixed-A slopes and S3 cross-check", lines, fs=7.2)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--nboot", type=int, default=NBOOT)
    ap.add_argument("--out", default=str(HERE / f"linearity_S6_{STAMP}"))
    a = ap.parse_args()
    t_all = time.time()
    # prior slope of the toy weights (as S2: mean over run types of the 15-60 ADC fitted-A data slope, nearest of 1, 2, 3)
    sl = []
    for rt in RTS:
        d = lc.load_cache("data", rt)
        w = lc.row_weights(rt, d)
        e = np.geomspace(15, 60, 8)
        h, _ = np.histogram(d["amain"], bins=e, weights=w)
        cnt, _ = np.histogram(d["amain"], bins=e)
        xm = np.sqrt(e[:-1] * e[1:])
        ok = cnt > 20
        sl.append(-np.polyfit(np.log(xm[ok]), np.log((h / np.diff(e))[ok]), 1, w=np.sqrt(cnt[ok]))[0])
    prior_s = min(s2.SLOPES, key=lambda s: abs(s - float(np.mean(sl))))
    log(f"[S6] data dN/dA slopes {np.round(sl, 2)} -> toy weights A^-{prior_s:g}")
    with mp.get_context("fork").Pool(min(a.jobs, 4)) as pool:
        res = pool.map(work, [(rt, prior_s, a.nboot) for rt in RTS], chunksize=1)
    RR = {r["rt"]: r for r in res}
    tab = []
    for rt in RTS:
        R = RR[rt]
        nm = R["names"].size
        for m in range(nm):
            if R["pwo4"][m]:
                note = f"{R['names'][m]}"
                for xn in XS:
                    if np.isfinite(R["X"][xn][m]):
                        tab.append(("module", rt, m, xn, 0, 0, 0, R["X"][xn][m], np.nan, note))
        analyse(R, tab)
    c4.write_tsv(a.out + ".tsv", tab, ["table", "run_type", "group", "quantity", "lo", "hi", "n", "value", "err", "note"])
    # --- PDF
    w0 = WINS[0]
    lines = [
        "Question: does the low-integral bend of raw peak / fitted integral grow with the module noise (sigma_ref), as the noise maximum (2.5 sigma of 100 samples) predicts?",
        "Selection (data): standing selection 'both' (chi2/dof > 4 & E < 100 MeV removed, exotic f1-f4 removed) and clean rows (k = 1, no clip, main window complete); PbWO4; run 24937 excluded; runs of a type pooled.",
        "bend_m = M_win / M_ref - 1, M = population-weighted median (row_weights) of raw peak / fitted integral, win = 57-82 (and 40-100), ref = 200-3000 of the same module; >= 30 sampled rows in both; error = joint",
        f"stratified bootstrap ({a.nboot} replicates).  Module counts in 57-82: " + ", ".join(f"{rt} {int(RR[rt]['okd', w0].sum())}" for rt in RTS) + "; 40-100: " + ", ".join(f"{rt} {int(RR[rt]['okd', WINS[1]].sum())}" for rt in RTS) + ".",
        "sigma_ref = mean of the two runs' median sig_ref (rt_setup).  Ta caveat: sigma_ref median " + ", ".join(f"{rt} {np.nanmedian(RR[rt]['X']['sigma_ref'][RR[rt]['okd', w0]]):.3f}" for rt in RTS)
        + " vs measured core sigma " + ", ".join(f"{np.nanmedian(RR[rt]['X']['sigma_meas'][RR[rt]['okd', w0]]):.3f}" for rt in RTS) + " (same order of the run types); both are used as x.",
        "pred_max = S1 per-module data-driven <max of 100 noise samples> (cache s1_mean_max_noise.npz).",
        "TOY: S2 arms (30000 + 200000 injections per run type; no new injections), selection = DAQ read-out flag (m1 > 10 ADC) x production-chain kept (A_main >= 10) x chi2 cut A (chi2/dof > 4 & E < 100 MeV removed, E = integral x median "
        "calibration factor of the run type, " + ", ".join(f"{rt} {RR[rt]['toy_info']['fac']:.3f}" for rt in RTS) + " MeV per integral unit) x clean (k = 1, not truncated).  EXOTIC FLAGS f1-f4 CANNOT BE APPLIED TO TOYS (they need real-event neighbours): "
        "the toy has no exotic removal, the data have; the toy chi2 distribution is that of single template pulses in real noise.",
        f"Toy weights for the data-plane bend: A^(1-s) w0 with s = {prior_s:g} (S2 convention).  Fixed-A bend (page 'fixed true amplitude'): ratio at injected A0 within +-11 %, normalised to the same module's value at A 100-300; independent of the prior.",
        "Toy per-module counts: " + ", ".join(f"{rt}: {int(np.isfinite(RR[rt]['toy_dp'][w0][:, 0]).sum())} modules in 57-82" for rt in RTS) + ".  Fractions of toys passing: " + "; ".join(
            f"{rt} read-out {100 * RR[rt]['toy_info']['f_ro']:.0f} %, full {100 * RR[rt]['toy_info']['f_full']:.0f} %" for rt in RTS) + ".",
        "Caveats: (1) bends are small (a few percent) and per-module errors are of the same size, so correlations are diluted by noise; use the binned fits and slope errors.  (2) Modules with >= 30 rows in 57-82 are the busier ones (population "
        "biased towards inner modules).  (3) sigma_ref is the median of the reference waveforms of the run; most modules carry the median of others (S2 setup note).  (4) The data bend contains cluster, cross-talk and pulse-shape effects absent in the toy "
        "(exotics partly removed by the cuts).  (5) Toy / data slope ratio is per-module version of the S2 63 % explained fraction.",
        "Pages: 1 text; 2-3 data bend vs sigma_ref (57-82, 40-100); 4 data vs S1 predicted maximum; 5 data vs measured sigma; 6-7 toy data-plane bend vs sigma_ref; 8-9 toy vs data per group (57-82, 40-100); 10-12 fixed-A toy; 13-14 tables.",
    ]
    with PdfPages(a.out + ".pdf") as pdf:
        text_page(pdf, "S6 per-module bend amplitude vs sigma_ref (2026-11-19)", lines)
        for win in WINS:
            scatter_page(pdf, RR, win, "sigma_ref", "data", f"S6 DATA: per-module bend {win[0]:g}-{win[1]:g} vs sigma_ref (selection both, clean, population-weighted medians; reference 200-3000)")
        scatter_page(pdf, RR, w0, "pred_max", "data", "S6 DATA: bend 57-82 vs S1 predicted noise maximum of the module")
        scatter_page(pdf, RR, w0, "sigma_meas", "data", "S6 DATA: bend 57-82 vs measured core sigma of the module")
        for win in WINS:
            scatter_page(pdf, RR, win, "sigma_ref", "toy", f"S6 TOY (data-plane, weights A^-{prior_s:g}): per-module bend {win[0]:g}-{win[1]:g} vs sigma_ref, modules of the data selection")
        for win in WINS:
            group_page(pdf, RR, win)
        fixed_page(pdf, RR, "full", "rawA", "bend of median raw / true A (%)")
        fixed_page(pdf, RR, "ro", "rawA", "bend of median raw / true A (%), read-out only")
        fixed_page(pdf, RR, "full", "rawI", "bend of median raw / fitted integral (%)")
        table_page(pdf, RR)
        npage = len(pdf._file.pageList) if hasattr(pdf, "_file") else -1
    log(f"[S6] done: {a.out}.pdf ({npage} pages), {a.out}.tsv ({len(tab)} rows), wall {time.time() - t_all:.0f} s; worker walls " + ", ".join(f"{rt} {RR[rt]['wall']:.0f}" for rt in RTS))
    for rt in RTS:
        R = RR[rt]
        f, ft, rat = R["fit"][(w0, "sigma_ref", "data")], R["fit"][(w0, "sigma_ref", "toy_dp")], R["ratio", w0]
        log(f"[S6] {rt}: modules {f['n']}, data slope {f['slope']:.2f} +- {f['slope_err']:.2f} %/ADC (r {f['pr']:.2f} p {f['pp']:.2g}, rho {f['sr']:.2f} p {f['sp']:.2g}); toy slope {ft['slope']:.2f} +- {ft['slope_err']:.2f}; ratio {rat[0]:.2f} +- {rat[1]:.2f}")


if __name__ == "__main__":
    main()
