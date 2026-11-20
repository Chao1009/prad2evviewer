#!/usr/bin/env python3
"""linearity_s3_estimators.py -- S3 of the raw-peak vs fitted-integral linearity study (2026-11-19): which raw estimator stays linear in the fitted integral down to threshold?

    source setup_env.sh
    python3 waveform_analysis/pileup_analysis/linearity/linearity_s3_estimators.py [--s1-wait MIN] [--standin] [--stamp 20261119] [--out DIR]

Question: page (a) of integral_vs_rawsum_full_all_20261117.pdf (raw peak = max over the 100-sample record of sample - pedestal, vs the fitted integral A I_m) has a median ratio raw / integral
that is flat above integral ~120 and bends UP below ~100.  S1 (noise-maximum model) and S2 (toy injection) test the cause; S3 keeps the data and swaps the raw estimator.
Inputs: linearity/cache/data_<rt>.npz (stratified sample of kept PbWO4 rows with waveforms, pipeline pedestal ped_pipe, fit onset tmain, A_main, I_m; linearity_common.py), noise_<rt>.npz
(stand-in only), cache/s1_mean_max_noise.npz written by S1 (estimator iii).  Run types: 4 (RTS); run 24937 is not in the caches.
Estimators E (all minus the pipeline pedestal ped_pipe = pileup_rates.pedestal; ratio r = E / integral, integral = A_main I_m):
  (0)   raw peak = max(Y - ped_pipe) over the whole record (page (a)).
  (i)   Y[i*] - ped_pipe at i* = rint((tmain + t_pk) / 4 ns), t_pk = template peak time after onset (bank), rint = round half to even (ties have measure zero), clipped to 0..99.
        The 'nearest of the two bracketing samples with the higher value' variant is NOT done: it picks the higher sample, so it re-introduces the upward noise selection of (0).
  (ii)  mean(Y[i*-1 .. i*+1]) - ped_pipe, no sampling-phase correction.
  (iip) DIAGNOSTIC: (ii) divided by the unit-peak template's own 3-sample mean at the row's phase (bank.shape at 4 i - tmain, i = i*-1..i*+1), i.e. an amplitude in ADC; its ratio to the
        integral is ~ 1 / I_m (the 'linear' level is then its own high-integral median).
  (iii) max - <max noise>: (0) minus the S1 expected maximum of 100 noise samples after pedestal subtraction (run-type scalar mean_max_N100_rt of the S1 file; stand-in: exact expectation
        sigma * E[max of 100 standard normals] with sigma = 3-sigma-clipped core std of the first-30-sample segments of noise_<rt>.npz, Gaussian, no zero-suppression bias).
  Control (diagnostic only): (i), (ii) with i* shifted by -1 / +1 sample (= fitted onset moved by -/+4 ns).
(i), (ii), (iip) use the fitted onset tmain, which carries the same noise as the fitted A (they are correlated through the fit), so these estimators are not independent of the integral:
a noise fluctuation that moves the fit towards a larger A also moves i*; the comparison is therefore a test of the max-selection bias, not an independent amplitude measurement.
Statistics: all rows are clean (k == 1, no overflow sample, main fit window complete) unless the table says k2 (rows with k >= 2).  The data sample is stratified in integral, so per-bin
medians need no weights; the 2D densities use row_weights.  Bins: EDGES (28 integral strata) plus the ranges 40-57, 57-82, 82-118, 120-250, 200-3000; a bin needs >= 20 rows.  Median error =
bootstrap (asymptotic for n > 20000), 16/84 % half width / median (rhw) error = bootstrap of 100 resamples.  Reference ratio ref = median of r over integral 200-3000 of the estimator
itself; normalised deviation dev = median(bin) / ref - 1 with error sqrt((e / ref)^2 + (med eref / ref^2)^2) (the reference rows are independent of the bins below 200).  Linearity threshold at
tolerance tol = lowest EDGES lower edge such that, for ALL valid bins above it with lower edge < 3000 (above that, near the end of each run type's spectrum, the ratio drops by 3-8 % for every estimator; cause not investigated), |dev| - dev_err < tol (deviation consistent with <= tol at 1 sigma).  Range summaries (the ranges, the reference and the resolution half widths) are POPULATION-WEIGHTED (row_weights; weighted median and 16/84 %), errors from a bootstrap that resamples rows within their strata; per-stratum (EDGES) bins
are unweighted (constant weight inside a stratum).
Outputs (this folder): linearity_S3_<stamp>.pdf (text pages, per-estimator density pages, ratio / residual page, resolution page, t0-shift control page, 40 example waveforms) and
linearity_S3_<stamp>.tsv (columns table, run_type, estimator, lo, hi, n, median, err, dev, dev_err, q16, q84, rhw, rhw_err, note).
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
import linearity_common as lc                           # noqa: E402  (sets the PILEUP_* defaults, imports numpy)
import numpy as np                                      # noqa: E402
import matplotlib                                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                         # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages    # noqa: E402
from matplotlib.colors import LogNorm                   # noqa: E402

plt.rcdefaults()
RTS, RT_LABEL, EDGES = lc.RTS, lc.RT_LABEL, lc.EDGES
S1_FILE = lc.CACHE / "s1_mean_max_noise.npz"
HI = (200.0, 3000.0)                                    # high-integral reference range
RANGES = [(40.0, 57.0), (57.0, 82.0), (82.0, 118.0), (120.0, 250.0), HI]
MIN_N = 20
SEED = 20261119
N_EX = 10
XB = np.geomspace(40.0, 3e4, 81)                        # density page bins
YB = np.geomspace(3.0, 5e3, 101)
MAIN = ["0", "i", "ii", "iii"]
EST_ALL = ["0", "i", "ii", "iii", "iip"]
EST_NAME = {"0": "(0) raw peak", "i": "(i) sample at fitted onset + t_pk", "ii": "(ii) 3-sample mean at i*", "iii": "(iii) raw - <max noise>", "iip": "(iip) 3-sample mean, phase corrected [diag]",
            "i-1": "(i) i* - 1 [ctl]", "i+1": "(i) i* + 1 [ctl]", "ii-1": "(ii) i* - 1 [ctl]", "ii+1": "(ii) i* + 1 [ctl]"}
COL = {"0": "k", "i": "tab:blue", "ii": "tab:orange", "iii": "tab:green", "iip": "tab:purple", "i-1": "tab:cyan", "i+1": "tab:red", "ii-1": "gold", "ii+1": "tab:brown"}


# ------------------------------------------------------------------------------------------------------------ S1 value / stand-in
def gauss_max_mean(n=100):
    """Exact E[max of n standard normals] by quadrature of x n phi(x) Phi(x)^(n-1)."""
    from scipy.special import ndtr
    x = np.linspace(-9.0, 9.0, 400001)
    pdf = np.exp(-0.5 * x * x) / np.sqrt(2 * np.pi)
    return float(np.trapezoid(x * n * pdf * ndtr(x) ** (n - 1), x))


def noise_sigma(rt):
    """Core noise sigma of the pedestal region (first 30 samples): 3-sigma-clipped (6 iterations) std of the pooled residuals about each record's median; error sigma / sqrt(2 N).
    The plain std is 2-24 ADC (heavy non-Gaussian tail: pulses and activity in the first 30 samples), the core agrees with the pipeline's sigma_ref (~1.0-1.1 ADC)."""
    x = lc.load_cache("noise", rt)["x"].astype(np.float64)
    r = (x - np.median(x, axis=1, keepdims=True)).ravel()
    s = r.std()
    for _ in range(6):
        s = r[np.abs(r) < 3 * s].std()
    return float(s), float(s / np.sqrt(2 * r.size))


def get_max_noise(wait_min, force_standin):
    """{rt: (value, err)}, source text.  S1 file when present (polled for wait_min minutes), else the stand-in."""
    t0 = time.time()
    while not force_standin and not S1_FILE.exists() and time.time() - t0 < 60 * wait_min:
        print(f"[s3] waiting for {S1_FILE.name} ({(time.time() - t0) / 60:.0f} min)", flush=True)
        time.sleep(60)
    if not force_standin and S1_FILE.exists():
        z = np.load(S1_FILE, allow_pickle=True)
        names = [str(v) for v in z["rts" if "rts" in z.files else "rt"]]
        vals = np.asarray(z["mean_max_N100_rt"], dtype=float)
        err = dict(zip(names, np.asarray(z["mean_max_N100_rt_err"], dtype=float))) if "mean_max_N100_rt_err" in z.files else dict.fromkeys(RTS, np.nan)
        out = {rt: (float(vals[names.index(rt)]), err[rt]) for rt in RTS}
        return out, f"S1 file {S1_FILE.name} (key mean_max_N100_rt, data-driven expected maximum of 100 samples; the file also has per-module values, only the run-type scalar is used; keys: {', '.join(z.files)})"
    sg = {rt: noise_sigma(rt) for rt in RTS}
    g = gauss_max_mean(100)
    out = {rt: (g * sg[rt][0], g * sg[rt][1]) for rt in RTS}
    return out, (f"S1 FILE NOT AVAILABLE -- STAND-IN <max noise> = sigma x {g:.4f} (exact E[max of 100 N(0,1)]) with sigma from noise_<rt>.npz: "
                 + ", ".join(f"{rt} {sg[rt][0]:.3f}" for rt in RTS) + " ADC.  The lead should rerun with the S1 file.")


# ------------------------------------------------------------------------------------------------------------ estimators
def load_rt(rt):
    d = lc.load_cache("data", rt)
    S = lc.rt_setup(rt, lc.RT_RUNS[rt][0])
    S2 = lc.rt_setup(rt, lc.RT_RUNS[rt][1])
    assert np.array_equal(S["names"], S2["names"]) and np.array_equal(S["pwo4"], S2["pwo4"]), "module list differs between the two runs"
    d["w"] = lc.row_weights(rt, d)
    return d, S


def estimators(d, S, mmax):
    """dict est -> E [n] (all rows) and the helper arrays (ist, row, tp)."""
    bank = S["bank"]
    row = bank.row[d["midx"].astype(np.int64)]
    tp = bank.t_pk[row].astype(np.float64)
    ar = np.arange(d["wf"].shape[0])
    Y = d["wf"].astype(np.float32) - d["ped_pipe"][:, None]
    tm = d["tmain"].astype(np.float64)
    ist = np.rint((tm + tp) / lc.DT).astype(np.int64)
    out = {"0": d["raw"].astype(np.float64)}
    for sh in (-1, 0, 1):
        ic = np.clip(ist + sh, 0, lc.NS - 1)
        i3 = np.clip(ic[:, None] + np.array([-1, 0, 1])[None, :], 0, lc.NS - 1)
        e1 = Y[ar, ic].astype(np.float64)
        e2 = np.take_along_axis(Y, i3, axis=1).astype(np.float64).mean(axis=1)
        sfx = "" if sh == 0 else f"{sh:+d}"
        out["i" + sfx], out["ii" + sfx] = e1, e2
        if sh == 0:
            sh3 = bank.shape(row[:, None], lc.DT * i3 - tm[:, None], np.float64).mean(axis=1)
            out["iip"] = np.where(sh3 > 0.05, e2 / np.maximum(sh3, 1e-9), np.nan)
            out["_sh3"] = sh3
            out["_i3"] = i3
    out["iii"] = out["0"] - mmax
    out["_ist"], out["_row"], out["_tp"] = ist, row, tp
    return out


# ------------------------------------------------------------------------------------------------------------ statistics
def summ(x, seed=7, nboot=100):
    """dict n, med, err, q16, q84, rhw, rhw_err of x; nan below MIN_N rows."""
    x = x[np.isfinite(x)]
    o = dict(n=int(x.size), med=np.nan, err=np.nan, q16=np.nan, q84=np.nan, rhw=np.nan, rhw_err=np.nan)
    if x.size < MIN_N:
        return o
    o["med"], o["err"] = lc.median_err(x)
    o["q16"], o["q84"] = np.percentile(x, [16, 84])
    o["rhw"] = 0.5 * (o["q84"] - o["q16"]) / o["med"]
    rng = np.random.default_rng(seed)
    nb = nboot if x.size <= 20000 else 40
    xs = x[rng.integers(0, x.size, (nb, x.size))]
    q = np.percentile(xs, [16, 84], axis=1)
    o["rhw_err"] = float(np.std(0.5 * (q[1] - q[0]) / np.median(xs, axis=1)))
    return o


def wquant(x, w, qs):
    """Weighted quantiles (qs in 0..1) of x with weights w: linear interpolation of the cumulative weight at the sample midpoints."""
    o = np.argsort(x)
    xs, cw = x[o], np.cumsum(w[o])
    return np.interp(np.asarray(qs) * cw[-1], cw - 0.5 * w[o], xs)


def wsumm(x, w, st, seed=7, nboot=100):
    """Population-weighted version of summ (weights w = row_weights, strata st): median, 16/84 %, rhw; errors = std of nboot replicates in which the rows are resampled within their strata
    (the weights stay with the rows)."""
    ok = np.isfinite(x)
    x, w, st = x[ok], w[ok], st[ok]
    o = dict(n=int(x.size), med=np.nan, err=np.nan, q16=np.nan, q84=np.nan, rhw=np.nan, rhw_err=np.nan)
    if x.size < MIN_N:
        return o
    o["q16"], o["med"], o["q84"] = wquant(x, w, [0.16, 0.5, 0.84])
    o["rhw"] = 0.5 * (o["q84"] - o["q16"]) / o["med"]
    srt = np.argsort(st, kind="stable")
    x, w, st = x[srt], w[srt], st[srt]
    u, first, cnt = np.unique(st, return_index=True, return_counts=True)
    start, count = np.repeat(first, cnt), np.repeat(cnt, cnt)
    rng = np.random.default_rng(seed)
    nb = nboot if x.size <= 40000 else 40
    meds, rh = np.empty(nb), np.empty(nb)
    for b in range(nb):
        ix = start + np.minimum((rng.random(x.size) * count).astype(np.int64), count - 1)
        a, m, c = wquant(x[ix], w[ix], [0.16, 0.5, 0.84])
        meds[b], rh[b] = m, 0.5 * (c - a) / m
    o["err"], o["rhw_err"] = float(meds.std()), float(rh.std())
    return o


def dev_of(o, ref):
    """(dev, dev_err) of summary o against the reference summary ref."""
    if not np.isfinite(o["med"]) or not np.isfinite(ref["med"]):
        return np.nan, np.nan
    d = o["med"] / ref["med"] - 1.0
    e = np.hypot(o["err"] / ref["med"], o["med"] * ref["err"] / ref["med"] ** 2)
    return d, e


def threshold(los, devs, errs, tol):
    """Lowest lower edge such that |dev| - err < tol for every valid bin above it (scan down from the top valid bin); (value, lowest valid lo)."""
    ok = np.isfinite(devs)
    idx = np.nonzero(ok)[0]
    if idx.size == 0:
        return np.nan, np.nan
    best = np.nan
    for b in idx[::-1]:
        if abs(devs[b]) - errs[b] < tol:
            best = los[b]
        else:
            break
    return best, los[idx[0]]


def analyse(rt, d, E, tab, res):
    """Fill tab (list of rows) and res[rt][est] with the per-bin summaries."""
    x = d["integral"]
    cl = d["clean"]
    k2 = d["k"] >= 2
    res[rt] = {}
    for est in EST_ALL + ["i-1", "i+1", "ii-1", "ii+1"]:
        r = E[est] / x
        w, stt = d["w"], d["stratum"]
        mr = cl & (x >= HI[0]) & (x < HI[1])
        ref = wsumm(r[mr], w[mr], stt[mr])
        assert np.isfinite(ref["med"]) and ref["med"] != 0, (rt, est)
        R = dict(ref=ref, bins=[], ranges={}, k2=[])
        for b in range(EDGES.size - 1):
            lo, hi = EDGES[b], EDGES[b + 1]
            m = (x >= lo) & (x < hi) if b < EDGES.size - 2 else (x >= lo) & (x <= hi)
            R["bins"].append(summ(r[cl & m]))
            R["k2"].append(summ(r[k2 & m]))
        for lo, hi in RANGES:
            mr = cl & (x >= lo) & (x < hi)
            R["ranges"][(lo, hi)] = wsumm(r[mr], w[mr], stt[mr])
        res[rt][est] = R
        tname = "shift" if est[-2:] in ("-1", "+1") else "bins"
        for b, o in enumerate(R["bins"]):
            dv, de = dev_of(o, ref)
            tab.append((tname, rt, est, EDGES[b], EDGES[b + 1], o, dv, de, ""))
        if tname == "bins":
            for b, o in enumerate(R["k2"]):
                dv, de = dev_of(o, ref)
                tab.append(("k2", rt, est, EDGES[b], EDGES[b + 1], o, dv, de, "rows with k>=2, normalised to the clean high-integral median"))
        for (lo, hi), o in R["ranges"].items():
            dv, de = dev_of(o, ref)
            tab.append(("range" if tname == "bins" else "shift_range", rt, est, lo, hi, o, dv, de, "high-integral reference" if (lo, hi) == HI else ""))
        if tname == "bins":
            los = EDGES[:-1]
            dv = np.array([dev_of(o, ref)[0] for o in R["bins"]])
            de = np.array([dev_of(o, ref)[1] for o in R["bins"]])
            R["thr"] = {}
            dv, de = np.where(los < HI[1], dv, np.nan), np.where(los < HI[1], de, np.nan)     # bins above 3000: -3 to -8 % drop near the spectrum end for all estimators, cause not investigated: outside the test
            for tol in (0.02, 0.05):
                v, lov = threshold(los, dv, de, tol)
                R["thr"][tol] = (v, lov)
                tab.append(("threshold", rt, est, v, np.nan, dict(n=0, med=tol, err=np.nan, q16=np.nan, q84=np.nan, rhw=np.nan, rhw_err=np.nan), np.nan, np.nan,
                            f"tol {tol:g}: lowest lower edge with |dev|-err<tol in all valid bins above up to lower edge 3000; lowest valid bin edge {lov:.1f}"))


def write_tsv(path, tab):
    cols = "table run_type estimator lo hi n median err dev dev_err q16 q84 rhw rhw_err note".split()

    def f(v):
        return "nan" if v is None or (isinstance(v, float) and not np.isfinite(v)) else (f"{v:.6g}" if isinstance(v, (float, np.floating)) else str(v))
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for t, rt, est, lo, hi, o, dv, de, note in tab:
            fh.write("\t".join([t, rt, est, f(float(lo)), f(float(hi)), str(o["n"]), f(o["med"]), f(o["err"]), f(dv), f(de), f(o["q16"]), f(o["q84"]), f(o["rhw"]), f(o["rhw_err"]), note]) + "\n")


# ------------------------------------------------------------------------------------------------------------ text pages
def pe(v, e, w=5, p=3):
    return f"{v:{w}.{p}f}+-{e:.{p}f}" if np.isfinite(v) else "   n/a"


def pct(v, e):
    return f"{100 * v:+6.1f}+-{100 * e:4.1f}" if np.isfinite(v) else "     n/a"


def text_pages(res, mmax, src, valid, frac, ranking):
    pages = []
    intro = ["Method (details in the script docstring).  Estimators E, ratio r = E / integral (integral = A_main I_m, clean rows: k == 1, no overflow, main fit window complete), medians in integral bins,",
             "reference ref = median of r over integral 200-3000 of each estimator itself; dev = median(bin)/ref - 1, all errors statistical (bootstrap of the median; dev error includes the error of ref).",
             "(0) raw peak max(Y - ped)    (i) Y[i*] - ped, i* = rint((tmain + t_pk)/4 ns)    (ii) mean(Y[i*-1..i*+1]) - ped (no phase correction)    (iii) raw - <max noise>",
             "(iip) = (ii) / template 3-sample mean at the row's phase: DIAGNOSTIC only.  Control: (i), (ii) with i* +-1 sample = fitted onset +-4 ns: DIAGNOSTIC only.",
             "CAUTION (i), (ii), (iip) use the fitted onset tmain, which carries the same noise as the fitted A (they are correlated through the fit).  They are not independent of the integral:",
             "a fluctuation that raises the fitted A also moves i*, so a flat ratio for them shows the absence of the max-selection bias, not a calibrated amplitude measurement.",
             f"<max noise> for (iii): " + "; ".join(f"{RT_LABEL[rt]} {mmax[rt][0]:.3f}" + (f"+-{mmax[rt][1]:.3f}" if np.isfinite(mmax[rt][1]) else "") for rt in RTS) + " ADC.  Source: " + src,
             "k >= 2 rows: shown as white contours of the density pages and as table k2 in the TSV (main-pulse quantities as for clean rows, normalised to the clean high-integral median).",
             "Validation: i* within +-1 sample of the raw-peak sample (rawarg), clean rows, integral 200-3000: " + "; ".join(f"{RT_LABEL[rt]} {100 * frac[rt][0]:.2f}+-{100 * frac[rt][1]:.2f} %" for rt in RTS) + ".",
             "Range rows (57-82, 82-118, 120-250, 200-3000, reference, resolution) are population-weighted medians (row_weights; errors: bootstrap within strata); per-stratum bins and plots of the bins are unweighted.", ""]
    ln = list(intro)
    ln.append("Table 1: high-integral (200-3000) median ratio r = E / integral, +- statistical error")
    ln.append(f"{'run type':18s}" + "".join(f"{EST_NAME[e].split(' ')[0]:>16s}" for e in EST_ALL) + "        n rows")
    for rt in RTS:
        ln.append(f"{RT_LABEL[rt]:18s}" + "".join(f"{pe(res[rt][e]['ref']['med'], res[rt][e]['ref']['err'], 7, 5):>16s}" for e in EST_ALL) + f"   {res[rt]['0']['ref']['n']}")
    ln.append("(0) above integral 120 (all clean rows >= 120): " + "; ".join(f"{RT_LABEL[rt]} {valid[rt][0]:.5f}+-{valid[rt][1]:.5f}" for rt in RTS))
    ln.append("")
    for (lo, hi) in [(57.0, 82.0), (82.0, 118.0), (40.0, 57.0)]:
        ln.append(f"Table 2: deviation (median ratio in integral {lo:.0f}-{hi:.0f} / high-integral median - 1), % +- error")
        ln.append(f"{'run type':18s}" + "".join(f"{EST_NAME[e].split(' ')[0]:>16s}" for e in EST_ALL) + "      n rows (0)")
        for rt in RTS:
            row = f"{RT_LABEL[rt]:18s}"
            for e in EST_ALL:
                o = res[rt][e]["ranges"][(lo, hi)]
                row += f"{pct(*dev_of(o, res[rt][e]['ref'])):>16s}"
            ln.append(row + f"   {res[rt]['0']['ranges'][(lo, hi)]['n']}")
        ln.append("")
    pages.append(ln)
    ln = []
    ln.append("Table 3: linearity threshold = lowest integral bin edge above which |dev| - err < tol in every valid bin (2 % / 5 %), bins with lower edge < 3000 only; '<=x' = all valid bins down to the lowest populated edge x pass; none = fails at the top")
    ln.append(f"{'run type':18s}" + "".join(f"{EST_NAME[e].split(' ')[0]:>16s}" for e in EST_ALL))
    for tol in (0.02, 0.05):
        for rt in RTS:
            row = f"{RT_LABEL[rt]:18s}"
            for e in EST_ALL:
                v, lov = res[rt][e]["thr"][tol]
                s = "none" if not np.isfinite(v) else (f"<={v:.0f}" if abs(v - lov) < 1e-9 else f"{v:.0f}")
                row += f"{s:>16s}"
            ln.append(row + f"   (tol {100 * tol:.0f} %)")
    ln.append("")
    ln.append("Table 4: estimator resolution rhw = (q84 - q16)/2 / median of the ratio, % +- error")
    for (lo, hi) in [(120.0, 250.0), (57.0, 82.0)]:
        ln.append(f"integral {lo:.0f}-{hi:.0f}")
        ln.append(f"{'run type':18s}" + "".join(f"{EST_NAME[e].split(' ')[0]:>16s}" for e in EST_ALL) + "      n rows (0)")
        for rt in RTS:
            ln.append(f"{RT_LABEL[rt]:18s}" + "".join(f"{'%6.1f+-%4.1f' % (100 * res[rt][e]['ranges'][(lo, hi)]['rhw'], 100 * res[rt][e]['ranges'][(lo, hi)]['rhw_err']):>16s}" for e in EST_ALL)
                      + f"   {res[rt]['0']['ranges'][(lo, hi)]['n']}")
        ln.append("")
    ln.append("Table 5: t0 control (DIAGNOSTIC): deviation at integral 57-82, % +- error, each variant normalised to its own high-integral median (the median ratio itself drops by the phase loss)")
    ln.append(f"{'run type':18s}" + "".join(f"{e:>18s}" for e in ["i-1", "i", "i+1", "ii-1", "ii", "ii+1"]))
    for rt in RTS:
        ln.append(f"{RT_LABEL[rt]:18s}" + "".join(f"{pct(*dev_of(res[rt][e]['ranges'][(57.0, 82.0)], res[rt][e]['ref'])):>18s}" for e in ["i-1", "i", "i+1", "ii-1", "ii", "ii+1"]))
    ln.append(f"{'high-int median':18s}")
    for rt in RTS:
        ln.append(f"{RT_LABEL[rt]:18s}" + "".join(f"{pe(res[rt][e]['ref']['med'], res[rt][e]['ref']['err'], 7, 5):>18s}" for e in ["i-1", "i", "i+1", "ii-1", "ii", "ii+1"]))
    pages.append(ln)
    pages.append(ranking)
    return pages


def make_ranking(res):
    """Auto-generated verdict lines from the numbers (ranking per run type by the 5 % threshold, then the 57-82 resolution)."""
    ln = ["Verdict (generated from the numbers): per run type, main estimators ordered by linearity (5 % threshold, lower is better; ties by |dev| at 57-82) and by resolution at 57-82", ""]
    for rt in RTS:
        def key(e):
            v = res[rt][e]["thr"][0.05][0]
            o = res[rt][e]["ranges"][(57.0, 82.0)]
            return (np.inf if not np.isfinite(v) else v, abs(dev_of(o, res[rt][e]["ref"])[0]))
        ordl = sorted(MAIN + ["iip"], key=key)
        ln.append(f"{RT_LABEL[rt]}: linearity order " + " < ".join(
            f"{e} (thr5 {res[rt][e]['thr'][0.05][0]:.0f}, thr2 {res[rt][e]['thr'][0.02][0]:.0f}, dev57-82 {pct(*dev_of(res[rt][e]['ranges'][(57.0, 82.0)], res[rt][e]['ref'])).strip()} %)"
            for e in ordl))
        ordr = sorted(MAIN + ["iip"], key=lambda e: res[rt][e]["ranges"][(57.0, 82.0)]["rhw"])
        ln.append(f"{'':{len(RT_LABEL[rt])}s}  resolution order (rhw at 57-82, %) " + " < ".join(f"{e} {100 * res[rt][e]['ranges'][(57.0, 82.0)]['rhw']:.1f}+-{100 * res[rt][e]['ranges'][(57.0, 82.0)]['rhw_err']:.1f}" for e in ordr))
        ln.append("")
    return ln


def draw_text(pdf, title, lines, size=7.6):
    fig = plt.figure(figsize=(16.5, 8.5))
    fig.text(0.02, 0.975, title, fontsize=12, weight="bold", va="top")
    body = "\n".join(textwrap.fill(l, 195, subsequent_indent="    ") if not l.startswith(" ") and len(l) > 195 else l for l in lines)
    fig.text(0.02, 0.94, body, fontsize=size, va="top", family="monospace")
    pdf.savefig(fig)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------------------ figures
def smooth(H, s=1.0):
    from scipy.ndimage import gaussian_filter
    return gaussian_filter(H, s)


def density_page(pdf, est, data, E_all, res):
    fig, axs = plt.subplots(2, 2, figsize=(12, 11), constrained_layout=True)
    xc, yc = np.sqrt(XB[:-1] * XB[1:]), np.sqrt(YB[:-1] * YB[1:])
    for ax, rt in zip(axs.ravel(), RTS):
        d = data[rt]
        E = E_all[rt][est]
        x = d["integral"]
        ok = np.isfinite(E) & (E > 0)
        cl = d["clean"] & ok
        H, _, _ = np.histogram2d(x[cl], E[cl], bins=[XB, YB], weights=d["w"][cl])
        q = ax.pcolormesh(XB, YB, np.where(H.T > 0, H.T, np.nan), norm=LogNorm(vmin=max(H[H > 0].min(), 1)), cmap="viridis", rasterized=True)
        k2 = (d["k"] >= 2) & ok
        H2, _, _ = np.histogram2d(x[k2], E[k2], bins=[XB, YB], weights=d["w"][k2])
        Z = smooth(H2)
        if Z.max() > 0:
            ax.contour(xc, yc, Z.T, levels=Z.max() * np.array([0.02, 0.1, 0.4]), colors="white", linewidths=[0.6, 0.9, 1.3])
        R = res[rt][est]
        ref = R["ref"]["med"]
        ax.plot(XB, ref * XB, "r--", lw=1.2, label=f"E = {ref:.4f} x integral (high-integral median)")
        xm = np.array([np.nan if not np.isfinite(o["med"]) else o["med"] for o in R["bins"]])
        ib = np.clip(np.searchsorted(EDGES, x, side="right") - 1, 0, EDGES.size - 2)
        xs = np.array([np.median(x[d["clean"] & (ib == b)]) if (d["clean"] & (ib == b)).any() else np.nan for b in range(EDGES.size - 1)])
        ok2 = np.isfinite(xm) & np.isfinite(xs)
        ax.plot(xs[ok2], xm[ok2] * xs[ok2], "o-", color="orange", ms=3, lw=1.2, label="median E per integral bin (clean)")
        ax.plot([], [], color="white", lw=1.2, label="k >= 2 rows (contours 2/10/40 % of peak)")
        ax.set_xscale("log"), ax.set_yscale("log")
        ax.set_xlim(40, 3e4), ax.set_ylim(3, 5e3)
        ax.set_xlabel("fitted integral A I_m (ADC x samples)"), ax.set_ylabel("E (ADC)")
        ax.set_title(f"{RT_LABEL[rt]}, clean n = {int(d['clean'].sum())} (weighted density)", fontsize=10)
        ax.legend(fontsize=7, loc="lower right", facecolor="0.85", framealpha=0.9)
        fig.colorbar(q, ax=ax, pad=0.01, label="population rows (weighted)")
    fig.suptitle(f"S3 plot (a) with estimator {EST_NAME[est]}", fontsize=12)
    pdf.savefig(fig, dpi=130)
    plt.close(fig)


def ratio_page(pdf, res):
    fig, axs = plt.subplots(2, 4, figsize=(21, 10), constrained_layout=True, gridspec_kw=dict(height_ratios=[1.3, 1]))
    xs = np.sqrt(EDGES[:-1] * EDGES[1:])
    for j, rt in enumerate(RTS):
        a, b = axs[0, j], axs[1, j]
        for e in EST_ALL:
            R = res[rt][e]
            ref = R["ref"]
            med = np.array([o["med"] for o in R["bins"]])
            err = np.array([o["err"] for o in R["bins"]])
            dv = np.array([dev_of(o, ref)[0] for o in R["bins"]])
            de = np.array([dev_of(o, ref)[1] for o in R["bins"]])
            kw = dict(color=COL[e], marker="o", ms=3, lw=1.1, capsize=1.5, elinewidth=0.8)
            a.errorbar(xs * (1 + 0.012 * EST_ALL.index(e)), med / ref["med"], err / ref["med"], label=EST_NAME[e], **kw)
            b.errorbar(xs * (1 + 0.012 * EST_ALL.index(e)), 100 * dv, 100 * de, **kw)
        a.axhline(1, color="gray", lw=0.6)
        a.set_ylim(0.5, 1.9)
        b.axhline(0, color="gray", lw=0.6)
        for t in (2, 5):
            b.axhspan(-t, t, color="gray", alpha=0.10 if t == 5 else 0.15, lw=0)
        b.set_ylim(-15, 15)
        for ax in (a, b):
            ax.set_xscale("log"), ax.set_xlim(40, 3e4), ax.grid(alpha=0.25)
            ax.set_xlabel("fitted integral A I_m", fontsize=10)
        a.axvspan(*HI, color="tab:red", alpha=0.07, lw=0)
        a.set_title(f"{RT_LABEL[rt]}", fontsize=11)
        a.set_ylabel("median ratio / high-integral median", fontsize=10)
        b.set_ylabel("median / ref - 1 (%), bands 2 %, 5 %", fontsize=10)
        if j == 0:
            a.legend(fontsize=7.5, loc="upper right")
    fig.suptitle("S3: median ratio E / integral vs integral, normalised to each estimator's own high-integral (200-3000, red band) median\nerror bars = bootstrap error of the bin median; bins >= 20 rows", fontsize=12)
    pdf.savefig(fig, dpi=130)
    plt.close(fig)


def resolution_page(pdf, res):
    fig, axs = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    xs = np.sqrt(EDGES[:-1] * EDGES[1:])
    for ax, rt in zip(axs.ravel(), RTS):
        for e in EST_ALL:
            R = res[rt][e]
            v = np.array([o["rhw"] for o in R["bins"]])
            ev = np.array([o["rhw_err"] for o in R["bins"]])
            ax.errorbar(xs * (1 + 0.012 * EST_ALL.index(e)), 100 * v, 100 * ev, color=COL[e], marker="o", ms=3, lw=1.1, capsize=1.5, label=EST_NAME[e])
        ax.set_xscale("log"), ax.set_yscale("log"), ax.set_xlim(40, 3e4), ax.grid(alpha=0.25)
        ax.set_xlabel("fitted integral A I_m"), ax.set_ylabel("(q84 - q16)/2 / median of ratio (%)", fontsize=9)
        ax.set_title(RT_LABEL[rt], fontsize=10)
    axs[0, 0].legend(fontsize=7)
    fig.suptitle("S3: estimator resolution vs integral (scatter about the fitted integral; includes the fit's own noise)", fontsize=12)
    pdf.savefig(fig, dpi=130)
    plt.close(fig)


def shift_page(pdf, res):
    fig, axs = plt.subplots(2, 2, figsize=(12, 10), constrained_layout=True)
    xs = np.sqrt(EDGES[:-1] * EDGES[1:])
    ests = ["0", "i-1", "i", "i+1", "ii-1", "ii", "ii+1"]
    for ax, rt in zip(axs.ravel(), RTS):
        for n, e in enumerate(ests):
            R = res[rt][e]
            med = np.array([o["med"] for o in R["bins"]])
            err = np.array([o["err"] for o in R["bins"]])
            ref = R["ref"]["med"]
            ax.errorbar(xs * (1 + 0.012 * n), med / ref, err / ref, color=COL[e], marker="o", ms=3, lw=1.0, capsize=1.5, ls="--" if "ii" in e and e != "0" else "-", label=EST_NAME.get(e, e))
        ax.axhline(1, color="gray", lw=0.6)
        ax.set_xscale("log"), ax.set_xlim(40, 3e4), ax.set_ylim(0.5, 2.0), ax.grid(alpha=0.25)
        ax.set_xlabel("fitted integral A I_m"), ax.set_ylabel("median ratio / own high-integral median", fontsize=9)
        ax.set_title(RT_LABEL[rt], fontsize=10)
    axs[0, 0].legend(fontsize=7)
    fig.suptitle("S3 control (DIAGNOSTIC): estimators (i), (ii) at the fitted onset shifted by -1 / +1 sample (+-4 ns): dependence on the fitted timing", fontsize=12)
    pdf.savefig(fig, dpi=130)
    plt.close(fig)


def example_pages(pdf, rt, d, S, E, rng):
    x = d["integral"]
    cand = np.nonzero(d["clean"] & (x >= 60) & (x <= 150))[0]
    sel = np.sort(rng.choice(cand, N_EX, replace=False))
    fig, axs = plt.subplots(5, 2, figsize=(14, 17), constrained_layout=True)
    bank = S["bank"]
    tg = np.arange(0.0, 400.0, 0.5)
    for ax, i in zip(axs.ravel(), sel):
        ped = d["ped_pipe"][i]
        Y = d["wf"][i].astype(np.float64) - ped
        t = lc.DT * np.arange(lc.NS)
        row = E["_row"][i]
        off = float(d["ped_fit"][i]) - float(ped)
        fit = d["amain"][i] * bank.shape(np.full(tg.size, row), tg - float(d["tmain"][i]), np.float64) + off
        ist = int(np.clip(E["_ist"][i], 0, lc.NS - 1))
        ax.axvspan(t[max(ist - 1, 0)] - 2, t[min(ist + 1, lc.NS - 1)] + 2, color="tab:orange", alpha=0.2, lw=0)
        ax.vlines(t, 0, Y, color="0.55", lw=0.8)
        ax.step(t, Y, where="mid", color="0.2", lw=0.8)
        ax.plot(tg, fit, color="tab:blue", lw=1.2, label="A x template + fit baseline offset")
        ra = int(d["rawarg"][i])
        ax.plot(t[ra], Y[ra], "rv", ms=7, label="raw max")
        ax.plot(t[ist], Y[ist], "s", mfc="none", mec="tab:green", ms=9, mew=1.5, label="sample at i*")
        ax.axhline(0, color="gray", lw=0.5)
        lo, hi = max(0.0, d["tmain"][i] - 40), min(396.0, d["tmain"][i] + 160)
        ax.set_xlim(lo, hi)
        ax.set_title(f"{rt} run {d['run'][i]} {S['names'][int(d['midx'][i])]} ev {d['evn'][i]}  A {d['amain'][i]:.1f}  integral {x[i]:.1f}  tmain {d['tmain'][i]:.1f} ns\n"
                     f"r: raw {E['0'][i] / x[i]:.3f}  (i) {E['i'][i] / x[i]:.3f}  (ii) {E['ii'][i] / x[i]:.3f}  (iii) {E['iii'][i] / x[i]:.3f}  (iip) {E['iip'][i] / x[i]:.3f}", fontsize=7.5, loc="left", pad=2)
        ax.set_xlabel("t (ns)", fontsize=8), ax.set_ylabel("Y - ped_pipe (ADC)", fontsize=8)
        ax.tick_params(labelsize=8)
    axs[0, 0].legend(fontsize=7, loc="upper right")
    fig.suptitle(f"S3 examples {RT_LABEL[rt]}: {N_EX} random clean rows, integral 60-150 (seed {SEED})\norange band = 3-sample window at i*; fit curve includes the fit's own baseline offset (ped_fit - ped_pipe)", fontsize=10)
    pdf.savefig(fig, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog="See the module docstring for method, inputs and outputs.")
    ap.add_argument("--s1-wait", type=float, default=0.0, help="minutes to poll for cache/s1_mean_max_noise.npz before using the stand-in (default 0)")
    ap.add_argument("--standin", action="store_true", help="do not look for the S1 file; use the stand-in <max noise>")
    ap.add_argument("--stamp", default="20261119")
    ap.add_argument("--out", default=str(HERE))
    a = ap.parse_args()
    t_start = time.time()
    out = Path(a.out)
    mmax, src = get_max_noise(a.s1_wait, a.standin)
    print("[s3] <max noise>:", {k: v for k, v in mmax.items()}, "|", src, flush=True)
    data, setup, E_all, tab, res = {}, {}, {}, [], {}
    frac, valid = {}, {}
    for rt in RTS:
        d, S = load_rt(rt)
        E = estimators(d, S, mmax[rt][0])
        for k, v in E.items():
            if not k.startswith("_"):
                assert np.isfinite(v[d["clean"]]).all(), (rt, k, "non-finite E on clean rows")
        data[rt], setup[rt], E_all[rt] = d, S, E
        analyse(rt, d, E, tab, res)
        x = d["integral"]
        hi = d["clean"] & (x >= HI[0]) & (x < HI[1])
        w = np.abs(E["_ist"] - d["rawarg"].astype(int)) <= 1
        p = w[hi].mean()
        frac[rt] = (float(p), float(np.sqrt(p * (1 - p) / hi.sum())))
        for b in range(EDGES.size - 1):
            m = d["clean"] & (x >= EDGES[b]) & (x < EDGES[b + 1])
            if m.sum() >= MIN_N:
                pb = w[m].mean()
                tab.append(("istar_match", rt, "i", EDGES[b], EDGES[b + 1], dict(n=int(m.sum()), med=float(pb), err=float(np.sqrt(pb * (1 - pb) / m.sum())), q16=np.nan, q84=np.nan, rhw=np.nan, rhw_err=np.nan),
                            np.nan, np.nan, "median column = fraction of clean rows with |i* - rawarg| <= 1"))
        m120 = d["clean"] & (x >= 120)
        valid[rt] = (lambda o: (o["med"], o["err"]))(wsumm((E["0"] / x)[m120], d["w"][m120], d["stratum"][m120]))
        print(f"[s3] {rt}: n {x.size}, clean {d['clean'].sum()}, raw/integral >120: {valid[rt][0]:.4f}+-{valid[rt][1]:.4f}, 200-3000: {res[rt]['0']['ref']['med']:.4f}, i* within +-1 of rawarg: {100 * p:.2f} %",
              flush=True)
    write_tsv(out / f"linearity_S3_{a.stamp}.tsv", tab)
    rank = make_ranking(res)
    pages = text_pages(res, mmax, src, valid, frac, rank)
    rng = np.random.default_rng(SEED)
    with PdfPages(out / f"linearity_S3_{a.stamp}.pdf") as pdf:
        for i, ln in enumerate(pages):
            draw_text(pdf, f"S3 raw estimators vs fitted integral: results (page {i + 1})", ln)
        for est in EST_ALL:
            density_page(pdf, est, data, E_all, res)
        ratio_page(pdf, res)
        resolution_page(pdf, res)
        shift_page(pdf, res)
        for rt in RTS:
            example_pages(pdf, rt, data[rt], setup[rt], E_all[rt], rng)
    print(f"[s3] wrote {out / f'linearity_S3_{a.stamp}.pdf'} and .tsv, {time.time() - t_start:.0f} s", flush=True)


if __name__ == "__main__":
    main()
