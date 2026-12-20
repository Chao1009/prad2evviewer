#!/usr/bin/env python3
"""linearity_s7_verdict.py -- S7 of the raw-peak vs fitted-integral linearity study (2026-11-19): verdict pages and the consolidated S4-S7 PDF / TSV.

    python3 linearity_s7_verdict.py          # needs the stage outputs linearity_S{3cut,4,5,6,7a}_20261119.{pdf,tsv} (stage scripts: linearity_s3cut_baseline.py, linearity_s4_*, s5_*, s6_*, s7a_*)

The script reads the stage TSVs: section 1 and the per-stage tables are read from them via g(); the section-2 summary line, section 4 and the VERDICT block are typed literals checked against the TSVs on 2026-11-21 and must be re-checked after any stage rerun.  It writes
  linearity_S4S7_20261119.pdf  = verdict pages (this script) + the stage PDFs in the order S3cut, S4, S5, S6, S7a
  linearity_S4S7_20261119.tsv  = the stage TSVs stacked, first column = stage (S3cut, S4, S5, S6, S7a); tables are those of the stage TSVs (columns differ by stage; the header of each stage is
                                 written as a '#stage<TAB>columns...' comment row before its rows)
Standing selection of all stages: chi2/dof > 4 & E < 100 MeV removed (E = integral x calibration factor of the run's runinfo file) and exotic f1-f4 removed (f5 stays).  PbWO4 only; run 24937 excluded.
Verdict: the low-integral rise of raw peak / fitted integral is a property of the raw peak as an amplitude estimator (selection on noise-raised peaks, noise maximum, pulse-shape scatter), not of the fitter.
"""
from __future__ import annotations
import sys
import textwrap
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from pypdf import PdfWriter

ST = "20261119"
STAGES = ["S3cut", "S4", "S5", "S6", "S7a"]
RTS = ["0p73GeV_H2", "2p24GeV_H2", "3p49GeV_H2", "2p24GeV_Ta_X17"]
LAB = {"0p73GeV_H2": "0.73 H2", "2p24GeV_H2": "2.24 H2", "3p49GeV_H2": "3.49 H2", "2p24GeV_Ta_X17": "2.24 Ta"}


def rows(stage):
    out = []
    for i, ln in enumerate(open(HERE / f"linearity_{stage}_{ST}.tsv")):
        f = ln.rstrip("\n").split("\t")
        if i:
            out.append(f)
    return out


def num(x):
    try:
        return float(x)
    except ValueError:
        return np.nan


def main():
    c = rows("S3cut")        # table run_type mode quantity lo hi n value err note
    s7 = rows("S7a")         # table run_type variant quantity lo hi n value err note
    s4 = rows("S4")          # table run_type population quantity lo hi n value err ...
    def g(rs, t, rt, m, q, lo=None, hi=None, base=None):
        for r in rs:
            if r[0] == t and r[1] == rt and r[2] == m and r[3] == q and (lo is None or num(r[4]) == lo) and (hi is None or num(r[5]) == hi) and (base is None or base in r[9]):
                return num(r[7]), num(r[8])
        return np.nan, np.nan
    L = []
    L.append("S7 VERDICT -- amplitude-vs-integral linearity (S4-S7, 2026-11-19)")
    L.append("")
    L.append("Standing selection: chi2/dof > 4 & E < 100 MeV removed (potential cross-talk; E = integral x calibration factor of the run's runinfo file = pileup_rates.module_gain x A_main) and exotic f1-f4 removed (f5 kept). PbWO4, run 24937 excluded. Errors: 68 % (bootstrap / Wilson, Kish n_eff for weighted fractions).")
    L.append("")
    L.append("1. Removed fraction of kept PbWO4 rows [%], 68 % Wilson   (chi2 cut: exact counts of the rawsum files; exo and union: weighted stratified sample)")
    L.append(f"{'run type':10s} {'chi2/dof>4 & E<100':>22s} {'exotic f1-f4':>18s} {'union':>18s}")
    for rt in RTS:
        a = g(c, "pop_frac", rt, "chi2", "removed_pct_exact", base="base kept")
        b = g(c, "pop_frac", rt, "exo", "removed_pct_sample", base="base kept")
        u = g(c, "pop_frac", rt, "both", "removed_pct_sample", base="base kept")
        L.append(f"{LAB[rt]:10s} {a[0]:12.3f} +- {a[1]:.3f} {b[0]:10.3f} +- {b[1]:.3f} {u[0]:10.3f} +- {u[1]:.3f}")
    L.append("")
    L.append("2. Bend of raw peak / integral over the 200-3000 level [%] (weighted median per range), before -> after both cuts (change with paired error)")
    L.append(f"{'run type':10s} {'range':>8s} {'none':>14s} {'both':>14s} {'change [pp]':>16s}")
    for rt in RTS:
        for lo, hi in ((40, 57), (57, 82), (82, 118)):
            n0 = g(c, "range", rt, "none", "dev_pct_est0", lo, hi)
            b0 = g(c, "range", rt, "both", "dev_pct_est0", lo, hi)
            d0 = g(c, "range_diff", rt, "both", "ddev_pct_est0", lo, hi)
            L.append(f"{LAB[rt]:10s} {lo:3d}-{hi:<4d} {n0[0]:8.2f}+-{n0[1]:.2f} {b0[0]:8.2f}+-{b0[1]:.2f} {d0[0]:9.2f}+-{d0[1]:.2f}")
    L.append("=> the cut changes the bend by < 1 pp except 3.49 GeV (-2.4 pp of 52 % at 40-57, -1.8 pp of 12 % at 57-82); the cut reduces the 57-82 bend by 0.01+-0.00 / 0.97+-0.09 / 1.84+-0.09 / 0.22+-0.03 pp (0.1 / 8.8+-0.8 / 15.3+-0.8 / 2.9+-0.4 % of it) for 0.73 / 2.24 / 3.49 / Ta; most of the bend is not made of cut rows.")
    L.append("")
    L.append("3. Fraction of the 40-82 excess explained by the toy (readout + production chain; S7a; both selections applied; pooled = inverse-variance mean, error scaled by sqrt(chi2/dof) of the run-type disagreement)")
    for v, nm in (("toy_none", "no shape scatter (S2 model)"), ("toy_str", "+ shape scatter, time-stretch variant"), ("toy_pk", "+ shape scatter, peak-only variant")):
        r = [x for x in s7 if x[0] == "excess" and x[1] == "pooled" and x[2] == v and x[3] == "fraction_pct" and num(x[4]) == 40 and num(x[5]) == 82]
        if r:
            L.append(f"   {nm:44s} {num(r[0][7]):6.1f} +- {num(r[0][8]):.1f} %")
    for v, nm in (("toy_none", "none"), ("toy_str", "stretch"), ("toy_pk", "peak-only")):
        pr_ = []
        for rt in RTS:
            r = [x for x in s7 if x[0] == "excess" and x[1] == rt and x[2] == v and x[3] == "fraction_pct" and num(x[4]) == 40 and num(x[5]) == 82]
            if r:
                pr_.append(f"{LAB[rt]} {num(r[0][7]):.0f}+-{num(r[0][8]):.0f}")
        L.append(f"   per run type, {nm}: " + "; ".join(pr_) + " %")
    L.append("   (S2 reported 63 +- 1 % (unscaled error; run types 56-84 %) with the S2 definition of the high-integral level; the S7a definition (median 200-3000) gives ~66 % for the same toy.)")
    L.append("   The run types disagree (pooled chi2/dof 24-38; some toys explain > 100 %), so the pooled error above is the scaled one. The shape-scatter amplitude is calibrated on integral >= 170 only; the 40-82 explanation is an EXTRAPOLATION of that power law (the sigma_shape estimator is clipped to 0 on the no-scatter toy below 250, so its absolute values carry a closure floor of ~0.7 % H2 / ~2.5 % Ta).")
    L.append("")
    L.append("4. Other stages (numbers in the stage pages / TSVs):")
    L.append("   S4  secondary pulses: the share of the 40-82 bend that A (all selected rows) has over the clean isolated sample C is 3.3+-0.5 / 6.1+-0.7 / 6.8+-0.6 / 0.3+-0.9 % (0.73 / 2.24 / 3.49 / Ta; ~10-19 % (H2) / < 4 % (Ta) at 82-250), an UPPER bound (C is waveform-selected and also trims noise-raised peaks). A - B (k = 1 vs all) is <= 0 but cannot see unfitted secondaries in k = 1 records. No lower bound is established: secondary pulses contribute at most ~7 % of the 40-82 bend.")
    L.append("   S5  pedestal (57-82 bend, shifts vs the 30-sample pedestal, paired error ~0.1 pp): first-3-sample mean P3 +0.15..+0.30 pp (+0.27 Ta); fit baseline +0.6..+0.9 pp (Ta +0.87+-0.08 = 12 % of its bend); module constant +0.16..+0.18 pp (Ta +0.94+-0.09 = 13 %). Emulated firmware NPED = 3 pedestal (Vnoise with PED = rint(module constant), P3c): -1.7 to -1.8 pp (16-24 sigma) = a 16-24 % LOWER bend, but P3c is a model artefact (negative samples clipped at 0 bias Vnoise upward) and not the TET reference: the DAQ's TET reference is a fixed per-channel PED, NPED = 3 only feeds Vnoise (pulse start / integration). Pedestal choice moves the bend by <= 13 % (excluding P3c); it does not remove it.")
    L.append("   S6  per module: bend vs sigma_ref positive but weak in data (57-82 slope 3.7 +- 2.2, 11.0 +- 3.1, 5.1 +- 2.6 % per ADC for 0.73 / 2.24 / 3.49; Ta -1.7 +- 1.9), toy slopes all positive; chi2/dof of the fits 3-6 (module effects beyond noise).")
    L.append("   S7a shape scatter: data sigma_shape (peak / integral, noise removed) 4.5-5.0 (+-0.05) % at integral 200-400, 2.2-2.6 (+-0.01) % at 800-3000: not amplitude independent (~ I^-1/2); a toy calibrated to it (integral >= 170) raises the explained excess from 73+-5 % to 90+-5 % (stretch) / 94+-6 % (peak-only) at 40-82 (extrapolated below 170).")
    L.append("")
    L.append("VERDICT")
    L.append("  - The bend of raw peak / fitted integral at integral < ~120 (E < ~15 MeV) is produced by the raw peak: selection of noise-raised peaks near the DAQ threshold and the A >= 10 keep, the noise maximum over the record, and pulse-shape scatter. The fit amplitude itself is nearly unbiased where it matters (S2: 0.0 +- 0.1 % overall; +0.65 to +2.0 % at true A 5-8 ADC (pooled +1.1 +- 0.1 %, Ta largest); the 6-8 % shift of the KEPT fitted amplitude at A 8-10 ADC is the A_main >= 10 selection, i.e. selection, not fit response).")
    L.append("  - Cross-talk-like rows (chi2/dof > 4, E < 100 MeV) and exotic f1-f4 are not the cause: removing them leaves the bend (change < 1 pp, up to 2.4 pp at 3.49 GeV).")
    L.append("  - Standing check proposal: the 3-sample mean at the fitted onset (S3 estimator ii), normalised to its own 200-3000 level, instead of the raw maximum; after both cuts its max |deviation| from the 200-3000 level over integral 64-3000 is 1.3-1.7 +- 0.1 % per run type (before the cuts: 1.3-2.8 +- 0.15 %, 3.49 GeV worst); above 3000 it rises by up to +2.5 % (2.24/3.49 H2, integral 7000-15000) and then drops by 2-4 % near the spectrum end (not investigated, as in S3).")
    L.append("  - Residual nonlinearity: the scatter toy leaves 10 +- 5 % (stretch) / 6 +- 6 % (peak-only) of the 40-82 excess unexplained, consistent with 0 to ~10 %; per run type the residual ranges from -14 % to +18 %. The 40-82 explanation extrapolates the shape-scatter law below its calibration range; no evidence that the remainder comes from the fitter.")
    fig = plt.figure(figsize=(11, 8.5))
    PdfPages(HERE / "_s7_verdict_tmp.pdf").close()
    with PdfPages(HERE / "_s7_verdict_tmp.pdf") as pdf:
        txt = []
        for ln in L:
            txt += textwrap.wrap(ln, 150, subsequent_indent="      ") or [""]
        per = 58
        for p in range(0, len(txt), per):
            fig = plt.figure(figsize=(11, 8.5))
            fig.text(0.03, 0.97, "\n".join(txt[p:p + per]), va="top", family="monospace", size=7.2)
            pdf.savefig(fig)
            plt.close(fig)
    w = PdfWriter()
    for f in [HERE / "_s7_verdict_tmp.pdf"] + [HERE / f"linearity_{s}_{ST}.pdf" for s in STAGES]:
        w.append(str(f))
    w.write(str(HERE / f"linearity_S4S7_{ST}.pdf"))
    (HERE / "_s7_verdict_tmp.pdf").unlink()
    with open(HERE / f"linearity_S4S7_{ST}.tsv", "w") as out:
        for s in STAGES:
            lines = open(HERE / f"linearity_{s}_{ST}.tsv").read().splitlines()
            out.write("#stage\t" + lines[0] + "\n")
            for ln in lines[1:]:
                out.write(f"{s}\t{ln}\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
