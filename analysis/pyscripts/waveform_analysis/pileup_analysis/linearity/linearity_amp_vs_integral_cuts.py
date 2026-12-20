#!/usr/bin/env python3
"""linearity_amp_vs_integral_cuts.py -- raw peak and fitted amplitude vs fitted integral with the standing cuts (2026-11-20).

    python3 waveform_analysis/pileup_analysis/linearity/linearity_amp_vs_integral_cuts.py [--out DIR]

Selection modes of linearity_s4s7_common: 'none' (S1-S3), 'chi2' (chi2/dof > 4 & E < 100 MeV removed), 'exo' (exotic f1-f4 removed), 'both' (union).
Inputs: cache/data_<rt>.npz and cache/exo_<rt>.npz through linearity_s4s7_common.load_data (no raw data is read); cache/s3cut_pop_<rt>.npz for the exact chi2 population counts.
Run types lc.RTS (PbWO4 only); run 24937 is not in the caches (asserted).  raw = raw peak max(Y - ped_pipe); amp = fitted A_main; integral = A_main I_m.
Page per run type: rows 1-2 = raw vs integral and amp vs integral as population-weighted (row_weights) log-colour 2D densities, selection none (left) and both (right), axes and
style of the S3 density page (s3.XB, s3.YB); orange = weighted median per integral bin.  Row 3 = ratio profile: population-weighted median of raw / integral per EDGES bin, normalised to
the mode's own 200-3000 median (s3.wsumm, the S4-S7 figure of merit), for none / chi2 / exo / both overlaid; error bars = bin-median bootstrap error (as the S3 ratio page).
amp / integral equals 1 / I_m of the module by construction, so no amp-ratio profile is drawn.
Page title: removed fractions with 68 % Wilson intervals: chi2 = exact rawsum counts (base: all kept rows, as S3cut); exo and union = weighted sample (base: all cached rows, n_eff).
Output: linearity_amp_vs_integral_cuts_20261120.pdf in this folder (one page per run type).
"""
from __future__ import annotations

import sys
import argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
import linearity_s4s7_common as sc                      # noqa: E402  (imports linearity_common as lc)
import linearity_common as lc                           # noqa: E402
import linearity_s3_estimators as s3                    # noqa: E402  (XB, YB, HI, MIN_N, wsumm, wquant: S3 axes, style and statistics)
import numpy as np                                      # noqa: E402
import matplotlib                                       # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt                         # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages    # noqa: E402
from matplotlib.colors import LogNorm                   # noqa: E402

plt.rcdefaults()
RTS, RT_LABEL, EDGES, CACHE = lc.RTS, lc.RT_LABEL, lc.EDGES, lc.CACHE
MODES = sc.MODES
STAMP = "20261120"
MCOL = {"none": "k", "chi2": "tab:blue", "exo": "tab:green", "both": "tab:purple"}
R57 = (57.0, 82.0)
XLAB = "fitted integral A I_m (ADC x samples)"


def bin_mask(x, b):
    """Integral stratum b of EDGES (lower edge inclusive; the last stratum includes its upper edge), as in S3 / S4."""
    lo, hi = EDGES[b], EDGES[b + 1]
    return (x >= lo) & (x < hi) if b < EDGES.size - 2 else (x >= lo) & (x <= hi)


def exact_chi2(rt):
    """(pct, lo, hi, n): chi2 removal over the exact rawsum population of rt (base: all kept rows), 68 % Wilson (percent)."""
    z = np.load(CACHE / f"s3cut_pop_{rt}.npz")
    k, n = int(z["rej"].sum()), int(z["tot"].sum())
    p, lo, hi = sc.wilson(k, n)
    return 100 * p, 100 * lo, 100 * hi, n


def removal_title(rt, d):
    """Title line with the removed fractions: chi2 exact, exo and union from the weighted sample (Wilson 68 %, n_eff)."""
    pc, elo, ehi, n = exact_chi2(rt)
    txt = [f"chi2 {pc:.3f} (+{ehi:.3f} / -{elo:.3f}) %"]
    for name, m in (("exo", d["rej_exo"]), ("union", d["rej_chi2"] | d["rej_exo"])):
        p, lo, hi, nrow, ne = sc.wfrac(m, d["w"])
        txt.append(f"{name} {p:.3f} (+{hi:.3f} / -{lo:.3f}) %")
    return ("removed, 68 % Wilson: " + ", ".join(txt) + f"\n[chi2: exact rawsum counts, N = {n}; exo, union: weighted sample, {nrow} rows, n_eff {ne:.0f}]")


def profile(d, mode):
    """(per-stratum summaries, HI summary, 57-82 summary) of the population-weighted median of raw / integral over the rows kept by mode (s3.wsumm)."""
    keep, x, w, st = d["keep"][mode], d["integral"], d["w"], d["stratum"]
    r = d["raw"].astype(np.float64) / x
    bins = []
    for b in range(EDGES.size - 1):
        m = keep & bin_mask(x, b)
        bins.append(s3.wsumm(r[m], w[m], st[m]))
    out = {}
    for key, (lo, hi) in (("ref", s3.HI), ("r57", R57)):
        m = keep & (x >= lo) & (x < hi)
        out[key] = s3.wsumm(r[m], w[m], st[m])
    return bins, out["ref"], out["r57"]


def page(pdf, rt, d, prof):
    x, w = d["integral"], d["w"]
    xs = np.sqrt(EDGES[:-1] * EDGES[1:])
    fig = plt.figure(figsize=(14, 17), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 0.9])
    for row, (q, ylab) in enumerate(((d["raw"], "raw peak (ADC)"), (d["amain"], "fitted amplitude A_main (ADC)"))):
        for col, mode in enumerate(("none", "both")):
            ax = fig.add_subplot(gs[row, col])
            m = d["keep"][mode] & (q > 0)
            H, _, _ = np.histogram2d(x[m], q[m], bins=[s3.XB, s3.YB], weights=w[m])
            qm = ax.pcolormesh(s3.XB, s3.YB, np.where(H.T > 0, H.T, np.nan), norm=LogNorm(vmin=max(H[H > 0].min(), 1)), cmap="viridis", rasterized=True)
            med = np.full(EDGES.size - 1, np.nan)
            for b in range(EDGES.size - 1):
                mb = m & bin_mask(x, b)
                if mb.sum() >= s3.MIN_N:
                    med[b] = s3.wquant(q[mb], w[mb], [0.5])[0]
            ax.plot(xs, med, "o-", color="orange", ms=3, lw=1.2, label="weighted median per integral bin")
            ax.set_xscale("log"), ax.set_yscale("log")
            ax.set_xlim(40, 3e4), ax.set_ylim(3, 5e3)
            ax.set_xlabel(XLAB), ax.set_ylabel(ylab)
            ax.set_title(f"{sc.MODE_LABEL[mode]}: {int(m.sum())} rows (weighted density)", fontsize=10)
            ax.legend(fontsize=7, loc="lower right", facecolor="0.85", framealpha=0.9)
            cb = fig.colorbar(qm, ax=ax, pad=0.01)
            cb.set_label("population rows (weighted)", fontsize=8), cb.ax.tick_params(labelsize=8)
    ax = fig.add_subplot(gs[2, :])
    for i, mode in enumerate(MODES):
        bins, ref, _ = prof[mode]
        med = np.array([o["med"] for o in bins]) / ref["med"]
        err = np.array([o["err"] for o in bins]) / ref["med"]
        ax.errorbar(xs * (1 + 0.012 * i), med, err, color=MCOL[mode], marker="o", ms=3, lw=1.1, capsize=1.5, elinewidth=0.8,
                    label=f"{sc.MODE_LABEL[mode]} (ref {ref['med']:.4f})")
    ax.axhline(1, color="gray", lw=0.6)
    ax.axvspan(*s3.HI, color="tab:red", alpha=0.07, lw=0)
    ax.set_xscale("log"), ax.set_xlim(40, 3e4), ax.set_ylim(0.5, 1.9), ax.grid(alpha=0.25)
    ax.set_xlabel(XLAB), ax.set_ylabel("median r / own 200-3000 median")
    ax.set_title("ratio profile r = raw / integral: population-weighted median per integral bin (bins >= 20 rows), error bars = bootstrap of the bin median", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")
    fig.suptitle(f"{RT_LABEL[rt]} (PbWO4, run 24937 excluded): amplitude vs fitted integral, selection none (left) and both (right)\n" + removal_title(rt, d), fontsize=10)
    pdf.savefig(fig, dpi=120)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter, epilog="See the module docstring for method, inputs and outputs.")
    ap.add_argument("--out", default=str(HERE))
    a = ap.parse_args()
    path = Path(a.out) / f"linearity_amp_vs_integral_cuts_{STAMP}.pdf"
    with PdfPages(path) as pdf:
        for rt in RTS:
            d = sc.load_data(rt)
            assert not np.isin(d["run"], sorted(lc.EXCLUDE_RUNS)).any(), "excluded run in the cache"
            prof = {mode: profile(d, mode) for mode in MODES}
            print(f"[amp] {rt}: rows {d['integral'].size}; {removal_title(rt, d)}", flush=True)
            for mode in ("none", "both"):
                bins, ref, r57 = prof[mode]
                bend = r57["med"] / ref["med"] - 1.0
                print(f"[amp] {rt} {mode:5s}: raw/integral median 57-82 = {r57['med']:.4f} +- {r57['err']:.4f} (n {r57['n']}); 200-3000 ref {ref['med']:.4f} +- {ref['err']:.4f}; "
                      f"57-82 / ref - 1 = {100 * bend:+.2f} %", flush=True)
            page(pdf, rt, d, prof)
        print(f"[amp] wrote {path} with {pdf.get_pagecount()} pages", flush=True)


if __name__ == "__main__":
    main()
