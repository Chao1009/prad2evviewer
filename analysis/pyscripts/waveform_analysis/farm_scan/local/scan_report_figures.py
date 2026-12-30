#!/usr/bin/env python3
"""Cross-energy summary figures (PDF) for the farm-scan pass-1 report: reads the pass-1
local TSVs under farm_scan/out/ and the local reference tables, writes four PDFs plus
scan_report_figures_numbers.tsv (every plotted value with its source file, also printed)."""
import argparse
import logging
import math
import os
from collections import Counter

import numpy as np
import matplotlib
matplotlib.use("Agg")
logging.getLogger("fontTools").setLevel(logging.ERROR)  # font-embedding timestamp chatter
import matplotlib.pyplot as plt

WA = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(WA, "farm_scan", "out")
SETS = [  # rt, directory, product date, flagged runs, dropped runs (no kept channels)
    ("0p73GeV_H2", "local_pass1_20261219_0p73GeV_H2_23runs", "20261230", {24597, 24645}, set()),
    ("2p24GeV_H2", "local_pass1_20261219_2p24GeV_H2_56runs", "20261230", {25319, 25332, 25357},
     set()),
    ("3p49GeV_H2", "local_pass1_20261219_3p49GeV_H2_82runs", "20261230",
     {24689, 24730, 24838, 24856, 24918, 24920}, set()),
]
# stage-2 Table 21 rows (rt row of fit_energy --stage2-table), where they exist
STAGE2 = {"0p73GeV_H2": "farm_scan_0p73GeV_H2_table21_stage2_20261229.tsv"}
COLORS = {"0p73GeV_H2": "#2a78d6", "2p24GeV_H2": "#eb6834", "3p49GeV_H2": "#1baf7a"}
BOUNDARIES = {"0p73GeV_H2": [24581, 24603, 24633], "3p49GeV_H2": [24671, 24817, 24835]}
REF_T21 = os.path.join(WA, "energy_resolution", "improvement", "control_phase2_v3_final.tsv")
REF_TIME = os.path.join(WA, "cluster_time", "ct_seed_resolution_ep_20261219.tsv")
Q_RES = "central e-p sigma_E/E oos (%)"  # Crystal Ball, the Table 21 definition
Q_RESG = "central e-p sigma_E/E oos, Gaussian 2 sigma (%)"  # report definition (20261230)
Q_TEP = "time e-p sigma_core (ps)"
Q_TALL = "time all sigma_core (ps)"
Q_FANY = "exotic f_any rate (%)"
Q_CUT = "pile-up cut rate (%)"
Q_K2 = "pile-up k>=2 rate (%)"
NUMBERS = []  # (energy, quantity, value, error, source)

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e0",
                     "grid.linewidth": 0.6, "axes.axisbelow": True, "pdf.fonttype": 42})

def read_tsv(path):
    """Tab-separated file with '#' comment lines; returns list of dicts."""
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f if l.strip() and not l.startswith("#")]
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t"))) for l in lines[1:]]

def fnum(s):
    try: return float(s)
    except (TypeError, ValueError): return float("nan")

def record(e, q, v, err, src):
    NUMBERS.append((e, q, v, err, os.path.relpath(src, WA)))

def load(date_override=None):
    data = []
    for rt, d, date, flagged, dropped in SETS:
        date = date_override or date
        base = os.path.join(OUT, d)
        p_fit = os.path.join(base, f"stability_fits_{date}.tsv")
        p_runs = os.path.join(base, f"stability_runs_{date}.tsv")
        p_rates = os.path.join(base, f"farm_scan_{rt}_rates_run_{date}.tsv")
        p_t21 = os.path.join(base, f"farm_scan_{rt}_table21_{date}.tsv")
        ep = [fnum(r["eprime"]) for r in read_tsv(p_t21) if r["kind"] == "run"]
        ep_mev = Counter(round(x, 1) for x in ep if math.isfinite(x)).most_common(1)[0][0]
        fits = {r["quantity"]: r for r in read_tsv(p_fit) if r["fit_set"].startswith("excl_")}
        runs = [r for r in read_tsv(p_runs) if int(r["run"]) not in dropped]
        rates = [r for r in read_tsv(p_rates)
                 if r["kind"] == "run" and int(r["run"]) not in dropped | flagged]
        p_s2 = os.path.join(base, STAGE2[rt]) if rt in STAGE2 else None
        data.append(dict(rt=rt, E=ep_mev / 1000.0, flagged=flagged, fits=fits, runs=runs,
                         rates=rates, p_fit=p_fit, p_runs=p_runs, p_rates=p_rates, p_t21=p_t21,
                         p_s2=p_s2))
        record(ep_mev / 1000.0, "E' majority (GeV)", ep_mev / 1000.0, "", p_t21)
    return data

def stage2_point(D):
    """Stage-2 Table 21 rt row (mean +- SE over the split rows of all chunks), or None."""
    if not D["p_s2"] or not os.path.exists(D["p_s2"]):
        return None
    rows = [r for r in read_tsv(D["p_s2"]) if r["kind"] == "rt"]
    if not rows:
        return None
    v, e = fnum(rows[0]["res_cb_oos"]), fnum(rows[0]["res_cb_oos_se"])
    record(D["E"], "stage-2 Table 21 res_cb_oos (%) [rt row, mean over splits]", v, e, D["p_s2"])
    return v, e

def fit_point(D, q):
    r = D["fits"][q]
    v, e = fnum(r["mean"]), fnum(r["scaled_se"])
    record(D["E"], f"{q} [{r['fit_set']} constant fit]", v, e, D["p_fit"])
    return v, e

def run_mean(D, col):
    x = np.array([fnum(r[col]) for r in D["runs"] if int(r["run"]) not in D["flagged"]])
    x = x[np.isfinite(x)]
    m, se = x.mean(), x.std(ddof=1) / math.sqrt(len(x))
    record(D["E"], f"{col} run mean (n={len(x)})", m, se, D["p_runs"])
    return m, se

def merged(D, key):
    k = sum(fnum(r[f"{key}_n"]) for r in D["rates"])
    n = sum(fnum(r["n_kept"]) for r in D["rates"])
    p, z = k / n, 1.0
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    lo, hi = 100 * (c - h), 100 * (c + h)
    record(D["E"], f"{key} merged (%) [Wilson68 lo={lo:.6g} hi={hi:.6g}]", 100 * p,
           (hi - lo) / 2, D["p_rates"])
    return 100 * p, 100 * p - lo, hi - 100 * p

def ref_t21(E_by_rt):
    out = {}
    for r in read_tsv(REF_T21):
        if r["rt"] in E_by_rt and r["stage"] == "v3":
            out[r["rt"]] = (fnum(r["res_cb_oos"]), fnum(r["res_cb_oos_se"]))
            record(E_by_rt[r["rt"]], "local Table 21 v3 res_cb_oos (%)", *out[r["rt"]], REF_T21)
    return out

def ref_time(E_by_rt):
    if not os.path.exists(REF_TIME):
        print(f"# e-p time reference absent: {REF_TIME}; overlay skipped")
        return {}
    out = {}
    for r in read_tsv(REF_TIME):
        rt = r["run_type"].replace(".", "p").replace(" GeV ", "GeV_")
        if r["table"] == "run_type" and rt in E_by_rt:
            out[rt] = (fnum(r["sig_core_ps"]), fnum(r["err_core_ps"]))
            record(E_by_rt[rt], "local e-p seed time sig_core_ps", *out[rt], REF_TIME)
    return out

def save(fig, path, tight=False):
    if tight:
        fig.tight_layout()
    fig.savefig(path, bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)

def energy_axis(ax):
    ax.set_xlabel("E' (GeV)")
    ax.set_xlim(0.4, 4.0)

def fig_resolution(data, ref, path):
    """Left: the report's central resolution (iterated Gaussian +-2 sigma, res_g2_oos) with the
    two-parameter curve through the 2.24 and 3.49 GeV points. Right: the Crystal Ball value of
    the same splits (Table 21 definition) against the local Table 21 v3 and the stage-2 row."""
    fig, (axg, axc) = plt.subplots(1, 2, figsize=(11, 4))
    pts = {}
    for D in data:
        v, e = fit_point(D, Q_RESG)
        pts[D["rt"]] = (D["E"], v)
        axg.errorbar(D["E"], v, e, fmt="o", ms=6, color=COLORS[D["rt"]], capsize=2, zorder=3)
        vc, ec = fit_point(D, Q_RES)
        axc.errorbar(D["E"], vc, ec, fmt="o", ms=6, color=COLORS[D["rt"]], capsize=2, zorder=3)
        if D["rt"] in ref:
            axc.errorbar(D["E"] + 0.06, *ref[D["rt"]], fmt="D", ms=5, mfc="white",
                         color=COLORS[D["rt"]], capsize=2, zorder=3)
        s2pt = stage2_point(D)
        if s2pt:
            axc.errorbar(D["E"] - 0.06, *s2pt, fmt="s", ms=5, mfc="white", color=COLORS[D["rt"]],
                         capsize=2, zorder=3)
    (E2, s2), (E3, s3) = pts["2p24GeV_H2"], pts["3p49GeV_H2"]
    a2 = (s2 ** 2 - s3 ** 2) / (1 / E2 - 1 / E3)
    b2 = s2 ** 2 - a2 / E2
    a, b = math.sqrt(a2), math.sqrt(b2)
    E0 = data[0]["E"]
    pred = math.sqrt(a2 / E0 + b2)
    src = data[1]["p_fit"]
    record("", "curve a (% sqrt(GeV)) through 2.24/3.49 farm Gaussian points", a, "", src)
    record("", "curve b (%) through 2.24/3.49 farm Gaussian points", b, "", src)
    record(E0, "curve prediction sigma_E/E Gaussian (%) at 0.73 GeV E'", pred, "", src)
    E = np.linspace(0.5, 4.0, 200)
    axg.plot(E, np.sqrt(a2 / E + b2), "--", color="#6b6b66", lw=1.2, zorder=2)
    h = [axg.errorbar([], [], [], fmt="o", color="#444441"),
         plt.Line2D([], [], ls="--", color="#6b6b66")]
    axg.legend(h, ["farm pass 1, Gaussian $\\pm2\\sigma$, normal runs, constant fit",
                   rf"$\sigma^2=a^2/E'+b^2$ through 2.24, 3.49 GeV: a={a:.2f}% GeV$^{{1/2}}$, b={b:.2f}%"],
               frameon=False, loc="upper right")
    axg.set_title("report definition: iterated Gaussian $\\pm2\\sigma$", fontsize=9)
    h = [axc.errorbar([], [], [], fmt="o", color="#444441"),
         axc.errorbar([], [], [], fmt="D", mfc="white", color="#444441"),
         axc.errorbar([], [], [], fmt="s", mfc="white", color="#444441")]
    axc.legend(h, ["farm pass 1, Crystal Ball, normal runs, constant fit", "local Table 21 (v3)",
                   "stage-2 Table 21 (mean over splits)"], frameon=False, loc="upper right")
    axc.set_title("Table 21 definition: Crystal Ball (comparison)", fontsize=9)
    for ax in (axg, axc):
        energy_axis(ax)
        ax.set_ylim(1.2, 4.2)
        ax.set_ylabel(r"central e-p $\sigma_E/E$ (%)")
    save(fig, path, tight=True)

def fig_time(data, ref, path):
    fig, ax = plt.subplots(figsize=(6, 4))
    series = [(Q_TEP, "o", "e-p seed time, farm pass 1 (normal runs, constant fit)"),
              (Q_TALL, "s", "all-hits time, farm pass 1 (normal runs, constant fit)")]
    for q, m, _ in series:
        xy = [(D["E"], *fit_point(D, q)) for D in data]
        ax.plot([p[0] for p in xy], [p[1] for p in xy], "-", color="#b5b5ae", lw=0.8, zorder=1)
        for D, (x, v, e) in zip(data, xy):
            ax.errorbar(x, v, e, fmt=m, ms=6, color=COLORS[D["rt"]], capsize=2, zorder=3)
    for D in data:
        if D["rt"] in ref:
            ax.errorbar(D["E"] + 0.06, *ref[D["rt"]], fmt="D", ms=5, mfc="white",
                        color=COLORS[D["rt"]], capsize=2, zorder=3)
    h = [ax.errorbar([], [], [], fmt=m, color="#444441") for _, m, _ in series]
    labels = [s[2] for s in series]
    if ref:
        h.append(ax.errorbar([], [], [], fmt="D", mfc="white", color="#444441"))
        labels.append("local e-p seed time reference")
    ax.legend(h, labels, frameon=False, loc="upper right")
    energy_axis(ax)
    ax.set_ylabel(r"time $\sigma_{core}$ (ps)")
    save(fig, path)

def fig_rates(data, path):
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9, 3.8))
    panels = [(axl, "f_any", "f_any_pct", "o", "exotic f_any"),
              (axl, "cut", "cut_pct", "s", "PR-cut pile-up"),
              (axr, "k2", "k2_pct", "o", r"k$\geq$2 pulses")]
    for ax, key, col, m, lab in panels:
        means = []
        for D in data:
            v, e = run_mean(D, col)
            p, lo, hi = merged(D, key)
            means.append(v)
            ax.errorbar(D["E"], v, e, fmt=m, ms=6, color=COLORS[D["rt"]], capsize=2, zorder=3)
            ax.errorbar(D["E"] + 0.08, p, [[lo], [hi]], fmt=m, ms=3, mfc="white",
                        color=COLORS[D["rt"]], capsize=1, zorder=3)
        ax.plot([D["E"] for D in data], means, "-", color="#b5b5ae", lw=0.8, zorder=1)
    for ax, keys in ((axl, ("exotic f_any", "o", "PR-cut pile-up", "s")), (axr, (r"k$\geq$2 pulses", "o"))):
        h, labels = [], []
        for lab, m in zip(keys[::2], keys[1::2]):
            h += [ax.errorbar([], [], [], fmt=m, color="#444441"),
                  ax.errorbar([], [], [], fmt=m, ms=3, mfc="white", color="#444441")]
            labels += [f"{lab}: run mean $\\pm$ SE", f"{lab}: merged (Wilson 68%)"]
        ax.legend(h, labels, frameon=False, loc="best")
        energy_axis(ax)
    axl.set_yscale("log")
    axl.set_ylabel("rate (% of kept channels)")
    axr.set_ylabel(r"k$\geq$2 pulses (% of kept channels)")
    save(fig, path, tight=True)

def fig_runs(data, path):
    rows = [("res_g2_oos", "res_g2_oos_se", Q_RESG, r"$\sigma_E/E$ (%)"),
            ("t_ep", "t_ep_err", Q_TEP, "e-p time (ps)"),
            ("t_all", "t_all_err", Q_TALL, "all-hits time (ps)"),
            ("k2_pct", "k2_err", Q_K2, r"k$\geq$2 (%)")]
    widths = [max(len(D["runs"]), 40) for D in data]
    fig, axes = plt.subplots(4, 3, figsize=(10, 9), sharex="col",
                             gridspec_kw={"width_ratios": widths})
    for j, D in enumerate(data):
        rn = [int(r["run"]) for r in D["runs"]]
        idx = np.arange(len(rn))
        flag = np.array([r in D["flagged"] for r in rn])
        for i, (col, ecol, q, ylab) in enumerate(rows):
            ax = axes[i, j]
            y = np.array([fnum(r[col]) for r in D["runs"]])
            e = np.array([fnum(r[ecol]) for r in D["runs"]])
            for r, yy, ee in zip(rn, y, e):
                record(D["E"], f"run {r} {col}" + (" (flagged)" if r in D["flagged"] else ""),
                       yy, ee, D["p_runs"])
            c, ok = COLORS[D["rt"]], ~flag & np.isfinite(y)
            lo, hi = np.min(y[ok] - e[ok]), np.max(y[ok] + e[ok])
            lo, hi = lo - 0.15 * (hi - lo), hi + 0.15 * (hi - lo)
            inr = (y >= lo) & (y <= hi)
            ax.errorbar(idx[ok], y[ok], e[ok], fmt="o", ms=3, color=c, lw=0.8)
            ax.errorbar(idx[flag & inr], y[flag & inr], e[flag & inr], fmt="o", ms=4,
                        mfc="white", color=c, lw=0.8)
            for k in np.flatnonzero(flag & np.isfinite(y) & ~inr):  # flagged, off scale
                ax.plot(idx[k], hi if y[k] > hi else lo, "^" if y[k] > hi else "v", ms=5,
                        mfc="white", color=c, clip_on=False)
            ax.set_ylim(lo, hi)
            ax.axhline(fit_point(D, q)[0], color="#6b6b66", lw=0.8)
            for bnd in BOUNDARIES.get(D["rt"], []):
                k = int(np.searchsorted(rn, bnd))
                ax.axvline(k - 0.5, color="#8a8a84", ls=":", lw=0.9)
            if j == 0:
                ax.set_ylabel(ylab)
            if i == 0:
                ax.set_title(f"E' = {D['E']:.3f} GeV ({len(rn)} runs)", fontsize=9)
        step = math.ceil(len(rn) / (5 if len(rn) < 40 else 9))
        axes[-1, j].set_xticks(idx[::step])
        axes[-1, j].set_xticklabels([str(r) for r in rn[::step]], rotation=60, fontsize=7)
        axes[-1, j].set_xlim(-1, len(rn))
    fig.supxlabel("run (index order); hollow = flagged run, triangle = flagged run off scale, "
                  "dotted = period boundary, line = normal-run constant fit", fontsize=8)
    save(fig, path, tight=True)

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", default="farm_scan/results/waveform_analysis_full_scan/figures")
    ap.add_argument("--date", default=None,
                    help="product date for every energy (default: per-energy dates in SETS)")
    args = ap.parse_args()
    out = args.out_dir if os.path.isabs(args.out_dir) else os.path.join(WA, args.out_dir)
    os.makedirs(out, exist_ok=True)
    data = load(args.date)
    E_by_rt = {D["rt"]: D["E"] for D in data}
    t21, tref = ref_t21(E_by_rt), ref_time(E_by_rt)
    fig_resolution(data, t21, os.path.join(out, "fig_resolution_vs_energy.pdf"))
    fig_time(data, tref, os.path.join(out, "fig_time_vs_energy.pdf"))
    fig_rates(data, os.path.join(out, "fig_rates_vs_energy.pdf"))
    fig_runs(data, os.path.join(out, "fig_stability_runs.pdf"))
    fmt = lambda x: x if isinstance(x, str) else f"{x:.6g}"
    rows = dict.fromkeys("\t".join([fmt(e), q, fmt(v), fmt(err), src]) for e, q, v, err, src in NUMBERS)
    lines = ["energy_GeV\tquantity\tvalue\terror\tsource"] + list(rows)
    with open(os.path.join(out, "scan_report_figures_numbers.tsv"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))

if __name__ == "__main__":
    main()
