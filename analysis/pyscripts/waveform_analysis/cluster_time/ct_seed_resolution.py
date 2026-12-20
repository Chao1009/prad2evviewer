#!/usr/bin/env python3
"""ct_seed_resolution.py -- seed-time resolution against the RF, per run type (cluster_time study).

Seed time = t0 + t50 of the seed module's matched-filter fit (t50: 50 % leading-edge point of the module template,
mf_pulse.py), TCAL offsets applied.  phi = fold(t_seed - nearest RF-A edge, P_meas); residual r = phi - circular mean
of the seed module in the run.  Elastic single-cluster sample of timing_states S1 plus h_k == 1 of the seed.
Outputs: sigma_core (iterative +-2 sigma truncated Gaussian), robust sigma, FWHM/2.355, 3 sigma_core tail, per run
type and per run; sigma_core vs seed amplitude (fit sigma^2 = a^2/A^2 + b^2) and vs seed energy.
USAGE  python3 ct_seed_resolution.py [--runs R ...] [--sample ep] ;  (ep: select_ep sample, outputs ct_seed_resolution_ep_<stamp>, caches res_ep_<run>.npz; results_ep_20261219.md)
        needs `source ../../setup_env.sh` only when a table or RF dump is missing
Outputs  ct_seed_resolution_20261219.pdf / .tsv here; caches output/cluster_time/ (gitignored).
"""
from __future__ import annotations

import argparse
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ct_common as K

TSV = os.path.join(K.HERE, f"ct_seed_resolution_{K.STAMP}.tsv")       # main() points these at ct_seed_resolution_ep_<stamp> for --sample ep
PDF = os.path.join(K.HERE, f"ct_seed_resolution_{K.STAMP}.pdf")
SAMPLE_TXT = {"all": "elastic single-cluster sample, E_cl >= 200 MeV, h_k == 1.",
              "ep": "e-p sample (select_ep: single cluster, pool seed, used module, elastic window, no Moller tag), h_k == 1."}
SAMPLE = "all"
COLS = ["table", "run_type", "run", "bin", "lo", "hi", "n", "n_modules", "mu_ps", "sig_core_ps", "err_core_ps", "sig_rob_ps",
        "sig_fwhm_ps", "tail3_pct", "std_ps", "a_ps_adc", "b_ps", "chi2", "ndf", "note"]


def load_run(run, sample="all"):
    """Residual arrays of a run, cached in output/cluster_time/res_<run>.npz (sample all) or res_ep_<run>.npz (e-p sample, with the
    corrected cluster energy e_corr, the centroid x, y and the cut flow flow_<cut>)."""
    p = os.path.join(K.OUT, f"res_{run}.npz" if sample == "all" else f"res_ep_{run}.npz")
    if os.path.exists(p):
        z = np.load(p)
        return {q: z[q] for q in z.files}
    tab = K.table(run, ep=sample == "ep")
    if sample == "ep":
        sel, ex, flow = K.ep_mask(run, tab)
        d = K.residuals(tab, sel=sel, extra=ex)
        d |= {f"flow_{q}": v for q, v in flow.items()}
    else:
        d = K.residuals(tab)
    if run == K.OLD_RUN:
        d["r_state"], d["state"], cut = K.state_split(d["r"], d["seed"])
        d["state_cut"] = cut
    os.makedirs(K.OUT, exist_ok=True)
    np.savez_compressed(p, **{q: np.asarray(v) for q, v in d.items()})
    return d


def row(table, rt, run, binlab, lo, hi, x, nmod, **kw):
    s = K.summarize(x)
    ps = lambda v: "%.2f" % (1e3 * v) if np.isfinite(v) else ""          # noqa: E731
    r = dict(table=table, run_type=rt, run=run, bin=binlab, lo=lo, hi=hi, n=s["n"], n_modules=nmod, mu_ps=ps(s["mu"]),
             sig_core_ps=ps(s["sig_core"]), err_core_ps=ps(s["err_core"]), sig_rob_ps=ps(s["sig_rob"]), sig_fwhm_ps=ps(s["sig_fwhm"]),
             tail3_pct="%.3f" % (100 * s["tail3"]) if np.isfinite(s["tail3"]) else "", std_ps=ps(s["std"]),
             a_ps_adc="", b_ps="", chi2="", ndf="", note="")
    r |= kw
    return r, s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", type=int, nargs="*", default=K.RUNS)
    ap.add_argument("--sample", choices=("all", "ep"), default="all", help="all: elastic single-cluster sample (2026-12-19); ep: select_ep sample")
    args = ap.parse_args()
    global TSV, PDF, SAMPLE
    SAMPLE = args.sample
    tag = "" if SAMPLE == "all" else "ep_"
    TSV = os.path.join(K.HERE, f"ct_seed_resolution_{tag}{K.STAMP}.tsv")
    PDF = os.path.join(K.HERE, f"ct_seed_resolution_{tag}{K.STAMP}.pdf")
    K.warn_flagged(args.runs)
    data = {run: load_run(run, SAMPLE) for run in args.runs}
    data0 = {run: dict(d) for run, d in data.items()}
    rows, pooled, perrun, ampdat, endat, notes = [], {}, {}, {}, {}, []
    for rt in K.RT_ORDER:
        st = rt.endswith("per state")
        data = {run: dict(d) for run, d in data0.items()}
        runs = [r for r in args.runs if K.RUN_TYPE[r] == rt.replace(", per state", "")]
        if not runs:
            continue
        for r in runs:                                                      # pseudo type: state-recentred residuals, finite cells only
            if st:
                f = np.isfinite(data[r]["r_state"])
                data[r] = {q: (v[f] if np.ndim(v) and len(v) == f.size else v) for q, v in data[r].items()}
                data[r]["r"] = data[r]["r_state"]
        cat = lambda q: np.concatenate([data[r][q] for r in runs])        # noqa: E731
        # modules of different runs are distinct (module, run) cells; count distinct modules
        nmod = len(set(int(m) for r in runs for m in np.unique(data[r]["seed"])))
        x = cat("r")
        rw, s = row("run_type", rt, "all", "", "", "", x, nmod)
        rows.append(rw)
        pooled[rt] = (x, s)
        perrun[rt] = []
        for r in runs:
            rw2, s2 = row("run", rt, r, "", "", "", data[r]["r"], data[r]["n_mod_used"], note=f"N sel {data[r]['n_selected']}, k1 {data[r]['n_k1']}")
            rows.append(rw2)
            perrun[rt].append((r, s2))
        for var, lab, store in (("a", "amp", ampdat), ("e", "energy", endat)):
            v = cat(var)
            ed = K.log_bins(v)
            cs, ss, es, ns = [], [], [], []
            for i in range(len(ed) - 1):
                m = (v >= ed[i]) & (v < ed[i + 1])
                rw3, s3 = row(lab, rt, "all", i, "%.2f" % ed[i], "%.2f" % ed[i + 1], x[m], "")
                rows.append(rw3)
                cs.append(float(np.median(v[m])))
                ss.append(s3["sig_core"])
                es.append(s3["err_core"])
                ns.append(s3["n"])
            fit = K.fit_amp(cs, ss, es) if lab == "amp" else None
            if lab == "amp":
                rows.append(dict(table="ampfit", run_type=rt, run="all", bin="", lo="", hi="", n=int(sum(ns)), n_modules="", mu_ps="",
                                 sig_core_ps="", err_core_ps="", sig_rob_ps="", sig_fwhm_ps="", tail3_pct="", std_ps="",
                                 a_ps_adc="%.1f +- %.1f" % (1e3 * fit["a"], 1e3 * fit["ea"]), b_ps="%.2f +- %.2f" % (1e3 * fit["b"], 1e3 * fit["eb"]),
                                 chi2="%.2f" % fit["chi2"], ndf=fit["ndf"], note="sigma^2 = a^2/A^2 + b^2, A = seed h_a (ADC)"))
            (ampdat if lab == "amp" else endat)[rt] = (np.array(cs), np.array(ss), np.array(es), ed, fit)
    if K.OLD_RUN in data0 and "state" in data0[K.OLD_RUN]:
        d0 = data0[K.OLD_RUN]
        for stl in (0, 1):
            m = d0["state"] == stl
            rw4, _ = row("state", "3.49 GeV H2 old", K.OLD_RUN, stl, "", "", d0["r_state"][m & np.isfinite(d0["r_state"])], "",
                         note="state %d (cut %.2f ns): fraction %.3f, mean r %.1f ps" % (stl, d0["state_cut"], m.mean(), 1e3 * d0["r"][m].mean()))
            rows.append(rw4)
    with open(TSV, "w") as fh:
        fh.write("# cluster_time seed-time resolution%s; times in ps; phi = fold(t_seed(TCAL) - t_RF,nearest A, P_meas), recentred per module-run\n" % ("" if SAMPLE == "all" else " (e-p sample, select_ep)"))
        fh.write("# TDC LSB 23.4 ps -> uniform-quantisation rms %.1f ps (jitter floor, quoted, not subtracted)\n" % (1e3 * K.JITTER_FLOOR))
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in COLS) + "\n")
    plots(pooled, perrun, ampdat, endat, rows)
    print("wrote", TSV, PDF)
    for rt, (x, s) in pooled.items():
        print(f"{rt:18s} N={s['n']:8d} core={1e3*s['sig_core']:.1f}+-{1e3*s['err_core']:.1f} rob={1e3*s['sig_rob']:.1f} fwhm={1e3*s['sig_fwhm']:.1f} tail3={100*s['tail3']:.2f}%")
    for rt, (cs, ss, es, ed, fit) in ampdat.items():
        print(rt, "a=%.1f ps ADC b=%.1f ps chi2/ndf=%.1f/%d" % (1e3 * fit["a"], 1e3 * fit["b"], fit["chi2"], fit["ndf"]))


# ------------------------------------------------------------------------------------------------ plots
def plots(pooled, perrun, ampdat, endat, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from scipy.stats import norm
    rts = list(pooled)
    colors = dict(zip(K.RT_ORDER, ["#4c78a8", "#f58518", "#54a24b", "#b279a2", "#79506f", "#e45756"]))
    with PdfPages(PDF) as pdf:
        # (i) table
        fig, ax = plt.subplots(figsize=(11, 7.5))
        ax.axis("off")
        hdr = ["run type", "N clusters", "modules", "core (ps)", "robust (ps)", "FWHM/2.355 (ps)", "tail >3 core (%)", "std (ps)"]
        cells = []
        for rt in rts:
            r = next(q for q in rows if q["table"] == "run_type" and q["run_type"] == rt)
            cells.append([rt, f"{r['n']:,}", r["n_modules"], f"{r['sig_core_ps']} +- {r['err_core_ps']}", r["sig_rob_ps"], r["sig_fwhm_ps"], r["tail3_pct"], r["std_ps"]])
        t = ax.table(cellText=cells, colLabels=hdr, loc="upper center", cellLoc="center")
        t.auto_set_font_size(False)
        t.set_fontsize(9)
        t.scale(1, 1.8)
        ax.set_title("Seed-time (t0 + t50, TCAL) resolution vs RF, per run type" + (", e-p events" if SAMPLE == "ep" else ""), fontsize=12)
        ax.text(0.0, 0.25, "residual r = phi - circular mean of the seed module in its run; " + SAMPLE_TXT[SAMPLE] + "\n"
                           "RF/TDC jitter floor (23.4 ps LSB, uniform quantisation) = %.1f ps rms: lower bound, not subtracted." % (1e3 * K.JITTER_FLOOR),
                transform=ax.transAxes, fontsize=9, va="top")
        pdf.savefig(fig)
        plt.close(fig)
        # (ii) residual histograms
        for log in (False, True):
            fig, axs = plt.subplots(len(rts), 1, figsize=(8.5, 2.6 * len(rts)))
            for ax, rt in zip(np.atleast_1d(axs), rts):
                x, s = pooled[rt]
                rs = s["sig_rob"]
                half = K.P_MEAS / 2 if log else min(8 * rs, K.P_MEAS / 2)
                bw = rs / 6.0
                ed = np.arange(-half, half + bw, bw)
                h, e = np.histogram(x, ed)
                c = 0.5 * (e[1:] + e[:-1])
                ax.errorbar(c, h, np.sqrt(h), fmt=".", ms=3, color="k", lw=0.6)
                g = s["n"] * bw * norm.pdf(c, s["mu"], s["sig_core"])
                # normalise the overlay to the +-2 sigma core population
                nc = ((x >= s["mu"] - 2 * s["sig_core"]) & (x <= s["mu"] + 2 * s["sig_core"])).sum()
                g *= nc / (s["n"] * (norm.cdf(2) - norm.cdf(-2)))
                ax.plot(c, g, color=colors[rt], lw=1.5, label=f"core Gaussian, sigma = {1e3*s['sig_core']:.0f} ps")
                if log:
                    ax.set_yscale("log")
                    ax.set_ylim(0.5, h.max() * 3)
                ax.set_title(f"{rt}   N = {s['n']:,}   robust {1e3*s['sig_rob']:.0f} ps, tail > 3 core {100*s['tail3']:.2f} %", fontsize=9)
                ax.set_xlabel("residual (ns)")
                ax.legend(fontsize=8)
            fig.tight_layout()
            pdf.savefig(fig)
            plt.close(fig)
        # (iii) sigma vs amplitude and energy
        fig, axs = plt.subplots(len(rts), 2, figsize=(10, 2.7 * len(rts)))
        axs = np.atleast_2d(axs)
        for ax2, rt in zip(axs, rts):
            for ax, store, xl in ((ax2[0], ampdat, "seed amplitude h_a (ADC)"), (ax2[1], endat, "seed energy (MeV)")):
                cs, ss, es, ed, fit = store[rt]
                ax.errorbar(cs, 1e3 * ss, 1e3 * es, fmt="o", color=colors[rt], ms=4)
                if fit is not None:
                    xx = np.geomspace(cs.min() * 0.8, cs.max() * 1.2, 100)
                    ax.plot(xx, 1e3 * K.amp_model(xx, fit["a"], fit["b"]), "k-", lw=1,
                            label="a = %.0f ps ADC, b = %.0f ps\nchi2/ndf %.1f/%d" % (1e3 * fit["a"], 1e3 * fit["b"], fit["chi2"], fit["ndf"]))
                    ax.legend(fontsize=7)
                ax.axhline(1e3 * K.JITTER_FLOOR, color="gray", ls=":", lw=0.8)
                ax.set_xscale("log")
                ax.set_xlabel(xl, fontsize=8)
                ax.set_ylabel("sigma_core (ps)", fontsize=8)
                ax.set_title(rt, fontsize=8)
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)
        # (iv) per run
        fig, axs = plt.subplots(1, len(rts), figsize=(3.2 * len(rts), 4), sharey=True)
        for ax, rt in zip(np.atleast_1d(axs), rts):
            rr = perrun[rt]
            ax.bar(range(len(rr)), [1e3 * s["sig_core"] for _, s in rr], yerr=[1e3 * s["err_core"] for _, s in rr], color=colors[rt])
            ax.set_xticks(range(len(rr)))
            ax.set_xticklabels([str(r) for r, _ in rr], rotation=60, fontsize=8)
            ax.axhline(1e3 * K.JITTER_FLOOR, color="gray", ls=":", lw=0.8)
            ax.set_title(rt, fontsize=9)
        np.atleast_1d(axs)[0].set_ylabel("sigma_core (ps)")
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)


if __name__ == "__main__":
    main()
