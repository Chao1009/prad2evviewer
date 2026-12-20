#!/usr/bin/env python3
"""ct_seed_module_dtrf.py -- t_cluster - t_RF distribution of every PbWO4 seed module, per run type.

t_cluster = seed t0 + t50 (TCAL applied), t_RF = nearest RF-A edge, phi = fold(., P_meas).  Per panel: thick = residual after the
per-run recentre on the module's circular mean (runs of a type pooled); thin = raw pooled phi about its circular mean (a run-to-run
frame step shows as extra peaks).  Pages of 6 x 5 modules, W598 W496 W661 first, then by name; modules with N < 100 are listed only.
Per-cluster cache (module, run, phi, h_a, E_seed, r): output/cluster_time/res_<run>.npz (ct_seed_resolution.load_run).
Outputs  ct_seed_module_dtrf_20261219.pdf / .tsv;  --sample ep: e-p sample (res_ep_<run>.npz), ct_seed_module_dtrf_ep_20261219.pdf / .tsv
"""
from __future__ import annotations

import argparse
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ct_common as K
import ct_seed_resolution as R

PDF = os.path.join(K.HERE, f"ct_seed_module_dtrf_{K.STAMP}.pdf")
TSV = os.path.join(K.HERE, f"ct_seed_module_dtrf_{K.STAMP}.tsv")
FIRST = ["W598", "W496", "W661"]
N_MIN = 100
COLS = ["table", "run_type", "module", "run", "n", "n_runs", "mu_raw_ps", "sig_core_ps", "sig_rob_ps", "tail3_pct"]
RTS = [t for t in K.RT_ORDER if not t.endswith("per state")]


def stats(r, phi):
    s = K.summarize(r)
    mu = K.C.circ_mean(phi, K.P_MEAS)
    return s, mu


def main():
    global PDF, TSV
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", choices=("all", "ep"), default="all")
    sample = ap.parse_args().sample
    tag = "" if sample == "all" else "ep_"
    PDF = os.path.join(K.HERE, f"ct_seed_module_dtrf_{tag}{K.STAMP}.pdf")
    TSV = os.path.join(K.HERE, f"ct_seed_module_dtrf_{tag}{K.STAMP}.tsv")
    K.warn_flagged(K.RUNS)
    data = {run: R.load_run(run, sample) for run in K.RUNS}
    names = [str(n) for n in data[K.RUNS[0]]["mod_name"]]
    assert all([str(n) for n in data[r]["mod_name"]] == names for r in K.RUNS)
    rows, per = [], {}
    ps = lambda v: "%.2f" % (1e3 * v) if np.isfinite(v) else ""               # noqa: E731
    for rt in RTS:
        runs = [r for r in K.RUNS if K.RUN_TYPE[r] == rt]
        for mi, nm in enumerate(names):
            parts = []
            for r in runs:
                m = data[r]["seed"] == mi
                if m.sum():
                    parts.append((r, data[r]["r"][m], data[r]["phi"][m]))
                    if m.sum() >= N_MIN:
                        s, mu = stats(data[r]["r"][m], data[r]["phi"][m])
                        rows.append(dict(table="module_run", run_type=rt, module=nm, run=r, n=s["n"], n_runs=1, mu_raw_ps=ps(mu),
                                         sig_core_ps=ps(s["sig_core"]), sig_rob_ps=ps(s["sig_rob"]),
                                         tail3_pct="%.3f" % (100 * s["tail3"]) if np.isfinite(s["tail3"]) else ""))
            if not parts:
                continue
            r_all = np.concatenate([p[1] for p in parts])
            phi_all = np.concatenate([p[2] for p in parts])
            n = r_all.size
            if n < N_MIN:
                per[(rt, nm)] = dict(n=n, skipped=True)
                rows.append(dict(table="module_type", run_type=rt, module=nm, run="all", n=n, n_runs=len(parts), mu_raw_ps="",
                                 sig_core_ps="", sig_rob_ps="", tail3_pct=""))
                continue
            s, mu = stats(r_all, phi_all)
            per[(rt, nm)] = dict(n=n, s=s, mu=mu, r=r_all, phi=phi_all, nr=len(parts), skipped=False)
            rows.append(dict(table="module_type", run_type=rt, module=nm, run="all", n=n, n_runs=len(parts), mu_raw_ps=ps(mu),
                             sig_core_ps=ps(s["sig_core"]), sig_rob_ps=ps(s["sig_rob"]),
                             tail3_pct="%.3f" % (100 * s["tail3"]) if np.isfinite(s["tail3"]) else ""))
    with open(TSV, "w") as fh:
        fh.write("# per seed module, t_seed(t0+t50, TCAL) - t_RF,nearest A folded with P_meas; mu_raw = circular mean of the pooled raw phi (ps, frame phase)\n")
        fh.write("# module_type rows: runs of the type pooled after per-run recentre (n_runs contributing); module_run rows: one run, N >= %d\n" % N_MIN)
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in COLS) + "\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    nr, nc = 6, 5
    bins = np.arange(-1.2, 1.2001, 0.03)
    skipped = []
    with PdfPages(PDF) as pdf:
        for rt in RTS:
            mods = [nm for nm in names if (rt, nm) in per]
            order = [m for m in FIRST if m in mods] + sorted(m for m in mods if m not in FIRST)
            ok = [m for m in order if not per[(rt, m)]["skipped"]]
            skipped.append((rt, [(m, per[(rt, m)]["n"]) for m in order if per[(rt, m)]["skipped"]]))
            for pg in range(0, len(ok), nr * nc):
                fig, axs = plt.subplots(nr, nc, figsize=(11, 11.5))
                for ax in axs.ravel():
                    ax.axis("off")
                for ax, nm in zip(axs.ravel(), ok[pg:pg + nr * nc]):
                    d = per[(rt, nm)]
                    ax.axis("on")
                    raw = K.C.fold(d["phi"] - d["mu"], K.P_MEAS)
                    ax.hist(d["r"], bins, histtype="stepfilled", color="#4c78a8", alpha=0.6)
                    ax.hist(raw, bins, histtype="step", color="k", lw=0.5)
                    ax.set_title(f"{nm}  N={d['n']}  runs={d['nr']}\ncore {1e3*d['s']['sig_core']:.0f}  rob {1e3*d['s']['sig_rob']:.0f} ps", fontsize=6.5,
                                 color="#b30000" if nm in FIRST else "k")
                    ax.tick_params(labelsize=5)
                fig.suptitle(f"{rt}{' (e-p)' if sample == 'ep' else ''}: seed t0+t50 - t_RF (ns); filled = per-run recentred, line = raw pooled about its circular mean; page {pg // (nr * nc) + 1}", fontsize=8)
                fig.tight_layout(rect=(0, 0, 1, 0.97))
                pdf.savefig(fig)
                plt.close(fig)
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.axis("off")
        txt = f"Modules with N < {N_MIN} (not drawn), per run type:\n\n" + "\n".join(
            f"{rt}: " + (", ".join(f"{m}({n})" for m, n in lst) if lst else "none") for rt, lst in skipped)
        import textwrap
        ax.text(0, 1, "\n".join(textwrap.fill(l, 110) for l in txt.split("\n")), va="top", fontsize=7, family="monospace")
        pdf.savefig(fig)
        plt.close(fig)
    print("wrote", PDF, TSV)
    for rt, lst in skipped:
        print(rt, "modules drawn", sum(1 for (t, _), d in per.items() if t == rt and not d["skipped"]), "skipped", len(lst))


if __name__ == "__main__":
    main()
