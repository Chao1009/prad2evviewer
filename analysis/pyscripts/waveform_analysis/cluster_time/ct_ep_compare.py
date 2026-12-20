#!/usr/bin/env python3
"""ct_ep_compare.py -- all-events (2026-12-19) versus e-p seed-time resolution, per run type, with the e-p selection efficiency.

Reads the two ct_seed_resolution TSVs (run: python3 ct_seed_resolution.py and ... --sample ep first) and the per-run caches
output/cluster_time/res_<run>.npz / res_ep_<run>.npz.  Efficiency of a run type = N(e-p residual sample) / N(all-events residual sample), both after
the h_k == 1 cut and the 200-cluster module-run floor; the cut flow of select_ep (pool clusters matched to the timing table) is summed over the runs.
Writes ct_ep_compare_20261219.tsv and prints markdown tables (for results_ep_20261219.md).
"""
from __future__ import annotations

import csv
import os
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ct_common as K

OUTTSV = os.path.join(K.HERE, f"ct_ep_compare_{K.STAMP}.tsv")
FLOW = ["pool_clusters", "pool_unmatched", "input", "single", "pool_seed", "seed_e", "used_module", "window", "not_moller", "selected"]


def rd(sample):
    p = os.path.join(K.HERE, f"ct_seed_resolution_{'' if sample == 'all' else 'ep_'}{K.STAMP}.tsv")
    with open(p) as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def main():
    A, E = rd("all"), rd("ep")
    get = lambda rows, tab, rt, run="all": next((r for r in rows if r["table"] == tab and r["run_type"] == rt and str(r["run"]) == str(run)), None)   # noqa: E731
    out = []
    print("| run type | N all | N e-p | efficiency | core all | core e-p | robust all | robust e-p | FWHM/2.355 all | FWHM/2.355 e-p | tail>3core all | tail>3core e-p |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for rt in K.RT_ORDER:
        a, e = get(A, "run_type", rt), get(E, "run_type", rt)
        if a is None or e is None:
            continue
        eff = int(e["n"]) / int(a["n"])
        f = lambda r, c: ("%s +- %s" % (r[c], r["err_core_ps"])) if c == "sig_core_ps" else r[c]   # noqa: E731
        print(f"| {rt} | {int(a['n']):,} | {int(e['n']):,} | {100 * eff:.2f} % | {f(a, 'sig_core_ps')} | {f(e, 'sig_core_ps')} | {a['sig_rob_ps']} | {e['sig_rob_ps']} | "
              f"{a['sig_fwhm_ps']} | {e['sig_fwhm_ps']} | {a['tail3_pct']} % | {e['tail3_pct']} % |")
        out.append(dict(table="run_type", run_type=rt, run="all", n_all=a["n"], n_ep=e["n"], eff=f"{eff:.5f}", core_all=a["sig_core_ps"], core_ep=e["sig_core_ps"],
                        rob_all=a["sig_rob_ps"], rob_ep=e["sig_rob_ps"], fwhm_all=a["sig_fwhm_ps"], fwhm_ep=e["sig_fwhm_ps"],
                        tail_all=a["tail3_pct"], tail_ep=e["tail3_pct"], mod_all=a["n_modules"], mod_ep=e["n_modules"]))
    print("\nPer run (sigma_core, ps; N)\n")
    print("| run type | run | N all | N e-p | efficiency | core all | core e-p | modules all | modules e-p |")
    print("|---|---|---|---|---|---|---|---|---|")
    for rt in K.RT_ORDER:
        for r in A:
            if r["table"] == "run" and r["run_type"] == rt:
                e = get(E, "run", rt, r["run"])
                if e is None:
                    continue
                eff = int(e["n"]) / max(int(r["n"]), 1)
                print(f"| {rt} | {r['run']} | {int(r['n']):,} | {int(e['n']):,} | {100 * eff:.2f} % | {r['sig_core_ps']} | {e['sig_core_ps']} | {r['n_modules']} | {e['n_modules']} |")
                out.append(dict(table="run", run_type=rt, run=r["run"], n_all=r["n"], n_ep=e["n"], eff=f"{eff:.5f}", core_all=r["sig_core_ps"], core_ep=e["sig_core_ps"],
                                mod_all=r["n_modules"], mod_ep=e["n_modules"]))
    print("\nAmplitude fit sigma^2 = a^2/A^2 + b^2\n")
    print("| run type | a all (ps ADC) | a e-p | b all (ps) | b e-p | chi2/ndf all | chi2/ndf e-p |")
    print("|---|---|---|---|---|---|---|")
    for rt in K.RT_ORDER:
        a, e = get(A, "ampfit", rt), get(E, "ampfit", rt)
        if a is None or e is None:
            continue
        print(f"| {rt} | {a['a_ps_adc']} | {e['a_ps_adc']} | {a['b_ps']} | {e['b_ps']} | {a['chi2']}/{a['ndf']} | {e['chi2']}/{e['ndf']} |")
        out.append(dict(table="ampfit", run_type=rt, run="all", a_all=a["a_ps_adc"], a_ep=e["a_ps_adc"], b_all=a["b_ps"], b_ep=e["b_ps"],
                        chi2_all=a["chi2"], ndf_all=a["ndf"], chi2_ep=e["chi2"], ndf_ep=e["ndf"]))
    print("\nselect_ep cut flow (pool clusters of the report matched to the timing table; cumulative, summed over the runs)\n")
    print("| run type | " + " | ".join(FLOW) + " |")
    print("|---|" + "---|" * len(FLOW))
    for rt in K.RT_ORDER[:3] + K.RT_ORDER[3:4] + K.RT_ORDER[5:]:
        runs = [r for r in K.RUNS if K.RUN_TYPE[r] == rt]
        fl = {q: 0 for q in FLOW}
        for r in runs:
            p = os.path.join(K.OUT, f"res_ep_{r}.npz")
            if not os.path.exists(p):
                continue
            z = np.load(p)
            for q in FLOW:
                if f"flow_{q}" in z.files:
                    fl[q] += int(z[f"flow_{q}"])
        print(f"| {rt} | " + " | ".join(f"{fl[q]:,}" for q in FLOW) + " |")
        out.append(dict(table="flow", run_type=rt, run="all", **{f"flow_{q}": fl[q] for q in FLOW}))
    print("\nAll-events residuals restricted to the seed modules that have e-p clusters in the same run (geometry check; sigma_core, ps)\n")
    print("| run type | N | modules | core all-events, e-p modules | core e-p |")
    print("|---|---|---|---|---|")
    for rt in K.RT_ORDER:
        st = rt.endswith("per state")
        runs = [r for r in K.RUNS if K.RUN_TYPE[r] == rt.replace(", per state", "") and os.path.exists(os.path.join(K.OUT, f"res_ep_{r}.npz"))]
        xs, nm, xe = [], set(), []
        for r in runs:
            za, ze = np.load(os.path.join(K.OUT, f"res_{r}.npz")), np.load(os.path.join(K.OUT, f"res_ep_{r}.npz"))
            if not ze["seed"].size:
                continue
            m = np.isin(za["seed"], np.unique(ze["seed"]))
            xa, xb = (za["r_state"], ze["r_state"]) if st else (za["r"], ze["r"])
            xs.append(xa[m][np.isfinite(xa[m])])
            xe.append(xb[np.isfinite(xb)])
            nm |= {int(q) for q in np.unique(ze["seed"])}
        if not xs:
            continue
        sa, se = K.summarize(np.concatenate(xs)), K.summarize(np.concatenate(xe))
        print(f"| {rt} | {sa['n']:,} | {len(nm)} | {1e3 * sa['sig_core']:.1f} | {1e3 * se['sig_core']:.1f} |")
        out.append(dict(table="geometry_check", run_type=rt, run="all", n_all=sa["n"], mod_ep=len(nm), core_all="%.2f" % (1e3 * sa["sig_core"]), core_ep="%.2f" % (1e3 * se["sig_core"])))
    cols = sorted({c for r in out for c in r}, key=lambda c: (c not in ("table", "run_type", "run"), c))
    with open(OUTTSV, "w") as fh:
        fh.write("# all-events versus e-p seed-time resolution (ps); efficiency = N e-p / N all, residual samples after h_k == 1 and the module-run floor\n")
        fh.write("\t".join(cols) + "\n")
        for r in out:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print("\nwrote", OUTTSV, file=sys.stderr)


if __name__ == "__main__":
    main()
