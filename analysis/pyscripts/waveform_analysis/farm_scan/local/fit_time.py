#!/usr/bin/env python3
"""fit_time.py -- binned sigma_core per module and per run from the time_mod histograms (package F3, D6).

Inputs : the out tree through fs_common: time_mod.npz (hist_all / hist_ep [1152, 400] of the folded, recentred RF residual r in +-2 ns, 10 ps
         bins; summed over runs for the per-module table), time_run.tsv (in-job run_all / run_ep rows, ps).
Method : each histogram is expanded to points (the counts of a bin spread evenly over the bin) and passed to ct_common.gauss_core (the unbinned
         truncated-normal fit of cluster_time, not re-implemented), as red_time.py validated against the in-job value.
Outputs (<out-dir>/farm_scan_<rt>_<kind>_<date>.tsv, fs_io header):
  time_module  one row per module and sample (all | ep): n, mu_ps, sig_core_ps, err_core_ps, n_core, status (sparse: n < ct_common.SIG_FLOOR_N;
               no_ep: empty sample); watch = 1 for W335 W613 W307 W457 W398 (rows kept even when empty)
  time_run     one row per run and sample: binned sig_core_ps next to the in-job value (sig_core_injob_ps), diff_ps = binned - in-job, status
Usage: fit_time.py <out tree> [--tag T] [--out-dir D]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402

SAMPLES = ("all", "ep")


def expand(h, edges) -> np.ndarray:
    """Points of a histogram (counts spread evenly inside each bin), ns."""
    h = np.asarray(h, np.int64)
    idx = np.repeat(np.arange(h.size), h)
    if idx.size == 0:
        return np.zeros(0)
    first = np.cumsum(h) - h
    j = np.arange(idx.size) - first[idx]
    return edges[idx] + (j + 0.5) / h[idx] * (edges[idx + 1] - edges[idx])


def core(h, edges) -> dict:
    """gauss_core of one histogram: n, mu_ps, sig_core_ps, err_core_ps, n_core, status."""
    K = fc.analysis()[3]
    x = expand(h, edges)
    mu, s, e, nc = K.gauss_core(x) if x.size else (fc.NAN,) * 3 + (0,)
    st = "no_ep" if x.size == 0 else "sparse" if (x.size < K.SIG_FLOOR_N or not np.isfinite(s)) else "ok"
    return dict(n=int(x.size), mu_ps=1e3 * mu, sig_core_ps=1e3 * s, err_core_ps=1e3 * e, n_core=int(nc), status=st)


def module_rows(rt: fc.RT) -> list[dict]:
    mod = rt.merged("time")
    names = np.asarray(mod["modules"]).astype(str)
    watch = fc.watch_flags(names)
    rows = []
    for s in SAMPLES:
        res = [core(mod[f"hist_{s}"][j], mod["edges"]) for j in range(len(names))]
        for j, r in enumerate(res):
            rows.append({"rt": rt.rt, "sample": s, "module": names[j], "watch": int(watch[j]), **r})
    return rows


def run_rows(rt: fc.RT) -> list[dict]:
    inj = {(int(r["run"]), r["table"]): r for r in rt.rows("time_run") if r["table"] in ("run_all", "run_ep")}
    rows = []
    for run in rt.runs:
        m = rt.run_mod(run, "time")
        for s in SAMPLES:
            b = core(m[f"hist_{s}"].sum(0), m["edges"])
            j = inj.get((run, f"run_{s}"), {})
            v = fc.fl(j.get("sig_core_ps"))
            rows.append({"rt": rt.rt, "run": run, "sample": s, **b, "n_injob": fc.fl(j.get("n")), "sig_core_injob_ps": v,
                         "err_core_injob_ps": fc.fl(j.get("err_core_ps")), "diff_ps": b["sig_core_ps"] - v,
                         "status_injob": j.get("status", "")})
    return rows


def main():
    a = fc.cli_args(__doc__)
    try:
        rts = fc.load_all(a.out_tree)
    except fc.ProvenanceError as e:
        sys.exit(f"refused: {e}")
    for rt in rts:
        if not rt.runs:
            continue
        rr = run_rows(rt)
        print(fc.write_table(a.out_dir, rt, a.tag, "time_module", module_rows(rt)))
        print(fc.write_table(a.out_dir, rt, a.tag, "time_run", rr))
        for r in rr:
            print(f"  {rt.rt} run {r['run']} {r['sample']}: binned {r['sig_core_ps']:.2f} ps, in-job {r['sig_core_injob_ps']:.2f} ps, "
                  f"diff {r['diff_ps']:+.2f} ps ({r['status']})")


if __name__ == "__main__":
    main()
