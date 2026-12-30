#!/usr/bin/env python3
"""fit_energy.py -- per-module Crystal Ball fits and the Table 21 rows (package F3, D6, D13).

Inputs : the out tree through fs_common (energy_mod.npz summed over the runs of each rt, energy_run.tsv rows, stage 2 when present).
Method : per PbWO4 module, BM.cb_single (energy_resolution_benchmark, not re-implemented) on the merged histogram of x = E - E'_M (bin and axis
         from the file, seed guess x = 0), in sample and out of sample; res_pct = 100 sigma / (E'_M + mu).  Modules with fewer than the
         benchmark's minimum counts give NaN rows (kept, never masked); the watch-list rows carry watch = 1.
Outputs (<out-dir>/farm_scan_<rt>_<kind>_<date>.tsv, fs_io header):
  (job energy_module sums leave out runs whose manifest calib flags say poscorr skipped / gains unity / failed report; the table21 rt row does not)
  energy_module  one row per module (and per source job | stage2): N, mu_x, sigma, res_pct and the *_oos fits
  table21        Table 21 style rows: kind run (one per run and source: res_cb_oos +- SE, res_cb +- SE, res_g2_oos, sep_pi, tails, eff, leak,
                 yield_pct, n_splits, status) and kind rt (mean +- SE over all split rows of the rt, BM.mean_se as BM summary.tsv, n_runs).
                 Rows with status no_ep / sparse (empty-target rt, too few events) are carried with their label.
--chain v3|v4 (default v3): v4 takes the stage-2 chunks report_<K>_v4 (stage2_report.py --chain v4), tags the products _v4 (file kind
  <kind>_v4, tag T_v4) and adds a chain column; v3 and v4 rows coexist.  Ta run types always use the v3 chunks (user decision), labelled
  chain = v3 (Ta).  The job (stage-1) rows are v3 in both; only the stage-2 rows change.
--stage2-table: only the stage-2 Table 21 (kind table21_stage2: the stage-2 run and rt rows, mean +- SE over all split rows of the chunks); no module fits.
  The chunk rows come from one BM.report per chunk of runs (ring calibration over the chunk's runs), so the rt row is the mean of per-chunk calibrations.
Usage: fit_energy.py <out tree> [--tag T] [--out-dir D] [--chain v3|v4] [--stage2-table] [--allow-mixed-provenance]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402


RUN_COLS = ("res_cb_oos", "res_cb_oos_se", "res_cb", "res_cb_se", "res_g2_oos", "res_g2_oos_se", "res_g2", "res_g2_se", "mu_ep_oos",
            "mu_ep", "sep_pi_oos", "sep_pi_oos_se", "sep_pi", "sep_pi_se", "tail_lo3_oos", "tail_hi3_oos", "tail_lo_f_oos", "tail_hi_f_oos",
            "tail_lo3", "tail_hi3", "tail_lo_f", "tail_hi_f", "eff_cut_oos", "eff_cut", "leak_cut_oos", "leak_cut", "yield_pct", "n_pool",
            "n_used", "n_range", "n_splits", "eprime")


def fit_hists(mod: dict) -> dict:
    """Per-module CB fits of an energy_mod dict -> {mu_x, sigma, mu_x_oos, sigma_oos} (arrays [n_mod], NaN when not fitted)."""
    BM = fc.analysis()[2]
    n = len(mod["modules"])
    out = {k: np.full(n, fc.NAN) for k in ("mu_x", "sigma", "mu_x_oos", "sigma_oos")}
    edges = np.asarray(mod["edges_mod"], float)
    if edges.size < 2:
        return out
    c, bw, kS = 0.5 * (edges[:-1] + edges[1:]), float(edges[1] - edges[0]), float(mod["kS"])
    for suf, key in (("", "hist_mod"), ("_oos", "hist_mod_oos")):
        for j in range(n):
            y = np.asarray(mod[key][j], float)
            out["mu_x" + suf][j], out["sigma" + suf][j] = BM.cb_single(c, y, edges[0], edges[-1], bw, kS, 0.0)   # NaN below BM's own minimum count
    return out


def chain_label(rt: fc.RT, source: str) -> str:
    """chain column: job rows are v3; stage-2 rows are the rt's effective chain, Ta labelled as the forced v3."""
    if source == "job":
        return "v3"
    return "v3 (Ta)" if fc.fs_io.is_ta(rt.rt) else rt.chain


def job_merged(rt: fc.RT) -> dict:
    """Sum of the job energy_mod over the runs, without the runs whose manifest calib flags say poscorr skipped / gains unity / failed report
    (their pooled events are not from the full calibration); all runs when every run is flagged."""
    keep = [r for r in rt.runs if not fc.calib_bad(fc.calib_text(rt.calib.get(r)))]
    return fc.sum_mods([rt.run_mod(r, "energy") for r in keep or rt.runs], f"{rt.rt} energy")


def module_rows(rt: fc.RT) -> list[dict]:
    rows = []
    for source, mod in (("job", job_merged(rt) if rt.runs else None), ("stage2", rt.stage2_merged())):
        if mod is None:
            continue
        fit = fit_hists(mod)
        ep = np.asarray(mod["ep_mod"], float)
        names = np.asarray(mod["modules"]).astype(str)
        cols = dict(rt=rt.rt, source=source, chain=chain_label(rt, source), module=names, watch=fc.watch_flags(names).astype(int), ep_mod=ep,
                    N=mod["n_pool_mod"], mu_x=fit["mu_x"], sigma=fit["sigma"], res_pct=100 * fit["sigma"] / (ep + fit["mu_x"]),
                    mu_x_oos=fit["mu_x_oos"], sigma_oos=fit["sigma_oos"], res_pct_oos=100 * fit["sigma_oos"] / (ep + fit["mu_x_oos"]),
                    status="ok" if np.asarray(mod["edges_mod"]).size else "no_ep")
        rows += fc.table_rows(cols, len(names))
    return rows


def table21_rows(rt: fc.RT, sources=("job", "stage2")) -> list[dict]:
    BM = fc.analysis()[2]
    rows = []
    for source, src in (("job", rt.rows("energy_run") if rt.runs else []), ("stage2", rt.stage2_rows())):
        if source not in sources:
            continue
        runs = [r for r in src if r["kind"] == "run"]
        for r in runs:
            rows.append({"kind": "run", "rt": rt.rt, "source": source, "chain": chain_label(rt, source), "run": r.get("run", ""), "chunk": r.get("chunk", ""),
                         "status": r.get("status", ""),
                         "calib": fc.calib_text(rt.calib.get(int(fc.fl(r.get("run"))))) if source == "job" else "", **{c: fc.fl(r.get(c)) for c in RUN_COLS}})
        sp = [r for r in src if r["kind"] == "split" and r.get("status", "ok") != "no_ep"]
        if runs:
            tot = {"kind": "rt", "rt": rt.rt, "source": source, "chain": chain_label(rt, source), "run": "", "chunk": "", "n_runs": len(runs),
                   "n_splits": len(sp), "n_pool": sum(fc.fl(r["n_pool"]) for r in sp)}
            for q in ("res_cb_oos", "res_cb", "res_g2_oos", "res_g2", "sep_pi_oos", "sep_pi", "yield_pct"):
                tot[q], tot[q + "_se"] = BM.mean_se([fc.fl(r.get(q)) for r in sp])
            sts = {r["status"] for r in runs}
            tot["status"] = "ok" if sts == {"ok"} else ",".join(sorted(sts))
            rows.append(tot)
    return rows


def main():
    a = fc.cli_args(__doc__, chain=True, extra=lambda ap: ap.add_argument("--stage2-table", action="store_true", help="write only the stage-2 Table 21 (kind table21_stage2)"))
    try:
        rts = fc.load_all(a.out_tree, chain=a.chain)
    except fc.ProvenanceError as e:
        sys.exit(f"refused: {e}")
    for rt in rts:
        if a.stage2_table:
            if rt.chunks:
                print(fc.write_table(a.out_dir, rt, a.tag, "table21_stage2" + ("_v4" if a.chain == "v4" else ""), table21_rows(rt, ("stage2",)), chain=rt.chain))
            continue
        t21 = table21_rows(rt)
        sfx = "_v4" if a.chain == "v4" else ""
        for kind, rows in (("energy_module", module_rows(rt)), ("table21", t21)):
            print(fc.write_table(a.out_dir, rt, a.tag, kind + sfx, rows, chain=rt.chain))
        for r in t21:
            if r["kind"] == "run":
                print(f"  {rt.rt} run {r['run']} chunk {r['chunk'] or '-'} [{r['source']}] {r['status']}: res_cb_oos = {r['res_cb_oos']:.4f} +- "
                      f"{r['res_cb_oos_se']:.4f} %, n_splits {r['n_splits']:.0f}")


if __name__ == "__main__":
    main()
