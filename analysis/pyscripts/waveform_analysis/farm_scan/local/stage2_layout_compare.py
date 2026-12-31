#!/usr/bin/env python3
"""stage2_layout_compare.py -- stage-2 Table 21 rows of one run type under several chunk layouts (c2, c8, cAll), and their differences.

Why    : stage-2 rows depend on how many runs share a BM.report call (the position correction and shape factor are trained on all runs of the call,
         HOWTORUN 6); make_workflow.py --stage 2 --chunk-runs 2|8|all writes the layouts to out/<rt>/report_c<N>_<k>[_v4] side by side.
Inputs : <out tree>/<rt>/report_c<N>_<k>[_v4]/ (rsynced; fs_common.RT(layout=...) reads one layout at a time) and the stage-1 run_<run>/ job rows of the
         same tree.  Rows come from fit_energy.table21_rows (imported: run and rt rows, mean +- SE over the split rows) and RT.stage2_rows / RT.rows.
Output : <out-dir>/stage2_layouts_<rt>_<date>.{tsv,md}.  TSV (fs header first), column `kind`:
           split  one row per (layout, run, split, path): the stage-2 split rows of each layout and the stage-1 job rows (layout `job`)
           run    one row per (layout, run): fit_energy run rows;  rt  one row per layout: fit_energy rt row (res_*, _se = SE over the split rows)
           pair   layout `a` minus layout `b` (b may be `job`): split rows paired on (run, split, path): n pairs, n bit-identical, and per quantity the
                  pooled mean difference d_<q> and its SE (paired SE = sd / sqrt(n));  d_<q>_rt / _rt_se: the rt-row difference with the quadrature
                  error of the two rt rows (unpaired, covers different run sets)
Usage  : python3 farm_scan/local/stage2_layout_compare.py out/pass1_20261219 --rt 2p24GeV_H2 [--layouts c2 c8 cAll] [--chain v3|v4] [--out-dir D] [--date YYYYMMDD]
         [--allow-mixed-provenance]
"""
from __future__ import annotations

import argparse
import itertools
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402
import fit_energy  # noqa: E402

QUANT = ("res_cb_oos", "res_cb", "res_g2_oos", "res_g2", "mu_ep_oos", "sep_pi_oos", "yield_pct")
JOB = "job"
COLUMNS = (["kind", "rt", "layout", "other", "run", "split", "path", "chunk", "status", "n_runs", "n_splits", "n_pairs", "n_identical"]
           + list(QUANT) + [f"{q}_se" for q in QUANT] + [f"d_{q}{s}" for q in QUANT for s in ("", "_se", "_rt", "_rt_se")])


def split_table(rt: fc.RT, layout: str) -> dict:
    """{(run, split, path): row} of the split rows of a layout ('job' = the stage-1 job rows), numbers as floats."""
    src = rt.rows("energy_run") if layout == JOB else rt.stage2_rows()
    out = {}
    for r in src:
        if r.get("kind") == "split" and r.get("status", "ok") != "no_ep":
            out[(int(fc.fl(r["run"])), int(fc.fl(r["split"])), r.get("path", ""))] = r
    return out


def pair_row(rt_name: str, a: str, b: str, sa: dict, sb: dict, rta: dict | None, rtb: dict | None, mean_se) -> dict:
    """Pooled paired difference a - b over the split keys both layouts have, plus the rt-row difference of the two Table 21 rt rows."""
    keys = sorted(set(sa) & set(sb))
    row = dict(kind="pair", rt=rt_name, layout=a, other=b, n_pairs=len(keys),
               n_identical=sum(all(sa[k].get(q) == sb[k].get(q) for q in QUANT) for k in keys))
    for q in QUANT:
        row[f"d_{q}"], row[f"d_{q}_se"] = mean_se([fc.fl(sa[k].get(q)) - fc.fl(sb[k].get(q)) for k in keys])
        if rta and rtb and f"{q}_se" in rta and f"{q}_se" in rtb:
            row[f"d_{q}_rt"] = rta[q] - rtb[q]
            row[f"d_{q}_rt_se"] = math.hypot(rta[f"{q}_se"], rtb[f"{q}_se"])
    return row


def compare(out_tree: Path, rt_name: str, layouts: list[str], chain: str = "v3", quiet: bool = True) -> list[dict]:
    """All rows (see the module docstring) for run type rt_name."""
    BM = fc.analysis()[2]
    rts = {lay: fc.RT(out_tree, rt_name, quiet, chain, layout=lay) for lay in layouts}
    rows, splits, rtrow = [], {}, {}
    # the job rows come from the first layout's RT (the runs are the same object for every layout)
    first = rts[layouts[0]]
    for lay in (JOB, *layouts):
        rt = first if lay == JOB else rts[lay]
        if lay != JOB and not rt.chunks:
            print(f"{rt_name}: layout {lay}: no complete report_{lay}_<k> chunk, left out", file=sys.stderr)
            continue
        splits[lay] = split_table(rt, lay)
        for k, r in splits[lay].items():
            rows.append(dict(kind="split", rt=rt_name, layout=lay, run=k[0], split=k[1], path=k[2], chunk=r.get("chunk", ""), status=r.get("status", ""),
                             **{q: fc.fl(r.get(q)) for q in QUANT}))
        for r in fit_energy.table21_rows(rt, ("job",) if lay == JOB else ("stage2",)):
            if r["kind"] == "rt":
                rtrow[lay] = r
            rows.append(dict(kind=r["kind"], rt=rt_name, layout=lay, run=r.get("run", ""), chunk=r.get("chunk", ""), status=r["status"],
                             n_runs=r.get("n_runs", ""), n_splits=r.get("n_splits", ""), **{q: r.get(q, "") for q in QUANT},
                             **{f"{q}_se": r.get(f"{q}_se", "") for q in QUANT}))
    have = [x for x in (*layouts, JOB) if x in splits]
    for a, b in itertools.combinations(have, 2):
        a, b = (b, a) if a == JOB else (a, b)       # job is always the reference b
        rows.append(pair_row(rt_name, a, b, splits[a], splits[b], rtrow.get(a), rtrow.get(b), BM.mean_se))
    return rows


def write_md(path: Path, rt_name: str, rows: list[dict], layouts: list[str], chain: str) -> None:
    f = lambda v, p=4: "" if v in ("", None) or (isinstance(v, float) and math.isnan(v)) else f"{float(v):.{p}f}"   # noqa: E731
    L = [f"# Stage-2 layouts, {rt_name} ({chain})", "",
         "Table 21 rt rows per layout (`job` = stage-1 one-run reports; percent; mean +- SE over the split rows).", "",
         "| layout | runs | splits | res_cb_oos | res_cb | res_g2_oos | mu_ep_oos | sep_pi_oos | yield % |", "|---|---|---|---|---|---|---|---|---|"]
    for r in (x for x in rows if x["kind"] == "rt"):
        L.append(f"| {r['layout']} | {r['n_runs']} | {r['n_splits']} | " + " | ".join(
            f"{f(r[q])} +- {f(r[q + '_se'])}" for q in ("res_cb_oos", "res_cb", "res_g2_oos", "mu_ep_oos", "sep_pi_oos", "yield_pct")) + " |")
    L += ["", "Paired differences a - b (split rows paired on run, split, path; percentage points; mean +- paired SE; `rt diff` = difference of the rt rows, "
          "quadrature of their SEs).", "",
          "| a | b | pairs | identical | d res_cb_oos | rt diff res_cb_oos | d res_cb | d res_g2_oos | d mu_ep_oos | d sep_pi_oos |", "|---|---|---|---|---|---|---|---|---|---|"]
    for r in (x for x in rows if x["kind"] == "pair"):
        L.append(f"| {r['layout']} | {r['other']} | {r['n_pairs']} | {r['n_identical']} | {f(r['d_res_cb_oos'])} +- {f(r['d_res_cb_oos_se'])} | "
                 f"{f(r.get('d_res_cb_oos_rt'))} +- {f(r.get('d_res_cb_oos_rt_se'))} | {f(r['d_res_cb'])} +- {f(r['d_res_cb_se'])} | "
                 f"{f(r['d_res_g2_oos'])} +- {f(r['d_res_g2_oos_se'])} | {f(r['d_mu_ep_oos'])} +- {f(r['d_mu_ep_oos_se'])} | {f(r['d_sep_pi_oos'])} +- {f(r['d_sep_pi_oos_se'])} |")
    path.write_text("\n".join(L) + "\n")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_tree", type=Path, help="fetched out tree <out>/<rt>/{run_<run>,report_c<N>_<k>}/")
    ap.add_argument("--rt", required=True)
    ap.add_argument("--layouts", nargs="+", help="layouts to compare (default: every c<N> / cAll layout found under <rt>)")
    ap.add_argument("--chain", choices=("v3", "v4"), default="v3")
    ap.add_argument("--out-dir", type=Path, default=fc.CACHE / "layouts")
    ap.add_argument("--date", default=None)
    ap.add_argument("--allow-mixed-provenance", action="store_true", help="accept chunks / runs with different git_hash or runlist_sha256 (warns)")
    a = ap.parse_args(argv)
    fc.ALLOW_MIXED = a.allow_mixed_provenance
    lays = a.layouts or [x for x in fc.layouts(a.out_tree, a.rt) if x]
    if not lays:
        print(f"{a.rt}: no report_c<N>_<k> layout under {a.out_tree}", file=sys.stderr)
        return 1
    try:
        rows = compare(a.out_tree, a.rt, lays, a.chain, quiet=False)
    except fc.ProvenanceError as e:
        sys.exit(f"refused: {e}")
    a.out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"stage2_layouts_{a.rt}{'_v4' if a.chain == 'v4' else ''}_{a.date or fc.today()}"
    fc.fs_io.write_tsv(a.out_dir / f"{stem}.tsv", fc.fs_io.make_header(None, a.rt, [], None, table="stage2_layouts", layouts=lays, chain=a.chain), rows, COLUMNS)
    write_md(a.out_dir / f"{stem}.md", a.rt, rows, lays, a.chain)
    print(a.out_dir / f"{stem}.tsv")
    print(a.out_dir / f"{stem}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
