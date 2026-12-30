#!/usr/bin/env python3
"""ring_skip_test.py -- stage-2 chunk split rows vs the single-run report rows of the same (run, split, path): does a multi-run BM.report call
move the pool rows (Table 21 quantity) relative to the one-run stage-1 job report?

Inputs : --chunks ROOT: <ROOT>/<rt>/report_*/energy_run.tsv (stage-2 chunks, two or more runs each; e.g. the archive of a chunk-2 layout);
         --jobs ROOT: <ROOT>/<rt>/*/energy_run.tsv holding one run each (stage-1 run_<run>/ directories, or 1-run report_* chunks).
Output : per run type and chunk the paired differences chunk - job of the split rows (variant all, the report path): n pairs, n bit-identical,
         mean +- SE (SE = sd / sqrt(n)) of each quantity, then pooled over the chunks of the run type; --tsv writes the same rows.
Usage  : python3 farm_scan/local/ring_skip_test.py --chunks farm_scan/out/pass1_20261219/archive_stage2_chunk2/out \
             --jobs farm_scan/out/pass1_20261219 --rt 2p24GeV_H2 3p49GeV_H2 [--tsv out.tsv]
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

QUANT = ("res_cb_oos", "res_cb", "mu_ep_oos", "n_used")


def split_rows(path: Path) -> dict:
    """{(run, split, path): row} of the kind=split rows of an energy_run.tsv (fs header and comment lines skipped)."""
    with open(path) as f:
        rd = csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t")
        return {(int(r["run"]), int(r["split"]), r["path"]): r for r in rd if r.get("kind") == "split"}


def load(root: Path, rt: str, pattern: str):
    """[(directory name, rows)] of the energy_run.tsv files <root>/<rt>/<pattern>/."""
    return [(p.parent.name, split_rows(p)) for p in sorted((root / rt).glob(f"{pattern}/energy_run.tsv"))]


def mean_se(v):
    v = [x for x in v if math.isfinite(x)]
    n = len(v)
    if n == 0:
        return float("nan"), float("nan"), 0
    m = sum(v) / n
    se = math.sqrt(sum((x - m) ** 2 for x in v) / (n - 1) / n) if n > 1 else float("nan")
    return m, se, n


def _f(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def compare(chunks, jobs, quant=QUANT, nruns=None):
    """Rows per chunk with >= 2 runs (exactly nruns if given; a run set seen in an earlier chunk is skipped) plus a pooled row:
    dict(chunk, runs, n, n_identical, <q>_mean, <q>_se)."""
    job = {}
    for _, rows in jobs:
        if len({k[0] for k in rows}) == 1:
            job.update(rows)
    out, pooled = [], {q: [] for q in quant}
    pooled_n = pooled_same = 0
    seen = set()
    for name, rows in chunks:
        runs = sorted({k[0] for k in rows})
        if len(runs) < 2 or (nruns and len(runs) != nruns) or tuple(runs) in seen:
            continue
        seen.add(tuple(runs))
        pairs = [(rows[k], job[k]) for k in sorted(rows) if k in job]
        r = dict(chunk=name, runs=",".join(map(str, runs)), n=len(pairs),
                 n_identical=sum(all(a[q] == b[q] for q in quant) for a, b in pairs))
        for q in quant:
            d = [_f(a[q]) - _f(b[q]) for a, b in pairs]
            pooled[q] += d
            r[f"{q}_mean"], r[f"{q}_se"], _ = mean_se(d)
        pooled_n += r["n"]
        pooled_same += r["n_identical"]
        out.append(r)
    tot = dict(chunk="all", runs=f"{len(out)} chunks", n=pooled_n, n_identical=pooled_same)
    for q in quant:
        tot[f"{q}_mean"], tot[f"{q}_se"], _ = mean_se(pooled[q])
    return out + [tot]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--chunks", type=Path, required=True, help="root holding <rt>/report_*/energy_run.tsv of the multi-run chunks")
    ap.add_argument("--jobs", type=Path, required=True, help="root holding <rt>/*/energy_run.tsv of one run each")
    ap.add_argument("--rt", nargs="+", default=["2p24GeV_H2", "3p49GeV_H2"])
    ap.add_argument("--nruns", type=int, help="only chunks of exactly this many runs (an archive may mix chunk layouts)")
    ap.add_argument("--tsv", type=Path, help="write the rows here")
    a = ap.parse_args(argv)
    cols = ["rt", "chunk", "runs", "n", "n_identical"] + [f"{q}_{s}" for q in QUANT for s in ("mean", "se")]
    allrows = []
    for rt in a.rt:
        rows = compare(load(a.chunks, rt, "report_*"), load(a.jobs, rt, "*"), nruns=a.nruns)
        if rows[-1]["n"] == 0:
            print(f"{rt}: no chunk with two or more runs and matching job rows under {a.chunks / rt}")
            continue
        for r in rows:
            r["rt"] = rt
            print(f"{rt} {r['chunk']:>10} runs {r['runs']:<14} n {r['n']:4d} identical {r['n_identical']:4d}  "
                  + "  ".join(f"d{q} {r[f'{q}_mean']:+.4f} +- {r[f'{q}_se']:.4f}" for q in QUANT))
        allrows += rows
    if a.tsv:
        with open(a.tsv, "w") as f:
            f.write("\t".join(cols) + "\n")
            f.writelines("\t".join(f"{r[c]:.6g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n" for r in allrows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
