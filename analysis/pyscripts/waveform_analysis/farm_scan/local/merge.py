#!/usr/bin/env python3
"""merge.py -- merge the fetched farm_scan out tree per run type (package F3).

Inputs : <out tree> = <out>/<rt>/run_<run>/*  and optional stage-2 <out>/<rt>/report_<K>/* (see fs_common).  Run directories without
         manifest.json are skipped and listed.  Exit 1 with a message when the runs of one rt carry different runlist_sha256 / git_hash
         or different histogram axes; a warning lists the runs whose git_dirty is true.
Outputs: <out-dir>/<rt>/ (default FS/local/cache/<tag>/<rt>/, gitignored), each file with the fs_io header (runs, runlist, git hash):
         energy_mod.npz, time_mod.npz, pileup_mod.npz   additive sums over the runs (axes checked identical)
         energy_run.tsv, time_run.tsv, events.tsv        rows of all runs, run and rt columns first (run taken from the directory)
         energy_mod_stage2.npz, energy_run_stage2.tsv    stage-2 chunks, kept apart (chunk column); only when chunks exist
The other local tools load the same merge through fs_common.RT, so they need not read this cache; it is the inspectable merged copy.
Usage: merge.py <out tree> [--tag T] [--out-dir D]
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_common as fc  # noqa: E402
import fs_io  # noqa: E402


def merge_rt(rt: fc.RT, out_dir: Path, tag: str) -> list[Path]:
    d = Path(out_dir) / rt.rt
    made = []
    if rt.runs:
        for name in ("energy", "time", "pileup"):
            p = d / f"{name}_mod.npz"
            fs_io.save_npz(p, rt.header(tag, f"{name}_mod"), **rt.merged(name))
            made.append(p)
        for name in ("energy_run", "time_run", "events"):
            p = d / f"{name}.tsv"
            rows = rt.rows(name)
            fs_io.write_tsv(p, rt.header(tag, name), rows)
            made.append(p)
    if rt.chunks:
        p = d / "energy_mod_stage2.npz"
        fs_io.save_npz(p, rt.header(tag, "energy_mod_stage2"), **rt.stage2_merged())
        q = d / "energy_run_stage2.tsv"
        fs_io.write_tsv(q, rt.header(tag, "energy_run_stage2"), rt.stage2_rows())
        made += [p, q]
    return made


def main():
    a = fc.cli_args(__doc__)
    try:
        rts = fc.load_all(a.out_tree)
        made = [p for rt in rts for p in merge_rt(rt, a.out_dir, a.tag)]
    except fc.ProvenanceError as e:
        sys.exit(f"merge refused: {e}")
    for rt in rts:
        print(f"{rt.rt}: {len(rt.runs)} runs {rt.runs}, {len(rt.chunks)} stage-2 chunks, skipped {rt.skipped}")
    print("\n".join(str(p) for p in made))


if __name__ == "__main__":
    main()
