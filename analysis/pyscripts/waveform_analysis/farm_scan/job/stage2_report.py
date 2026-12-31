#!/usr/bin/env python3
"""stage2_report.py -- stage 2 of farm_scan (D13): one BM.report over the BM scan files of a chunk of runs, then the energy reducer.

Inputs : WORK/<rt>/run_<run>/bm/<bm_rt>/run_<run>.npz of the listed runs (stage 1), BM = energy_resolution_benchmark (imported, patched at
         runtime only: THR_DUMP = True, NPROC, RUN_TYPE_OF[run]); the report runs at the control gate (BM.CONTROL_GATE[bm_rt]).
Outputs: OUT/<rt>/report_<chunk>/{energy_mod.npz, energy_run.tsv (chunk column, run column always), manifest.json (written last)}, each with the
         fs_io header; the BM report itself stays in WORK/<rt>/report_<chunk>/report/<bm_rt>/.  Re-entrant: skipped when the manifest exists.
         Chunk ids c<N>_<k> / cAll_<k> (make_workflow.py --chunk-runs) give report_c<N>_<k> and header layout c<N> / cAll; WORK/<rt>/report_<chunk> holds that layout's scan links.
         --chain v4 (default v3; the farm jobs stay v3): v4 constants of energy_resolution/v4 through BM.take_overrides, output report_<chunk>_v4
         (header chain, chain_effective, chain_sets); Ta run types are always v3 (user decision) and use the plain report_<chunk>.
         Runs without a scan file are listed in the manifest (missing_runs); a failed report gives no_ep rows, never an exception.
         Memory: the P7 ring calibration (BM.RING_CALIB_BY_RT) is off by default (--ring-calib turns it on; header ring_calib).  It changes only
         the ring rows of the BM report in WORK, never the pool rows: energy_mod.npz and energy_run.tsv are bit-identical with and without it
         (2.24 GeV 25228+25257, 2026-12-30), while it holds the ring clusters of every split (2-run chunk 9.7 GB peak RSS on, about 2 GB off).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fs_io  # noqa: E402
import red_energy  # noqa: E402


NONLIN_DEFAULT = "nonlin_v4_20261219.json"       # relative: under BM.V4_DIR (energy_resolution/v4)


def chain_for(rt: str, chain: str) -> str:
    """Effective chain: Ta run types stay v3 whatever --chain says (user decision)."""
    if chain not in ("v3", "v4"):
        raise ValueError(f"chain {chain!r}: v3 or v4")
    return "v3" if fs_io.is_ta(rt) else chain


def layout_of(chunk: str) -> str:
    """Layout of a chunk id: 'c<N>' / 'cAll' from c<N>_<k> / cAll_<k> (make_workflow.py --chunk-runs), '' for the default layout (plain number)."""
    m = re.fullmatch(r"(c\d+|cAll)_\d+", str(chunk))
    return m.group(1) if m else ""


def v4_sets(bm_rt: str, runs, nonlin: str = NONLIN_DEFAULT, lms: bool = True) -> list[str]:
    """The BM `--set NAME=VALUE` strings of the v4 chain: CHAIN, NONLIN_TABLE and, at 2p24GeV_H2 when every run has an LMS gain-correction
    file (BM.LMS_DIR/prad_<run:06d>_gain_corr.root), LMS_CORR=True."""
    sets = ['CHAIN="v4"', f"NONLIN_TABLE={nonlin!r}"]
    if lms and bm_rt == "2p24GeV_H2":
        d = Path(red_energy._bm().LMS_DIR)
        if runs and all((d / f"prad_{int(r):06d}_gain_corr.root").exists() for r in runs):
            try:                                     # lms_corr.py reads the ROOT files with uproot; without it the report would fail into no_ep rows
                import uproot  # noqa: F401
            except ImportError:
                raise SystemExit("[stage2] LMS_CORR needs uproot in the job venv (pip install -r env/requirements.txt), or pass --no-lms") from None
            sets.append("LMS_CORR=True")
    return sets


def run_report(scan_dir: Path, report_root: Path, bm_rt: str, runs, nproc: int, sets=(), ring: bool = False) -> Path:
    """BM.report over scan_dir at the control gate with THR_DUMP; returns the per-run-type report directory.  sets: BM --set strings, applied
    through BM.take_overrides (type-checked, recorded in the report) and undone afterwards.  ring False: BM.RING_CALIB_BY_RT emptied for the
    call (no P7 ring calibration; pool rows unchanged, module docstring)."""
    BM = red_energy._bm()
    BM.THR_DUMP = True
    BM.NPROC = nproc
    for r in runs:
        BM.RUN_TYPE_OF[r] = bm_rt
    old = {k: getattr(BM, k) for k in ("CHAIN", "NONLIN_TABLE", "LMS_CORR", "OVERRIDES", "RING_CALIB_BY_RT")}
    try:
        if not ring:
            BM.RING_CALIB_BY_RT = {}
        if sets:
            BM.take_overrides([x for s in sets for x in ("--set", s)])
        BM.report(str(scan_dir), [], str(report_root))
    finally:
        for k, v in old.items():
            setattr(BM, k, v)
        BM._V4.clear()
    return report_root / bm_rt


def stage2(rt: str, chunk: str, runs, out_root: Path, work_root: Path, tag: str = "", nproc: int = 1, runlist: Path | None = None,
           chain: str = "v3", nonlin: str = NONLIN_DEFAULT, lms: bool = True, ring: bool = False) -> Path:
    """chain v4: the BM v4 constants (v4_sets) and output report_<chunk>_v4 next to the v3 report_<chunk>; Ta run types run v3 into the v3 directory."""
    eff = chain_for(rt, chain)
    if eff != chain:
        print(f"[stage2] {rt}: --chain {chain} ignored, Ta rows are always v3 (user decision); output is the v3 report_{chunk}", flush=True)
    sfx = "_v4" if eff == "v4" else ""
    out = Path(out_root) / rt / f"report_{chunk}{sfx}"
    if (out / "manifest.json").exists():
        print(f"[stage2] {out}: manifest exists, skipped", flush=True)
        return out
    bm_rt = red_energy.analysis_rt(rt)
    base = Path(work_root) / rt / f"report_{chunk}{sfx}"
    scan, rep = base / "scan" / bm_rt, base / "report"
    scan.mkdir(parents=True, exist_ok=True)
    linked, missing = [], []
    for r in runs:
        src = Path(work_root) / rt / f"run_{r}" / "bm" / bm_rt / f"run_{r}.npz"
        if src.exists():
            dst = scan / src.name
            if dst.is_symlink() or dst.exists():
                dst.unlink()
            dst.symlink_to(src.resolve())
            linked.append(r)
        else:
            missing.append(r)
    sets = v4_sets(bm_rt, linked, nonlin, lms) if eff == "v4" else []
    t0 = time.monotonic()
    rdir = rep / bm_rt
    if linked:
        try:
            rdir = run_report(scan, rep, bm_rt, linked, nproc, sets, ring)
        except (Exception, SystemExit) as exc:        # a failed report gives labelled no_ep rows
            print(f"[stage2] BM.report failed: {exc!r}", flush=True)
    t_rep = time.monotonic() - t0
    mod, rows = red_energy.energy_reduce(rdir, None, rt)
    for r in rows:
        r["chunk"] = chunk
    splits = sorted({r["split"] for r in rows if r.get("kind") == "split"})
    header = fs_io.make_header(None, rt, splits, None, runlist.name if runlist else "",
                               fs_io.sha256_file(runlist) if runlist and runlist.exists() else "", tag=tag, chunk=chunk, runs=[int(r) for r in runs], missing_runs=missing,
                               layout=layout_of(chunk), analysis_rt=bm_rt, report_seconds=round(t_rep, 1), chain=chain, chain_effective=eff,
                               chain_sets=sets, ring_calib=ring, chain_note="Ta run types are always v3 (user decision)" if eff != chain else "")
    fs_io.save_npz(out / "energy_mod.npz", header, **mod)
    fs_io.write_tsv(out / "energy_run.tsv", header, rows, ["chunk"] + list(red_energy.COLS))
    files = {}
    for n in ("energy_mod.npz", "energy_run.tsv"):
        p = out / n
        files[n] = dict(size=p.stat().st_size, sha1=fs_io.sha1_file(p, 40))
    fs_io._atomic_bytes(out / "manifest.json", json.dumps(dict(header=header, files=files), indent=1, sort_keys=True).encode())
    print(f"[stage2] {out}: {len(rows)} rows, report {t_rep:.0f} s", flush=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rt", required=True)
    ap.add_argument("--chunk", required=True)
    ap.add_argument("--runs", required=True, help="comma-separated run numbers")
    ap.add_argument("--out-root", default=os.environ.get("FS_OUT_ROOT"))
    ap.add_argument("--work-root", default=os.environ.get("FS_WORK_ROOT"))
    ap.add_argument("--tag", default=os.environ.get("FS_TAG", ""))
    ap.add_argument("--nproc", type=int, default=int(os.environ.get("FS_WORKERS", "1")))
    ap.add_argument("--chain", choices=("v3", "v4"), default="v3", help="energy chain of the report (default v3; v4 -> report_<chunk>_v4, Ta stays v3)")
    ap.add_argument("--nonlin-table", default=NONLIN_DEFAULT, help="v4 NONLIN_TABLE (relative: under energy_resolution/v4)")
    ap.add_argument("--no-lms", action="store_true", help="v4: no LMS_CORR at 2p24GeV_H2 (default: on when every run has an LMS file)")
    ap.add_argument("--ring-calib", action="store_true", help="run the P7 ring calibration (default off: ring rows only, about 4x the memory)")
    ap.add_argument("--runlist", type=Path, default=None, help="run list file (name and sha256 go into the headers)")
    a = ap.parse_args(argv)
    if not (a.out_root and a.work_root):
        ap.error("--out-root and --work-root (or FS_OUT_ROOT and FS_WORK_ROOT) are required")
    stage2(a.rt, a.chunk, [int(x) for x in a.runs.split(",") if x], Path(a.out_root), Path(a.work_root), a.tag, a.nproc, a.runlist, a.chain, a.nonlin_table, not a.no_lms, a.ring_calib)


if __name__ == "__main__":
    main()
