#!/usr/bin/env python3
"""make_runlists.py -- write the farm_scan run lists from the user's good-run spreadsheets (plan D2).

Inputs (read-only, DATA = /Users/L00338853/work/PRad/data): 2.2GeV_Long_good_run_list.xls, Good_run_lists_728MeV_combined.xls,
PRad2_overview_024000_025100_3.5GeV_combined.xls and notes/rcdb_runs_prad2_20261117.tsv (target column).  The xls files are converted
once with `soffice --headless --convert-to xlsx` into a scratch directory (or --xlsx-dir with existing conversions), then read with openpyxl.
Outputs (this directory): good_runs_2p24GeV_H2_<date>.txt, good_runs_0p73GeV_H2_<date>.txt, h2_3p49.txt, empty_0p73.txt, empty_2p24.txt,
empty_3p49.txt.  Each has a '#' header (source, date, rule, rt, sha256 of each source file), then one run per line with an optional tag.
Run 24937 is never listed.  Prints the run count of every list.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
DATA = Path("/Users/L00338853/work/PRad/data")
RCDB = HERE.parents[2] / "notes" / "rcdb_runs_prad2_20261117.tsv"      # analysis/pyscripts/notes
XLS_22 = "2.2GeV_Long_good_run_list.xls"
XLS_073 = "Good_run_lists_728MeV_combined.xls"
XLS_349 = "PRad2_overview_024000_025100_3.5GeV_combined.xls"
EXCLUDED = {24937}
OLD_WINDOW_MAX = 24512            # runs <= this are the old 3.49 GeV window (BM run type 3p49GeV_H2_old)
GEM_ONLY_CONFIG = "prad_v2_scint"
MIN_MINUTES = 10.0
RULE_349 = ("type A, plain H2 (overview 'type' == 'type A (H2)' and RCDB target == 'H2'), run_length >= 10 min, not 24937; "
            "runs <= 24512 tagged old_window; runs with RCDB run_config prad_v2_scint (GEM-only data) tagged gem_only")
RULE_349_EMPTY = ("type B empty hydrogen cell (overview 'type' == 'type B (Empty Cell)' and RCDB target == 'Empty Cell'; "
                  "'Empty Cell & Chamber' (type C), plain 'type B' and the beam-off entry are not used), run_length >= 10 min, "
                  "not 24937; runs <= 24512 tagged old_window")


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def to_xlsx(src: Path, out_dir: Path) -> Path:
    """Convert one .xls to .xlsx in out_dir (reuses an existing conversion)."""
    dst = out_dir / (src.stem + ".xlsx")
    if not dst.exists():
        subprocess.run(["soffice", "--headless", "--convert-to", "xlsx", "--outdir", str(out_dir), str(src)],
                       check=True, capture_output=True)
    return dst


def sheet_rows(xlsx: Path, sheet: str | None = None) -> list[tuple]:
    ws = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)[sheet] if sheet else openpyxl.load_workbook(xlsx, read_only=True).worksheets[0]
    return [r for r in ws.iter_rows(values_only=True)]


def runs_22(xlsx: Path) -> list[int]:
    """Single column of run numbers, verbatim."""
    return [int(r[0]) for r in sheet_rows(xlsx) if r and r[0] is not None]


def blocks_073(xlsx: Path) -> dict[str, list[int]]:
    """The '=== TYPE X - BASE|STRICT (n runs) ===' blocks of the 0.73 GeV sheet: {'A BASE': [...], 'A STRICT': [...], ...}."""
    out: dict[str, list[int]] = {}
    key = None
    for r in sheet_rows(xlsx):
        s = str(r[0]).strip() if r and r[0] is not None else ""
        m = re.match(r"TYPE ([A-D]) - (BASE|STRICT) \((\d+) runs\)", s)
        if m:
            key = f"{m.group(1)} {m.group(2)}"
            out[key] = []
            out[key + " n"] = int(m.group(3))
        elif key and re.fullmatch(r"\d{5,6}", s):
            out[key].append(int(s))
    for k in [k for k in out if k.endswith(" n")]:          # declared counts must match what was read
        assert len(out[k[:-2]]) == out[k], f"{k[:-2]}: {len(out[k[:-2]])} runs read, {out[k]} declared"
        del out[k]
    return out


def overview_349(xlsx: Path) -> list[dict]:
    rows = sheet_rows(xlsx, "Full Overview")
    head = rows[0]
    return [dict(zip(head, r)) for r in rows[1:] if r[0] is not None]


def rcdb_target() -> dict[int, str]:
    out = {}
    for line in RCDB.read_text().splitlines()[1:]:
        f = line.split("\t")
        if len(f) > 6 and f[0].isdigit():
            out[int(f[0])] = f[6]
    return out


def rcdb_gem_only() -> set[int]:
    """Runs whose RCDB run_config is prad_v2_scint (GEM-only runs: scint trigger, 0 kept calorimeter channels)."""
    out = set()
    for line in RCDB.read_text().splitlines()[1:]:
        f = line.split("\t")
        if len(f) > 9 and f[0].isdigit() and f[9].strip() == GEM_ONLY_CONFIG:
            out.add(int(f[0]))
    return out


def select_349(rows: list[dict], target: dict[int, str], typ: str, tgt: str) -> list[tuple[int, str]]:
    sel, gem_only = [], rcdb_gem_only()
    for r in rows:
        run = int(r["run"])
        try:
            length = float(r["run_length(min)"])
        except (TypeError, ValueError):
            continue
        if run in EXCLUDED or r["type"] != typ or target.get(run) != tgt or length < MIN_MINUTES:
            continue
        sel.append((run, "gem_only" if run in gem_only else "old_window" if run <= OLD_WINDOW_MAX else ""))
    return sorted(sel)


def write_list(path: Path, rt: str, sources: list[Path], rule: str, runs: list[tuple[int, str]], date: str, note: str = "") -> None:
    assert not any(r in EXCLUDED for r, _ in runs)
    lines = [f"# source: {', '.join(s.name for s in sources)}", f"# date: {date}", f"# rule: {rule}", f"# rt: {rt}"]
    lines += [f"# sha256: {sha256(s)}  {s.name}" for s in sources]
    if note:
        lines.append(f"# note: {note}")
    lines.append(f"# n_runs: {len(runs)}")
    lines += [f"{r}\t{t}" if t else str(r) for r, t in runs]
    path.write_text("\n".join(lines) + "\n")
    print(f"{path.name}: {len(runs)} runs ({sum(1 for _, t in runs if t)} tagged)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", type=Path, default=DATA)
    ap.add_argument("--out-dir", type=Path, default=HERE)
    ap.add_argument("--xlsx-dir", type=Path, help="existing .xlsx conversions (default: convert into a temporary directory)")
    ap.add_argument("--date", default=dt.date.today().strftime("%Y%m%d"))
    a = ap.parse_args(argv)
    tmp = None
    if a.xlsx_dir is None:
        tmp = Path(tempfile.mkdtemp(prefix="fs_runlists_"))
    xdir = a.xlsx_dir or tmp
    try:
        x22, x073, x349 = (to_xlsx(a.data / n, xdir) for n in (XLS_22, XLS_073, XLS_349))
        o = a.out_dir
        s22, s073, s349 = (a.data / n for n in (XLS_22, XLS_073, XLS_349))

        write_list(o / f"good_runs_2p24GeV_H2_{a.date}.txt", "2p24GeV_H2", [s22],
                   "verbatim: the single column of the user's 2.2 GeV long good-run list", [(r, "") for r in runs_22(x22)], a.date)
        b = blocks_073(x073)
        strict = set(b["A STRICT"])
        write_list(o / f"good_runs_0p73GeV_H2_{a.date}.txt", "0p73GeV_H2", [s073],
                   "verbatim: block 'TYPE A - BASE' (the strict subset is tagged strict, not excluded)",
                   [(r, "strict" if r in strict else "") for r in b["A BASE"]], a.date)
        write_list(o / "empty_0p73.txt", "empty_0p73", [s073],
                   "verbatim: block 'TYPE B - BASE' (empty cell; strict subset tagged strict)",
                   [(r, "strict" if r in set(b["B STRICT"]) else "") for r in b["B BASE"]], a.date)
        write_list(o / "empty_2p24.txt", "empty_2p24", [s22],
                   "the 2.2 GeV list marks no empty-cell run (single column of good H2 runs): empty list",
                   [], a.date)
        rows, tgt = overview_349(x349), rcdb_target()
        write_list(o / "h2_3p49.txt", "3p49GeV_H2", [s349, RCDB], RULE_349, select_349(rows, tgt, "type A (H2)", "H2"), a.date,
                   "no user good-run list exists for 3.49 GeV (plan Q1); for the user's check; gem_only = RCDB run_config prad_v2_scint (GEM-only runs, dropped 2026-12-28)")
        write_list(o / "empty_3p49.txt", "empty_3p49", [s349, RCDB], RULE_349_EMPTY,
                   select_349(rows, tgt, "type B (Empty Cell)", "Empty Cell"), a.date,
                   "no user list exists for 3.49 GeV; same rule as h2_3p49.txt with the empty hydrogen cell")
    finally:
        if tmp:
            shutil.rmtree(tmp, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
