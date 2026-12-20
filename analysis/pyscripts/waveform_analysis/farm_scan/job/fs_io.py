#!/usr/bin/env python3
"""fs_io.py -- shared output helpers of farm_scan (job side and local side).

Every output file carries a provenance header (a JSON object):
  TSV  first line   "# fs_header {json}"  then one tab-separated column line, then rows
  npz  key "header" (0-d unicode array holding the JSON)
Header fields: schema, run, rt, splits (list of split numbers), n_s, runlist_name, runlist_sha256, tag, git_hash, git_dirty,
code_versions ({file: sha1[:12]} of the reused analysis files and the farm_scan job files), python, numpy, scipy, host, created (UTC).
Writes are atomic: <name>.part then os.replace.  PbWO4 module axis: every per-module array is indexed like pbwo4_modules()
(the PbWO4 entries of $PRAD2_DATABASE_DIR/hycal_map.json in file order, 1152 names), stored as key "modules" in each *_mod.npz.
"""
from __future__ import annotations

import csv
import datetime as _dt
import hashlib
import io
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

import numpy as np

SCHEMA = 1
FS = Path(__file__).resolve().parent.parent              # waveform_analysis/farm_scan
WA = FS.parent                                           # waveform_analysis
PYS = WA.parent                                          # analysis/pyscripts
CODE_FILES = (                                           # reused analysis code (D5) and the farm_scan job code
    WA / "pileup_analysis" / "pileup_rates.py",
    WA / "energy_resolution_benchmark.py",
    WA / "pileup_analysis" / "exotic_events" / "exotic_p4_module_rates.py",
    WA / "pileup_analysis" / "exotic_events" / "exotic_p7_cluster_level.py",
    WA / "pileup_analysis" / "exotic_events" / "exotic_p10_yield_impact.py",
    WA / "pileup_analysis" / "exotic_events" / "exotic_p12_rates_vs_energy.py",
    WA / "cluster_time" / "ct_common.py",
    WA / "timing_states" / "ts_common.py",
    PYS / "rf_time_dump.py",
)


def is_ta(rt: str) -> bool:
    """Ta-target run types (2p24GeV_Ta_X17 ...): the energy chain is always v3 there (user decision 2026-12-19, plan_v4_calibration)."""
    return "_Ta_" in rt


def sha1_file(p: Path, n: int = 12) -> str:
    try:
        return hashlib.sha1(Path(p).read_bytes()).hexdigest()[:n]
    except OSError:
        return "missing"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def code_versions() -> dict:
    files = list(CODE_FILES) + sorted((FS / "job").glob("*.py")) + sorted((FS / "job").glob("*.sh"))
    return {str(Path(f).relative_to(PYS)): sha1_file(f) for f in files}


def git_info() -> tuple[str, bool]:
    """(HEAD hash, dirty) of the checkout holding this file; dirty = uncommitted changes to the files of code_versions()."""
    try:
        h = subprocess.run(["git", "-C", str(PYS), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=30).stdout.strip()
        paths = [str(Path(p).relative_to(PYS)) for p in CODE_FILES] + [str((FS / "job").relative_to(PYS))]
        st = subprocess.run(["git", "-C", str(PYS), "status", "--porcelain", "--", *paths], capture_output=True, text=True,
                            timeout=60).stdout.strip()
        return (h or "unknown"), bool(st)
    except (OSError, subprocess.SubprocessError):
        return "unknown", True


def make_header(run: int | None, rt: str, splits, n_s: int | None, runlist_name: str = "", runlist_sha256: str = "",
                tag: str = "", **extra) -> dict:
    import scipy
    gh, dirty = git_info()
    h = dict(schema=SCHEMA, run=None if run is None else int(run), rt=rt, splits=[int(s) for s in splits],
             n_s=None if n_s is None else int(n_s), runlist_name=runlist_name, runlist_sha256=runlist_sha256, tag=tag,
             git_hash=gh, git_dirty=dirty, code_versions=code_versions(), python=platform.python_version(),
             numpy=np.__version__, scipy=scipy.__version__, host=platform.node(),
             created=_dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"))
    h.update(extra)
    return h


def _atomic_bytes(path: Path, data: bytes) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    with open(part, "wb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    os.replace(part, path)


def write_tsv(path: Path, header: dict, rows: list[dict], columns: list[str] | None = None) -> None:
    """Rows (dicts) -> TSV with the header line; columns default to the union of row keys in first-seen order."""
    if columns is None:
        columns = []
        for r in rows:
            for k in r:
                if k not in columns:
                    columns.append(k)
    buf = io.StringIO()
    buf.write("# fs_header " + json.dumps(header, sort_keys=True) + "\n")
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(columns)
    for r in rows:
        w.writerow([_fmt(r.get(c, "")) for c in columns])
    _atomic_bytes(path, buf.getvalue().encode())


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return repr(float(v))                            # full precision (round-trips)
    if isinstance(v, (list, tuple)):
        return ",".join(str(x) for x in v)
    return v


def read_tsv(path: Path) -> tuple[dict, list[dict]]:
    """(header, rows) of a TSV written by write_tsv; values stay strings."""
    with open(path) as f:
        first = f.readline()
        if not first.startswith("# fs_header "):
            raise ValueError(f"{path}: no fs_header line")
        header = json.loads(first[len("# fs_header "):])
        rows = list(csv.DictReader(f, delimiter="\t"))
    return header, rows


def save_npz(path: Path, header: dict, **arrays) -> None:
    buf = io.BytesIO()
    np.savez_compressed(buf, header=np.array(json.dumps(header, sort_keys=True)), **arrays)
    _atomic_bytes(path, buf.getvalue())


def load_npz(path: Path) -> tuple[dict, dict]:
    """(header, {key: array}) of an npz written by save_npz (no pickle)."""
    with np.load(path, allow_pickle=False) as z:
        header = json.loads(str(z["header"]))
        return header, {k: z[k] for k in z.files if k != "header"}


def read_header(path: Path) -> dict:
    path = Path(path)
    if path.suffix == ".npz":
        with np.load(path, allow_pickle=False) as z:
            return json.loads(str(z["header"]))
    return read_tsv(path)[0]


def pbwo4_modules(db_dir: str | None = None) -> list[str]:
    """PbWO4 module names in hycal_map.json order (the module axis of every *_mod.npz)."""
    db = Path(db_dir or os.environ.get("PRAD2_DATABASE_DIR", "") or (PYS.parent.parent / "database"))
    return [m["n"] for m in json.loads((db / "hycal_map.json").read_text()) if m["t"] == "PbWO4"]


if __name__ == "__main__":
    json.dump(make_header(None, "", [], None), sys.stdout, indent=1)
    print()
