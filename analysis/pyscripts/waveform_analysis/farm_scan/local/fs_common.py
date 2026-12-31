#!/usr/bin/env python3
"""fs_common.py -- shared helpers of the farm_scan local tools (package F3): loading a fetched out tree, provenance checks, sums over runs,
Wilson wrapper, naming and the provenance header of every table.

Inputs : <out tree> = <out>/<rt>/run_<run>/{energy_mod.npz, energy_run.tsv, time_mod.npz, time_run.tsv, pileup_mod.npz, events.tsv, manifest.json}
         and optional stage-2 chunks <out>/<rt>/report_<K>/{energy_mod.npz, energy_run.tsv, manifest.json}.  A run directory without
         manifest.json is incomplete (job not finished): skipped and listed.
Outputs: none by itself (library).  Tables are named farm_scan_<rt>[_<kind>]_<YYYYMMDD>.{tsv,pdf} and carry an fs_io header (runs, runlist name
         and sha256, tag, job git hash as job_git_hash / job_git_dirty, local code git hash as git_hash).
Provenance rule: the runs of one run type must carry one runlist_sha256 and one git_hash (ProvenanceError otherwise); git_dirty runs only warn.
  Opt-in --allow-mixed-provenance (reruns after a code or runlist change, stage-2 chunks of another commit): warns, and the header records
  mixed_provenance = {key: {value[:12]: [labels]}}.
No threshold is defined here: Wilson interval (exotic_p4_module_rates.wilson, 68 %) and SMALL_N (exotic_p12_rates_vs_energy) are imported.
"""
from __future__ import annotations

import datetime
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
FS = HERE.parent
sys.path.insert(0, str(FS / "job"))
import fs_io  # noqa: E402

WA = fs_io.WA
CACHE = HERE / "cache"
WATCH = ("W335", "W613", "W307", "W457", "W398")         # D9: explicit rows in every per-module table, never masked
AXIS_MAJORITY = False   # set by --axis-majority (3.49 GeV: runs 24529-24532 are at 3488.4 MeV, the rest 3485.4 MeV)
ALLOW_MIXED = False     # set by --allow-mixed-provenance (reruns and stage-2 chunks made by a later commit / runlist version: warn, record, do not refuse)
CHECKED = {"modules", "ep_mod", "edges_mod", "edges_pool", "kE", "kS", "slice_edges", "edges", "p_meas"}   # identical over runs, not summed
NAN = float("nan")


class ProvenanceError(Exception):
    """Runs of one run type disagree in runlist_sha256 / git_hash, or an axis of the arrays to sum differs."""


def analysis():
    """Imports of the reused analysis code (D5): returns (p4, p12, BM, K) = exotic_p4_module_rates, exotic_p12_rates_vs_energy,
    energy_resolution_benchmark, ct_common."""
    os.environ.setdefault("PILEUP_EXOTIC", "1")
    for p in (WA / "pileup_analysis" / "exotic_events", WA / "pileup_analysis", WA, WA / "cluster_time", WA / "timing_states"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    import exotic_p4_module_rates as p4
    import exotic_p12_rates_vs_energy as p12
    import energy_resolution_benchmark as BM
    import ct_common as K
    return p4, p12, BM, K


def fl(v) -> float:
    """TSV string -> float (NaN for empty / unparsable)."""
    try:
        return float(v)
    except (TypeError, ValueError):
        return NAN


def today() -> str:
    return datetime.date.today().strftime("%Y%m%d")


def out_name(rt: str, kind: str, ext: str, date: str | None = None) -> str:
    return f"farm_scan_{rt}{'_' + kind if kind else ''}_{date or today()}.{ext}"


def modules() -> list[str]:
    return fs_io.pbwo4_modules()


def watch_flags(mods) -> np.ndarray:
    w = np.isin(np.asarray(mods).astype(str), WATCH)
    if int(w.sum()) != len(WATCH):
        raise ProvenanceError(f"watch-list modules missing from the module axis: found {int(w.sum())} of {len(WATCH)}")
    return w


# ---------------------------------------------------------------------------------------------------------------- Wilson rates
def wilson_pct(c, n):
    """(pct, lo, hi) in percent of c / n with the 68 % Wilson interval (exotic_p4_module_rates.wilson); arrays or scalars; NaN where n <= 0
    or c > n (not a binomial proportion)."""
    c, n = np.asarray(c, float), np.asarray(n, float)
    lo, hi = analysis()[0].wilson(np.minimum(c, np.maximum(n, 1.0)), n)
    ok = (n > 0) & (c <= n)
    f = lambda a: np.where(ok, 100.0 * np.asarray(a, float), NAN)   # noqa: E731
    out = (f(c / np.maximum(n, 1.0)), f(lo), f(hi))
    return out if out[0].ndim else tuple(float(x) for x in out)


def rate_cols(name: str, c, n) -> dict:
    """{<name>_n, <name>_pct, <name>_lo, <name>_hi} (arrays) for counts c over n."""
    pct, lo, hi = wilson_pct(c, n)
    return {f"{name}_n": np.asarray(c), f"{name}_pct": pct, f"{name}_lo": lo, f"{name}_hi": hi}


def table_rows(cols: dict, size: int) -> list[dict]:
    """Column arrays (scalars broadcast) -> list of row dicts of length size; numpy scalars become Python numbers."""
    rows = []
    for i in range(size):
        r = {}
        for k, v in cols.items():
            x = v[i] if isinstance(v, (np.ndarray, list, tuple)) else v
            r[k] = x.item() if isinstance(x, np.generic) else x
        rows.append(r)
    return rows


# ---------------------------------------------------------------------------------------------------------------- loading
def _first_header(path: Path) -> dict:
    if path.suffix == ".npz":
        return fs_io.read_header(path)
    with open(path) as f:
        line = f.readline()
    if not line.startswith("# fs_header "):
        raise ProvenanceError(f"{path}: no fs_header line")
    return json.loads(line[len("# fs_header "):])


def calib_text(c) -> str:
    """Manifest calib flags -> 'k=v,...' (sorted); '' when none were recorded."""
    return ",".join(f"{k}={v}" for k, v in sorted(c.items())) if isinstance(c, dict) else ""


def calib_bad(text: str) -> bool:
    """True when the flags say the energy calibration of the run is not the full one: poscorr skipped, gains unity (in sample or out of sample),
    or the report failed.  report=unknown (flag file unreadable) is not bad: the rows exist."""
    return any(x in text.split(",") for x in ("poscorr=skipped", "poscorr=skipped_oos", "gains=unity", "gains=unity_oos", "report=failed"))


def is_complete(d: Path) -> bool:
    return (d / "manifest.json").exists()


def list_rts(out: Path) -> list[str]:
    """Run types of an out tree: directories holding run_<run> (or report_<K>) subdirectories."""
    return sorted(d.name for d in Path(out).iterdir()
                  if d.is_dir() and any(c.is_dir() and c.name.startswith(("run_", "report_")) for c in d.iterdir()))


class RT:
    """The complete runs (and stage-2 chunks) of one run type of an out tree, with the provenance check done."""

    def __init__(self, out: Path, rt: str, quiet: bool = False, chain: str = "v3", layout: str = ""):
        self.out, self.rt = Path(out), rt
        self.chain = "v3" if fs_io.is_ta(rt) else chain          # effective chain of the stage-2 chunks: Ta is always v3 (user decision)
        sfx = "_v4" if self.chain == "v4" else ""
        base = self.out / rt
        self.skipped = sorted(d.name for d in base.glob("run_*") if d.is_dir() and not is_complete(d))
        self.dirs = {}
        for d in sorted(base.glob("run_*")):
            if d.is_dir() and is_complete(d):
                self.dirs[int(d.name[4:])] = d
        self.runs = sorted(self.dirs)
        # v3 and v4 chunks never mix; layouts never mix: layout "" = the default report_<K> (plain number), "c2" / "c8" / "cAll" = report_<layout>_<K> (make_workflow.py --chunk-runs)
        pat = re.compile(rf"report_{re.escape(layout)}_\d+(_v4)?" if layout else r"report_\d+(_v4)?")
        mine = [d for d in sorted(base.glob("report_*")) if d.is_dir() and pat.fullmatch(d.name) and d.name.endswith("_v4") == (sfx == "_v4")]
        self.layout = layout
        self.chunks = {d.name[7:len(d.name) - len(sfx)]: d for d in mine if is_complete(d)}
        self.skipped += sorted(d.name for d in mine if not is_complete(d))
        self.headers = {}
        self.calib = {r: json.loads((d / "manifest.json").read_text()).get("calib") for r, d in self.dirs.items()}   # manifest calib flags (None: not recorded)
        self._check(quiet)
        self._cache = {}

    def _check(self, quiet):
        items = []
        for label, d in [(f"run {r}", d) for r, d in self.dirs.items()] + [(f"chunk {k}", d) for k, d in self.chunks.items()]:
            man = json.loads((d / "manifest.json").read_text())
            self.headers[label] = man["header"]
            items.append((label, man["header"]))
            for fn in man.get("files", {}):
                if fn.endswith((".npz", ".tsv")) and (d / fn).exists():
                    items.append((f"{label}/{fn}", _first_header(d / fn)))
        self.mixed = {}
        for key in ("runlist_sha256", "git_hash"):
            vals = {}
            for label, h in items:
                vals.setdefault(h.get(key), []).append(label)
            if len(vals) > 1 and ALLOW_MIXED:
                self.mixed[key] = {str(v)[:12]: sorted({x.split("/")[0] for x in ls}) for v, ls in vals.items()}
                if not quiet:
                    short = {v: (ls if len(ls) <= 5 else f"{len(ls)} runs / chunks") for v, ls in self.mixed[key].items()}
                    print(f"WARNING rt {self.rt}: --allow-mixed-provenance: {key} differs: {short}", file=sys.stderr)
            elif len(vals) > 1:
                raise ProvenanceError(f"rt {self.rt}: runs carry different {key}: " + "; ".join(
                    f"{v!r} in {', '.join(sorted({x.split('/')[0] for x in ls}))}" for v, ls in vals.items()))
        dirty = sorted({label.split("/")[0] for label, h in items if h.get("git_dirty")})
        if dirty and not quiet:
            print(f"WARNING rt {self.rt}: git_dirty is true for {', '.join(dirty)} (code differs from the committed hash)", file=sys.stderr)
        if self.skipped and not quiet:
            print(f"rt {self.rt}: skipped (no manifest.json, job incomplete): {', '.join(self.skipped)}", file=sys.stderr)
        h0 = items[0][1] if items else {}
        self.job = dict(runlist_name=h0.get("runlist_name", ""), runlist_sha256=h0.get("runlist_sha256", ""),
                        job_git_hash=h0.get("git_hash", ""), job_git_dirty=bool(dirty), n_s=h0.get("n_s"))

    def run_splits(self, run) -> list[int]:
        return list(self.headers[f"run {run}"].get("splits", []))

    def run_mod(self, run: int, name: str) -> dict:
        """Arrays of <name>_mod.npz of one run (cached)."""
        k = (run, name)
        if k not in self._cache:
            self._cache[k] = fs_io.load_npz(self.dirs[run] / f"{name}_mod.npz")[1]
        return self._cache[k]

    def merged(self, name: str) -> dict:
        return sum_mods([self.run_mod(r, name) for r in self.runs], f"{self.rt} {name}")

    def stage2_merged(self):
        """Sum of the stage-2 energy_mod.npz over chunks, or None."""
        if not self.chunks:
            return None
        return sum_mods([fs_io.load_npz(d / "energy_mod.npz")[1] for d in self.chunks.values()], f"{self.rt} stage 2 energy")

    def rows(self, name: str) -> list[dict]:
        """Rows of <name>.tsv of all runs, strings, with run and rt as the first columns (run from the directory)."""
        out = []
        for r in self.runs:
            for row in fs_io.read_tsv(self.dirs[r] / f"{name}.tsv")[1]:
                out.append({"run": r, "rt": self.rt, **{k: v for k, v in row.items() if k not in ("run", "rt")}})
        return out

    def stage2_rows(self) -> list[dict]:
        """Rows of the stage-2 energy_run.tsv of all chunks, strings, with chunk and rt first (kept separate from the job rows)."""
        out = []
        for k, d in self.chunks.items():
            for row in fs_io.read_tsv(d / "energy_run.tsv")[1]:
                out.append({"chunk": k, "rt": self.rt, **{q: v for q, v in row.items() if q not in ("chunk", "rt")}})
        return out

    def header(self, tag: str, kind: str, **extra) -> dict:
        return fs_io.make_header(None, self.rt, [], self.job["n_s"], self.job["runlist_name"], self.job["runlist_sha256"], tag,
                                 table=kind, runs=self.runs, run_splits={str(r): self.run_splits(r) for r in self.runs},
                                 stage2_chunks=sorted(self.chunks), skipped_runs=self.skipped, job_git_hash=self.job["job_git_hash"],
                                 job_git_dirty=self.job["job_git_dirty"], **({"mixed_provenance": self.mixed} if self.mixed else {}), **extra)


def _is_empty(m: dict) -> bool:
    return "edges_mod" in m and m["edges_mod"].size == 0     # energy reducer's labelled no_ep result: zero-width histograms


def sum_mods(mods: list[dict], what: str = "") -> dict:
    """Sum of additive *_mod arrays over runs.  Axes (modules, edges, E'_M, kE, kS, slice edges) must be identical (ProvenanceError);
    empty energy results (no_ep, zero-width histograms) contribute nothing unless every run is empty."""
    if not mods:
        return {}
    ref = mods[0]
    for m in mods[1:]:
        if set(m) != set(ref):
            raise ProvenanceError(f"{what}: runs carry different keys")
    live = [m for m in mods if not _is_empty(m)] or [ref]
    if AXIS_MAJORITY and len(live) > 1:        # runs with another beam energy carry other E'_M / E-axis scales (kE, kS): sum only the majority axis group
        sig = [b"".join(np.asarray(m[k]).tobytes() for k in sorted(CHECKED & set(m))) for m in live]
        cnt = {g: sig.count(g) for g in set(sig)}
        top = max(cnt, key=cnt.get)
        if sum(1 for v in cnt.values() if v == cnt[top]) > 1:
            raise ProvenanceError(f"{what}: --axis-majority: no unique majority axis group (sizes {sorted(cnt.values())})")
        if cnt[top] < len(live):
            print(f"[sum_mods] {what}: --axis-majority keeps {sig.count(top)} of {len(live)} runs (others carry different axes)", file=sys.stderr)
            live = [m for m, g in zip(live, sig) if g == top]
    out = {}
    for k in ref:
        if k in CHECKED:
            vals = [m[k] for m in (mods if k == "modules" else live)]
            for v in vals[1:]:
                if not np.array_equal(vals[0], v, equal_nan=v.dtype.kind == "f"):
                    raise ProvenanceError(f"{what}: axis {k!r} differs between runs")
            out[k] = vals[0]
        else:
            out[k] = np.sum([m[k] for m in live], axis=0)
    return out


def layouts(out: Path, rt: str) -> list[str]:
    """Stage-2 layouts present for rt: '' (default report_<K>) and the c<N> / cAll of report_c<N>_<K>[_v4] directories."""
    found = set()
    for d in (Path(out) / rt).glob("report_*"):
        m = re.fullmatch(r"report_(c\d+|cAll)_\d+(_v4)?", d.name)
        found.add(m.group(1) if m else ("" if re.fullmatch(r"report_\d+(_v4)?", d.name) else None))
    return sorted(x for x in found if x is not None)


def load_all(out: Path, quiet: bool = False, chain: str = "v3") -> list[RT]:
    """Every run type of the out tree that has at least one complete run or chunk (chain: which stage-2 chunks, see RT)."""
    rts = [RT(out, rt, quiet, chain) for rt in list_rts(out)]
    return [r for r in rts if r.runs or r.chunks]


def write_table(out_dir: Path, rt: RT, tag: str, kind: str, rows: list[dict], columns=None, date: str | None = None, **hextra) -> Path:
    p = Path(out_dir) / out_name(rt.rt, kind, "tsv", date)
    fs_io.write_tsv(p, rt.header(tag, kind, **hextra), rows, columns)
    return p


def read_table(out_dir: Path, rt: str, kind: str, date: str | None = None) -> list[dict]:
    """Rows (strings) of the newest farm_scan_<rt>_<kind>_<date>.tsv in out_dir (the given date when set)."""
    pat = out_name(rt, kind, "tsv", date or "*")
    hits = sorted(Path(out_dir).glob(pat))
    if not hits:
        raise FileNotFoundError(f"{Path(out_dir) / pat}: run the tool that writes the {kind} table first")
    return fs_io.read_tsv(hits[-1])[1]


def cli_args(doc: str, extra=None, chain: bool = False):
    import argparse
    ap = argparse.ArgumentParser(description=doc.split("\n")[0])
    ap.add_argument("out_tree", type=Path, help="fetched out tree <out>/<rt>/run_<run>/ (e.g. FS/out/<tag>)")
    ap.add_argument("--tag", default=None, help="tag of the products (default: name of the out tree directory)")
    ap.add_argument("--out-dir", type=Path, default=None, help="products directory (default FS/local/cache/<tag>/; FS/ for the real products)")
    if chain:
        ap.add_argument("--chain", choices=("v3", "v4"), default="v3", help="stage-2 chain (v4: report_<K>_v4 chunks, products tagged _v4; Ta stays v3)")
    ap.add_argument("--axis-majority", action="store_true", help="sum the additive *_mod arrays only over the runs sharing the most common axes "
                                                                 "(beam-energy steps change E'_M and the E axis scale); default: refuse")
    ap.add_argument("--allow-mixed-provenance", action="store_true", help="accept runs / chunks of one run type with different runlist_sha256 or git_hash "
                                                                          "(warns; recorded in the header as mixed_provenance); default: refuse")
    if extra:
        extra(ap)
    a = ap.parse_args()
    global AXIS_MAJORITY, ALLOW_MIXED
    AXIS_MAJORITY, ALLOW_MIXED = a.axis_majority, a.allow_mixed_provenance
    a.chain = getattr(a, "chain", "v3")
    a.tag = (a.tag or Path(a.out_tree).resolve().name) + ("_v4" if a.chain == "v4" else "")
    a.out_dir = a.out_dir or CACHE / a.tag
    return a
