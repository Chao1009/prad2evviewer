#!/usr/bin/env python3
"""reduce_run.py -- one farm_scan job: one (run type, run) over N_s splits -> the D6 reductions.

Inputs   evio splits prad_0<run>.evio.<NNNNN> of one run (--evio), run type --rt (0p73GeV_H2 | 2p24GeV_H2 | 3p49GeV_H2 | empty_0p73 |
         empty_2p24 | empty_3p49 | 3p49GeV_H2_old), PRAD2_DATABASE_DIR and prad2py on the path (job_env.sh).
Steps    1 PR scan per split (pileup_rates.scan, PILEUP_EXOTIC=1), one subprocess per split   -> WORK/pr/run_<run>_s<split>.npz
         2 BM scan per split (energy_resolution_benchmark.scan, subprocess), merged            -> WORK/bm/<bm_rt>/run_<run>.npz
         3 BM report at the control gate with THR_DUMP (energy_resolution_benchmark.report)    -> WORK/report/<bm_rt>/
         4 RF dump per split (rf_time_dump.py, subprocess)                                     -> WORK/rf/<run:06d>_<split:05d>.npz
         5 reducers red_pileup / red_energy / red_time                                         -> OUT/*_mod.npz, *_run.tsv, events.tsv
         WORK/candidates.npz, then OUT/manifest.json last (header + files with size and sha1; its presence = job complete).
Layout   OUT = <out-root>/<rt>/run_<run>/ (small, rsynced), WORK = <work-root>/<rt>/run_<run>/ (hit-level, stays on /volatile).
Re-entrant: every finished step is skipped on a rerun; files are written .part then renamed; a manifest with the same splits and git hash
         ends the job at once ("complete").  A split whose scan crashes (truncated evio) is recorded as failed and the job exits 1 with no manifest.
No threshold, gate or cut is defined here: the analysis modules are imported unchanged, only run-type tables are patched at run time.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fs_io  # noqa: E402

WA, PYS = fs_io.WA, fs_io.PYS
EMPTY = {"empty_0p73": "0p73GeV_H2", "empty_2p24": "2p24GeV_H2", "empty_3p49": "3p49GeV_H2"}
RUN_TYPES = ("0p73GeV_H2", "2p24GeV_H2", "3p49GeV_H2", *EMPTY, "3p49GeV_H2_old")
EXCLUDED_RUNS = (24937,)
EVIO_RE = re.compile(r"prad_0*(\d+)\.evio\.(\d+)$")


def analysis_rts(rt: str) -> tuple[str, str]:
    """(PR run type, BM run type) of a job run type."""
    if rt in EMPTY:
        return EMPTY[rt], EMPTY[rt]
    if rt == "3p49GeV_H2_old":
        return "3p49GeV_H2", "3p49GeV_H2_old"
    if rt in RUN_TYPES:
        return rt, rt
    raise ValueError(f"unknown run type {rt!r}")


def parse_evio(path: str) -> tuple[int, int]:
    m = EVIO_RE.search(os.path.basename(path))
    if not m:
        raise ValueError(f"{path}: file name must be prad_0<run>.evio.<split>")
    return int(m.group(1)), int(m.group(2))


def sha1_full(p: Path) -> str:
    return hashlib.sha1(Path(p).read_bytes()).hexdigest()


def to_wa_paths() -> None:
    for p in (PYS, WA, WA / "pileup_analysis"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))


# children: one scan per process (a truncated evio can segfault) =====================================================
def child_main(argv: list[str]) -> None:
    """--child pr|bm RUN ANALYSIS_RT OUT EVIO...: the scan of the analysis module with the run type patched in."""
    kind, run, art, out, evios = argv[0], int(argv[1]), argv[2], argv[3], argv[4:]
    os.environ["PILEUP_EXOTIC"] = "1" if kind == "pr" else os.environ.get("PILEUP_EXOTIC", "0")
    to_wa_paths()
    if kind == "pr":
        import pileup_rates as mod
    else:
        import energy_resolution_benchmark as mod
    mod.RUN_TYPE_OF[run] = art
    mod.scan(out, evios)


def run_child(kind, run, art, out_final: Path, evios, tmp: Path, log: Path) -> tuple[bool, float]:
    """Scan in a subprocess to <tmp>/<name>.part.npz, rename to out_final on success; (ok, wall seconds)."""
    t0 = time.monotonic()
    tmp.mkdir(parents=True, exist_ok=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    part = tmp / (out_final.stem + ".part.npz")
    part.unlink(missing_ok=True)
    env = dict(os.environ, PILEUP_EXOTIC="1") if kind == "pr" else dict(os.environ)
    with open(log, "w") as lf:
        rc = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--child", kind, str(run), art, str(part), *map(str, evios)],
                            stdout=lf, stderr=subprocess.STDOUT, env=env).returncode
    ok = rc == 0 and part.exists()
    if ok:
        out_final.parent.mkdir(parents=True, exist_ok=True)
        os.replace(part, out_final)
    return ok, time.monotonic() - t0


def run_rf(evio: str, rf_dir: Path, log: Path) -> tuple[bool, float]:
    t0 = time.monotonic()
    rf_dir.mkdir(parents=True, exist_ok=True)
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w") as lf:
        rc = subprocess.run([sys.executable, str(PYS / "rf_time_dump.py"), evio, "--out", str(rf_dir)],
                            stdout=lf, stderr=subprocess.STDOUT).returncode
    return rc == 0, time.monotonic() - t0


# steps ===============================================================================================================
def bm_scan_current(bm_npz: Path, splits) -> bool:
    if not bm_npz.exists():
        return False
    try:
        with np.load(bm_npz, allow_pickle=False) as z:
            return sorted(int(s) for s in z["splits"]) == sorted(splits)
    except Exception:
        return False


# BM scan file keys (energy_resolution_benchmark.scan): equal in every split file / summed / concatenated in split order; h_ev also offset
BM_SAME = ("run", "run_type", "beam_mev", "calib", "dead_modules", "bank", "bank_sha1", "mod_name", "mod_pwo4", "overrides")
BM_SUM = ("n_seen", "n_pass", "n_clip_fallback", "mod_n_base_ref", "mod_n_bad", "mod_n_trunc", "wall_s")
BM_CAT = ("splits", "ev_number", "ev_split", "h_mod", "h_t", "h_e", "h_a", "h_k", "h_apk_raw", "h_apk_par", "h_apk_par0", "h_tcfd")


def bm_merge(parts, out_final: Path, tmp: Path) -> None:
    """The BM scan file of the run from per-split scan files (split order): the arrays of the serial scan over all splits.  Event indices h_ev
    continue across splits (offset by the n_pass of the earlier splits); the serial scan's hit order (event, module, -energy) holds because each
    split's events follow the earlier ones; h_extra is False at a split boundary either way (a split without hits stores h_extra = [False] for
    its 0 hits: cut to its h_ev length; no hit at all: [False], as the serial scan).  wall_s is the sum.  A key without a rule fails."""
    zs = []
    for p in parts:
        with np.load(p, allow_pickle=False) as z:
            zs.append({k: z[k] for k in z.files})
    out = {}
    for k in zs[0]:
        if any(k not in z for z in zs):
            raise KeyError(f"BM split files differ in key {k}")
        if k in BM_SAME:
            if not all(np.array_equal(z[k], zs[0][k]) for z in zs):
                raise ValueError(f"BM split files differ in {k}")
            out[k] = zs[0][k]
        elif k in BM_SUM:
            out[k] = np.asarray(sum((z[k] for z in zs[1:]), zs[0][k]), dtype=zs[0][k].dtype)
        elif k in BM_CAT:
            out[k] = np.concatenate([z[k] for z in zs])
        elif k == "h_extra":
            out[k] = np.concatenate([z[k][:z["h_ev"].size] for z in zs])
            if out[k].size == 0:
                out[k] = np.zeros(1, dtype=zs[0][k].dtype)
        elif k == "h_ev":
            off = np.cumsum([0] + [int(z["n_pass"]) for z in zs[:-1]])
            out[k] = np.concatenate([(z[k].astype(np.int64) + o).astype(z[k].dtype) for z, o in zip(zs, off)])
        else:
            raise KeyError(f"no merge rule for BM key {k}")
    tmp.mkdir(parents=True, exist_ok=True)
    part = tmp / (out_final.stem + ".part.npz")
    np.savez_compressed(part, **out)
    out_final.parent.mkdir(parents=True, exist_ok=True)
    os.replace(part, out_final)


def calib_flags(skips) -> dict:
    """Manifest flags from BM.CALIB_SKIPS: poscorr / gains = ok | skipped / unity (the in-sample calibration) | skipped_oos / unity_oos (only an
    out-of-sample half)."""
    out = {}
    for what, bad in (("poscorr", "skipped"), ("gains", "unity")):
        ins = {w for k, w, _ in skips if k == what}
        out[what] = bad if True in ins else f"{bad}_oos" if ins else "ok"
    return out


def bm_report(bm_dir: Path, report_root: Path, bm_rt: str, procs: int, log) -> bool:
    """BM.report at the control gate (gates = [] -> CONTROL_GATE[rt], as the CLI) with THR_DUMP and PC_SPARSE_SKIP; False (logged) if it fails
    on sparse data.  A failed pool task or a dead worker (BM.WorkerError) is not sparse data: it propagates (the job fails at once).  The
    calibration flags (calib_flags) go to <report>/calib_flags.json."""
    to_wa_paths()
    import energy_resolution_benchmark as BM
    BM.THR_DUMP = True
    BM.PC_SPARSE_SKIP = True                             # too few e-p clusters for a position-correction map: uncorrected, flagged
    BM.NPROC = max(1, procs)
    BM.CALIB_SKIPS.clear()
    try:
        BM.report(str(bm_dir), [], report_root)
    except BM.WorkerError:
        raise
    except (Exception, SystemExit) as e:                 # sparse e-p data of an empty target: the reducers label the rows
        log(f"[warn] BM.report failed for {bm_rt}: {type(e).__name__}: {e}")
        return False
    flags = calib_flags(BM.CALIB_SKIPS)
    fs_io._atomic_bytes(report_root / bm_rt / "calib_flags.json", json.dumps(flags, sort_keys=True).encode())
    return True


def merge_events(ev_rows, wall: dict, extra_total: dict) -> list[dict]:
    """Per-split rows (reducer counters + wall_*_s) and a total row (sums of numeric counters, elementwise for lists)."""
    rows = []
    for r in ev_rows:
        r = dict(r)
        s = int(r["split"])
        r.update({f"wall_{k}_s": wall.get(k, {}).get(str(s)) for k in ("pr", "rf")})
        rows.append(r)
    cols = []
    for r in rows:
        cols += [k for k in r if k not in cols and k != "split"]
    tot = {"split": "total"}
    for k in cols:
        vals = [r[k] for r in rows if r.get(k) not in (None, "")]
        if vals and all(isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool) for v in vals):
            tot[k] = sum(vals)
        elif vals and all(isinstance(v, (list, tuple, np.ndarray)) for v in vals) and len({len(v) for v in vals}) == 1:
            tot[k] = list(np.sum(np.array(vals), axis=0))
    for k in ("run", "rt", "analysis_rt"):              # identifiers, not counters
        if rows and k in rows[0]:
            tot[k] = rows[0][k]
    tot.update(extra_total)
    return rows + [tot]


def manifest_complete(out: Path, splits, git_hash: str) -> bool:
    mf = out / "manifest.json"
    if not mf.exists():
        return False
    try:
        h = json.loads(mf.read_text())["header"]
        return sorted(h["splits"]) == sorted(splits) and h["git_hash"] == git_hash
    except Exception:
        return False


def load_timing(p: Path) -> dict:
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return {}


def save_timing(p: Path, t: dict) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    part = p.with_name(p.name + ".part")
    part.write_text(json.dumps(t, indent=1, sort_keys=True))
    os.replace(part, p)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rt", required=True, choices=RUN_TYPES)
    ap.add_argument("--run", required=True, type=int)
    ap.add_argument("--evio", required=True, nargs="+")
    ap.add_argument("--out-root", required=True, type=Path)
    ap.add_argument("--work-root", required=True, type=Path)
    ap.add_argument("--runlist", type=Path, default=None)
    ap.add_argument("--n-s", type=int, default=10)
    ap.add_argument("--tag", default="")
    ap.add_argument("--scan-only", action="store_true", help="stop after the scan steps (no reducers, no manifest)")
    ap.add_argument("--workers", type=int, default=1, help="parallel per-split PR scans, RF dumps and BM scans; BM report processes")
    a = ap.parse_args(argv)

    if a.run in EXCLUDED_RUNS:
        sys.exit(f"[ERROR] run {a.run} is excluded")
    parsed = [parse_evio(f) for f in a.evio]
    if {r for r, _ in parsed} != {a.run}:
        sys.exit(f"[ERROR] evio files {[os.path.basename(f) for f in a.evio]} do not all belong to run {a.run}")
    order = sorted(range(len(parsed)), key=lambda i: parsed[i][1])
    evios = [str(a.evio[i]) for i in order]
    splits = [parsed[i][1] for i in order]
    pr_rt, bm_rt = analysis_rts(a.rt)
    out, work = a.out_root / a.rt / f"run_{a.run}", a.work_root / a.rt / f"run_{a.run}"
    log = lambda s: print(s, flush=True)  # noqa: E731
    gh = fs_io.git_info()[0]
    if manifest_complete(out, splits, gh):
        log(f"[reduce_run] {a.rt} run {a.run}: complete ({out / 'manifest.json'})")
        return 0

    tpath = work / "logs" / "timing.json"
    timing = load_timing(tpath)                                     # {step: {split or "run": seconds}}
    t_job = time.monotonic()
    pr_dir, bm_dir, rf_dir = work / "pr", work / "bm" / bm_rt, work / "rf"
    report_root, tmp, logs = work / "report", work / "tmp", work / "logs"
    pr_file = lambda s: pr_dir / f"run_{a.run}_s{s}.npz"                       # noqa: E731
    rf_file = lambda s: rf_dir / f"{a.run:06d}_{s:05d}.npz"                    # noqa: E731
    bm_npz = bm_dir / f"run_{a.run}.npz"
    bm_part = lambda s: work / "bm_parts" / bm_rt / f"run_{a.run}_s{s}.npz"   # noqa: E731  per-split BM scans (outside bm_dir: the report reads every *.npz there)
    failed = []

    def per_split(step, todo_fn, work_fn):
        todo = [(s, f) for s, f in zip(splits, evios) if not todo_fn(s)]
        log(f"[{step}] {len(splits) - len(todo)} of {len(splits)} splits done, {len(todo)} to run")
        t0 = time.monotonic()
        with ThreadPoolExecutor(max_workers=max(1, a.workers)) as ex:
            res = list(ex.map(lambda sf: (sf[0],) + work_fn(*sf), todo))
        for s, ok, w in res:
            log(f"[{step}] split {s:05d}: {'ok' if ok else 'FAILED'} {w:.0f} s")
            if ok:
                timing.setdefault(step, {})[str(s)] = w
            else:
                failed.append((step, s))
        save_timing(tpath, timing)
        return time.monotonic() - t0

    per_split("pr", lambda s: pr_file(s).exists(),
              lambda s, f: run_child("pr", a.run, pr_rt, pr_file(s), [f], tmp, logs / f"pr_{s:05d}.log"))
    per_split("rf", lambda s: rf_file(s).exists(), lambda s, f: run_rf(f, rf_dir, logs / f"rf_{s:05d}.log"))
    if failed:
        log(f"[reduce_run] FAILED splits {failed}: no manifest")
        return 1

    if bm_scan_current(bm_npz, splits):
        log(f"[bm] scan present: {bm_npz}")
    else:                                                           # one BM scan per split (--workers in parallel), merged into the run file
        (report_root / bm_rt / ".report_done").unlink(missing_ok=True)   # a new BM scan invalidates the report
        t0 = time.monotonic()
        per_split("bm_split", lambda s: bm_part(s).exists(),
                  lambda s, f: run_child("bm", a.run, bm_rt, bm_part(s), [f], tmp, logs / f"bm_{s:05d}.log"))
        if failed:
            log(f"[reduce_run] FAILED splits {failed}: no manifest (a BM split scan that dies without an error in its log, "
                f"logs/bm_<split>.log, was most likely killed for memory: sacct State OUT_OF_MEMORY / MaxRSS near the -ram limit)")
            return 1
        bm_merge([bm_part(s) for s in splits], bm_npz, tmp)
        for s in splits:
            bm_part(s).unlink(missing_ok=True)                      # merged: the split files are not read again
        w = time.monotonic() - t0
        log(f"[bm] scan ok {w:.0f} s ({len(splits)} splits merged)")
        timing.setdefault("bm", {})["run"] = w
        save_timing(tpath, timing)

    # the parent's report and time reducer call BM.clusterers, which reads RUN_TYPE_OF (log weight per run type): patch it as the scan child does
    to_wa_paths()
    import energy_resolution_benchmark as BM
    BM.RUN_TYPE_OF[a.run] = bm_rt
    report_dir = report_root / bm_rt
    done = report_dir / ".report_done"
    if done.exists() and (report_dir / "thr_clusters.npz").exists():
        log(f"[report] present: {report_dir}")
    else:
        t0 = time.monotonic()
        ok = bm_report(bm_dir, report_root, bm_rt, a.workers, log)
        timing.setdefault("report", {})["run"] = time.monotonic() - t0
        if ok:
            done.parent.mkdir(parents=True, exist_ok=True)
            done.write_text("ok\n")
        save_timing(tpath, timing)
        log(f"[report] {'ok' if ok else 'failed (continuing)'} {timing['report']['run']:.0f} s")

    if a.scan_only:
        log(f"[reduce_run] scan steps done; wall s by step {timing}")
        return 0

    # reducers
    sys.path.insert(0, str(HERE))
    import red_energy, red_pileup, red_time                           # noqa: E401
    t0 = time.monotonic()
    pr_map = {s: pr_file(s) for s in splits}
    pu = red_pileup.pileup_reduce(pr_map, a.run, a.rt)
    en_mod, en_rows = red_energy.energy_reduce(report_dir, a.run, a.rt)
    shutil.rmtree(report_root / "ct_cache", ignore_errors=True)   # ts_common writes its cluster cache non-atomically: never reuse it
    tm_mod, tm_rows = red_time.time_reduce(bm_npz, rf_dir, report_dir, a.run, a.rt, splits)
    timing.setdefault("reduce", {})["run"] = time.monotonic() - t0
    save_timing(tpath, timing)

    rl = a.runlist
    hdr = fs_io.make_header(a.run, a.rt, splits, a.n_s, rl.name if rl else "", fs_io.sha256_file(rl) if rl and rl.exists() else "",
                            a.tag, analysis_rt=bm_rt if bm_rt == pr_rt else f"PR {pr_rt} / BM {bm_rt}")
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    fs_io.save_npz(out / "pileup_mod.npz", hdr, **pu["mod"])
    fs_io.save_npz(out / "energy_mod.npz", hdr, **en_mod)
    fs_io.write_tsv(out / "energy_run.tsv", hdr, en_rows)
    fs_io.save_npz(out / "time_mod.npz", hdr, **tm_mod)
    fs_io.write_tsv(out / "time_run.tsv", hdr, tm_rows)
    totals = {f"wall_{k}_s": timing.get(k, {}).get("run") for k in ("bm", "report", "reduce")}
    totals["wall_job_s"] = time.monotonic() - t_job
    fs_io.write_tsv(out / "events.tsv", hdr, merge_events(pu["events"], timing, totals))
    fs_io.save_npz(work / "candidates.npz", hdr, **pu["candidates"])
    names = ["pileup_mod.npz", "energy_mod.npz", "energy_run.tsv", "time_mod.npz", "time_run.tsv", "events.tsv"]
    files = {n: dict(size=(out / n).stat().st_size, sha1=sha1_full(out / n)) for n in names}
    try:                                                            # calibration flags of the report (absent: report failed or older than the flags)
        flags = json.loads((report_dir / "calib_flags.json").read_text()) if done.exists() else {"report": "failed"}
    except (OSError, ValueError):
        flags = {"report": "unknown"}
    fs_io._atomic_bytes(out / "manifest.json", json.dumps(dict(header=hdr, files=files, calib=flags), indent=1, sort_keys=True).encode())
    wall = {k: round(sum(v.values()), 1) for k, v in timing.items()}
    log(f"[reduce_run] {a.rt} run {a.run}: {len(splits)} splits complete, {sum(f['size'] for f in files.values()) / 1e6:.2f} MB in {out}; "
        f"wall s by step (sum over splits) {wall}")
    return 0


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        child_main(sys.argv[2:])
    else:
        sys.exit(main())
