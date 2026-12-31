#!/usr/bin/env python3
"""make_workflow.py -- generate the swif2 workflows of farm_scan from the run lists and the /mss split listing (plan D3, D4, D13).

Inputs: farm_config.sh (sourced by bash; run types, run lists, resources, roots), the run list of each run type, and the split listing
(`ls $FS_MSS_ROOT/prad_0<run>/` on the farm, or --listing-file: lines `prad_0<run>.evio.<NNNNN>`, e.g. a fake listing for dry runs).
Outputs under --out-dir (default submit/generated/<tag>/): jobs_<rt>_<tag>.tsv (run, n_avail, splits, mss paths) and swif2_<rt>_<tag>.sh
(stage 1: workflow farm_scan_<rt>_<tag>, one add-job per run with one -input per split); with --stage 2 jobs_report_<rt>_<tag>.tsv and
swif2_report_<rt>_<tag>.sh (workflow farm_report_<rt>_<tag>, one job per chunk of FS_STAGE2_CHUNK runs, a 1-run tail joined to the previous chunk, to be submitted after stage 1);
--stage 2 --chunk-runs N|all (N runs per job, 0 or "all" = the whole run type in one job) adds a layout tag so that layouts never collide:
workflow farm_report_<rt>_c<N>_<tag> (cAll for the whole run type), jobs fr_<rt>_c<N>_<k>, script swif2_report_<rt>_c<N>_<tag>.sh, jobs_report_<rt>_c<N>_<tag>.tsv, chunk
id c<N>_<k> (farm_stage2.sh --chunk), outputs OUT/<rt>/report_c<N>_<k>/ and WORK/<rt>/report_c<N>_<k>/, log fr_<rt>_c<N>_<k>.log; -ram and -time of each job come
from its run count (farm_config.sh fs_stage2_ram_mb / fs_stage2_time).  Without --chunk-runs the names above and FS_STAGE2_CHUNK / FS_RAM_STAGE2 are unchanged.
--stage 2 --chain v4 names them jobs_report_<rt>_v4_<tag>.tsv, swif2_report_<rt>_v4_<tag>.sh, workflow farm_report_<rt>_v4_<tag>, jobs fr_<rt>_<k>_v4,
and passes --chain v4 to farm_stage2.sh (output OUT/<rt>/report_<k>_v4/; the v3 names and outputs are unchanged); with a layout the v4 mark follows the layout:
..._<rt>_c<N>_v4_<tag>, fr_<rt>_c<N>_<k>_v4, report_c<N>_<k>_v4.
--dry-run writes the files, prints the script and never calls swif2.  Without it the config must have no SET_ME and the scripts are run.
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FS = HERE.parent
CONFIG = FS / "farm_config.sh"
SWIF2_NOTE = "# every swif2 option below: confirm with swif2 add-job -help (F0)"
FILE_RE = re.compile(r"prad_0*(\d+)\.evio\.(\d+)$")


def load_config(path: Path = CONFIG) -> dict[str, str]:
    """Source the config in bash and return the FS_* variables."""
    out = subprocess.run(["env", "-i", f"PATH={os.environ['PATH']}", f"HOME={os.environ.get('HOME', '/')}", "bash", "-c",
                          'set -a; source "$1"; env -0', "_", str(path)], check=True, capture_output=True, text=True).stdout
    kv = (item.split("=", 1) for item in out.split("\0") if "=" in item)
    return {k: v for k, v in kv if k.startswith("FS_")}


def read_runlist(path: Path, skip_tags=()) -> list[int]:
    runs, skipped = [], []
    for line in Path(path).read_text().splitlines():
        f = line.split()
        if not f or f[0].startswith("#"):
            continue
        if len(f) > 1 and f[1] in skip_tags:
            skipped.append((f[0], f[1]))
            continue
        runs.append(int(f[0]))
    if skipped:
        tags = ",".join(sorted({t for _, t in skipped}))
        sys.stderr.write(f"note: {len(skipped)} runs skipped by tag(s) {tags} ({skipped[0][0]}..{skipped[-1][0]}) from {path}; use --skip-tags '' to include\n")
    return runs


def splits_for(n_splits: int, n_s: int) -> list[int]:
    """Indices into the sorted split listing: i * n_splits // n_s for i < n_s; all of them if there are fewer than n_s."""
    if n_splits <= n_s:
        return list(range(n_splits))
    return [i * n_splits // n_s for i in range(n_s)]


def read_listing_file(path: Path) -> dict[int, list[int]]:
    """{run: sorted split numbers} from a file of evio file names (any directory prefix)."""
    out: dict[int, list[int]] = {}
    for line in Path(path).read_text().splitlines():
        m = FILE_RE.search(line.strip())
        if m:
            out.setdefault(int(m.group(1)), []).append(int(m.group(2)))
    return {r: sorted(set(s)) for r, s in out.items()}


def list_mss(mss_root: str, run: int) -> list[int]:
    p = subprocess.run(["ls", f"{mss_root}/prad_0{run}"], capture_output=True, text=True)
    if p.returncode:
        raise SystemExit(f"cannot list {mss_root}/prad_0{run}: {p.stderr.strip()}")
    return sorted(int(m.group(2)) for m in map(FILE_RE.search, p.stdout.split()) if m)


def mss_path(cfg: dict, run: int, split: int) -> str:
    return f"{cfg['FS_MSS_ROOT']}/prad_0{run}/prad_0{run}.evio.{split:05d}"


def pick_splits(avail: list[int], n_s: int) -> list[int]:
    return [avail[i] for i in splits_for(len(avail), n_s)]


def swif_log_opts(cfg: dict) -> str:
    """-stdout/-stderr from FS_SWIF_LOG.  The farm's sbatch filter accepts only /dev/null or /farm_out/... (a /volatile path fails at launch):
    default /dev/null (the job writes its own log under work/logs, see job/job_log.sh); "" = omit the flags (swif's /farm_out default)."""
    v = cfg.get("FS_SWIF_LOG", "/dev/null")
    if v == "":
        return ""
    if v != "/dev/null" and not v.startswith("/farm_out/"):
        raise SystemExit(f"FS_SWIF_LOG must be /dev/null, '' or a path starting /farm_out/ (got {v!r})")
    return f" -stdout {v} -stderr {v}" if v == "/dev/null" else f" -stdout {v}.out -stderr {v}.err"


def common_opts(cfg: dict, name: str, ram: str, disk: str, time: str, cores: int | str = 1) -> str:
    return (f"-account {cfg['FS_ACCOUNT']} -partition {cfg['FS_PARTITION']} -cores {cores} -ram {ram} -disk {disk} -time {time} "
            f"-name {name}{swif_log_opts(cfg)}")


def stage1_script(cfg: dict, rt: str, jobs: list[tuple[int, list[int]]], runlist_name: str, suffix: str) -> str:
    wf = f"farm_scan_{rt}_{cfg['FS_TAG']}{suffix}"
    farm_dir = f"{cfg['FS_CHECKOUT']}/waveform_analysis/farm_scan"
    ram, disk, time = (cfg[f"FS_{k}_{rt}"] for k in ("RAM", "DISK", "TIME"))
    L = ["#!/bin/bash", "set -euo pipefail", SWIF2_NOTE,
         f"swif2 create -workflow {wf} 2>/dev/null || true      # fine if it already exists"]
    for run, spl in jobs:
        name = f"fs_{rt}_{run}{suffix}"
        inputs = " ".join(f"-input prad_0{run}.evio.{s:05d} mss:{mss_path(cfg, run, s)}" for s in spl)
        cmd = (f"bash {farm_dir}/job/farm_job.sh --rt {rt} --run {run} --splits {','.join(str(s) for s in spl)} "
               f"--runlist {farm_dir}/runlists/{runlist_name} --n-s {cfg['FS_NS']} "
               f"--workers {cfg['FS_CORES']}")
        L.append(f"swif2 add-job -workflow {wf} {common_opts(cfg, name, ram, disk, time, cfg['FS_CORES'])} {inputs} {cmd}")
    mc = cfg.get("FS_MAX_CONCURRENT", "")
    L.append(f"swif2 run -workflow {wf}" + (f" -maxconcurrent {mc}" if mc else ""))
    return "\n".join(L) + "\n"


def stage2_resources(n_runs: int, config: Path = CONFIG) -> tuple[str, str]:
    """(-ram, -time) of a stage-2 job of n_runs runs: fs_stage2_ram_mb / fs_stage2_time of farm_config.sh (one source of the rule)."""
    p = subprocess.run(["bash", "-c", 'source "$1"; echo "$(fs_stage2_ram_mb "$2")MB"; fs_stage2_time "$2"', "_", str(config), str(n_runs)],
                       check=True, capture_output=True, text=True)
    ram, time = p.stdout.split()
    return ram, time


def layout_tag(chunk_runs: int | None) -> str:
    """Layout tag of --chunk-runs: '' (default layout, legacy names), 'c<N>', or 'cAll' for the whole run type (0 / 'all')."""
    if chunk_runs is None:
        return ""
    return "cAll" if chunk_runs == 0 else f"c{chunk_runs}"


def chunk_runs_arg(v: str) -> int:
    if v.lower() == "all":
        return 0
    if not v.isdigit():
        raise argparse.ArgumentTypeError(f"--chunk-runs: a positive integer, 0 or 'all' (got {v!r})")
    return int(v)


def stage2_chunks(runs: list[int], k: int) -> list[list[int]]:
    """Chunks of k runs (k 0: all runs in one); a 1-run tail joins the previous chunk (a 1-run report reproduces the job rows, HOWTORUN 6)."""
    k = k or max(len(runs), 1)
    chunks = [runs[i:i + k] for i in range(0, len(runs), k)]
    if k >= 2 and len(chunks) > 1 and len(chunks[-1]) == 1:
        chunks[-2:] = [chunks[-2] + chunks[-1]]
    return chunks


def stage2_script(cfg: dict, rt: str, chunks: list[list[int]], suffix: str, chain: str = "v3", layout: str = "") -> str:
    """layout '' = default names and FS_RAM_STAGE2 / FS_TIME_STAGE2; 'c<N>' / 'cAll' = layout names and per-job resources of the run count."""
    cs = "_v4" if chain == "v4" else ""
    lt = f"_{layout}" if layout else ""
    wf = f"farm_report_{rt}{lt}{cs}_{cfg['FS_TAG']}{suffix}"
    farm_dir = f"{cfg['FS_CHECKOUT']}/waveform_analysis/farm_scan"
    L = ["#!/bin/bash", "set -euo pipefail", SWIF2_NOTE,
         f"swif2 create -workflow {wf} 2>/dev/null || true", "# submit only after the stage-1 workflow has finished"]
    for k, runs in enumerate(chunks):
        name = f"fr_{rt}{lt}_{k}{cs}{suffix}"
        ram, time = stage2_resources(len(runs)) if layout else (cfg["FS_RAM_STAGE2"], cfg["FS_TIME_STAGE2"])
        opts = common_opts(cfg, name, ram, cfg["FS_DISK_STAGE2"], time)
        cid = f"{layout}_{k}" if layout else str(k)
        L.append(f"swif2 add-job -workflow {wf} {opts} bash {farm_dir}/job/farm_stage2.sh --rt {rt} --chunk {cid} "
                 f"--runs {','.join(str(r) for r in runs)}" + (" --chain v4" if chain == "v4" else ""))
    L.append(f"swif2 run -workflow {wf}")
    return "\n".join(L) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--rt", nargs="+", help="run types (default FS_RUN_TYPES)")
    ap.add_argument("--runlist", type=Path, help="run list file replacing FS_RUNLIST_<rt> (use with one --rt)")
    ap.add_argument("--runs", help="comma-separated runs: restrict the run list to these")
    ap.add_argument("--listing-file", type=Path, help="file of evio names instead of `ls` on /mss")
    ap.add_argument("--nsplits", type=int, help="splits per run (default FS_NS)")
    ap.add_argument("--all-splits", action="store_true", help="every split of each run")
    ap.add_argument("--skip-tags", help="space-separated tags to skip (default FS_SKIP_TAGS; '' skips none)")
    ap.add_argument("--stage", type=int, choices=(1, 2), default=1)
    ap.add_argument("--chain", choices=("v3", "v4"), default="v3", help="stage 2 only: energy chain of the report (v4 -> report_<k>_v4, own workflow)")
    ap.add_argument("--chunk-runs", type=chunk_runs_arg, default=None, metavar="N|all",
                    help="stage 2 only: runs per job overriding FS_STAGE2_CHUNK (0 or 'all' = whole run type in one job); names get the layout tag c<N> / cAll, "
                         "-ram / -time follow the run count (farm_config.sh fs_stage2_ram_mb / fs_stage2_time)")
    ap.add_argument("--suffix", default="", help="appended to workflow and job names (resubmission of missing runs)")
    ap.add_argument("--out-dir", type=Path, help="default submit/generated/<tag>")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)

    if a.chunk_runs is not None and a.stage != 2:
        ap.error("--chunk-runs needs --stage 2")
    if a.chain == "v4" and a.stage != 2:
        ap.error("--chain v4 needs --stage 2 (stage 1 is always v3)")
    cfg = load_config()
    if not a.dry_run:
        p = subprocess.run(["bash", "-c", 'source "$1"; fs_check_config', "_", str(CONFIG)], capture_output=True, text=True)
        if p.returncode:
            sys.stderr.write(p.stderr)
            return 2
    n_s = a.nsplits or int(cfg["FS_NS"])
    skip = (cfg["FS_SKIP_TAGS"] if a.skip_tags is None else a.skip_tags).split()
    out = a.out_dir or HERE / "generated" / cfg["FS_TAG"]
    out.mkdir(parents=True, exist_ok=True)
    listing = read_listing_file(a.listing_file) if a.listing_file else None
    only = {int(r) for r in a.runs.split(",")} if a.runs else None
    scripts = []
    for rt in a.rt or cfg["FS_RUN_TYPES"].split():
        rl = a.runlist or Path(cfg[f"FS_RUNLIST_{rt}"])
        runs = [r for r in read_runlist(rl, skip) if only is None or r in only]
        tag = cfg["FS_TAG"] + a.suffix
        if a.stage == 2:
            if a.chain == "v4" and "_Ta_" in rt:
                ap.error(f"{rt}: Ta run types are always v3 (farm_stage2.sh would write the v3 report_<k>); submit them without --chain v4")
            k = int(cfg["FS_STAGE2_CHUNK"]) if a.chunk_runs is None else a.chunk_runs
            chunks = stage2_chunks(runs, k)
            lay = layout_tag(a.chunk_runs)
            lt = f"_{lay}" if lay else ""
            cs = "_v4" if a.chain == "v4" else ""
            (out / f"jobs_report_{rt}{lt}{cs}_{tag}.tsv").write_text("chunk\truns\n" + "".join(f"{i}\t{','.join(map(str, c))}\n" for i, c in enumerate(chunks)))
            script, path = stage2_script(cfg, rt, chunks, a.suffix, a.chain, lay), out / f"swif2_report_{rt}{lt}{cs}_{tag}.sh"
        else:
            jobs, rows = [], []
            for run in runs:
                avail = listing.get(run, []) if listing is not None else list_mss(cfg["FS_MSS_ROOT"], run)
                if not avail:
                    sys.stderr.write(f"warning: no split listed for run {run} ({rt}); skipped\n")
                    continue
                spl = avail if a.all_splits else pick_splits(avail, n_s)
                jobs.append((run, spl))
                rows.append(f"{run}\t{len(avail)}\t{','.join(map(str, spl))}\t{','.join(mss_path(cfg, run, s) for s in spl)}\n")
            (out / f"jobs_{rt}_{tag}.tsv").write_text("run\tn_avail\tsplits\tmss_paths\n" + "".join(rows))
            script, path = stage1_script(cfg, rt, jobs, rl.name, a.suffix), out / f"swif2_{rt}_{tag}.sh"
        path.write_text(script)
        scripts.append(path)
        if a.dry_run:
            print(f"# {path}")
            print(script, end="")
    if not a.dry_run:
        for p in scripts:
            subprocess.run(["bash", str(p)], check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
