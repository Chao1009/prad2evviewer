#!/bin/bash
# farm_config.sh -- single configuration of farm_scan; sourced by every farm script and parsed (by sourcing) by submit/make_workflow.py.
# KEY=VALUE lines plus two helper functions.  Edit values here; no code change is needed.  No secrets belong in this file.
#
# Keys that must be set before anything is submitted ("SET_ME" until then; `fs_check_config` refuses while any is SET_ME):
#   FS_ACCOUNT    swif2 -account / sbatch --account (the Slurm project; "hallb" verified 2026-12-25, "clas12" also allowed).  Find: `swif2 add-job -help` (option name), `sacctmgr show assoc user=$USER format=account,partition`.
#   FS_PARTITION  swif2 -partition / sbatch --partition ("production" verified 2026-12-25).  Find: same sacctmgr call, or `sinfo -s`.
#   FS_VOLATILE   farm root for products: <FS_VOLATILE>/<FS_TAG>/{out,work}.  Find: `ls /volatile` (group directory), then <group>/<user>/farm_scan.
#   FS_CHECKOUT   derived: the analysis/pyscripts directory of this clone (jobs run the code of the clone they are submitted from).
#   FS_PY_SETUP   one line that activates the python venv on the farm (e.g. `source /w/<...>/farm_scan_env/bin/activate`).
#   FS_FETCH_HOST user@host of the machine rsync reads from (default jyzhou@ifarm).  Only fetch_outputs.sh needs it.
#   FS_SSH_JUMP   ssh -J jump host for fetch_outputs.sh (default jyzhou@login.jlab.org; "" = no jump host).
# FS_CORES, FS_MB_PR_WORKER, FS_MB_BM_WORKER, FS_MB_REDUCE, FS_MB_HEADROOM, FS_MAX_CONCURRENT: stage-1 resources (fs_ram_mb below; CHANGES_20261225.md)
# Every swif2 option name and unit below is unverified until F0: confirm with `swif2 add-job -help` (F0).

FS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

FS_ACCOUNT="hallb"
FS_PARTITION="production"
FS_VOLATILE="SET_ME"
FS_CHECKOUT="$(cd "$FS_DIR/../.." && pwd)"   # derived from this file's location; no edit needed
FS_PY_SETUP="source /w/hallb-scshelf2102/prad/jz/farm_scan_env/bin/activate"   # venv created by env/setup_ifarm.sh
FS_FETCH_HOST="jyzhou@ifarm"
FS_SSH_JUMP="jyzhou@login.jlab.org"             # ssh -J jump host of fetch_outputs.sh; "" = none
FS_FETCH_DEST="$FS_DIR/out/pass1_20261219"      # Mac copy of out/; must equal $FS_DIR/out/$FS_TAG for missing.sh

FS_TAG="${FS_TAG:-pass1_20261219}"                        # names workflows, farm directories, generated/<tag>/
FS_NS=10                                         # splits per run, evenly spaced (D3)
FS_MSS_ROOT="/mss/clas12/rg-o/data"              # run directories prad_0<run>/ below it
FS_CACHE_ROOT="/cache/clas12/rg-o/data"          # D4 fallback: usual /mss -> /cache mapping (unverified)
FS_RUN_TYPES="0p73GeV_H2 2p24GeV_H2 3p49GeV_H2 empty_0p73 empty_2p24 empty_3p49"
FS_SKIP_TAGS="old_window gem_only"              # run-list tags not submitted (second column of the list files)

FS_RUNLIST_0p73GeV_H2="$FS_DIR/runlists/good_runs_0p73GeV_H2_20261219.txt"
FS_RUNLIST_2p24GeV_H2="$FS_DIR/runlists/good_runs_2p24GeV_H2_20261219.txt"
FS_RUNLIST_3p49GeV_H2="$FS_DIR/runlists/h2_3p49.txt"
FS_RUNLIST_empty_0p73="$FS_DIR/runlists/empty_0p73.txt"
FS_RUNLIST_empty_2p24="$FS_DIR/runlists/empty_2p24.txt"
FS_RUNLIST_empty_3p49="$FS_DIR/runlists/empty_3p49.txt"

# stage-1 resources: the phases run one after another (N parallel PR scans + RF dumps, N parallel BM scans, report, reducers), so the peak is the largest phase
FS_CORES=4                                       # cores per stage-1 job = reduce_run --workers (parallel per-split PR scans, RF dumps, BM scans; report pool)
FS_MB_PR_WORKER=2800                             # PR scan peak RSS per split process: 2.75 GB measured (run 25257 split 100, macOS time -l)
FS_MB_BM_WORKER=2400                             # BM scan peak RSS per split process: 2.39 GB measured (run 25257 split 100, macOS time -l)
FS_MB_REDUCE=8700                                # red_time (parent, after the scans): 6.08 GB at 7 splits (25257, 2.24 GeV) = 0.87 GB per split, x 10 (inference)
FS_MB_HEADROOM=1800                              # python parent, Linux-vs-macOS RSS uncertainty; confirm with sacct MaxRSS on F0
FS_MAX_CONCURRENT=40                             # swif2 run -maxconcurrent of stage 1 (bounds active jobs and /cache pins); flag name verified against `swif2 run -help` 2026-12-25; "" omits it

# fs_ram_mb [N]: MB of one stage-1 job at N workers (default FS_CORES): max(max(FS_MB_PR_WORKER, FS_MB_BM_WORKER) * N, FS_MB_REDUCE) + FS_MB_HEADROOM
#   (N=1: 10500, N=4: 13000)
fs_ram_mb() {
    local n="${1:-$FS_CORES}" w="$FS_MB_PR_WORKER"
    [ "$FS_MB_BM_WORKER" -gt "$w" ] && w="$FS_MB_BM_WORKER"
    w=$(( w * n ))
    [ "$FS_MB_REDUCE" -gt "$w" ] && w="$FS_MB_REDUCE"
    echo $(( w + FS_MB_HEADROOM ))
}

# swif2 job stdout/stderr (the farm's sbatch filter accepts only /dev/null or /farm_out/...; /volatile paths fail at launch with SITE_LAUNCH_FAIL).
# FS_SWIF_LOG: "/dev/null" (default; the job's own log is $(fs_work_root)/logs/<job>.log), "" = omit the flags so swif writes
# /farm_out/$USER/swif/<workflow>/<job>-<attempt>.{out,err} (needs /farm_out/$USER to exist), or a /farm_out/... prefix (@job_name@, @attempt_id@ allowed;
# ".out"/".err" are appended).  make_workflow.py refuses anything else.
FS_SWIF_LOG="/dev/null"

# per run type: RAM, disk, wall time of one stage-1 job (D4).  Disk: 10 swif2 -input files of about 2.15 GB = 21.5 GB if staged inputs count toward -disk
# (verified `swif2 add-job -help` 2026-12-25); products go to /volatile, so 30GB covers inputs plus logs and tmp.  Time: estimated job wall about 1-1.5 h
# at 4 cores on the farm, 5h = margin (placeholder until F0's sacct elapsed; Slurm default 4h, max 24h).
for _rt in $FS_RUN_TYPES; do
    declare "FS_RAM_$_rt=$(fs_ram_mb)MB"; declare "FS_DISK_$_rt=30GB"; declare "FS_TIME_$_rt=5h"
done
unset _rt

# stage 2 (D13): one job per chunk of FS_STAGE2_CHUNK runs; resources are estimates (no input files are staged)
FS_STAGE2_CHUNK=2
# 2 is the minimum: at 2.24/3.49 GeV the position correction and shape factor are trained on all runs of the BM.report call, so a 1-run chunk
# reproduces the stage-1 job rows, which is what stage 2 exists to avoid (HOWTORUN section 6; out/local_pass1_20261219_ring_skip_test_20261230.md).
# The P7 ring calibration (also skipped for one run) changes ring rows only; stage2_report.py leaves it off by default (--ring-calib), which
# removes most of the memory below.
# measured 2026-12-29: 3-run chunk hit the 4000MB cap (MaxRSS 3.9997 GB, OOM on all 5-run chunks); memory scales with runs per chunk, ~1.3 GB/run + base
# 2026-12-30: 5-run chunks OOM at 10000MB at 2.24/3.49 GeV (only the 1–2-run tail chunks survived); 0.73 GeV 5-run chunks fit in 10 GB
# 2026-12-30: at 2.24/3.49 GeV a 2-run chunk needs 8–16+ GB (MaxRSS of completed chunks 8.3–15.9 GB; a third OOM at 16 GB), ~8 GB per run,
# scaling with clusters (those figures are with the ring calibration); 2 runs per chunk at 32000MB keeps that margin until sacct shows the ring-off peak
FS_RAM_STAGE2=32000MB
FS_DISK_STAGE2=5GB
FS_TIME_STAGE2=6h
# Per-layout resources (make_workflow.py --stage 2 --chunk-runs N|all): -ram and -time of a job follow its run count N (fs_stage2_ram_mb, fs_stage2_time).
# Basis: Mac measurement 2026-12-30, ring calibration off (the stage2_report.py default), --nproc 1, /usr/bin/time -l, 1 vs 2 runs per call
# (about 7-11 splits per run, production has 10):
#   2.24 GeV 25228 / 25257 / both: peak RSS 2.07 / 2.08 / 2.68 GB, wall 221 / 145 / 364 s;   3.49 GeV 24698 / 24911 / both: 2.30 / 1.99 / 1.99 GB, 162 / 150 / 300 s.
#   Memory is nearly flat from 1 to 2 runs (+0.6 GB at 2.24, -0.3 GB at 3.49: the peak is one phase of the report, not the sum of the runs); time is linear,
#   about 145-220 s per run.  Assumption: both are linear in N beyond 2 runs, with the largest measured slope (0.6 GB/run) and a 1.5x margin; the 1-2 run
#   data cannot show a slope change at 56-82 runs, so cAll is an extrapolation until sacct MaxRSS / Elapsed of c8 are in.
#   Time on the farm: the 0.73 GeV stage-2 chunk of 3 runs took 34 min (about 3-4x the Mac per run): 12 min per run + 30 min fixed, x1.5.
FS_S2_RAM_BASE_MB=2100                           # fixed part (python, BM, templates, reducer): the 1-run peak, 2.0-2.3 GB, rounded
FS_S2_RAM_PER_RUN_MB=600                         # largest measured increase per extra run
FS_S2_RAM_MARGIN_PCT=150                         # 1.5 x
FS_S2_RAM_FLOOR_MB=8000                          # also covers Linux-vs-macOS RSS and the 8.3-15.9 GB of 2-run chunks with the ring calibration on (2026-12-30 sacct)
FS_S2_RAM_CAP_MB=64000                           # production nodes have 94 GB
FS_S2_TIME_BASE_MIN=30
FS_S2_TIME_PER_RUN_MIN=12
FS_S2_TIME_MARGIN_PCT=150
FS_S2_TIME_FLOOR_H=3
FS_S2_TIME_CAP_H=12                              # swif2/Slurm maximum is 2 days; the estimate for cAll is 18 h at 2.24 GeV (56 runs) and 26 h at 3.49 GeV (82 runs), so those layouts may need FS_S2_TIME_CAP_H raised

# fs_stage2_ram_mb N: MB of a stage-2 job of N runs = clamp(MARGIN x (BASE + PER_RUN x N), FLOOR, CAP)   (N=2: 8000, N=8: 10350, N=56: 53550, N=82: 64000)
fs_stage2_ram_mb() {
    local n="${1:?runs per job}" v
    v=$(( (FS_S2_RAM_BASE_MB + FS_S2_RAM_PER_RUN_MB * n) * FS_S2_RAM_MARGIN_PCT / 100 ))
    [ "$v" -lt "$FS_S2_RAM_FLOOR_MB" ] && v="$FS_S2_RAM_FLOOR_MB"
    [ "$v" -gt "$FS_S2_RAM_CAP_MB" ] && v="$FS_S2_RAM_CAP_MB"
    echo "$v"
}
# fs_stage2_time N: whole hours of a stage-2 job of N runs = clamp(ceil(MARGIN x (BASE + PER_RUN x N) / 60), FLOOR, CAP)   (N=2: 3h, N=8: 4h, N=56: 12h, N=82: 12h)
fs_stage2_time() {
    local n="${1:?runs per job}" m h
    m=$(( (FS_S2_TIME_BASE_MIN + FS_S2_TIME_PER_RUN_MIN * n) * FS_S2_TIME_MARGIN_PCT / 100 )); h=$(( (m + 59) / 60 ))
    [ "$h" -lt "$FS_S2_TIME_FLOOR_H" ] && h="$FS_S2_TIME_FLOOR_H"
    [ "$h" -gt "$FS_S2_TIME_CAP_H" ] && h="$FS_S2_TIME_CAP_H"
    echo "${h}h"
}
FS_CONC=100                                      # max simultaneous Slurm array tasks (D4 fallback)

# fs_check_config [KEY ...]: non-zero and names the unset keys while any is SET_ME (default: the five submit keys)
fs_check_config() {
    local k bad=() keys="${*:-FS_ACCOUNT FS_PARTITION FS_VOLATILE FS_PY_SETUP}"
    for k in $keys; do
        if [ "${!k:-SET_ME}" = "SET_ME" ]; then bad+=("$k"); fi
    done
    if [ "${#bad[@]}" -gt 0 ]; then echo "farm_config.sh: set these keys first: ${bad[*]}" >&2; return 1; fi
}

# fs_runs RT: run numbers of the run list of RT, one per line, without the runs whose tag is in FS_SKIP_TAGS
fs_runs() {
    local v="FS_RUNLIST_$1"
    [ -n "${!v:-}" ] || { echo "no run list configured for $1" >&2; return 1; }
    awk -v skip=" $FS_SKIP_TAGS " '/^[ \t]*(#|$)/ {next} { if ($2 != "" && index(skip, " " $2 " ")) next; print $1 }' "${!v}"
}

# fs_out_root: where OUT/ lives for this tag: FS_OUT_ROOT override, else the farm volatile root
fs_out_root() { echo "${FS_OUT_ROOT:-$FS_VOLATILE/$FS_TAG/out}"; }
fs_work_root() { echo "${FS_WORK_ROOT:-$FS_VOLATILE/$FS_TAG/work}"; }
