#!/bin/bash
# farm_job.sh --rt RT --run RUN --splits S1,S2,... [--evio-dir DIR] [--runlist FILE] [--n-s N] [--workers N]
# One farm_scan job: reduce_run.py on the listed splits of one run.  Evio = DIR/prad_0<run>.evio.<NNNNN> (default DIR = cwd, where swif2
# stages its -input files); a split missing there is taken from /cache (FS_MSS_ROOT with /mss -> /cache).  Exit 0 only if manifest.json exists.
# --workers N (default 1; make_workflow.py passes FS_CORES) = reduce_run parallel per-split scans.
# tcsh users: run as `bash farm_job.sh ...`; do not source.  Settings: farm_config.sh, farm_env.sh (see job_env.sh).
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$here/job_log.sh"; fs_source_env "$here/job_env.sh"
RT=""; RUN=""; SPLITS=""; EVIO_DIR="$PWD"; RUNLIST=""; NS="${FS_NS:-10}"; WORKERS=1
while [ $# -gt 0 ]; do
    case "$1" in
        --rt) RT="$2"; shift 2 ;;
        --run) RUN="$2"; shift 2 ;;
        --splits) SPLITS="$2"; shift 2 ;;
        --evio-dir) EVIO_DIR="$2"; shift 2 ;;
        --runlist) RUNLIST="$2"; shift 2 ;;
        --n-s) NS="$2"; shift 2 ;;
        --workers) WORKERS="$2"; shift 2 ;;
        *) echo "[farm_job] unknown argument $1" >&2; exit 2 ;;
    esac
done
[ -n "$RT" ] && [ -n "$RUN" ] && [ -n "$SPLITS" ] || { echo "usage: $0 --rt RT --run RUN --splits S1,S2,... [--evio-dir DIR] [--runlist FILE] [--n-s N] [--workers N]" >&2; exit 2; }
[ -n "${FS_OUT_ROOT:-}" ] && [ -n "${FS_WORK_ROOT:-}" ] || { echo "[farm_job] ERROR: FS_OUT_ROOT/FS_WORK_ROOT unset (set FS_VOLATILE in farm_config.sh or export both)" >&2; exit 2; }
fs_log_attach "fs_${RT}_${RUN}"
if [ -z "$RUNLIST" ]; then v="FS_RUNLIST_$RT"; RUNLIST="${!v:-}"; fi
EVIOS=()
IFS=',' read -ra SP <<< "$SPLITS"
for s in "${SP[@]}"; do
    n=$(printf '%05d' "$((10#$s))"); f="prad_0${RUN}.evio.$n"; p="$EVIO_DIR/$f"
    if [ ! -e "$p" ]; then
        p="${FS_MSS_ROOT:-/mss/clas12/rg-o/data}/prad_0${RUN}/$f"; p="/cache${p#/mss}"
        [ -e "$p" ] || { echo "[farm_job] ERROR: $f not in $EVIO_DIR nor $p" >&2; exit 2; }
    fi
    EVIOS+=("$p")
done
ARGS=(--rt "$RT" --run "$RUN" --evio "${EVIOS[@]}" --out-root "$FS_OUT_ROOT" --work-root "$FS_WORK_ROOT" --n-s "$NS" --tag "$FS_TAG" --workers "$WORKERS")
[ -n "$RUNLIST" ] && ARGS+=(--runlist "$RUNLIST")
echo "[farm_job] $(date) host $(hostname) rt $RT run $RUN splits $SPLITS workers $WORKERS python $($PYTHON --version 2>&1)"
rc=0; "$PYTHON" "$FS_JOB_DIR/reduce_run.py" "${ARGS[@]}" || rc=$?
[ "$rc" -eq 0 ] || { echo "[farm_job] ERROR: reduce_run.py exit $rc" >&2; exit "$rc"; }
[ -e "$FS_OUT_ROOT/$RT/run_$RUN/manifest.json" ] || { echo "[farm_job] ERROR: no manifest.json" >&2; exit 1; }
