#!/bin/bash
# farm_stage2.sh --rt RT --chunk K --runs R1,R2,... : stage 2 (D13) of one run type chunk; see stage2_report.py.
# K is the chunk id: a number (default layout, outputs report_K) or c<N>_<k> / cAll_<k> (make_workflow.py --chunk-runs layouts, outputs report_c<N>_<k>).
# Needs FS_OUT_ROOT / FS_WORK_ROOT (job_env.sh derives them from farm_config.sh unless set). Exit 0 only if manifest.json exists.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RT=""; CHUNK=""; RUNS=""; CHAIN="v3"
while [ $# -gt 0 ]; do
  case "$1" in
    --rt) RT="$2"; shift 2;;
    --chunk) CHUNK="$2"; shift 2;;
    --runs) RUNS="$2"; shift 2;;
    --chain) CHAIN="$2"; shift 2;;
    *) echo "usage: $0 --rt RT --chunk K --runs R1,R2,... [--chain v3|v4]" >&2; exit 2;;
  esac
done
[ -n "$RT" ] && [ -n "$CHUNK" ] && [ -n "$RUNS" ] || { echo "usage: $0 --rt RT --chunk K --runs R1,R2,..." >&2; exit 2; }
source "$here/job_log.sh"; fs_source_env "$here/job_env.sh"
[ -n "${FS_WORK_ROOT:-}" ] || { echo "[farm_stage2] ERROR: FS_WORK_ROOT unset" >&2; exit 2; }
SFX=""; [ "$CHAIN" = v4 ] && case "$RT" in *_Ta_*) ;; *) SFX="_v4";; esac
fs_log_attach "fr_${RT}_${CHUNK}${SFX}"
v="FS_RUNLIST_$RT"; RL=()
[ -n "${!v:-}" ] && RL=(--runlist "${!v}")
"$PYTHON" "$here/stage2_report.py" --rt "$RT" --chunk "$CHUNK" --runs "$RUNS" --out-root "$FS_OUT_ROOT" --work-root "$FS_WORK_ROOT" \
    --tag "$FS_TAG" --chain "$CHAIN" --nproc "${FS_WORKERS:-1}" ${RL[@]+"${RL[@]}"}
[ -f "$FS_OUT_ROOT/$RT/report_$CHUNK$SFX/manifest.json" ] || { echo "[ERROR] no manifest.json" >&2; exit 1; }
