#!/bin/bash
# farm_array.sbatch RT   -- Slurm array task of the D4 fallback: run line $SLURM_ARRAY_TASK_ID (after the header) of $FS_JOBS through farm_job.sh,
# reading the evio files from /cache.  Started by jcache_fallback.sh submit, which exports FS_DIR and FS_JOBS (a spooled copy of this script
# cannot find its own directory).
set -euo pipefail
RT="$1"
source "${FS_DIR:?FS_DIR not exported}/farm_config.sh"
LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${FS_JOBS:?FS_JOBS not exported}")
[ -n "$LINE" ] || { echo "no line ${SLURM_ARRAY_TASK_ID} in $FS_JOBS" >&2; exit 2; }
RUN=$(cut -f1 <<< "$LINE"); SPLITS=$(cut -f3 <<< "$LINE")
RL="FS_RUNLIST_$RT"
exec bash "$FS_CHECKOUT/waveform_analysis/farm_scan/job/farm_job.sh" --rt "$RT" --run "$RUN" --splits "$SPLITS" \
     --evio-dir "$FS_CACHE_ROOT/prad_0$RUN" --runlist "$FS_CHECKOUT/waveform_analysis/farm_scan/runlists/$(basename "${!RL}")" --n-s "$FS_NS" --workers "$FS_CORES"
