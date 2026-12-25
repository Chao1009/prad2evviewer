#!/bin/bash
# jcache_fallback.sh get|check|submit RT [--wait]   -- D4 fallback when swif2 `-input mss:` does not work.  Run on ifarm.
#   get     jcache get of every /mss file of generated/<tag>/jobs_<rt>_<tag>.tsv, in batches of $BATCH (100)
#   check   count the files on /cache; exit 1 while any is missing; with --wait poll every 300 s until none is missing
#   submit  one Slurm array task per run of the jobs file (farm_array.sbatch -> farm_job.sh --evio-dir /cache/...)
# Pattern of snake_scan/farm/jcache.sh.  Confirm `jcache get`, `sbatch` options with `jcache help`, `sbatch --help` (F0).
set -euo pipefail
FSD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$FSD/farm_config.sh"
MODE="${1:?usage: jcache_fallback.sh get|check|submit RT [--wait]}"; RT="${2:?RT}"; WAIT="${3:-}"
JOBS="$FSD/submit/generated/$FS_TAG/jobs_${RT}_${FS_TAG}.tsv"
[ -s "$JOBS" ] || { echo "missing $JOBS (run make_workflow.py first)" >&2; exit 2; }
BATCH="${BATCH:-100}"
mss_files() { tail -n +2 "$JOBS" | cut -f4 | tr ',' '\n'; }
cache_of() { echo "${1/#$FS_MSS_ROOT/$FS_CACHE_ROOT}"; }
count_missing() {
    local miss=0 have=0 f
    while IFS= read -r f; do
        if [ -e "$(cache_of "$f")" ]; then have=$((have+1)); else miss=$((miss+1)); fi
    done < <(mss_files)
    echo "on /cache: $have, missing: $miss" >&2
    [ "$miss" -eq 0 ]
}
case "$MODE" in
  get)
    T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
    mss_files | split -l "$BATCH" - "$T/b_"
    for b in "$T"/b_*; do jcache get $(cat "$b"); done
    echo "requested $(mss_files | wc -l) files; follow with: $0 check $RT --wait";;
  check)
    if [ "$WAIT" = "--wait" ]; then until count_missing; do sleep 300; done; else count_missing; fi;;
  submit)
    fs_check_config
    count_missing || { echo "files still missing on /cache: not submitting" >&2; exit 1; }
    n=$(($(wc -l < "$JOBS") - 1))
    RAMV="FS_RAM_$RT"; TIMEV="FS_TIME_$RT"; MEM="${!RAMV}"; MEM="${MEM%B}"       # 13000MB -> 13000M (sbatch suffix)
    TL="${!TIMEV}"; TL="${TL%h}:00:00"                                            # 5h -> 5:00:00
    LOGS="$(fs_work_root)/logs"; mkdir -p "$LOGS"
    sbatch --account="$FS_ACCOUNT" --partition="$FS_PARTITION" --job-name="fs_${RT}" --array="1-$n%$FS_CONC" --cpus-per-task="$FS_CORES" \
           --mem="$MEM" --time="$TL" --output="$LOGS/fs_${RT}_%A_%a.out" \
           --export=ALL,FS_DIR="$FSD",FS_JOBS="$JOBS" "$FSD/submit/farm_array.sbatch" "$RT";;
  *) echo "usage: jcache_fallback.sh get|check|submit RT [--wait]" >&2; exit 2;;
esac
