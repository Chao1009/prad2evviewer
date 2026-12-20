#!/bin/bash
# resubmit.sh retry RT            -- swif2 retry-jobs for the failed jobs of the stage-1 workflow of RT (confirm syntax: swif2 retry-jobs -help, F0)
# resubmit.sh missing RT [OUT_ROOT] [make_workflow.py options]
#                                 -- regenerate and submit only the runs of RT that missing.sh lists, as workflow ..._re<N> (fresh job names)
# Run on ifarm.  `missing` needs the python of the farm (FS_PY_SETUP).
set -euo pipefail
FSD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$FSD/farm_config.sh"
MODE="${1:?usage: resubmit.sh retry|missing RT ...}"; RT="${2:?RT}"; shift 2
fs_check_config
case "$MODE" in
  retry)
    swif2 retry-jobs -workflow "farm_scan_${RT}_${FS_TAG}" -problems;;      # confirm: -problems (F0)
  missing)
    OUTARG=(); if [ "${1:-}" != "" ] && [[ "$1" != --* ]]; then OUTARG=("$1"); shift; fi
    runs=$("$FSD/submit/missing.sh" "$RT" ${OUTARG[@]+"${OUTARG[@]}"} | paste -sd, -) || true
    [ -n "$runs" ] || { echo "nothing missing for $RT"; exit 0; }
    eval "$FS_PY_SETUP"
    python3 "$FSD/submit/make_workflow.py" --rt "$RT" --runs "$runs" --suffix "_re$(date +%H%M%S)" "$@";;
  *) echo "usage: resubmit.sh retry|missing RT ..." >&2; exit 2;;
esac
