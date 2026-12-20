#!/bin/bash
# status.sh [RT ...] [--failed]   -- swif2 status of the stage-1 (and stage-2, if it exists) workflows of FS_TAG; --failed lists problem jobs only.
# Run on ifarm.  Every swif2 subcommand and option here: confirm with `swif2 status -help` (F0).
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/farm_config.sh"
fs_check_config FS_ACCOUNT FS_VOLATILE
FAILED=0; RTS=()
for a in "$@"; do if [ "$a" = "--failed" ]; then FAILED=1; else RTS+=("$a"); fi; done
[ "${#RTS[@]}" -gt 0 ] || RTS=($FS_RUN_TYPES)
for rt in "${RTS[@]}"; do
    for wf in "farm_scan_${rt}_${FS_TAG}" "farm_report_${rt}_${FS_TAG}"; do
        echo "== $wf"
        if [ "$FAILED" = 1 ]; then swif2 status -workflow "$wf" -jobs -problems || true   # confirm: -problems (F0)
        else swif2 status -workflow "$wf" || true; fi
    done
done
