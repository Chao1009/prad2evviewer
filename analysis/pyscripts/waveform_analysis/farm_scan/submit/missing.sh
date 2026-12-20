#!/bin/bash
# missing.sh RT [OUT_ROOT]   -- runs of the run list of RT (minus FS_SKIP_TAGS) without OUT/<rt>/run_<run>/manifest.json, one per line;
# the count goes to stderr, exit 0 only when none is missing.  OUT_ROOT: argument, else $FS_OUT_ROOT, else the farm out root if it exists,
# else the fetched Mac copy FS/out/<tag>/.
set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/farm_config.sh"
RT="${1:?usage: missing.sh RT [OUT_ROOT]}"
if [ -n "${2:-}" ]; then OUT="$2"
elif [ -n "${FS_OUT_ROOT:-}" ]; then OUT="$FS_OUT_ROOT"
elif [ "$FS_VOLATILE" != "SET_ME" ] && [ -d "$FS_VOLATILE/$FS_TAG/out" ]; then OUT="$FS_VOLATILE/$FS_TAG/out"
else OUT="$FS_DIR/out/$FS_TAG"; fi
[ -d "$OUT" ] || { echo "no out root $OUT" >&2; exit 2; }
n=0
for run in $(fs_runs "$RT"); do
    if [ ! -s "$OUT/$RT/run_$run/manifest.json" ]; then echo "$run"; n=$((n+1)); fi
done
echo "$RT: $n runs without manifest.json in $OUT" >&2
[ "$n" -eq 0 ]
