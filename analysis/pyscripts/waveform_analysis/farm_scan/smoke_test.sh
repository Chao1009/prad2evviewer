#!/bin/bash
# smoke_test.sh [--evio-dir DIR] [--root DIR]  -- F0 smoke test on ifarm (plan D12): one split (run 24590, split 00010, 0p73GeV_H2) through the
# full job, then the reduction is checked against the Mac reference committed in reference/0p73GeV_H2_run24590_s10/
# (compare_farm_local.py reference --check: integer arrays identical, res_cb within 1e-6, sigma_core within 0.1 ps).
#   --evio-dir DIR  directory that already holds prad_024590.evio.00010 (default: fetched to /cache with jcache, then polled)
#   --root DIR      scratch root for out/ and work/ (default $FS_VOLATILE/smoke; FS_VOLATILE must be set in farm_config.sh)
# Run as `bash smoke_test.sh` (tcsh login shell: never source it).  About 10-15 min on one core (--workers 1, one split: PR peak 2.75 GB); on a busy login node prefer
#   srun --account=<FS_ACCOUNT> --partition=<FS_PARTITION> --mem=5G --time=1:00:00 --pty bash smoke_test.sh
# Platform: the reference is from the Mac (arm64, Accelerate).  FS_REF_PLATFORM=1 (default when `uname -s` is not Darwin; 0 forces strict) adds
#   --platform to the reference check: integer arrays and counters stay bit-exact, fit-derived histograms and float fit columns get a tolerance
#   (FIT_HISTS, PLAT_* in local/compare_farm_local.py).  Expected last line on ifarm: `PASS (platform)`.
# Exit 0 = PASS.  A rerun with the same --root reuses finished steps (delete <root> for a clean run).
set -euo pipefail
FSD="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$FSD/job/job_env.sh"
RUN=24590; SPLIT=00010; RT=0p73GeV_H2; EVIO_DIR=""; ROOT=""
while [ $# -gt 0 ]; do
    case "$1" in
        --evio-dir) EVIO_DIR="$2"; shift 2 ;;
        --root) ROOT="$2"; shift 2 ;;
        *) echo "usage: $0 [--evio-dir DIR] [--root DIR]" >&2; exit 2 ;;
    esac
done
if [ -z "$ROOT" ]; then fs_check_config FS_VOLATILE; ROOT="$FS_VOLATILE/smoke"; fi
F="prad_0$RUN.evio.$SPLIT"
if [ -z "$EVIO_DIR" ]; then
    MSS="$FS_MSS_ROOT/prad_0$RUN/$F"; EVIO_DIR="$(dirname "/cache${MSS#/mss}")"
    if [ ! -s "$EVIO_DIR/$F" ]; then
        echo "[smoke] jcache get $MSS (untested on the Mac; confirm with jcache help)"
        jcache get "$MSS"
        for i in $(seq 1 120); do [ -s "$EVIO_DIR/$F" ] && break; sleep 60; done
    fi
fi
[ -s "$EVIO_DIR/$F" ] || { echo "[smoke] ERROR: $EVIO_DIR/$F not available" >&2; exit 2; }
export FS_OUT_ROOT="$ROOT/out" FS_WORK_ROOT="$ROOT/work" FS_TAG=smoke
t0=$(date +%s)
bash "$FSD/job/farm_job.sh" --rt "$RT" --run "$RUN" --splits "$SPLIT" --evio-dir "$EVIO_DIR" --n-s 1 --workers 1
echo "[smoke] job wall $(( $(date +%s) - t0 )) s (Mac reference: about 520 s for this split at --workers 1)"
PLAT=""; if [ "${FS_REF_PLATFORM:-$([ "$(uname -s)" = Darwin ] && echo 0 || echo 1)}" = 1 ]; then PLAT="--platform"; fi
"$PYTHON" "$FSD/local/compare_farm_local.py" reference --check "$FS_OUT_ROOT" "$RT" "$RUN" --ref-dir "$FSD/reference/${RT}_run${RUN}_s10" $PLAT
