#!/bin/bash
# job_env.sh -- sourced helper of the farm_scan job scripts (farm_job.sh, farm_stage2.sh); not run on its own.
# tcsh: the interactive farm shell is tcsh, these scripts are bash (swif2 runs them through the #! line).  To use them by hand run
#   `bash farm_job.sh ...`; never `source` them from tcsh.
# Order: farm_config.sh (shared keys), farm_env.sh (site overrides, optional), FS_PY_SETUP, then the exports below.
# FS_OUT_ROOT / FS_WORK_ROOT in the environment win over the roots derived from FS_VOLATILE (Mac use, where farm_config.sh may be SET_ME).
FS_JOB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FS_DIR="$(dirname "$FS_JOB_DIR")"
[ -f "$FS_DIR/farm_config.sh" ] && source "$FS_DIR/farm_config.sh"
[ -f "$FS_JOB_DIR/farm_env.sh" ] && source "$FS_JOB_DIR/farm_env.sh"
if [ -n "${FS_PY_SETUP:-}" ] && [ "$FS_PY_SETUP" != "SET_ME" ]; then eval "$FS_PY_SETUP"; fi
PRAD2_ROOT="${PRAD2_ROOT:-$(cd "$FS_DIR/../../../.." && pwd)}"
export PRAD2_DATABASE_DIR="${PRAD2_DATABASE_DIR:-$PRAD2_ROOT/database}"
export PYTHONPATH="${PRAD2_BINDINGS:-$PRAD2_ROOT/build/python}${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PYTHON="${PYTHON:-python3}"
FS_TAG="${FS_TAG:-}"
if [ -z "${FS_OUT_ROOT:-}" ] || [ -z "${FS_WORK_ROOT:-}" ]; then
    case "${FS_VOLATILE:-SET_ME}" in
        SET_ME|"") ;;
        *) FS_OUT_ROOT="${FS_OUT_ROOT:-$FS_VOLATILE/$FS_TAG/out}"; FS_WORK_ROOT="${FS_WORK_ROOT:-$FS_VOLATILE/$FS_TAG/work}" ;;
    esac
fi
export FS_DIR FS_JOB_DIR PRAD2_ROOT PYTHON FS_TAG FS_OUT_ROOT FS_WORK_ROOT
