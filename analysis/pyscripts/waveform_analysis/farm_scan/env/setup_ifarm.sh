#!/bin/bash
# setup_ifarm.sh [VENV_DIR]  -- one-time ifarm setup of farm_scan (plan F0, D11).  Run as `bash env/setup_ifarm.sh` (the login shell is tcsh;
# never `source` this file from tcsh).
#   1. creates a venv (default /w/hallb-scshelf2102/prad/jz/farm_scan_env; the home quota is full) from the interpreter chosen below (PY= overrides) and installs
#      env/requirements.txt;
#   2. builds prad2py (C++ decoder bindings, no ROOT, no GUI) into <repo>/build/python with that python;
#   3. imports everything the job needs and prints the FS_PY_SETUP line for farm_config.sh.
# Needs cmake >= 3.14, a C++17 compiler, python3-devel, zlib, and GitHub access (pybind11 is fetched at configure time).
set -euo pipefail
VENV="${1:-/w/hallb-scshelf2102/prad/jz/farm_scan_env}"
FSD="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ROOT="$(cd "$FSD/../../../.." && pwd)"                 # repo root (prad2evviewer clone)
BUILD="$ROOT/build"                                  # gitignored; job_env.sh finds the bindings in build/python
PY313=/w/hallb-scshelf2102/prad/jz/py313/bin/python3                 # conda env python=3.13 (HOWTORUN.md step 1)
MF_PY=/w/hallb-scshelf2102/prad/jz/miniforge3/bin/python3            # miniforge base (3.14: not validated for the pins)
if [ -z "${PY:-}" ]; then
    if [ -x "$PY313" ]; then PY="$PY313"; elif [ -x "$MF_PY" ]; then PY="$MF_PY"; else PY="$(command -v python3.13 || command -v python3.12 || command -v python3.11 || command -v python3)"; fi
fi   # numpy 2.4 needs >= 3.11 (RHEL 9 python3 is 3.9)
"$PY" -c 'import sys; sys.exit(sys.version_info < (3, 11))' || { echo "[setup] ERROR: $PY is missing or older than 3.11; run with PY=/path/to/python3.11+" >&2; exit 2; }
echo "[setup] repo $ROOT  venv $VENV  python $($PY --version 2>&1)"
[ -x "$VENV/bin/python" ] || $PY -m venv "$VENV"
"$VENV/bin/python" -m pip install --upgrade pip >/dev/null
"$VENV/bin/python" -m pip install -r "$FSD/env/requirements.txt"
cmake -S "$ROOT" -B "$BUILD" -DBUILD_PYTHON=ON -DBUILD_ANALYSIS=OFF -DBUILD_GUI=OFF -DPython_EXECUTABLE="$VENV/bin/python"
cmake --build "$BUILD" -j4 --target prad2py
export PYTHONPATH="$BUILD/python" PRAD2_DATABASE_DIR="$ROOT/database" MPLBACKEND=Agg
"$VENV/bin/python" - <<PYEOF
import sys
sys.path[:0] = ["$FSD/job", "$ROOT/analysis/pyscripts/waveform_analysis", "$ROOT/analysis/pyscripts/waveform_analysis/pileup_analysis"]
import numpy, scipy, matplotlib, prad2py
print("[setup] numpy", numpy.__version__, "scipy", scipy.__version__, "matplotlib", matplotlib.__version__, "prad2py", prad2py.__file__)
import fs_io
import red_energy
import red_pileup    # sets PILEUP_EXOTIC before pileup_rates is imported
import red_time
import pileup_rates
print("[setup] PbWO4 modules:", len(fs_io.pbwo4_modules()))
PYEOF
missing=0
for b in 0p73GeV_H2/templates_0p73GeV_H2.npz 2p24GeV_H2/templates_2p24GeV_H2.npz 3p49GeV_H2/templates_3p49GeV_H2.npz; do
    f="$ROOT/analysis/pyscripts/waveform_analysis/pulse_templates/$b"
    [ -s "$f" ] || { echo "[setup] MISSING template bank $f (gitignored *.npz: copy it from the Mac, see HOWTORUN.md step 1)"; missing=1; }
done
echo "[setup] put into farm_scan/farm_config.sh:  FS_PY_SETUP=\"source $VENV/bin/activate\""
exit $missing
