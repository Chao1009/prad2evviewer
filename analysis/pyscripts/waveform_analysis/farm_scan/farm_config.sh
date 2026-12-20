#!/bin/bash
# farm_config.sh -- single configuration of farm_scan; sourced by every farm script and parsed (by sourcing) by submit/make_workflow.py.
# KEY=VALUE lines plus two helper functions.  Edit values here; no code change is needed.  No secrets belong in this file.
#
# Keys that must be set before anything is submitted ("SET_ME" until then; `fs_check_config` refuses while any is SET_ME):
#   FS_ACCOUNT    swif2 -account / sbatch --account (the Slurm project; likely "hallb" -- a guess, not verified).  Find: `swif2 add-job -help` (option name), `sacctmgr show assoc user=$USER format=account,partition`.
#   FS_PARTITION  swif2 -partition / sbatch --partition.  Find: same sacctmgr call, or `sinfo -s`.
#   FS_VOLATILE   farm root for products: <FS_VOLATILE>/<FS_TAG>/{out,work}.  Find: `ls /volatile` (group directory), then <group>/<user>/farm_scan.
#   FS_CHECKOUT   derived: the analysis/pyscripts directory of this clone (jobs run the code of the clone they are submitted from).
#   FS_PY_SETUP   one line that activates the python venv on the farm (e.g. `source /w/<...>/farm_scan_env/bin/activate`).
#   FS_FETCH_HOST user@host of the machine rsync reads from (jump host handled in ~/.ssh/config, ProxyJump).  Only fetch_outputs.sh needs it.
# Every swif2 option name and unit below is unverified until F0: confirm with `swif2 add-job -help` (F0).

FS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

FS_ACCOUNT="SET_ME"
FS_PARTITION="SET_ME"
FS_VOLATILE="SET_ME"
FS_CHECKOUT="$(cd "$FS_DIR/../.." && pwd)"   # derived from this file's location; no edit needed
FS_PY_SETUP="SET_ME"
FS_FETCH_HOST="SET_ME"
FS_FETCH_DEST="$FS_DIR/out/pass1_20261219"      # Mac copy of out/; must equal $FS_DIR/out/$FS_TAG for missing.sh

FS_TAG="${FS_TAG:-pass1_20261219}"                        # names workflows, farm directories, generated/<tag>/
FS_NS=10                                         # splits per run, evenly spaced (D3)
FS_MSS_ROOT="/mss/clas12/rg-o/data"              # run directories prad_0<run>/ below it
FS_CACHE_ROOT="/cache/clas12/rg-o/data"          # D4 fallback: usual /mss -> /cache mapping (unverified)
FS_RUN_TYPES="0p73GeV_H2 2p24GeV_H2 3p49GeV_H2 empty_0p73 empty_2p24 empty_3p49"
FS_SKIP_TAGS="old_window"                        # run-list tags not submitted (second column of the list files)

FS_RUNLIST_0p73GeV_H2="$FS_DIR/runlists/good_runs_0p73GeV_H2_20261219.txt"
FS_RUNLIST_2p24GeV_H2="$FS_DIR/runlists/good_runs_2p24GeV_H2_20261219.txt"
FS_RUNLIST_3p49GeV_H2="$FS_DIR/runlists/h2_3p49.txt"
FS_RUNLIST_empty_0p73="$FS_DIR/runlists/empty_0p73.txt"
FS_RUNLIST_empty_2p24="$FS_DIR/runlists/empty_2p24.txt"
FS_RUNLIST_empty_3p49="$FS_DIR/runlists/empty_3p49.txt"

# per run type: RAM, disk, wall time of one stage-1 job (D4; 3.49 GeV gets 12 h)
for _rt in $FS_RUN_TYPES; do
    declare "FS_RAM_$_rt=2500MB"; declare "FS_DISK_$_rt=30GB"; declare "FS_TIME_$_rt=10h"
done
FS_TIME_3p49GeV_H2=12h
FS_TIME_empty_3p49=12h
unset _rt

# stage 2 (D13): one job per chunk of FS_STAGE2_CHUNK runs; resources are estimates (no input files are staged)
FS_STAGE2_CHUNK=5
FS_RAM_STAGE2=4000MB
FS_DISK_STAGE2=5GB
FS_TIME_STAGE2=6h
FS_CONC=100                                      # max simultaneous Slurm array tasks (D4 fallback)

# fs_check_config [KEY ...]: non-zero and names the unset keys while any is SET_ME (default: the five submit keys)
fs_check_config() {
    local k bad=() keys="${*:-FS_ACCOUNT FS_PARTITION FS_VOLATILE FS_PY_SETUP}"
    for k in $keys; do
        if [ "${!k:-SET_ME}" = "SET_ME" ]; then bad+=("$k"); fi
    done
    if [ "${#bad[@]}" -gt 0 ]; then echo "farm_config.sh: set these keys first: ${bad[*]}" >&2; return 1; fi
}

# fs_runs RT: run numbers of the run list of RT, one per line, without the runs whose tag is in FS_SKIP_TAGS
fs_runs() {
    local v="FS_RUNLIST_$1"
    [ -n "${!v:-}" ] || { echo "no run list configured for $1" >&2; return 1; }
    awk -v skip=" $FS_SKIP_TAGS " '/^[ \t]*(#|$)/ {next} { if ($2 != "" && index(skip, " " $2 " ")) next; print $1 }' "${!v}"
}

# fs_out_root: where OUT/ lives for this tag: FS_OUT_ROOT override, else the farm volatile root
fs_out_root() { echo "${FS_OUT_ROOT:-$FS_VOLATILE/$FS_TAG/out}"; }
fs_work_root() { echo "${FS_WORK_ROOT:-$FS_VOLATILE/$FS_TAG/work}"; }
