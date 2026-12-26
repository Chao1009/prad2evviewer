#!/bin/bash
# job_log.sh -- sourced first by farm_job.sh / farm_stage2.sh.  swif2 jobs run with -stdout/-stderr /dev/null (the farm's submit filter
# only accepts /farm_out/ paths), so the job copies its own output to $FS_WORK_ROOT/logs/<name>.log.
# fs_source_env FILE : source job_env.sh with its output held; if the script dies there (e.g. FS_PY_SETUP error) the held output is
#                      saved to $FS_WORK_ROOT/logs/early_<host>_<pid>.log (best effort) and shown on stderr.
# fs_log_attach NAME : from here on tee everything (the held output first) into $FS_WORK_ROOT/logs/NAME.log.
fs_source_env() {
    FS_PRE_OUT="$(mktemp "${TMPDIR:-/tmp}/fs_pre.XXXXXX")"
    trap 'rc=$?; exec 1>&3 2>&4; if [ "$rc" -ne 0 ] && [ -n "${FS_PRE_OUT:-}" ] && [ -f "$FS_PRE_OUT" ]; then cat "$FS_PRE_OUT" >&2;
          w="${FS_WORK_ROOT:-${FS_VOLATILE:+$FS_VOLATILE/${FS_TAG:-}/work}}";
          [ -n "${w:-}" ] && mkdir -p "$w/logs" 2>/dev/null && cat "$FS_PRE_OUT" >> "$w/logs/early_$(hostname)_$$.log" 2>/dev/null; fi' EXIT
    exec 3>&1 4>&2 > "$FS_PRE_OUT" 2>&1
    source "$1"
    exec 1>&3 2>&4 3>&- 4>&-
}
fs_log_attach() {
    trap - EXIT
    if mkdir -p "$FS_WORK_ROOT/logs" 2>/dev/null; then exec > >(tee -a "$FS_WORK_ROOT/logs/$1.log") 2>&1; fi
    cat "$FS_PRE_OUT"; rm -f "$FS_PRE_OUT"
}
