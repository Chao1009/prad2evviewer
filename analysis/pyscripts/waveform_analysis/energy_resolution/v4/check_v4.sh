#!/bin/bash
# check_v4.sh run <label> | cmp <ref label> <test label> | all <test label>  (plan_v4_calibration_20261219 V5)
#   run: default-path reports (no --set; CONTROL_GATE) of the five run types and the Ta Moller calibration into v4/cache/<label>/,
#        plus <label>/hashes.txt (sha1 of each table with '#' comment lines dropped) and <label>/code.sha1 (BM, MC).
#   cmp: per-table "identical" / "DIFFERS" lines (ref_v3 = the tables written before any v4 edit); farm_scan tests when present.
#   all: run <test label>, then cmp ref_v3 <test label>.
set -u
PY=/Users/L00338853/work/PRad/prad2evviewer/analysis/pyscripts
V4=$PY/waveform_analysis/energy_resolution/v4
S=$PY/output/energy_resolution/scan
RTS="0p73GeV_H2 2p24GeV_H2 3p49GeV_H2 3p49GeV_H2_old 2p24GeV_Ta_X17"
TABLES="summary.tsv splits.tsv regions_splits.tsv regions.tsv gains.tsv gains_regions.tsv modules.tsv poscorr_map.tsv poscorr_modules.tsv poscorr_extra.tsv runs.tsv compare.tsv cutflow.tsv geometry.tsv summary.md"
run() {
  local L=$V4/cache/$1; mkdir -p $L/logs
  cd $PY && source setup_env.sh >/dev/null && export MPLBACKEND=Agg
  shasum waveform_analysis/energy_resolution_benchmark.py waveform_analysis/moller_calib.py >| $L/code.sha1
  one() { python waveform_analysis/energy_resolution_benchmark.py report --out $L $S/$1 "${@:2}" >| $L/logs/$1.log 2>&1; echo "$1 rc=$?" >> $L/logs/rc.txt; }
  for rt in 0p73GeV_H2 3p49GeV_H2 3p49GeV_H2_old; do one $rt & done
  ( one 2p24GeV_H2; one 2p24GeV_Ta_X17 ) &     # Ta borrows the 2.24 GeV H2 position correction of the same root (PC_SETTING)
  ( python waveform_analysis/moller_calib.py report --out $L $S/2p24GeV_Ta_X17 >| $L/logs/moller.log 2>&1; echo "moller rc=$?" >> $L/logs/rc.txt ) &
  wait          # BM / MC are loaded at each launch: no edit of them until the Ta report has started
  hash_ $1
}
hash_() {
  local L=$V4/cache/$1; : >| $L/hashes.txt
  for d in $RTS 2p24GeV_Ta_X17_moller; do for f in $TABLES $(cd $L/$d 2>/dev/null && ls ring/*.tsv 2>/dev/null); do
    [ -e $L/$d/$f ] && echo "$d/$f $(grep -v '^#' $L/$d/$f | shasum | cut -c1-40)" >> $L/hashes.txt
  done; done
}
cmp_() {
  local A=$V4/cache/$1 B=$V4/cache/$2
  for d in $RTS 2p24GeV_Ta_X17_moller; do for f in $TABLES $(cd $A/$d 2>/dev/null && ls ring/*.tsv 2>/dev/null); do
    [ -e $A/$d/$f ] || [ -e $B/$d/$f ] || continue
    if [ ! -e $A/$d/$f ] || [ ! -e $B/$d/$f ]; then echo "$d $f MISSING in one side"; continue; fi
    if cmp -s <(grep -v '^#' $A/$d/$f) <(grep -v '^#' $B/$d/$f); then echo "$d $f identical"; else echo "$d $f DIFFERS"; fi
  done; done
  if ls $PY/waveform_analysis/farm_scan/tests/test_*.py >/dev/null 2>&1; then
    (cd $PY && python -m pytest -q waveform_analysis/farm_scan/tests 2>&1 | tail -1 | sed 's/^/farm_scan tests: /')
  else echo "farm_scan tests: none present"; fi
}
case "${1:-}" in
  run) run $2 ;;
  hash) hash_ $2 ;;
  cmp) cmp_ $2 $3 ;;
  all) run $2; cmp_ ref_v3 $2 ;;
  *) sed -n 2,6p $0; exit 2 ;;
esac
