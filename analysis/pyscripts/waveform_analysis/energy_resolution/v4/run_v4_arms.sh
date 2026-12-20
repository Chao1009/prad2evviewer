#!/bin/bash
# run_v4_arms.sh: the BM / MC report arms of plan_v4_calibration_20261219 (V1-V3) into v4/cache/<arm>/ (gitignored); logs in <arm>/logs.
#   v4      : CHAIN v4 + NONLIN_TABLE, five run types (Ta after 2.24 GeV H2: it borrows that position correction) and the Ta Moller arm (Q2)
#   lms     : 2.24 GeV H2, LMS_CORR (split-ordinal cross fit);  v3_lmsb / lms_lmsb: OOS_HALF lms_batch without / with LMS_CORR (D7 batch split)
#   period / allruns: 2.24 GeV H2, GAIN_PERIODS per general.json period / all five runs pooled (D8)
PY=/Users/L00338853/work/PRad/prad2evviewer/analysis/pyscripts
C=$PY/waveform_analysis/energy_resolution/v4/cache
S=$PY/output/energy_resolution/scan
NL=nonlin_v4_20261219.json
cd $PY && source setup_env.sh >/dev/null && export MPLBACKEND=Agg
one() { local arm=$1 rt=$2; mkdir -p $C/$arm/logs; t0=$(date +%s)
  python waveform_analysis/energy_resolution_benchmark.py report --out $C/$arm $S/$rt "${@:3}" >| $C/$arm/logs/$rt.log 2>&1
  echo "$arm $rt rc=$? wall=$(( $(date +%s)-t0 ))s" >> $C/$arm/logs/rc.txt; }
V4=(--set 'CHAIN="v4"' --set "NONLIN_TABLE=\"$NL\"")
case "${1:-all}" in
  v4)
    for rt in 0p73GeV_H2 3p49GeV_H2 3p49GeV_H2_old; do one v4 $rt "${V4[@]}" & done
    ( one v4 2p24GeV_H2 "${V4[@]}"; one v4 2p24GeV_Ta_X17 "${V4[@]}" ) &
    ( mkdir -p $C/v4/logs; python waveform_analysis/energy_resolution_benchmark.py report --calib moller "${V4[@]}" --out $C/v4 $S/2p24GeV_Ta_X17 >| $C/v4/logs/moller.log 2>&1; echo "v4 moller rc=$?" >> $C/v4/logs/rc.txt ) &
    wait ;;
  v4lms)   # CHAIN v4 + LMS_CORR at 2.24 GeV H2 (D9: LMS on in v4 since the D7 verdict accepted it)
    one v4_lms 2p24GeV_H2 "${V4[@]}" --set LMS_CORR=True ;;
  lms)
    one lms 2p24GeV_H2 --set LMS_CORR=True &
    one v3_lmsb 2p24GeV_H2 --set 'OOS_HALF="lms_batch"' &
    one lms_lmsb 2p24GeV_H2 --set LMS_CORR=True --set 'OOS_HALF="lms_batch"' &
    wait ;;
  periods)
    one period 2p24GeV_H2 --set "GAIN_PERIODS=((25257, 25260),)" &
    one allruns 2p24GeV_H2 --set "GAIN_PERIODS=((25228, 25257, 25260, 25299, 25320),)" &
    wait ;;
  all) $0 v4; $0 lms; $0 periods; $0 v4lms ;;
esac
