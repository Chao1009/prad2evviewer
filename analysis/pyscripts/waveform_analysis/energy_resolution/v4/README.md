# v4 energy calibration chain (plan `notes/plan_v4_calibration_20261219.md`)

Opt-in `CHAIN="v4"` path next to the control-v3 default (default report stays byte-identical). V4 = this directory,
BM = `waveform_analysis/energy_resolution_benchmark.py`, C = `V4/cache`.

## Switches (BM `OVERRIDABLE`; `--set` takes Python literals)
- `CHAIN` ("v3" default | "v4"): v4 requires `NONLIN_TABLE`; `LMS_CORR` is set by hand (on at 2.24 GeV H2, since D7 accepted it).
- `NONLIN_TABLE`: path of `nonlin_v4_20261219.json` (per-ring R_r(E) = 1 + a u + b u^2, u = ln(E/3485 MeV), anchored per run type).
- `LMS_CORR` (False), `LMS_DIR` (`database/gain_factor/gain_correction`): per-event LMS member-energy factor, 2.24 GeV H2 only.
- `GAIN_PERIODS`: tuples of run lists pooled for the gain solve. `OOS_HALF`: cross-fit half selector (e.g. LMS batch parity).
- Example: `python $WA/energy_resolution_benchmark.py report ... --set 'CHAIN="v4"' --set 'NONLIN_TABLE="nonlin_v4_20261219.json"' --set 'LMS_CORR=True'`.

## Scripts
- `check_v4.sh run <label> | cmp <ref> <test> | all <test>`: default-path reports into `cache/<label>/` with sha1 of every table, compared with `cache/ref_v3` ("identical" lines), plus `farm_scan` tests when present.
- `run_v4_arms.sh [v4|lms|periods|all|v4lms]`: BM/MC arms into `cache/<arm>/`: `v4` (nonlinearity only, five run types + Ta Moller Q2 arm), `lms` (LMS_CORR) with `v3_lmsb`/`lms_lmsb` (OOS_HALF lms_batch halves), `periods` (`period`, `allruns`), `v4lms` (CHAIN v4 + LMS_CORR, 2.24 GeV H2, `cache/v4_lms`).
- `fit_nonlin.py`: fits R_r on the L1 even splits, writes `nonlin_v4_<date>.json` and `l1_reclosure_<date>.tsv`.
- `lms_corr.py`: `drift` (writes `lms_drift_<date>.tsv`), `coverage`, `verdict <v3> <lms> [<v3 batch> <lms batch>]` (D7 rows to `lms_verdict_<date>.tsv`).
- `period_gains.py`: per-run vs period vs all-run gains, L2 bound -> `period_gains_<date>.tsv`.
- `v4_report.py`: side-by-side report (`--v3 ROOT --v4 ROOT --out DIR`, `--selftest`).

## Recipe order
1. `check_v4.sh` (default path identical). 2. `run_v4_arms.sh` (v4 and LMS roots). 3. `fit_nonlin.py`.
4. `lms_corr.py drift`, then `verdict` on the LMS roots. 5. `period_gains.py` on the real roots. 6. `v4_report.py`.
7. FIT overlay: `python $WA/energy_resolution_fit.py --root $C/ref_v3 --tag v3 --compare $C/v4 --compare-tag v4 --out $V4`.

## Outputs
`v4_calibration_<date>.{pdf,tsv}` (Table 21 rows v3 vs v4 with sigma_v4/sigma_v3 = 1 - a'_r within 2 SE, L1 closure, R_r and a'_r,
gain maps, LMS drift and verdict, periods, official-nl1 arm, Ta Moller v3 vs Q2 arm), `table21_v4_draft.md`,
`nonlin_v4_<date>.json`, `l1_reclosure_<date>.{tsv,pdf}`, `lms_drift_<date>.tsv`, `period_gains_<date>.tsv`.
Every TSV has a `#` header naming inputs and switches; percentages carry an error column.

## Caches
`cache/` holds BM report roots (`ref_v3`, `v4`, `lms`, `v3_lmsb`, `lms_lmsb`, `period`, `allruns`) and state npz; gitignored
(`**/cache/`), under 1 GB. Nothing is deleted by these scripts.

## Results
Table 21 v3 vs v4, the D7 / D9 consequence (2.24 GeV row = v4 + LMS) and the V1 closure status: `table21_v4_draft.md` and the plan Log.
