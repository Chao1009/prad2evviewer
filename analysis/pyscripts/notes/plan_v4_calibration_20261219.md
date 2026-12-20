# Plan: v4 energy calibration chain (nonlinearity, LMS batches, period gains) — 2026-12-19

Date: 2026-12-19. Status: executed 2026-12-19 (approved by the user: "adopt (a)-(c)"); V1 closure targets not met (Log); Q1/Q2 on supervisor defaults pending the user. Paths are relative to
`/Users/L00338853/work/PRad/prad2evviewer/analysis/pyscripts` unless absolute. WA = `waveform_analysis`; BM =
`WA/energy_resolution_benchmark.py`; MC = `WA/moller_calib.py`; FIT = `WA/energy_resolution_fit.py`; LE =
`WA/pileup_analysis/low_energy`; V4 = `WA/energy_resolution/v4` (new, all scripts of this plan); SCAN =
`output/energy_resolution/scan/<rt>/run_<run>.npz`; TEX = `WA/writeup/waveform_analysis_prad2_x17.tex`; DB =
`/Users/L00338853/work/PRad/prad2evviewer/database`; RES = `/Users/L00338853/work/PRad/prad2evviewer/.supervisor/working/research/2026-12-19-calibration-chain-vs-slides.md`;
PLAN-LE = `notes/plan_low_energy_reco_20261121.md`. "Table 21" = `tab:calibres` (TEX:1510-1530; the number is the
write-up's, not confirmed in the sources).

## Goal

Purpose: adopt (a)-(c) of RES §4 as an opt-in `CHAIN="v4"` path of the control-v3 chain and report v3 vs v4 side by
side: (a) a nonlinearity term validated on E_rec/E_pred vs energy (the L1 Møller-closure bins), (b) an LMS batch gain
correction tested out of sample on the Table 21 numbers, (c) period-pooled gains as a cross-check on the L2 spread.
Inputs: the existing SCAN npz (per-event hits: `ev_number`, `ev_split`, `h_ev`, `h_mod`, `h_e`, `h_a`; BM:1056-1066),
the L1 pair caches `LE/cache/l1_pairs_<rt>.npz` (fields run, split, ev, seed, x, y, e, er, mi, me),
`DB/gain_factor/gain_correction/prad_0252xx_gain_corr.root` (60 runs, 2.24 GeV only), `DB/runinfo/general.json`
periods, `notes/rcdb_runs_prad2_20261117.tsv` run times. No new scan is needed.
Outputs: `V4/v4_calibration_<date>.{pdf,tsv}` (v3 vs v4: Table 21 rows per run type, L1 closure before/after,
per-module gain maps, LMS drift bound, period-vs-run gain spread), `V4/nonlin_v4_<date>.json` (the fitted term),
`V4/table21_v4_draft.md` (draft Table 21-v4 rows), FIT extended to overlay v3 and v4, BM and MC with the opt-in
switches. Non-goals: TeX edits (user decides after V4); farm-script changes (`WA/farm_scan`, discussed after V4);
bowl-shape tables, damped update, manual iteration (RES §4 "do not adopt"); lead glass; new cuts; git; deletions.
Expected change size: BM about 150 lines, MC about 40, FIT about 30, V4 scripts about 550 new lines, `V4/README.md`
about 40; no existing output overwritten: BM report tables go to `output/energy_resolution/v4_<date>/<rt>/`, the
summary PDF, TSV and JSON to `V4/`.

## Approach

Each term is a separate `--set` constant (BM has no env vars; `OVERRIDABLE`, BM:250), all inert at default, so the
default report stays byte-identical (checked by `output/energy_resolution/control_phase2_v3_20261114/check_identical.sh`).
The nonlinearity is a per-ring function of cluster energy applied after gains and position correction (`apply_arm`,
BM:2109) and anchored to 1 at each run type's elastic-peak energy, so the per-run gain solve (`solve_gains`,
BM:1679) and the elastic-peak position are unchanged by construction; the peak width scales by the Jacobian
1-a'_r, a'_r = dlnR_r/dlnE at E_ep,rt (about 0.04 from the L1 slopes, so σ/E 1.746 → about 1.68 % at 2.24 GeV), which
is reported next to each Table 21-v4 row and is Q1 for the user (D3). Its parameters are
fitted on the L1 strict-arm bins of the even splits and validated on the odd splits, the higher cluster of each pair,
E1+E2, and the Ta pairs (D4). The LMS factor is a per-event member-energy multiplier applied before the solve, modelled
on `exotic_apply` (BM:1279), joined on `(run, ev_number)` (D6). Period pooling reuses `GAIN_COMBINE_RUNS` (BM:2193)
with a period map (D8). The report script reads the v3 and v4 report tables and the L1 TSVs and writes one PDF+TSV.
Rejected: fitting the nonlinearity on σ at the elastic peak (TEX:1506 tested that; it cannot see a scale bias at
200-700 MeV, RES §4); a global energy-independent gain plus the official 3.49 GeV-anchored nl1 (moves the 0.73 and
2.24 GeV elastic peaks by the L2 spread and would change Table 21); re-scanning (SCAN already has per-event data).

## Decisions

- D1 Form (recommended): per ring r, R_r(E) = 1 + a_r·u + b_r·u², u = ln(E/E_0), E_0 = 3485 MeV, E the v3 cluster
  energy after gains and position correction; v4 energy E' = E·R_r(E_ep,rt)/R_r(E), with E_ep,rt the elastic energy
  E'(θ) at the ring centre for the run type (`e_elastic`, BM:1395; `e_moller`, BM:1400). Why
  log and quadratic: the L1 bias relative to each run type's own peak is -6.6 % at 300-400 MeV (0.73 GeV), -6.6 to
  -3.5 % over 400-1100 MeV (2.24 GeV) and -1.1 to -2.7 % over 800-1800 MeV (3.49 GeV) (`LE/L1_moller_closure_20261121.tsv`,
  closure_low rows), a curve that bends (and at 2.24 GeV turns over below 500 MeV); the official linear t = (E-base)/1000 GeV (nonlinearity.cpp:306,
  HyCalCluster.cpp:457-473) cannot bend. The official form is kept as a comparison arm (D5).
- D2 Granularity: per ring (I1, I2, I3, M, O where populated) now; per module later on ifarm (decided from the repo, not
  a user question; `notes/plan_farm_scan_20261219.md` F3/F5 carries the ifarm step): L1 gives only n≈44 pairs per
  module at 0.73 GeV (35 at Ta), and only 142 modules have ≥300 seeds at all three energies (`gains.tsv` summed over runs).
- D3 Anchoring per run type keeps the gain solve, the even/odd cross-fit (BM:2872-2880) and `res_cb_oos` as in v3; the
  cross-energy consistency of the gains is reported, not enforced, in V3 (L2 residual). The v4 width is σ_v3·(1-a'_r)
  by construction; the Table 21 check is therefore σ_v4/σ_v3 = 1-a'_r within 2 SE (no extra broadening), and the draft
  Table 21-v4 quotes σ_v4 with a'_r in a column (recommended) or σ_v3 with σ_v4 and a'_r as extra columns if the user prefers
  (Q1); E' is applied everywhere in both cases; a'_r is extrapolated from the last populated L1 bin to the anchor (Risks).
- D4 Fit inputs and validation: fit on the strict-arm lower cluster of even splits (ordinal of the split within
  its run, as BM:2876), 100 MeV E_pred bins per ring (le1 `BIN`, LE1:54), three H2 energies jointly (shared R_r, per-rt anchors);
  validate on odd splits, the higher cluster, E1+E2, Ta pairs (not fitted). Targets: |bias| < 1 % for E_pred ≥ 300 MeV
  per ring and energy; E1+E2 within 0.5 % of the expected value (-0.49/-0.16/-0.10 %); σ_v4/σ_v3 = 1-a'_r within 2 SE (D3).
  The form (D1 vs official vs linear-in-u) is chosen by the odd-split χ²; the choice is logged, not a user question.
- D5 Arms in the L1 re-closure: v3; v3 + official nl1/nl2 (`NONLINEAR=True`, BM:209; June7 file: nl1 nonzero for 1006
  of 1151 W modules, median -0.0047, range -0.062 to +0.118, base_energy about 3470 MeV, so at 0.73 GeV
  t≈-2.7 is an extrapolation); v4 (D1). Only v4 feeds the Table 21-v4 draft.
- D6 LMS: 2.24 GeV H2 only (25228, 25257, 25260, 25299, 25320 have files; no 0.73, 3.49 or Ta file locally). Factor
  per batch and module: `gain_W` averaged over LMS1-2 (`ref_PMT` 12 digit mask, `analysis/include/gain_factor.h:176-188`)
  divided by its run mean (the per-run gain absorbs any constant, so `ref_run` normalisation is not needed); batch
  lookup is the last batch with `event_num_start ≤ ev_number` (gain_factor.h:219-227); batches of 4000 LMS events
  (GainCorrCompute.h:30), 4-23 per run; `gain_W == 0` means a failed fit, factor 1 (uproot: A3). Expected effect: a scratch uproot pass over the five files (planner-worker, 2026-12-19, not
  kept; slice 3 reproduces it as `lms_drift_<date>.tsv`) gave a within-run drift of 0.06-0.09 % RMS (median module),
  0.13-0.18 % at p99, about 0.003 % in quadrature on 1.746 %, below the 0.004 SE, so V2 is expected to yield a bound.
- D7 Out-of-sample test for LMS: arms v3 and v3+LMS, both through the existing even/odd cross-fit; plus the brief's
  batch split (gains from even batches, σ/E and CB peak on odd batches). Acceptance: Δσ/E ≤ 0 within SE and |Δμ| ≤ 2
  SE per run type; else LMS stays off in v4 and the bound is reported.
- D8 Periods: a ≥8 h beam period cannot be built from local data (runs 1-2 h long; 25228 / 25257+25260 / 25299 / 25320
  fall in four general.json periods, from_run 25200/25255/25292/25311). V3 compares per run (v3), per general.json
  period (25257+25260 pooled) and all five runs pooled, and recomputes the L2 bound (`LE/le2_gain_consistency.py:195`)
  with each; full ≥8 h periods are deferred to the ifarm scan (`notes/plan_farm_scan_20261219.md` F3/F5).
- D9 Switches: `CHAIN="v3"` (v3|v4), `NONLIN_TABLE=""` (path), `LMS_CORR=False`, `LMS_DIR=DB/gain_factor/gain_correction`,
  `GAIN_PERIODS=()` (tuples of run lists), all in `OVERRIDABLE`; `CHAIN="v4"` implies the table and, for 2.24 GeV, LMS
  only if V2 accepted. MC: `CHAIN`/`NONLIN_TABLE` honoured in `ecal`/`corrected` (MC:364, 493) and removed from its
  `unsupported` list (MC:196) only for these two names (Q2).
- D10 Cuts stated where they apply: BM control gate and pool cuts as v3; L1 applies the V3 saturated-seed veto on
  2.24/3.49 GeV H2 (LE1:56, 347-351; removes 0 pairs) and cannot apply the chi2/dof > 4 & E < 100 MeV cut or the exotic
  f1-f4 flags (LE1:19-20; no per-row chi2 in SCAN, every L1 cluster ≥ 200 MeV). No new cut in v4.
- D11 Conventions: PbWO4 only; 24937 excluded (`EXCLUDE_RUNS`, BM:240); every percentage with a Wilson 68 % interval or
  binomial error; no git operations; no deletions; caches under `V4/cache/` (gitignored by `**/cache/`), under 1 GB.
- D12 FIT update: `--root <report root>` and `--tag <label>` arguments plus a `--compare <root2>` overlay (v3 and v4
  curves on one figure, both parameter sets in the TSV); default call unchanged and byte-identical.

## Outline

- BM: constants (D9) near BM:209-250; `nl_view`/`apply_arm` (BM:2101-2133) gain a `nonlin` argument (ring → (a, b),
  E_ep per rt and ring) applied after `pc_eval`; `split_job` (BM:2469) applies the LMS factor to `me` before the pools
  reach `corrections` (BM:2181), modelled on `exotic_apply` (BM:1279); `corrections` pools runs per `GAIN_PERIODS`
  entry instead of per run when set (BM:2168-2204). Gotcha: `nl_view` output is also the solve input (BM:2181); the
  nonlinearity must enter after the solve, not in the training pools. Docstring (BM:1-30) and
  `WA/energy_resolution/README.md` list the new switches.
- MC: `ecal`/`corrected` apply the same table by seed ring; `resolve_report_globals` (MC:188-201) accepts the two names.
- FIT: argparse replaces the fixed paths (`energy_resolution/<rt>/summary.tsv`); dated output `resolution_fit_<tag>.*`.
- `V4/fit_nonlin.py`: reads the four L1 caches, rebuilds E_pred as le1 does (import `le1_moller_closure` helpers,
  `selection` LE1:331), fits D1, writes `nonlin_v4_<date>.json` {ring: [a, b], E0, E_ep by rt} and the closure arms TSV.
- `V4/lms_corr.py`: `load_lms(run) -> (event_num_start[], factor[nbatch, 1156])`, `factor_at(ev_number)`; drift table.
- `V4/period_gains.py`: period map from general.json + rcdb times; runs BM report with `GAIN_PERIODS`; MAD tables.
- `V4/v4_report.py`: side-by-side tables and figures; `table21_v4_draft.md`.
- `V4/check_v4.sh`: default-path hash check (wraps `check_identical.sh`) and `pytest WA/farm_scan/tests`.

## Slices

1. Scaffold and regression guard (V5 first half): constants, inert branches, `check_v4.sh`; reference report tables
   copied to `V4/cache/ref_v3/` before any edit. Tests: `test_default_identical: report at control gate, 5 rt ->
   check_identical.sh all "identical"`; `test_overridable: --set CHAIN=v4 without NONLIN_TABLE -> clear error`.
   Checkpoint: `V4/check_v4.sh` prints only "identical" lines and farm_scan tests pass.
2. Nonlinearity (V1): `fit_nonlin.py`, BM/MC application, L1 re-closure arms. Tests: `test_anchor: R(E_ep,rt) ratio
   = 1 -> elastic peak unchanged to 1e-9`; `test_oos_closure: odd-split bias per ring, E ≥ 300 MeV -> |bias| < 1 %`;
   `test_esum: E1+E2 -> within 0.5 % of expected`; `test_table21: v4 res_cb_oos / v3 -> 1-a'_r within 2 SE`. Checkpoint:
   `python V4/fit_nonlin.py` writes the JSON and `V4/l1_reclosure_<date>.tsv`; `BM report --set CHAIN=v4 ...` runs.
3. LMS (V2): `lms_corr.py`, `split_job` hook, drift table, out-of-sample arms at 2.24 GeV. Tests: `test_lookup: ev
   before first batch / after last -> first / last batch`; `test_zero_gain: gain_W 0 -> factor 1`; `test_join:
   factors per split cover > 99 % of events`; `test_oos: Δσ/E, Δμ with SE -> D7 rule`. Checkpoint: `V4/lms_drift_<date>.tsv`.
4. Periods (V3): `period_gains.py`. Tests: `test_period_map: 25257, 25260 -> same period; 25228 -> own`;
   `test_pooled_solve: pooled gains for a module with n ≥ 1000 in both runs -> within 2 σ_g of each per-run gain`;
   `test_l2_residual: bound rows per ring with bootstrap error`. Checkpoint: `V4/period_gains_<date>.tsv`.
5. Report and FIT (V4, V5 second half): `v4_report.py`, FIT arguments, README. Tests: `test_fit_default: FIT with no
   arguments -> byte-identical resolution_fit.tsv`; `test_report_rows: one Table 21 row per rt for v3 and v4 with SE`;
   `test_intervals: every percentage column has an error column`. Checkpoint: `V4/v4_calibration_<date>.{pdf,tsv}`
   and `V4/table21_v4_draft.md` exist; `check_v4.sh` still prints only "identical".

## Verification

`V4/check_v4.sh` (default path identical for the five run types, farm_scan tests green); the L1 odd-split closure
table meets D4 per ring and energy or the plan logs which rings fail and why; Table 21-v4 rows obey σ_v4/σ_v3 = 1-a'_r within 2 SE; the
PDF shows per-module gain maps v3 vs v4 and the LMS drift bound; every TSV has a `#` header naming inputs and switches.

## Risks

- The L1 bias may be partly cluster-level (threshold loss, no position correction at 0.73 GeV), not module response; a
  per-ring R absorbs it empirically, which is what the closure target measures, but the physical reading stays open.
- Ring O at 0.73 GeV (2674 pairs) and ring M at 3.49 GeV (123 pairs) are thin; the fit falls back to the nearest ring.
- The Ta term (Q2) rests on H2-derived R applied to Ta modules I2-O; a Ta closure failure means Ta keeps v3.
- At 2.24 GeV the L1 bins end at 1100-1200 MeV and at 3.49 GeV at 1700-1800 MeV, so R_r between the last populated
  bin and the anchor, and a'_r at the anchor, come from the quadratic alone; the higher cluster and E1+E2 (D4) reach
  closer to the peak and partly cover this.
- `ev_number` offsets per split in SCAN are unverified against `event_num_start` (A2); slice 3 checks coverage first.
- FIT's dated 11/15 files came from `output/energy_resolution/control_phase2_v3_20261114/resfit.py`, not FIT's default;
  the v4 overlay uses explicit `--root` paths so the two are not confused.

## Scope Notes

In: (a)-(c), the report, FIT and BM/MC switches, the regression guard. Out: the Goal's non-goals; per-module nl on ifarm;
`THR_DUMP` and `EXOTIC_HOOK` (BM:132, 137; untouched). Binding: control v3 stays the default chain
(`.supervisor/memory/decisions/2026-11-14-control-v3-is-the-energy-resolution-chain.md`); PbWO4 only
(`conventions/2026-11-17-waveform-studies-look-at-pbwo4-only.md`); percentages carry intervals
(`conventions/2026-11-18-percentages-carry-statistical-uncertainty.md`); no large files in git
(`conventions/2026-11-19-git-never-commits-large-data-files.md`).

## Assumptions

- A1 The L1 caches hold enough to recompute E_pred and the ring without a re-scan (fields listed in Goal; checked in
  slice 2 by reproducing the 11/21 closure_low rows to 0.01 %).
- A2 SCAN `ev_number` is the DAQ event number that `event_num_start` indexes (checked in slice 3 by join coverage).
- A3 uproot 5.7.7 (present in the user's python; PyROOT absent) reads the 60 files (checked by `test_lookup`).

## Work Packages

Cost basis (Mac): BM report 50-230 s per run type at the control gate (`control_phase2_v3_20261114/logs/walltimes.txt`), doubled by the cross-fit; one L1 re-closure pass
about 5 min per run type; no scan. Total under 4 h of machine time plus the implementation.

| id | package | Deps | cost | Status |
|---|---|---|---|---|
| V5 | regression guard (slices 1, 5) | none | 1 h | done |
| V1 | nonlinearity | V5 (scaffold) | 1 day impl, 1 h runs | done (targets not met) |
| V2 | LMS batch correction | V5 | 0.5 day, 30 min runs | done |
| V3 | period-pooled gains | V5 | 0.5 day, 30 min runs | done |
| V4 | results report, FIT, draft Table 21-v4 | V1, V2, V3 | 0.5 day | done |

### V1: Nonlinearity
- Goal: a per-ring term (D1) in BM and MC behind `CHAIN=v4`; done when slice-2 tests pass or the failing rings are logged.
- Owns: `V4/fit_nonlin.py`, `V4/nonlin_v4_<date>.json`, `V4/l1_reclosure_<date>.tsv`, BM `nl_view`/`apply_arm`, MC
  `ecal`/`corrected`.
- Deps: V5 (slice 1)
- Stages: execute
- Status: done
- Artifacts: ->

### V2: LMS batch correction
- Goal: per-event LMS factor at 2.24 GeV with the D7 out-of-sample verdict; done when `lms_drift_<date>.tsv` and the
  verdict row exist.
- Owns: `V4/lms_corr.py`, `V4/lms_drift_<date>.tsv`, BM `split_job` hook.
- Deps: V5 (slice 1)
- Stages: execute
- Status: done
- Artifacts: ->

### V3: Period-pooled gains
- Goal: per-run vs period vs all-run gains at 2.24 GeV and the L2 residual per ring; done when `period_gains_<date>.tsv` exists.
- Owns: `V4/period_gains.py`, `V4/period_gains_<date>.tsv`, BM `corrections` period pooling.
- Deps: V5 (slice 1)
- Stages: execute
- Status: done
- Artifacts: ->

### V4: Results report
- Goal: v3 vs v4 side by side with a draft Table 21-v4; done when slice-5 tests pass.
- Owns: `V4/v4_report.py`, `V4/v4_calibration_<date>.{pdf,tsv}`, `V4/table21_v4_draft.md`, FIT, `V4/README.md`.
- Deps: V1, V2, V3
- Stages: execute, write
- Status: done
- Artifacts: `V4/v4_calibration_<date>.{pdf,tsv}`, `V4/table21_v4_draft.md`

### V5: Regression guard
- Goal: default path byte-identical and farm_scan unaffected; done when `check_v4.sh` is clean after slice 5.
- Owns: `V4/check_v4.sh`, `V4/cache/ref_v3/`, BM constants and `OVERRIDABLE`, MC `resolve_report_globals`.
- Deps: none
- Stages: execute
- Status: done
- Artifacts: ->

## Questions

- Q1 Table 21-v4: quote σ_v4 (the v4 energy's width, smaller than v3 by the Jacobian 1-a'_r, about 4 % relative at
  2.24 GeV, with a'_r shown in a column), or keep the v3 width and let v4 act only below the elastic peak?
  Recommended: σ_v4 with the column; it is the resolution of the corrected energy, and the brief's "unchanged" test
  becomes σ_v4/σ_v3 = 1-a'_r (D3).
- Q2 Does the Ta Møller calibration (MC) get the same H2-derived per-ring term? Recommended: yes, applied after the
  Møller gain solve as in BM (D3), as a separate arm reported in V4 with the Ta L1 closure; the Ta row of Table 21-v4
  adopts it only if that closure passes D4, else Ta keeps v3.

## Log

- 2026-12-19 executor: V5 guard: check_v4.sh pre-edit reference vs final default run, 77/77 tables identical (incl. ring/*.tsv, summary.md, Ta Moller), farm_scan tests 45 passed.
- 2026-12-19 executor: V1 fit (log-quadratic, odd-split chi2 324.5 vs linear 559.5, official nl1 3459, v3 4971; I1<-I2, O<-M fallbacks); L1 targets NOT met: odd-split |bias| < 1 % at >= 300 MeV in 0/8 H2 cells (worst +2.61 +- 0.19 %, 2.24 GeV M), E1+E2 -1.01 / -0.68 / +0.01 % (0.73 / 2.24 / 3.49; pass only at 3.49), Ta closure fails in every ring; a' at 2.24 GeV 0.023 (plan expected 0.04). Cause not established: failing bins at ring edges and below the peak, pooled fit chi2/ndf 10.5 (7 to 18 per ring); candidates per Risks (cluster-level bias, quadratic extrapolation to the anchor). Moller peak_pct and period spread rows carry no SE (sources give none).
- 2026-12-19 executor: Table 21 v3 -> v4 (res_cb_oos, %): 0.73 3.160+-0.018 -> 2.954+-0.016; 2.24 1.746+-0.004 -> 1.708+-0.004 (v4+LMS 1.705+-0.004); 3.49 1.470+-0.007 -> 1.463+-0.007; 3.49 old 1.443+-0.007 -> 1.435+-0.007; Ta keeps v3 1.987+-0.025 (v4 1.941 info only); sigma_v4/sigma_v3 = 1 - a' within 2 SE at all four H2 types (pulls 0.51, 0.36, 0.04, -0.09); peak shifts <= 0.04 %.
- 2026-12-19 executor: V2 LMS drift 0.06-0.09 % RMS (median module), 0.13-0.18 % p99; join coverage 100 %; D7 accept (even/odd dsig -0.0025+-0.0015, batch split -0.0003+-0.0015; batch halves lopsided) -> LMS on in v4 at 2.24 GeV.
- 2026-12-19 executor: V3 periods: sigma/E per run 1.7458, period 1.7441, all 1.7441 (+-0.004; deltas null); L2 bound per ring unchanged within errors (I1 1.18/1.16/1.17, I2 0.79/0.70/0.73, I3 0.97/0.97/0.95, M 0.95/0.91/1.00 %); pooled_solve within 2 sigma_g 84+-6 % (period), 50+-8 % (all); ring O empty in the bound population.
- 2026-12-19 executor: Q2 Moller arm (anchor at the Moller mean E_pred, critic C1) over-corrects: cluster oos 4.095 -> 4.262 %, peak -0.61 -> -1.10 %; Ta keeps v3.
- decision: Q1 = Table 21-v4 quotes sigma_v4 with a'_r as a column; acceptance sigma_v4/sigma_v3 = 1 - a'_r within 2 SE (supervisor default, pending the user).
- decision: Q2 = Ta Moller calibration gets the H2-derived term after the Moller solve as a reported arm; the Ta row adopts it only if the Ta L1 closure passes; it fails, so Ta keeps v3 (supervisor default, pending the user).

## Todo

- [x] V5: slice 1 (constants, `check_v4.sh`, reference tables, farm_scan tests)
- [x] V1: slice 2 (`fit_nonlin.py`, BM/MC term, L1 re-closure arms, Table 21 check)
- [x] V2: slice 3 (`lms_corr.py`, hook, drift table, out-of-sample verdict)
- [x] V3: slice 4 (`period_gains.py`, L2 residual)
- [x] V4 + V5: slice 5 (`v4_report.py`, FIT arguments, README, draft Table 21-v4, final hash check)
