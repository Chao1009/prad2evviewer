# Open questions and pending items, consolidated 2026-11-19

This file collects every item that was still open on 2026-11-19 across the md files under `analysis/pyscripts/` (excluding
`.supervisor/` and `waveform_analysis/pileup_analysis/exotic_study/`). Each origin file carries the tag
`[open 2026-11-19 -> notes/open_questions_20261119.md]` on the item. Answered and superseded items stay in their origin
files with their tags and are not repeated here. Paths are relative to `analysis/pyscripts/`; `WA` = `waveform_analysis/`,
`IMP` = `WA/energy_resolution/improvement/`, `PV` = `notes/plan_pileup_fit_validation_20261116.md`. Line numbers are those
of 2026-11-19. Items marked *parked* belong to a parked track and need no action until the user reopens it.

Live plans and their next steps: `notes/plan_energy_resolution_improvement_20261112.md` (P14 left; then the curator
close-out), `notes/plan_p14_snake_scan_20261114.md` (farm pass, blocked on the ifarm login), `PV` (gate 1 on T3a;
linearity S1-S3 running), `notes/plan_amplitude_calibration_20261114.md` (parked at P2), `notes/plan_ifarm_scans_20261119.md`
(being written 2026-11-19).

## Energy resolution

| # | Item | Origin | Date |
|---|---|---|---|
| E1 | Which X17 resolution to quote: ep 1.987 %, pre-window pooled 1.98 %, or Møller pair sum 2.09 ± 0.04 % (no decision recorded) | `WA/energy_resolution/2p24GeV_Ta_X17_moller/README.md:76`; `WA/energy_resolution/2p24GeV_Ta_X17_hvcheck/README.md:36`; PV Log 2026-11-17 | 2026-11-17 |
| E2 | P14 transfer gate on the pooled farm scan, then P14.6 or the P14 conclusion; re-assess the merged-variant "artefact" argument | `notes/plan_p14_snake_scan_20261114.md` Todo; `IMP/P14_snake_scan.md:8` | 2026-11-14 |
| E3 | Curator close-out of the energy-resolution plan after the P14 verdict | `notes/plan_energy_resolution_improvement_20261112.md` Todo | 2026-11-14 |
| E4 | Optional, only if asked: per-run gain-drift check; position-correction arm at 0.73 GeV on v3 / on top of P16; Ta-specific position map | `notes/archive/week_plan_20261117.md` §3; `IMP/control_phase2_v3.md:194`; `IMP/P16_threshold_corr.md:131` | 2026-11-14 |
| E5 | Pulses inside `peak_pileup_gap` of the main pulse are unbounded in the snake-scan edge fit | `IMP/P14_edge_pileup_check.md:53` | 2026-11-14 |
| E6 | control v3 open points: mechanism of the 2.24 GeV `tail_lo_f` rise (waived); cause of the failed Ta P16 table; sub-additive 2.24 GeV M-ring step; resolution fit has zero degrees of freedom without the 3.49 GeV old runs; second-order paths of the cross fit | `IMP/control_phase2_v3.md:192-200`; `IMP/P16_threshold_corr.md:110` | 2026-11-14 |
| E7 | O and T ring constants (P14, Møller pairs, cosmics) and a production consumer for the P7 ring constants | `IMP/control_phase2_v3.md:196,199`; `IMP/P7_beyond_pool.md:42,52` | 2026-11-13 |
| E8 | Ta block-H gains need a calibration that frees the inner ring | PV Log 2026-11-18 (P9 deferred); `.supervisor/roadmap.md` item 2 | 2026-11-18 |
| E9 | Shape factor: store decision says "all four H2 types", control v3 applies it at 2.24/3.49 GeV only (0.73 GeV factor −0.13 pp residual, off); Ta refit on its own pool not done | `IMP/control_phase2_v2.md:76`; `IMP/control_phase2_v3.md` L141; `.supervisor/memory/decisions/2026-11-14-shape-factor-refit-adopted-at-all-h2-types.md` | 2026-11-14 |
| E10 | P16 slice-1 module-property confound; root cause of the 0.75× rotated I(φ) | `IMP/P16_threshold_corr.md:132`; `IMP/P10_phase_corr.md:62` | 2026-11-13 |
| E11 | Lead glass: correction with the stored raw lead-glass integral (rescan; P11 says not recommended); is lead glass in the PRad-II acceptance at all (all lead-glass calibration factors are 0) | `IMP/P11_boundary_lg.md:57`; `notes/energy_resolution_improvement_options_20261112.md:361,378` | 2026-11-12 |
| E12 | Seed-time-aware merge in C++ `grow_island`; time-walk correction of small late members; origin of the late timing tail; clipped-seed time pick-off (WaveAnalyzer fallback, about 0.6 ns off MF) not validated | `IMP/P8_secondaries_acceptance.md:107`; `IMP/P15_tgate_calibrated.md:147`; `notes/timing_consistency_gate_vs_crosstalk_20261113.md:66,80,81` | 2026-11-13 |
| E13 | 0.73 GeV seed-indexed refinement replication; E/E_ee flat-vs-azimuth check | `IMP/P6_gain_arm.md:98`; `IMP/P2_results.md:32` | 2026-11-13 |
| E14 | Options never run: common-mode noise subtraction (option 10), template refinements (option 11); HV and temperature history (−2 %/°C light yield) not studied; which metric matters for the cross section (CB core or tail fraction); fourth beam-energy point; PRad-I in-beam ep width at 1.1/2.2 GeV from a primary source | `notes/energy_resolution_improvement_options_20261112.md:365-380` | 2026-11-12 |
| E15 | Amplitude track (*parked*): Q3-Q6 of the plan; P2 rescan with cfd7/sum5; out-of-sample check of the sum variants; the 0.44 gain-solve cost; cluster-level U2 subtraction test | `notes/plan_amplitude_calibration_20261114.md` Open Questions, Todo; `IMP/AMP_P1b_excess.md:83,89,91`; `IMP/AMP_P1_estimators.md:44` | 2026-11-14 |
| E16 | 0.73 GeV fit: Gaussian ±2σ width (8-10 %) disagrees with the Crystal Ball (3.7 %); CB vs Gaussian "not decided" | `WA/opens.md:32` (item 5); `notes/archive/plan_r5_20261028.md` Decisions 2026-10-29; `notes/PbWO4_energy_resolution_summary.md:489` | 2026-10-29 |
| E17 | Whether `database/runinfo/general.json` should name the `x17_*_fadc` calibration files (factors about 6 % larger) | `notes/archive/plan_ri_20261104.md:214`; `notes/PbWO4_energy_resolution_20261021.md:184`; `notes/PbWO4_energy_resolution_20261105.md:120` | 2026-10-21 |
| E18 | Radians/degrees bug at `analysis/tools/hycal_energy_bowl_shape.cpp:179,231` (`atan2` passed to `ExpectedEnergy`); energy_bias, Geant4 profile and R6 on the R5nr-ri gains | `notes/PbWO4_energy_resolution_20261105.md:114`; `notes/rerun_inventory_20261104.md:140,168` | 2026-11-04 |
| E19 | Templates: pool selection order "still needs some thought"; noisy single-pulse templates; borrowed σ(t) for about 500 outer modules; no final critic review of `template_extract.py` | `WA/opens.md:89,93,95,101` (items 14-16, 19) | 2026-11-11 |
| E20 | Cross-talk: coupling upstream of the digitizers inferred, not tested; 24-40 % of late hits without a partner (full partner scan vs the cable map); partner veto not adopted; raw waveforms of the 10-50 MeV second-population seeds; fold the one-off analyses (`seed_chi2_two_peaks_10_50MeV.*`, `late_component.*`) into `crosstalk_study.py` or not | `WA/opens.md:107,113,115,117` (items 20-23); `WA/opens.md:120` (item 24) | 2026-11-11 |
| E21 | October chain residues not revisited under control v3: f(A) rejection reading; gains not refit after the position correction; peak-yield ratios 0.986/0.994 with position correction; b² < 0 and c² < 0 fits; Ta candidates above 1.2 E_beam (25825); Ta gated worse than legacy for best-50; Ta regression and S1 residual; `member_e` vs `e_mev` mismatch for 2.6 % of members; pool-module count vs the 138 used; R4 vs R5 +0.0078 pp not re-verified; LMS convention at 2.24 GeV; position-correction constants without rationale | `notes/PbWO4_energy_resolution_20261025.md:863-876`; `_20261027.md:78`; `_20261029.md:119,122`; `_20261030.md:118`; `notes/ep_resolution_walkthrough_20261102.md:819,820`; `notes/rerun_inventory_20261104.md:130-141`; `notes/position_correction_20261105.md:192`; `notes/PbWO4_methods_summary_20261027.md:391,392` | 2026-10-25 to 11-05 |
| E22 | Never-run October items: energy-dependent seed-time window W(E) in C++ (approved in principle); 2.24 GeV spectrum bimodality in 25260/25299/25320; 3x3/5x5 window sum vs island sum; X17 three-cluster ROC vs ΔT_max; module-level resolution maps on the benchmark records | `notes/archive/plan_20261021.md:404,406`; `notes/archive/plan_20261023.md:450`; `notes/archive/plan_waveform.md:153,275`; `notes/archive/PLAN_energy_resolution_benchmark.md:86`; `notes/PbWO4_energy_resolution_summary.md:654` | 2026-10-21 to 11-11 |
| E23 | ML cluster-level regression V1-V5 (*parked*) | `plans/plan_ml_clustering_20261027.md:117-121` | 2026-10-27 |

## Pile-up fitter

| # | Item | Origin | Date |
|---|---|---|---|
| F1 | Gate 1: the user's decision on starting T3a (per-module shape error); T3b/T3c not indicated; T3-T9 all wait on it | PV Todo; PV Log 2026-11-17 "user decision on starting T3a pending" | 2026-11-17 |
| F2 | T2 flat-top study "doesn't really work as I expected. I will think more" (user rethink pending) | PV Log 2026-11-17 | 2026-11-17 |
| F3 | Amplitude-vs-integral linearity S4-S7 (S1-S3 running) | PV "Amplitude-vs-integral linearity" | 2026-11-19 |
| F4 | 21k full-energy single-pulse channels with chi2/dof > 20 at 0.73 GeV vs about 200 at 2.24 GeV (energy-scale/window check pending) | PV Log 2026-11-17 side check | 2026-11-17 |
| F5 | T6 rate table with the overlapping/occupancy split (decided, not produced; T6 waits on gate 1) | PV Log 2026-11-17 decision; `notes/note_integral_vs_rawsum_20261117.md` Conclusion 3 | 2026-11-17 |
| F6 | H2 cut rates are upper limits; synthetic efficiency at r = 0.05 (quote 12 ns); generator shares one smear realisation for main and secondary; multi-pulse (2-6) generator mode | `WA/opens.md:73,75,83` (items 9, 10, 13); `notes/archive/plan_waveform.md:141` | 2026-10-20 to 11-11 |
| F7 | Baseline-offset alternative (reference baseline per module/file) not implemented | `WA/README.md:74` | 2026-11-12 |
| F8 | Fit-quality items from the cross-talk study: amplitude-dependent chi2/dof threshold; two-component MF for small members; P(window hit) vs seed amplitude at 0.73 GeV; raw-waveform look at 0.73 GeV window neighbours; template/noise model for the core chi2 tail; why 3.49 GeV seeds fit worse; figures not inspected by eye | `crosstalk_study/notes/crosstalk_findings_20261107.md:86-99` | 2026-11-07 |
| F9 | October fitter residues: real-data dchi2 needs an amplitude-dependent threshold; noise-model refit with a larger model term; C++ deconvolver still two-τ; origin of the second pile-up bump at about 23 ns; `pileup_rates_ri_20261104/report.md` carries stale title and commands; τ_r at high height cuts and energy independence | `notes/PbWO4_energy_resolution_20261028.md:150`; `_20261030.md:115`; `notes/PbWO4_energy_resolution_summary.md:651,653`; `notes/PbWO4_methods_summary_20261027.md:398`; `notes/PbWO4_energy_resolution_20261105.md:121`; `Commands_log_pre20261105.md:97` | 2026-10-23 to 11-05 |
| F10 | ML pile-up (*parked*): U3 amplitude-bias table, U5b, U6, U7; Ta CNN needs cleaner negatives, per-run operating point, more seeds and data, a fake-rate test | `plans/plan_ml_pileup_20261027.md:118,121-123`; `notes/ML_pileup_cnn_20261029.md:252-255`; `notes/rerun_inventory_20261104.md:178` | 2026-10-27 |

## Exotic events

| # | Item | Origin | Date |
|---|---|---|---|
| X1 | Visual page check of `exotic_summary_20261118.pdf` (253 pp) | PV Log 2026-11-18 P6c "deferred: visual page check" | 2026-11-18 |
| X2 | P1-P3 outputs still include run 24937 (pre-exclusive definitions, not regenerated) | PV Log 2026-11-18 | 2026-11-18 |
| X3 | Small-N cells: H2 slices with N < 100; count criterion on the f1-f5 colour maps; Møller D′ arm undefined | PV Log 2026-11-18 (P12, P13 deferred clauses) | 2026-11-18 |
| X4 | P10 PDF reads 3 cached negative lower bounds (cosmetic, do not print) | PV Log 2026-11-18 polish | 2026-11-18 |
| X5 | X17 beam-hole ring: what remains after the saturation flag (9 % truncated main pulses, W527/W528/W563 bad waveforms) | `WA/opens.md` item 12 | 2026-11-11 |

## ifarm

All blocked by the broken ifarm ssh login; capture the exact error first (`.supervisor/memory/facts/2026-11-19-ifarm-task-list.md`).
Scheduling belongs to `notes/plan_ifarm_scans_20261119.md` (being written).

| # | Item | Origin | Date |
|---|---|---|---|
| I1 | P14.7 snake-scan farm pass (approved; swif2/sbatch syntax, accounts and /cache mapping untested) | `notes/plan_p14_snake_scan_20261114.md` Todo; `WA/snake_scan/farm/README.md:4`; `WA/snake_scan/farm/TEST_RESULTS.md:66`; `notes/calibration_runs_snake_cosmic_20261112.md:102` | 2026-11-14 |
| I2 | Full-data exotic scan with PILEUP_EXOTIC=1: all five flags incl. f5 saturation statistics, amplitude-carrying H2 output (raw peak needs event ids), per-module rates with intervals, W335 and W613/W307/W457/W398 reported separately, good-run lists only | store ifarm task list item 1; PV Log 2026-11-18/19 | 2026-11-19 |
| I3 | Fetch runs 26263 (beam-off, lowered inner HV; target unresolved, 3.17 nA at 0 requested) and 26266 (cosmics), plus 26214 and 25864; RCDB run_type per run (TSV column empty) | `notes/rcdb_and_fetch_20261117.md:142,181,184`; `notes/elog_pradlog_summary_20261117.md:276` | 2026-11-17 |
| I4 | Full-data pile-up rate and multiplicity scan beyond the local 13 runs | store ifarm task list item 4 | 2026-11-19 |

## Write-up

| # | Item | Origin | Date |
|---|---|---|---|
| W1 | Compile `WA/writeup/waveform_analysis_prad2_x17.tex` (no TeX engine here), check section 8 tables/figures and the exotic chapter page count (est. 6.3-6.5 pp; cut candidates: the f5 method clause, the second "f2: wide pulses" sentence) | `notes/archive/tomorrow_20261115.md` Step 2; PV Log 2026-11-18 P11 | 2026-11-14 |
| W2 | Summary-table (`tab:summary`) row for the exotic chapter: deferred 2026-11-18, not present | PV Log 2026-11-18 writer P11 draft | 2026-11-18 |
| W3 | Sourced value for the calibration uncertainty (the unsourced "well inside the calibration uncertainty" was removed pending one) | PV Log 2026-11-18 writer P11 P8 filled | 2026-11-18 |
| W4 | Cross-talk figure: slices above the beam energy are artefacts; add a cut or a note | `WA/opens.md:122` (item 25) | 2026-11-11 |

## Infrastructure

| # | Item | Origin | Date |
|---|---|---|---|
| N1 | Relabel run 24578 as random-trigger (`prad_random_700MeV_v0`) in `/Users/L00338853/work/PRad/data/evio/README.md` (still listed under H2 728.918 MeV) | PV Log 2026-11-17 "data/evio/README.md should relabel 24578"; `notes/rcdb_and_fetch_20261117.md` "Run 24578 facts" | 2026-11-17 |
| N2 | `note_integral_vs_rawsum_20261117.md` numbers are 2-file-sample based and mix lead glass; the PbWO4-only full-scan numbers are in PV Log 2026-11-17 and `WA/pileup_analysis/integral_vs_rawsum_full_all_20261117.pdf` (note now points there; a numeric update is optional) | `notes/note_integral_vs_rawsum_20261117.md` Conclusions | 2026-11-17 |
| N3 | Elog gaps: HBLOG/PRADLOG attachments (HV and gain spreadsheets) never opened; run tables cut at 4000 chars (e.g. 25995-26048); cache vs tape availability per run; run numbers marked inferred; scan and cosmic trigger thresholds/prescales; provenance of the local EVIO copies; trigger latency/lookback change 07-03 (check the 140-156 ns window per X17 run) | `notes/elog_pradlog_summary_20261117.md:292-299`; `notes/calibration_runs_snake_cosmic_20261112.md:117`; `notes/rcdb_and_fetch_20261117.md:179,185`; PV Log 2026-11-17 PRADLOG line | 2026-11-12 to 11-17 |
| N4 | DAQ questions drafted, no reply recorded: run 24386 (restart, clock resync, veto change, RF two-phase, veto at +18.5 ns); veto V1-V4 cable delays and what changed in 25228/25257/25260; FADC clock topology and the crate 3 slots 15/8/18 deviation at 26230 | `notes/daq_queries_20261026.md:10-38`; `notes/archive/plan_20261025.md:519,520` | 2026-10-26 |
| N5 | RF offsets not adopted into `database/hycal_rf_offsets/` (time-definition mismatch with Replay.cpp); X17 RF D² per-period `time_calib.json`; Ta RF per-run calibration (e100) for 26138/26230 on runinfo; Ta 26230 timing (+1.99 ns) needs runinfo | `notes/archive/plan_rf_calib_20261026.md:242,243`; `notes/PbWO4_energy_resolution_20261026.md:68,226,239`; `notes/PbWO4_energy_resolution_20261105.md:119`; `notes/rerun_inventory_20261104.md:136,168` | 2026-10-26 to 11-05 |
| N6 | C++ decisions pending: CFD fraction and the log-normal refinement (study items: sub-sample phase correction on four splits held out, finer scan f = 0.55-0.65, walk vs amplitude); port of the spline-MF fitter (route a); mfstd V1 gate failure (MF/WA −2.2 % at low amplitude) | `notes/PbWO4_energy_resolution_summary.md:440,669`; `notes/PbWO4_energy_resolution_20261027.md:175`; `notes/archive/plan_mf_stdcal_20261102.md:185`; `notes/rerun_inventory_20261104.md:140` | 2026-10-27 to 11-04 |
| N7 | Pipeline hygiene: MF output not cached per split; harness `job_done` ignores gain/calibration sha1; whether `physics_calib` overrides its `-c` seed with runinfo; `poscorr_comparison.py` sees neither P16 nor M1; Ta control rebuild after the 2.24 GeV control | `notes/PbWO4_energy_resolution_20261105.md:117`; `_20261025.md:871`; `notes/rerun_inventory_20261104.md:178`; `IMP/control_phase2_v3.md:198`; `IMP/control_phase2.md:70` | 2026-10-25 to 11-14 |
| N8 | Hangs never explained: `prad_024386.evio.00040` (quarantined); scan orchestrator in the aggregation phase | `notes/archive/plan_waveform.md:302,311` | 2026-10-20 |
| N9 | `time_study/` rebuild parked (inputs `output/module_timing_20261030` deleted); per-seed-module t_cluster − t_veto fit (optional); ranking of causes 1 and 3 of the 3.49 GeV timing width | `WA/opens.md:138` (item 27); `time_study/notes/prior_timing_resolution_20261107.md` §4, :88 | 2026-11-07 |
| N10 | Cleanup block of 2026-11-11 not finished (`output/pulse_templates_prev3_20261111` still present); stray directory `WA/--help/` (about 2.1 GB, untracked since 2026-11-12) still present, delete or keep is the user's call | `WA/opens.md:139` (item 28); `notes/archive/week_plan_20261117.md` §3 Mon 11/17 | 2026-11-11 |
| N11 | LCRC/Swing ML work (*parked*, on hold since 2026-10-29): S6 checklist, Open Questions 1-6, S0-S6 | `plans/plan_ml_lcrc_20261028.md:159-164,196-201,206-221` | 2026-10-28 |
