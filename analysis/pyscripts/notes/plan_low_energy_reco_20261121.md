# Plan: low-energy energy-reconstruction precision (L1 Møller closure, L2 cross-energy gains, L3 injection closure, L4 crosstalk) — 2026-11-21

Date: 2026-11-21. Status: draft for user approval; nothing runs before approval. Paths are relative to
`/Users/L00338853/work/PRad/prad2evviewer/analysis/pyscripts` unless absolute. WA = `waveform_analysis`;
PA = `WA/pileup_analysis`; LIN = `PA/linearity`; LE = `PA/low_energy` (new, all outputs); PR = `PA/pileup_rates.py`;
BM = `WA/energy_resolution_benchmark.py`; MC = `WA/moller_calib.py`; SCAN = `output/energy_resolution/scan/<RT>/run_<run>.npz`
(hit-level, 6 H2 runs on disk); RS = `output/pileup_rates/rawsum_sample/run_<run>.npz` (per-channel fit rows, 2 splits per run,
the set behind the standing cut rates); DB = `/Users/L00338853/work/PRad/prad2evviewer/database`. Environment:
`source setup_env.sh`, `MPLBACKEND=Agg`. Related plans: `notes/plan_pileup_fit_validation_20261116.md` (S1–S7 linearity,
standing selection at :413-415), `notes/plan_ifarm_scans_20261119.md` (full-statistics repeats, see "ifarm repeats").

## Goal

Establish how precise the energy reconstruction is below about 1 GeV and down to the readout threshold: bias and resolution
vs true energy, per module and per ring, from data closure (L1), from gain consistency across beam energies (L2), from a
full-chain injection with known energy (L3), and the crosstalk contribution to the low-energy rejection (L4). The
amplitude-vs-integral check (S1–S7) is done and is not repeated.

Non-goals: changes to `PR` defaults or to `BM`; anything in `PA/exotic_study/`; lead glass; new calibration constants;
the low-energy spectrum vs simulation (deferred until the MC digitisation has TET and noise). No git operations, no deletions.

Expected change size: four new scripts under `LE/` (about 300, 150, 450, 300 lines) plus a 60-line `LE/le_common.py`
(selection, Wilson intervals, module/ring lookup, output naming); no edit to existing scripts. Outputs: one PDF and one TSV
per package, dated 2026-11-21; caches under `LE/cache/` (gitignored by the repo-root `.gitignore:52`, `**/cache/`), each under 1 GB.

## Approach

Four parallel packages that read existing caches and scans only; no EVIO decoding. L1 and L2 need no fits at all and run
first. L1 builds H2 Møller pairs from SCAN with `BM.cluster_events(..., pairs=)` (the `MOLLER_PAIRS` path, `BM:1351-1358`,
record `PAIR_REC` at `BM:1155`: seed, x, y, e, er, member indices, member energies) and compares the cluster energy with the
two-body prediction from the pair's angles. L2 compares the effective MeV/ADC of every module at 0.73, 2.24 and 3.49 GeV from
the existing per-energy gain tables. L3 extends the S2 toy (`LIN/linearity_s2_toy_injection.py`) from amplitude to energy and
from pooled to per-module, through the production chain (`LIN/linearity_common.py:88 production_chain` -> `PR.fit`) and
`PR.module_gain` (`PR:1460`). L4 tags same-FADC-slot coincidences on the per-channel rows of RS using `DB/hycal_map.json` and
sizes the crosstalk share of the standing rejection.

Rejected: a new Møller pair cache from EVIO (SCAN already holds the hits; clustering at report time takes minutes); using
`MC` for H2 (Ta-only by construction, `MC:50,215`); per-module injection with stored waveforms (would exceed 1 GB; summaries
only); re-measuring crosstalk coupling (done, `notes/crosstalk_figures_20261030.md`); a cluster-level crosstalk veto (out of
scope, crosstalk arrives outside the 4 ns cluster gate).

## Decisions

- D1 Kinematics (L1). Møller energy at polar angle θ: E(θ) = m_e[(γ+1)+(γ−1)cos²θ] / [(γ+1)−(γ−1)cos²θ], γ = E_beam/m_e
  (`MC:75 moller_e`; limit E ≈ 2m_e/θ² for γ ≫ 1, θ ≪ 1); partner relation tanθ1·tanθ2 = 2/(γ+1) (`MC:82`). Predicted
  energy per cluster: E_pred,i = E(θ_i) − ΔE_loss(θ_i) with `BM:1389 energy_loss` (target and window, about 4.5 MeV/cosθ).
  Angle input: HyCal cluster centroid (x, y) from the C++ log-weighted clusterer (`BM:1362-1366`), θ = atan(r/z) about a
  beam centre (x0, y0) and effective z fitted per run from the pairs with the `MC:284 kin_centre_z` iteration (3 passes);
  HyCal z = 7530.68 mm from `core.run_cfg.hycal_z` (fitted z about 7587 mm on Ta). No GEM input exists in this chain
  (0 hits for "gem" in BM and MC); the vertex is not assumed at z = 0.
- D2 Kinematic reach (L1). E(θ) falls as 2m_e/θ², so the low-energy cluster of a pair sits at large radius while its
  partner sits near the beam hole (block H, rows/cols 15–20, reaches r = 73 mm; PbWO4 pitch 20.77 mm, half-width 353 mm;
  T = 2 transition layers, so the fiducial edge is 307 mm on a side, 434 mm on the diagonal). Under the D3 fiducial on both
  seeds (partner r ≥ 74 mm), the lowest reachable cluster energy is about 850 MeV at 3.49 GeV, 390–480 MeV at 2.24 GeV
  (diagonal–side) and 220–335 MeV at 0.73 GeV, where pairs are nearly symmetric (E_beam/2 = 365 MeV, span under 150 MeV).
  Relaxing the partner to angle-only use (partner anywhere outside the hole ring, r ≥ 45 mm, T allowed) lowers these to
  about 300–410, 210–390 and 180–285 MeV (Q1). Tens of MeV are not reachable by Møller kinematics inside HyCal (30 MeV needs
  θ ≈ 10°); that range is covered by L3 only. Numbers are from the formula; the executor measures the realised minimum per
  run type from the pair cache and quotes it on the verdict page.
- D3 L1 selection, from `MC:296`: two largest clusters both PbWO4-seeded, isolation R_ISO = 60 mm, seed ≥ 200 MeV, fiducial
  outside H and T, |E1+E2 − E_beam| < 0.20 E_beam (opened to 0.30 for the E1+E2 panel), coplanarity |Δφ − 180°| < 10°,
  kinematic match |tanθ1 tanθ2 (γ+1)/2 − 1| < 0.15. Energies: `r.hit.energy` as control v3 reports it (position correction
  and ring-scoped gains included); figure of merit on the lower-energy cluster of each pair.
- D4 L1 observables. (a) (E_rec − E_pred)/E_pred vs E_pred in 100 MeV bins per run type, robust mean and σ (Crystal Ball
  core where N > 500, else median and MAD); (b) same split by ring (`BM:1158 module_regions`: I1, I2, I3, M, O; radius edges
  120, 160, 200, 300 mm) and per seed module (median only, N ≥ 30); (c) E1+E2 vs E1; (d) add-on: neighbour/seed ratio
  (1 − E_seed/E_cluster from `PAIR_REC` me) vs seed energy; (e) add-on: Σσ_ped of the cluster members in MeV
  (`mod_sig_ref` in SCAN, `BM:707 noise_reference`, times the module gain) vs measured σ_E in the same bin.
- D5 L2 quantity. Effective gain per module and energy G_m(E_beam) = factor_m × g_m, with factor_m from the calibration
  JSON of the run (`DB/calibration/`, resolved by `calib_resolve.py:12` via `DB/runinfo/general.json`) and g_m from
  `WA/energy_resolution/<RT>/gains.tsv` (columns `moller nonlinear run module g sigma_g n_seed n_member prior_frac`,
  `nonlinear=0` rows; run-averaged, weighted by 1/σ_g²). Ratios R_m = G_m(0.73)/G_m(3.49) and G_m(2.24)/G_m(3.49),
  normalised to their PbWO4 median, vs module, ring and radius; raw factors are the primary table, the nl1/nl2-corrected
  factors of the 0.73/3.49 file a second column. A common shift is time,
  HV or nonlinearity (not separable here, the LMS tables cover 2.24 GeV only, `output/lms_gain_20261028/`); the
  module-to-module scatter beyond σ_g is the per-module nonlinearity bound.
- D6 L3 chain. Injection = round(noise + A·shape_m), A = E_true /(I_m·factor_m) (`PR.module_gain`), shape_m = the module's
  spline from `pulse_templates/<rt>/templates_<rt>.npz` via `PR.Bank` (`PR:204`), noise = stitched first-30-sample
  segments (`LIN` noise bank, `linearity_s2_toy_injection.py:153,195`), t0 as S2 (`:226`). E_rec = A_main × I_m × factor_m
  after `production_chain` with the standing selection. Energy grid: 12 log-spaced points 5–1000 MeV; 100 injections per
  point per module for modules with ≥ 200 noise segments (98/165/221/236 modules at 0.73/2.24/3.49/Ta), ring-pooled for
  the rest; about 0.3 M fits per run type, the size of S2's dense arm. Cache stores per-injection summaries only (no
  waveforms; about 50 B each, under 100 MB per run type).
- D7 L3 efficiency and threshold. ε_m(E) = fraction of injections that pass readout emulation (m1 > TET = 10 ADC above the
  module pedestal proxy PM, `s2:355`; `DB/daq_config.json:86-100`), A_main ≥ 10 ADC, and the standing chi2/E cut; E50_m
  = energy at ε = 0.5 from a logistic fit. "Effective TET per module" is defined as E50_m and, in ADC, as TET + (PM_m −
  P30_m) with the S5 pedestals (`LIN/linearity_s5_pedestal.py`, tables `ped_diff`); PM is the pedestal proxy (no HyCal
  per-channel pedestal table exists in `DB/`, only GEM).
- D8 L3 secondary variant. One extra template pulse with amplitude drawn from the data amplitude spectrum of the module
  (`LIN/cache/rec_<rt>.npz`) at Δt uniform in [−40, +60] ns, in 20 % of injections; bias and ε reported with and without.
- D9 L4 definitions, from `notes/crosstalk_figures_20261030.md:13,25,146,176-189` and
  `crosstalk_study/notes/crosstalk_findings_20261107.md` 2c. Trigger pulse: same event, A_main ≥ 800 ADC. Candidate: a
  row on the same (crate, slot) from `DB/hycal_map.json` `daq`, with onset difference dt = t_cand − t_trig in [+7, +15] ns
  (crosstalk window; prompt core |dt| < 2 ns reported separately). Classes: adjacent (|Δchannel| = 1) and same-slot
  non-adjacent; each stratified by geometric distance (≤ 1.5 or > 1.5 module pitches) because slot and geometric adjacency
  are degenerate. Crosstalk share of the
  rejection = fraction of chi2/dof > 4 & E < 100 MeV rows that are candidates, with the far-pair (> 1.5 pitch) stratum as
  the clean estimate; control: the same fraction in a random window [+30, +38] ns.
- D10 Data. L1: SCAN for 24590, 24603 (0.73), 25228, 25257 (2.24), 24698, 24911 (3.49); Ta from the existing pair cache
  `output/energy_resolution/moller_x17/pairs_g4.npz` (25800, 26138; 26230 excluded from the local set). L2: the gain
  tables (no scan). L3: `LIN/cache/noise_<rt>.npz`, templates, calibration. L4: RS for the 8 linearity runs. Run 24937 never
  enters (`LIN/linearity_common.py:48 EXCLUDE_RUNS`; note `output/energy_resolution/scan/3p49GeV_H2/` also holds
  `run_24937.npz` and RS holds 13 runs, so L1 and L4 take the explicit run lists above, never a directory glob). PbWO4 only; percentages with Wilson 68 % intervals
  (`.supervisor/memory/conventions/2026-11-18-percentages-carry-statistical-uncertainty.md`); the V3 saturated-seed veto on
  2.24/3.49 H2 pairs is re-implemented in `le_common.py` from `PA/exotic_events/exotic_p10_yield_impact.py:75,119-145`
  (clipped seed with seed fraction > 0.95). The exotic f1–f4 flags exist per row only in `LIN/cache/exo_<rt>.npz`
  (aligned with the stratified `data_<rt>.npz`, `LIN/linearity_s4s7_common.py:84-100`), not in RS or SCAN; L4 therefore
  applies the chi2/E cut only on the full RS rows and states that f1–f4 is not applied (it removes 0.085/0.083/0.076 % of
  H2 and 1.04 % of Ta channels, `notes/plan_pileup_fit_validation_20261116.md:415`); L1 clusters carry no flags.

## Outline

- `LE/le_common.py`: `wilson(k, n) -> (p, lo, hi)`; `chi2e_mask(rows, rt) -> bool[]` (chi2/E only, `LIN/linearity_s4s7_common.py:95`); `daq_of(names)
  -> (crate, slot, ch)` from `hycal_map.json` (pattern `crosstalk_study/previous_20261107/crosstalk_study.py:215`);
  `ring_of(geo) ` wrapping `BM.module_regions`; `out_path(stem) -> LE/<stem>_20261121.{pdf,tsv}`. TSV layout as the
  linearity scripts: `table run_type key quantity value value_err n` (`LIN/linearity_S1_20261119.tsv`).
- `LE/le1_moller_closure.py` (`--rt`, `--jobs 8`, `--rebuild`): loads SCAN splits, calls
  `BM.clusterers` and `BM.cluster_events(..., pairs=dict)` per split (pattern `BM:2379`), applies D3, fits the beam centre
  and z per run (`MC:284`), writes `LE/cache/l1_pairs_<rt>.npz` (pairs only), then D4 panels. Gotcha: `cluster_events`
  requires the module-level `MOLLER_PAIRS` constant True, set it via `BM.MOLLER_PAIRS = True` in the script, never in BM.
- `LE/le2_gain_consistency.py` (no cache): reads the three H2 `gains.tsv` and the calibration JSONs, builds G_m, writes the
  ratio table and figures (ratio vs module index coloured by ring, histogram per ring, ratio vs radius with a linear fit).
- `LE/le3_injection_closure.py` (`--rt`, `--n-per-point 100`, `--jobs 8`, `--secondary`, `--rebuild`): imports the S2
  noise bank and `production_chain`; patches nothing in PR. Outputs: bias and σ_E/E vs E_true per ring and module,
  ε_m(E) curves, E50 map, chi2/dof and t0 − t0_true vs A (add-on), Σσ_ped per module in MeV.
- `LE/le4_crosstalk_rejection.py` (`--rt`, `--jobs 4`): per RS run of the 8-run list, joins rows by (event, crate, slot), tags candidates
  (D9), writes `LE/cache/l4_tags_<rt>.npz` (tagged rows and trigger rows only, under 200 MB), then rates, amplitude ratio
  A_cand/A_trig, dt distribution, and the rejection decomposition.

## Slices

1. L1 (`le1_moller_closure.py`, `le_common.py`). Tests: `pairs_cached: 24590 split 0 -> n_pairs > 0, every pair both
   PbWO4`; `kinematics_sum: moller_e(θ1)+moller_e(θ2) = E_beam + m_e within 1e-6 for partner angles` (`MC:88 run_tests`);
   `reach: min E_pred per rt within 10 % of the D2 strict value`; `wilson: (0, 10) -> (0, 0, 0.16)`. Checkpoint:
   `python LE/le1_moller_closure.py --rt 0p73GeV_H2` writes `LE/L1_moller_closure_20261121.{pdf,tsv}` with panels (a)–(e).
2. L2 (`le2_gain_consistency.py`). Tests: `ratio_identity: same table twice -> R = 1 for every module`; `median_norm:
   PbWO4 median of R = 1 ± 1e-9`; `ring_table: five rows with n, median, MAD, chi2/ndf`. Checkpoint: the script runs in
   under a minute and writes `LE/L2_gain_consistency_20261121.{pdf,tsv}`.
3. L3 (`le3_injection_closure.py`). Tests: `gain_roundtrip: A = E/(I_m factor_m) then E_rec with A_main = A -> E within
   1e-9`; `noise_only: E_true = 0 -> ε < 0.02 per rt` (false-pulse rate from noise); `high_energy_bias: E_true = 1000 MeV ->
   |bias| < 0.5 % pooled`; `cache_size: l3_<rt>.npz < 100 MB`. Checkpoint: one run type end to end
   (`--rt 2p24GeV_H2`), then all four; `LE/L3_injection_closure_20261121.{pdf,tsv}`.
4. L4 (`le4_crosstalk_rejection.py`). Tests: `daq_groups: PbWO4 (crate, slot) groups have ≤ 16 channels`; `self_exclusion:
   a trigger row is never its own candidate`; `control_window: candidate rate in [+30,+38] ns below the signal window at
   3.49 GeV`; `wilson columns present on every rate row`. Checkpoint: `LE/L4_crosstalk_rejection_20261121.{pdf,tsv}` for
   the four run types.

## Verification

All four PDFs and TSVs exist with the 2026-11-21 stamp; every rate row has `value_err`; no output row from run 24937 or a
lead-glass module (grep `G` names in the TSVs); `du -sh LE/cache` under 1.3 GB in total; `git status` shows only new files
under `LE/` and `notes/`; `PR` and `BM` unchanged (`git diff --stat` empty for both). A verdict page at the front of each
PDF states the acceptance result with numbers.

## Risks

- L1 statistics at 0.73 GeV: the pair span is about 150 MeV and both clusters sit near r ≈ 280 mm, so the per-module panel
  will be sparse (expect N ≥ 30 only for ring M); reported as such, full statistics on ifarm.
- L1 position systematics: 1 mm of centroid error moves E/E_pred by 0.3–0.9 % (`output/nonlin_20261104/step3/findings_step3.md`),
  so a closure bias below 1 % cannot be attributed to the energy chain alone; the beam-centre and z fit (D1) absorbs the
  common part, and the ring split shows the rest.
- L2: the 0.73 and 3.49 GeV runs share one calibration file (`calibration_factor_3p5_June7_nonLinear.json`) while 2.24 GeV
  uses `PRad2_2p2_round1_*`; a file-level shift appears as a common ratio offset, not a module trend. Time drift between
  May (0.73, 3.49) and June (2.24) is not separable (D5).
- L3 noise: no unbiased full-length pulse-free record exists (`LIN/linearity_common.py:30-31`); stitched segments lose
  long-range correlation (S1: not AR(1)); the 24578 random-trigger records are also zero-suppressed. Low-E bias from
  noise shape is bounded by comparing the two noise sources, not removed.
- L4: slot and geometric adjacency are degenerate; the far-pair stratum has low statistics at 0.73 GeV (crosstalk is
  absent there and above about 60 ADC), so the 0.73 share will be an upper limit.
- Runtime: L1 clustering of six runs at NPROC = 8 is "minutes" per run type (`WA/energy_resolution/README.md:99`); L3 at
  0.3 M fits per run type is comparable to S2's dense arm (not timed in the log; the script prints wall time).

## Scope Notes

In scope: the four packages and the add-ons in D4 and L3, local data only. Out of scope: the non-goals above, cluster-level
crosstalk vetoes, ifarm runs (listed below). The standing selection and the exotic-flag decisions are not reopened
(`.supervisor/memory/decisions/2026-11-18-exotic-waveforms-study-2026-11-17-18.md`,
`notes/plan_pileup_fit_validation_20261116.md:413-415`).

## Assumptions

- SCAN for the six H2 runs is complete (all splits, `wall_s` present); checked by `ls` and the npz header before slice 1.
- `BM.cluster_events` can be called from a script with `MOLLER_PAIRS` set on the module; checked by the `pairs_cached` test.
- `gains.tsv` rows with `nonlinear=0` exist for all three H2 run types; checked by `awk` before slice 2.
- `LIN/cache/noise_<rt>.npz` and `rec_<rt>.npz` are present for the four run types (388 MB cache); checked by `ls`.
- RS holds `ch_t`, `ch_chi2`, `ch_a`, `ch_ev`, `ch_midx` for the 8 runs (its other keys are `ex0_*`, `ex1_*`, `pm*`,
  `qx_*`, none a per-row flag); checked by `np.load(...).files`.

## Work Packages

### L1: Møller kinematic closure
- Goal: E_rec − E_pred vs E_pred per run type, ring and module, E1+E2 vs E1, lateral and noise-floor add-ons; done when
  slice 1's checkpoint passes for the three H2 types and Ta.
- Owns: `LE/le1_moller_closure.py`, `LE/le_common.py`, `LE/cache/l1_pairs_<rt>.npz`, `LE/L1_moller_closure_20261121.{pdf,tsv}`.
- Deps: none
- Stages: execute
- Status: done
- Artifacts: `LE/L1_moller_closure_20261121.pdf`
- Inputs: see D1, D3, D10.
- Figure of merit: robust mean of (E_rec − E_pred)/E_pred per 100 MeV bin; σ_E/E per bin; ring and module medians.
- Acceptance: |bias| < 1 % in every 100 MeV bin with N > 500 (target from `output/nonlin_20261104/step3/findings_step3.md:15`,
  ±0.15 % in the pool, and the 0.3–0.9 %/mm position systematic); ring-to-ring spread of the bias below 1 %; σ_E/E in the
  lowest populated bin within 20 % of the H2 resolution curve `MC:70 H2_CURVE` (about 4.0 % at 400 MeV); E1+E2 peak at
  E_beam within 0.5 %; Σσ_ped below 30 % of σ_E in that bin.
- Cost: SCAN read only (2.5 GB on disk); minutes per run type at 8 workers; cache under 50 MB.
- Can conclude: the energy scale and resolution of real clusters from the D2 minimum up (about 850/390/220 MeV strict),
  per ring; whether the low-energy cluster of an asymmetric pair is reconstructed consistently with the high-energy one.
  Cannot: anything below the D2 minimum; separation of position from energy systematics beyond the ring split.

### L2: Cross-energy gain consistency
- Goal: per-module G_m at the three H2 energies and their ratios; done when slice 2's checkpoint passes.
- Owns: `LE/le2_gain_consistency.py`, `LE/L2_gain_consistency_20261121.{pdf,tsv}`.
- Deps: none
- Stages: execute
- Status: done
- Artifacts: `LE/L2_gain_consistency_20261121.pdf`
- Inputs: see D5; comparison value from `output/nonlin_20261104/step3/fit_summary.txt` (joint slope a = +0.1 ± 0.3 %/GeV).
- Figure of merit: median and MAD of R_m per ring; chi2/ndf of R_m = const against σ_R from σ_g; slope of R_m vs radius.
- Acceptance: PbWO4-wide median of each ratio within ±1 % of 1 after the common normalisation is reported (the common
  offset itself is recorded, not judged); chi2/ndf < 2 per ring; modules with |R_m − 1| > 3 σ_R listed (watch-list rows
  W335, W613, W307, W457, W398 always shown).
- Cost: seconds; no cache.
- Can conclude: an upper bound on per-module gain nonlinearity between 0.73 and 3.49 GeV, and which modules deviate.
  Cannot: separate a common shift into time drift, HV and nonlinearity; anything below the elastic peaks (0.73 GeV lowest).

### L3: Full-chain injection closure and threshold efficiency
- Goal: bias, σ_E and ε(E) vs E_true per module and ring, 5–1000 MeV, with and without a secondary pulse, plus E50 and
  effective TET per module, chi2/dof and t0 resolution vs A; done when slice 3's checkpoint passes for four run types.
- Owns: `LE/le3_injection_closure.py`, `LE/cache/l3_<rt>.npz`, `LE/L3_injection_closure_20261121.{pdf,tsv}`.
- Deps: none (reads LIN caches; L1's Σσ_ped column is reused if present)
- Stages: execute
- Status: done
- Artifacts: `LE/L3_injection_closure_20261121.pdf`
- Inputs: see D6–D8; S2 chain at `LIN/linearity_s2_toy_injection.py:245-270`, `LIN/linearity_common.py:64,88`.
- Figure of merit: (E_rec − E_true)/E_true and σ_E/E_true per energy point; ε_m(E) and E50_m; t0 − t0_true σ vs A.
- Acceptance: |bias| < 1 % for E_true ≥ 100 MeV and < 3 % at 30 MeV, pooled per ring; ε ≥ 0.99 at E ≥ 3 × E50 for every
  module with ≥ 200 segments; E50 map with no module above 2 × the run-type median unless on the watch list; secondary
  variant changes the bias by < 1 % at 100 MeV; chi2/dof median within 1.0 ± 0.3 at all A.
- Cost: about 0.3 M fits per run type (S2 dense-arm scale, 8 jobs); cache under 100 MB per run type.
- Can conclude: the chain's own bias, resolution floor and threshold turn-on per module for an ideal-shape pulse in real
  noise. Cannot: shape scatter of real pulses (S7a: 4.5–5 %), pile-up beyond one secondary, long-range noise correlation.

### L4: Crosstalk and its share of the low-energy rejection
- Goal: same-slot coincidence rate, amplitude ratio and dt per run type, and the crosstalk fraction of the chi2/dof > 4 &
  E < 100 MeV rejection; done when slice 4's checkpoint passes.
- Owns: `LE/le4_crosstalk_rejection.py`, `LE/cache/l4_tags_<rt>.npz`, `LE/L4_crosstalk_rejection_20261121.{pdf,tsv}`.
- Deps: none
- Stages: execute
- Status: done
- Artifacts: `LE/L4_crosstalk_rejection_20261121.pdf`
- Inputs: see D9, D10; RS (8 runs, 2.6 GB); reference rates 0.113/2.81/6.02/1.89 % from `LIN/linearity_S3cut_20261119.tsv`.
- Figure of merit: candidate rate per trigger pulse (adjacent, same-slot, far stratum); A_cand/A_trig; dt histogram;
  rejected-row fraction that is a candidate, per run type and ring.
- Acceptance: the far-pair adjacent-channel coupling reproduces 1.0–1.4 % of the trigger amplitude at +12 ± 4 ns within
  uncertainties; the control window gives a candidate fraction below one third of the signal window at 2.24 and 3.49 GeV;
  the crosstalk share of the rejection quoted with Wilson intervals per run type, and the residual (non-crosstalk)
  rejection rate recomputed.
- Cost: numpy joins over about 1–13 M rows per run, minutes; cache under 200 MB.
- Can conclude: how much of the standing low-energy rejection is electronic crosstalk and what remains to explain.
  Cannot: the cross-crate path (open since 2026-10-30); whether crosstalk biases accepted clusters (it falls outside the
  4 ns cluster gate).

## ifarm repeats

Full-statistics repeats under `notes/plan_ifarm_scans_20261119.md`: L1 on IFD output (per-module panels at 0.73 GeV and
the asymmetric tail at 3.49 GeV need all good runs), L4 on IFA output (per-module crosstalk share), L2 once IFD gives
per-run gains for every good run (time-drift check). L3 needs no farm pass.

## Questions

- Q1 L1 partner fiducial. Strict (D3 on both seeds): the lowest cluster energies are about 850 / 390 / 220 MeV at
  3.49 / 2.24 / 0.73 GeV, so at the two higher energies L1 says nothing below 400 MeV. Angle-only partner (partner may sit
  in H outside the hole ring or in T; its energy enters only the |E1+E2 − E_beam| and tanθ1·tanθ2 cuts): reach about
  300 / 210 / 180 MeV, at the price of a partner centroid next to the hole (position systematic 0.3–0.9 %/mm, D1 centre
  fit absorbs the common part). Recommended: strict as the default arm; add the angle-only arm as a separately labelled
  table only if you want L1 to reach below 400 MeV at 2.24 and 3.49 GeV.

## Log

- 2026-11-21 decision: Q1 resolved by supervisor in the recommended form: strict D3 fiducial on both seeds is the headline; the angle-only-partner arm is added as a separately labelled near-hole table and figure in L1.
- 2026-11-21 L1: all four run types run (strict pairs 13318/392301/350811/11125 at 0.73/2.24/3.49/Ta); acceptance FAIL on bias: worst 100 MeV bin -6.6/-6.6/-2.7/-8.5 % (Wilson/stat err <=0.2 %), E1+E2 peak -6.3/-3.1/-1.4/-3.6 % vs E_beam; ring spread 0.92/0.66/1.33/2.57 % (PASS at 0.73, 2.24); sigma/E lowest bin PASS only at 0.73 (+15 %); Sigma sigma_ped share 6-9 % PASS everywhere. Origin: control-v3 gains are elastic-fitted without nonlinearity (gain medians 0.987/0.966/0.942-0.954), energy-dependent response, no kinematics bug found by critic recompute; reach min E_pred (strict / near-hole, MeV) 198/198, 336/240, 685/401, Ta 321/279. f1-f4 and chi2 not available in SCAN (V3 proxy flags 0 pairs); R_ISO replaced by exactly-two-clusters>60 MeV for H2; plan's Wilson(0,10)=0.16 is wrong (0.091 at 68 %), D2 numbers assumed Ta z, H2 sits at ~6266 mm; deferred: full-statistics repeat on ifarm, nl-corrected re-closure.
- 2026-11-21 L2: ran (1.6 s); acceptance FAIL on chi2/ndf: per ring I1,I2,I3,M = 485,221,55,0.05 (0.73/3.49) and 1237,318,47,12 (2.24/3.49); ring M prior-dominated (meaningless), ring O empty (tables stop at M); per-run-normalised offsets 0.9996 and 1.0021 (median 1 by construction), ring I1 at 2.24/3.49 = 0.9892 outside +-1 %; 43 %/55 % of modules beyond 3 sigma_R (Wilson +-2.3/+-2.1); same-energy run-pair baseline chi2/ndf at 3.49 is 122/368/10, so sigma_g underestimates run scatter, not a nonlinearity bound; deferred: W335, W613, W307 absent from tables.
- 2026-11-21 L3: done, critic 2 rounds; 4 rts, all 1152 PbWO4 modules (own noise if >=200 segs else ring-pooled), 22 energies 5-1000 MeV; pooled bias <=0.003% at >=100 MeV, 30 MeV |bias|<=0.06%, sigma_E/E 1.6-1.8% (30), 0.5% (100), 0.05% (1000); E50 median 9.4-10.1 MeV (Ta W494 19.1+0.3-0.4 vs 2x median 18.8, marginal FAIL); secondary +0.10..0.15% at 100 MeV PASS; Ta plateau FAIL (eps 96.0%, early-t0 bad_waveform pool; 99.4% for t0>=60 ns); chi2/dof median 0.13-0.82 FAIL all rts (ideal pulses; untested explanation); deferred: 3.49 GeV O/T plateau 98.8/99.2% vs 99.7 untraced, no PDF visual render; caches 18-29 MB
- 2026-11-21 L4: done, critic 2 rounds; rejected-row fractions reproduce S3cut (0.113/2.81/6.02/1.89%); crosstalk-tagged share of chi2/dof>4&E<100 rejection (any/far) 0.050/0.017% (0.73, upper limit), 7.21/6.31% (2.24 H2), 8.23/7.66% (3.49), 1.55/1.27% (Ta); residual rejection 0.113/2.606/5.528/1.858%; control/signal 0.082 (2.24), 0.067 (3.49) PASS; A1 FAIL: far-adjacent coupling 0.65-0.83% in D9 [+7,+15] ns (fitted onset peaks ~+4 ns), 0.94-1.10% in labelled alt [0,+8]; f1-f4 not applied; deferred: cross-crate path, PDF not rendered; caches 8 KB-31 MB
- 2026-12-19 L2 amended: like-for-like baseline (run pairs on the exact module population of each tag) and per-module nonlinearity bound per ring, sqrt(MAD_cross^2 - MAD_pair^2/2) +- bootstrap: 0.73/3.49 I1,I2,I3 = 1.94+-0.26, 1.75+-0.25, 1.56+-0.22 %; 2.24/3.49 I1,I2,I3 = 1.27+-0.19, 0.65+-0.13, 0.87+-0.13 % (raw MAD; x1.48 for sigma-equivalent); ring M prior-dominated (100 %) so no bound, O/T absent; sigma_g underestimates run scatter by k = 7.9, 13.6, 2.4 (I1,I2,I3), after scaling chi2/ndf still 7.8, 1.2, 9.2 (0.73) and 19.9, 1.7, 8.0 (2.24); outputs L2_gain_consistency_20261121.{pdf,tsv} (rows bound, bound_inputs); deferred: none

## Todo

- [x] L1: slice 1 (`le_common.py`, `le1_moller_closure.py`, pair caches, panels (a)–(e), verdict page)
- [x] L2: slice 2 (`le2_gain_consistency.py`, ratio tables, watch-list rows)
- [x] L3: slice 3 (`le3_injection_closure.py`, four run types, secondary variant, E50 map, chi2/t0 add-on)
- [x] L4: slice 4 (`le4_crosstalk_rejection.py`, tags cache, rejection decomposition)
- [ ] Verification block; one-line summary per package appended to `notes/open_questions_20261119.md` if new questions arise
