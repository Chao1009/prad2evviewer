# Energy calibration: control-v3 chain vs "Energy Calibration Workflow" slides

Scope: a read-only comparison of the HyCal energy calibration workflow in
`/Users/L00338853/work/PRad/energycalibrationworkflow_slides.pdf` (9 pages; Firefox print-to-PDF dated
2026-12-08; no title, author or date text on p.1) with the user's control-v3 chain. The C++ tools that
the slides name were traced in the local tree to fill in what the slides leave out (formulas, cuts).
Abbreviations: BM = `analysis/pyscripts/waveform_analysis/energy_resolution_benchmark.py`, MC = `.../moller_calib.py`,
TEX = `.../writeup/waveform_analysis_prad2_x17.tex`, PC = `analysis/tools/physics_calib.cpp`,
NL = `analysis/tools/nonlinearity.cpp`, BS = `analysis/tools/hycal_energy_bowl_shape.cpp`,
PLAN = `analysis/pyscripts/notes/plan_low_energy_reco_20261121.md` (the brief's `notes/` path is under `analysis/pyscripts/notes/`).
All paths are relative to `/Users/L00338853/work/PRad/prad2evviewer`.

**Version caveat (verified).** The slides use flags that the local sources do not have: `physics_calib -l -k`
(the local getopt is `"i:o:j:c:f:a"`, PC:208), `energy_bowl_shape -g 10 -m ep` (local options are `-o -n -f -j`, BS:122, with
GRID_SIZE=5), and `nonlinearity -B` (NL:84-92). PC was last changed locally on 2026-10-28. The slides
therefore describe a newer upstream version. Where this file cites tool internals, they come from the local
code and may differ from what the slides run.

## 1. Side by side

| Step / aspect | Slides workflow (+ local tool source) | control-v3 (BM/MC) |
|---|---|---|
| Raw input | `replay_rawdata --Ecalib` keeps waveforms, GEM data, timestamps; sum trigger only [p.3] | Own waveform replay of selected runs; matched-filter amplitude x template integral x calibration factor (BM:15; TEX:1395-1400) |
| Run/slow-control QA | `replay_filter` with `prad2_default.json` [p.4]. The slide screenshot shows livetime 88-100, current >1.0 and target P/T rel_rms. The local file has livetime 90-100, current >0.3, and 3 sigma rel_rms on six BPM channels only (analysis/cuts/prad2_default.json:3-17) | Curated run list RUN_TYPE_OF (BM:65-71); run 24937 excluded (BM:101). No EPICS-based period filter |
| Time dependence | LMS/alpha gain correction applied per event, in 4000-event batches (2000 for X17) relative to ref_run/ref_PMT [p.5]; formula in GainCorrCompute.cpp:288-302, applied in PC:560-566 | **None within a run.** Gains are solved per run (TEX:1426), and the LMS trigger is only vetoed (BM:80, 898) |
| Calibration periods | Defined from gain-monitor trends; at least 8 h of beam per period; one constant file per period (e.g. 2.2 GeV: 5 periods) [p.6] | One gain set per run (pool), and ring gains pooled over the runs of a type (BM:2189-2200) |
| Processes | e-p elastic for intercalibration (PC:378, "ep" only); bowl shape from e-p and copied to e-e [p.8]; nonlinearity from e-p and e-e peaks at 3 beam energies (NL:164-190) | e-p elastic (H2 types); Møller pairs for Ta X17 only (`--calib moller`, MC). No LMS, cosmics or snake scan (TEX:1576) |
| Event selection | sum trigger, nch<=100, exactly 1 cluster with nblocks>=3, PbWO4 seed, central hit |xd|,|yd|<0.3 inside rings 2-16 unless -a (PC:558-640) | Exactly one cluster above 500 kE; seed >=200 kE, r<200 mm, not the H block; timing control gate of 4-20 ns; hit window 100-200 ns (BM:82, 118-121, 228) |
| Measured energy | 5x5 `energy_square` sum of peak_integral x LMS gain (PC:569, 643) | Cluster sum of c_m I_m iota_m(phi) A with the M1 phase factor, shape factor and position correction (BM:45-56, 97; TEX:1402-1434) |
| Fit model | Per-module Gaussian peak (0.8-1.2 E_exp), CB optional; E_exp from module-centre theta (PC:376, 384-385) | Per-module CB prefit for a ±2 sigma window, then a ridge-regularised linear least-squares fit of member gains to E'(theta) per cluster (BM:1537-1574, 1679-1759; TEX:1418-1426) |
| Update rule | c <- c(1+0.85(E_exp/peak-1)), clamped to [0.5, 2]; applied even when the fit fails (PC:394-402) | Joint solve over all members; prior g0 = <E'>/mu, lambda = 30(0.64<E'>)^2/sigma^2 (BM:1700-1701) |
| Iteration | Manual `-i 1,2,3` per round; three rounds interleaved with bowl and NL steps [p.2, p.7-9]; no convergence test (PC) | Up to 6 passes, windows refitted in the first 3; stop when |dg| < max(1e-3, 0.5 sigma_g) (BM:174-176, 1748-1753) |
| Granularity | Per module; beam-hole and edge modules optionally not updated (-i chain, p.7); dead modules skipped (PC:370-373) | Per module (pool) plus a ring-scoped second solve for H/M (BM:237, 2851-2854); lead glass excluded (BM:1158-1166) |
| Position non-uniformity | "Bowl shape" 5x5 (or 10x10) cell bias per module, clamped to ±3 %, separate ep/ee tables chosen by cluster energy (BS:384-410; HyCalEnergyBias.h) [p.8] | Position correction map ("hybrid" at 2.24/3.49 GeV; none at 0.73 GeV) plus shape factor `shape_all2` (BM:45-56); energy_bias off |
| Nonlinearity | Dedicated step after round 2: per-module E_rec/E_exp = 1+nl1 t (+nl2 t^2) fitted across 0.7/2.2/3.5 GeV e-p and e-e peaks; only nl1 saved; f=1/(1+nl1 Delta) (NL; HyCalCluster.cpp:458-468) [p.9] | **Off** (NONLINEAR=False, BM:209). Enabling the calibration-file nl factor worsened sigma by 0.095±0.003 % at 3.49 GeV (TEX:1506) |
| Validation | `Erecon_check` and the physics_calib_viewer re-fit by eye [p.7] | Even/odd out-of-sample cross-fit; adopt a change only if Delta <= -2 SE (BM:216; TEX:1435-1436) |
| Systematics quoted | None [all pages] | Split SE on sigma_E/E (Table 21, TEX:1512-1528) |
| Outputs | `calib_factor_iterN.json` per round; general.json period entries; energy_bias/*.json; nonlinearity JSON [p.5-9] | gains.tsv, gains_regions.tsv, ring/, poscorr tables, summary/report (BM:2024-2037, 2206-2282, 2652-2703); THR_DUMP npz is diagnostic only (BM:132) |

Link (verified): control-v3's c_m comes from the run's general.json calibration file
(BM:64; e.g. `PRad2_2p2_round1_*.json` for 2.2 GeV, `calibration_factor_3p5_June7_nonLinear.json` for 3.5 GeV,
database/runinfo/general.json:44-97). control-v3 therefore starts from the **round-1** output of the slide
workflow and re-solves per-module gains on top of it. It does not use round-2/3, bowl or nonlinearity products.
The local general.json has the same five 2.2 GeV periods as slide p.6, but with `round1_*` files. The
slides list `PRad2_2p2_round3_*.json`, and their period 4 starts at 25310 rather than 25311 (general.json:72-97).
The local database is therefore two rounds behind the slides.

## 2. Material differences, ranked

Impact on Table 21 (sigma_E/E at a single energy per run type) and on the low-energy scale (L1/L2):

1. **No energy nonlinearity term (high impact on the low-energy scale, low impact on Table 21).** Gains are fitted
   at E'(elastic) only. PLAN:281 attributes L1 to exactly this: the worst 100 MeV bin is -6.6/-6.6/-2.7/-8.5 %, and the
   E1+E2 Møller peak is -6.3/-3.1/-1.4/-3.6 % relative to E_beam. Gain medians are 0.987/0.966/0.942-0.954. The slides have
   a dedicated per-module nl1 step across three beam energies and both processes [p.2, p.9]. Table 21 is measured at the
   elastic peak, where a scale-only gain is correct by construction, so its sigma values barely depend on this.
2. **No within-run LMS gain tracking (medium impact on Table 21).** The slides apply an LMS correction per batch of
   4000 events [p.5]. control-v3 absorbs drift only through per-run gains. Uncorrected drift within a run adds directly to the
   per-module peak width. The size is unmeasured here (inference; open question 1).
3. **Calibration periods vs per-run gains (impact on L2).** L2 finds a per-module gain spread between beam energies of
   0.65-1.94 % per ring (PLAN:285). In the slides, multi-run periods of at least 8 h [p.6] plus LMS give more statistics per
   module. Per-run solves trade that for flexibility. The L2 bound already subtracts same-energy run-pair scatter,
   sqrt(MAD_cross^2 - MAD_pair^2/2) (PLAN:285). Only drift that is correlated with the beam-energy period could still be in it (inference).
4. **Bowl-shape vs position correction plus shape factor (low to medium impact).** Both correct the response versus hit
   position. control-v3's version is validated out of sample. The slides' bowl table is limited to ±3 % per cell and is
   reused for e-e ("assuming they have same response", p.8). Adopting it would likely duplicate PC_SETTING.
5. **Fit and update method (low impact).** The slides use a damped (0.85) seed-module 5x5 peak ratio with a
   Gaussian fit, and update even on bad fits (PC:394-402). control-v3 uses a joint ridge solve over cluster members. control-v3's method is
   statistically stronger for the resolution, while the slide method is simpler and robust at the scale level.
6. **Selection (low impact).** The slides have no timing gate and do use EPICS/livetime filtering. control-v3 has
   timing gates and no slow-control filter. Beam-current or target excursions could leak into control-v3's runs unchecked
   (inference).

## 3. What one has and the other lacks

Slides only: an EPICS/livetime period filter; LMS/alpha time-series gain correction; calibration periods; the
three-energy nonlinearity fit; ep/ee bowl tables; a multi-round interleaving of these steps; the GEM-based option (NL `-g`).
control-v3 only: waveform matched-filter energies with phase (M1) and shape-factor corrections; timing control gates;
a ridge joint member solve with convergence criteria; ring-scoped H/M solves; Møller calibration for Ta; out-of-sample
cross-fit with an adoption rule and quoted uncertainties.

## 4. Worth adopting given L1/L2

- **Adopt: a nonlinearity term.** Either use the slides' per-module nl1 across 0.73/2.24/3.49 GeV, or fit control-v3 gains
  with g_m(E) = g_m(1+a_ring (E-E_ref)) using elastic peaks at three energies plus Møller E_pred bins. It
  directly targets L1. The TEX:1506 rejection tested the *old calibration-file* nl factor on a 3.49 GeV sigma metric. That
  test cannot detect a scale bias at 200-700 MeV, so the rejection does not cover this question. The validation metric should be
  E/E_pred versus energy (L1 bins), not sigma at the elastic peak.
- **Adopt (test first): LMS batch gain correction** from `prad_<run>_gain_corr.root` applied before the gain solve.
  Measure the change in Table 21 sigma out of sample. It also separates drift from nonlinearity in L2.
- **Consider: period-pooled gains** with the slides' period boundaries (general.json from_run) for low-statistics
  modules, as a check on the L2 spread.
- **Do not adopt:** the bowl-shape tables (they duplicate the position and shape corrections), the 0.85 damped update, or the
  manual iteration.

## 5. Facts vs inferences

Verified: every table row with a file:line or page citation; the version caveat; that c_m comes from round-1 files; the L1/L2 numbers (PLAN:281-285).
Inferred: that Table 21 sigma barely depends on nonlinearity (item 1); the size of within-run drift (item 2); period-correlated drift in L2 (item 3); that the slides run a newer tool
version; that the bowl-shape tables would duplicate the position correction.

## 6. Open questions and gaps

1. How large is the LMS-measured gain drift within a run for the Table 21 runs? The gain_corr files exist locally (database/gain_factor/gain_correction/prad_0252xx_gain_corr.root) but were not opened.
2. What do `-l`, `-k`, `-g 10`, `-m ee`, and `-B` do upstream? The upstream tool source was not fetched.
3. The flowchart on p.2 was text-extracted in scrambled order, so the step order is inferred. Only the p.6 image was checked, which confirmed round3_*, 25310 and five periods.
4. The nl1 values in `calibration_factor_3p5_June7_nonLinear.json` and the `energy_bias/*.json` contents were not inspected.
5. No tool found here produces the `_ee.json` bowl tables. The slides copy the ep table [p.8].
