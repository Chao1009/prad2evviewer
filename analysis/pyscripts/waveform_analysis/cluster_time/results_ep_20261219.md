# cluster_time results, e-p events (2026-12-19): seed-time resolution against the RF

Same observable as `results_20261219.md` (seed t0 + t50, TCAL, phi = fold(t_seed - nearest RF-A edge, P_meas), residual about the circular mean of
the seed module in its run, h_k == 1, module-runs with < 200 clusters dropped), restricted to e-p events by `select_ep` in `ct_common.py`.
The all-events outputs of 2026-12-19 are unchanged and shown beside the e-p numbers.

Scripts: `ct_common.py` (`select_ep`, `ep_mask`, `table(run, ep=True)`), `ct_seed_resolution.py --sample ep`, `ct_seed_module_dtrf.py --sample ep`,
`ct_ep_compare.py`; test `test_ct.py` (4 pass). Outputs: `ct_seed_resolution_ep_20261219.pdf/.tsv`, `ct_seed_module_dtrf_ep_20261219.pdf/.tsv`,
`ct_ep_compare_20261219.tsv`. Caches (gitignored): `output/cluster_time/res_ep_<run>.npz` (module, run, phi, h_a, E_seed, residual, corrected cluster
energy `e_corr`, centroid x, y, cut flow `flow_*`), `ep_tables/clusters_<run>.npz`, `ep_report/` (benchmark report dumps, `run.sh`, logs).

## The selection (hard-coded in `select_ep`)
BM = `waveform_analysis/energy_resolution_benchmark.py`, control v3 defaults (`control_phase2_v3.md`; decision 2026-11-14 "control v3 is the energy-resolution chain").
Corrected cluster energies, centroids and the per-run-type module set come from a rerun of the benchmark report with `THR_DUMP=True`
(`output/cluster_time/ep_report/run.sh`, no EVIO decoding; scan npz as input). Report wall time 1 to 9 min per run type.

| # | cut | value | provenance |
|---|---|---|---|
| 1 | single cluster | exactly one cluster above 500 MeV x kE in the event; kE = E_beam / 2239.51 | BM:118 SIGNAL_MIN, BM:1349-1350 (`len(big) != 1` drops the event), BM:2499 |
| 2 | pool seed | PbWO4 seed, centre radius < 200 mm, not in rows 15-20 x columns 15-20 | BM:120 INNER_R, BM:121 EXCLUDE_ROWCOL, BM:1146-1150 `pool_modules` |
| 3 | seed energy | raw seed module energy >= 200 MeV x kE | BM:119 SEED_MIN, BM:1363 |
| 4 | module set | seed module is "used": >= 30 events within 2 sigma_M of its prefit and elastic-Moller gap >= 3 sigma_M | BM:147-148, BM:151, BM:1537-1568 `module_set` (flag computed by the report, passed in) |
| 5 | elastic window | abs(E / E'(seed module centre) - 1) <= 2.5 s_ref, E = gain + position corrected cluster energy | BM:161 YIELD_NSIGMA, BM:1636-1641 `peak_yield` |
| 6 | not Moller | not (abs(E - E_ee) < 3 sigma and abs(E - E') > 2 sigma), sigma = E' sqrt((0.025 / sqrt(E' / GeV))^2 + 0.007^2), theta of the cluster centroid | BM:208 MOLLER_KIN_N/M, BM:158 MOLLER_RES_A/B, BM:2091-2098 `moller_tag` |

Per run type (`EP_CFG`): E_beam 728.9 (0.73 GeV), 2239.51 (2.24 GeV H2 and Ta), 3485.41 (3.49 GeV), 3488.43 (24386), from `database/runinfo/general.json`
via BM:803-814; target H2 (938.272 MeV) or Ta (180.948 u); HyCal z 6265.89 mm (Ta runs 7530.68 mm; BM:1126); s_ref = median over splits (both pile-up variants `all` and `nopu` pooled, NaN ignored; `all` alone would give 0.0411, 0.0182, 0.0153, 0.0152, 0.0232, a 1 to 5 % wider window, not rerun) of the legacy
path's sig_fix / mu_fix = 0.0406, 0.0180, 0.0151, 0.0149, 0.0221 (window +-10.2, 4.5, 3.8, 3.7, 5.5 %), BM:1644-1651; E' and E_ee: BM:1389-1410 (copied).
Run 24937 is not in the sample (BM:240 EXCLUDE_RUNS); the Ta runs are in.

Choices to flag (not unambiguous in the repo):
- Window (cut 5). The benchmark has three elastic notions: the per-module mu_M +- 2 sigma_M window (gain training, not stored in the dump), the one-sided
  `SEP_CUT_MEV` cut E > mu - c (BM:165-166, pi0 separation), and the two-sided peak-yield window. I took the last: the only two-sided window with named constants
  around E'. A symmetric window of 2.5 legacy Gaussian widths is wide at 0.73 GeV (+-10 %).
- Moller rejection (cut 6) is applied although `MOLLER_REJECT = False` in the benchmark (BM:205, "pending user confirmation"); the brief asked for it. The module set
  and the energies come from the default arm, which has it off. The kinematic tag is single-cluster, so "second-cluster information" enters only through cut 1 (a Moller
  pair has two clusters above 500 MeV x kE and never passes).
- Single cluster uses the benchmark's 500 MeV x kE, not the 200 MeV of the all-events table. The e-p cluster table is therefore rebuilt with `ts_common.build_clusters`
  (not edited; `C.E_CL_MIN` redirected for the call), because the 200 MeV table lost 22 % (2.24 GeV H2) and 60 % (Ta) of the pool clusters to a second cluster of 200-500 MeV.
- The benchmark's peak_yield counts only modules used by both the legacy and the gated path; `select_ep` uses the gated path's `used` flag alone (the dump has no legacy set).
- No dead-module fiducial cut: the benchmark has none (dead channels have no hits, BM:910-942). Position cut = cuts 2 and 5 (radius, centre block, energy at the module angle).
- s_ref comes from this study's report (v3 defaults); the committed `energy_resolution/<rt>/splits.tsv` gives values up to 5 % larger (0.0428, 0.0194, 0.0164, 0.0162, 0.0224), a different report state.

## Selection efficiency
Cut flow of the benchmark pool clusters (cumulative, summed over the runs; 24937 absent):

| run type | pool clusters | matched to timing table | + used module | + window | + not Moller = selected |
|---|---|---|---|---|---|
| 0.73 GeV H2 | 984,610 | 983,876 | 453,465 | 193,367 | 173,290 |
| 2.24 GeV H2 | 1,331,967 | 1,329,936 | 1,218,514 | 764,270 | 764,270 |
| 3.49 GeV H2 | 425,104 | 424,849 | 380,695 | 307,870 | 307,870 |
| 3.49 GeV H2 old (24386 only) | 108,797 | 108,742 | 85,868 | 73,818 | 73,818 |
| 2.24 GeV Ta X17 | 278,736 | 277,886 | 177,858 | 30,017 | 30,017 |

Cuts 1 to 3 pass essentially every pool cluster by construction (1 to 87 per run type fail the table's raw seed energy); unmatched pool clusters (< 1 %) have no RF edge in the timing table. The report also covers 24503 and 24512 (not in the timing study); the old-run row shows 24386 only.
The "efficiency" column below is a sample ratio N(e-p residual sample) / N(all-events residual sample), both after h_k == 1 and the 200-cluster module-run floor. It is not nested: the e-p sample uses the 500 MeV x kE single-cluster table, the all-events sample the 200 MeV one, so e-p holds events the all-events sample lacks. Pool-based efficiency (selected / matched pool clusters, from the table above): 17.6 % (0.73), 57.5 % (2.24), 72.5 % (3.49), 67.9 % (24386), 10.8 % (Ta).

## Resolution per run type (ps), all events versus e-p
| run type | N all | N e-p | sample ratio (non-nested) | core all | core e-p | robust all | robust e-p | FWHM/2.355 all | FWHM/2.355 e-p | tail > 3 core all | tail > 3 core e-p |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.73 GeV H2 | 2,728,875 | 159,009 | 5.83 % | 142.83 +- 0.06 | 129.24 +- 0.24 | 145.69 | 130.31 | 144.92 | 132.32 | 1.34 % | 0.81 % |
| 2.24 GeV H2 | 3,838,373 | 723,622 | 18.85 % | 96.79 +- 0.04 | 83.92 +- 0.07 | 99.14 | 84.37 | 98.13 | 86.42 | 1.52 % | 0.54 % |
| 3.49 GeV H2 | 1,091,877 | 295,259 | 27.04 % | 81.92 +- 0.06 | 75.27 +- 0.10 | 84.16 | 75.78 | 83.81 | 77.80 | 1.70 % | 0.63 % |
| 3.49 GeV H2 old, pooled (two states) | 264,510 | 66,191 | 25.02 % | 84.98 +- 0.16 | 88.35 +- 0.34 | 378.98 | 369.39 | 129.68 | 130.24 | 46.5 % | 45.7 % |
| 3.49 GeV H2 old, per state | 252,052 | 63,718 | 25.28 % | 77.16 +- 0.11 | 75.15 +- 0.22 | 78.30 | 75.73 | 79.36 | 77.53 | 1.06 % | 0.60 % |
| 2.24 GeV Ta X17 | 572,384 | 23,498 | 4.11 % | 122.16 +- 0.12 | 83.78 +- 0.40 | 125.46 | 84.88 | 122.61 | 84.80 | 1.95 % | 1.37 % |

Errors statistical only; the jitter floor is 6.8 ps (not subtracted). The pooled 24386 row documents the two-state failure, as before; use the per-state row.
Modules in the sample (all / e-p): 230 / 112, 212 / 125, 195 / 122, 136 / 58, 72 / 30. Binomial errors of the e-p tail percentages: 0.01 to 0.03 points for H2 (N = 6e4 to 7e5), 0.08 points for Ta (N = 2.3e4).

Geometry check (`ct_ep_compare.py`): all-events residuals restricted to the seed modules that appear in the e-p sample give core 145.2 / 89.0 / 78.0 / 77.1 (per state) / 118.6 ps
(0.73 / 2.24 / 3.49 / 24386 / Ta). Per run type (all events, all events on e-p modules, e-p): 0.73 GeV 142.8 / 145.2 / 129.2, 2.24 GeV 96.8 / 89.0 / 83.9, 3.49 GeV 81.9 / 78.0 / 75.3, Ta 122.2 / 118.6 / 83.8 ps. At 2.24 and 3.49 GeV H2 the module subset (inner pool modules) is the larger part of the gain (7.8 and 3.9 ps against 5.1 and 2.7 ps from the event mix); at 0.73 GeV and Ta the event mix dominates.

## Per-run spread (sigma_core, ps; N e-p)
- 0.73 GeV: 129.1 (24590, 110,405), 129.5 (24603, 48,604); all events 141.1 / 146.1. Spread 0.4 ps (was 5 ps).
- 2.24 GeV H2: 84.00, 83.82, 83.77, 84.02, 83.95 (25228, 25257, 25260, 25299, 25320): 0.25 ps; all events 96.6 to 96.9.
- 3.49 GeV H2: 75.47 (24698), 75.06 (24911); all events 82.4 / 81.4. 24937 has no e-p clusters (excluded by the benchmark).
- 24386: 88.35 pooled; 75.15 per state.
- Ta X17: 84.10 (25800, 15,170), 87.18 (26138, 1,257; 6 modules), 82.56 (26230, 7,071); all events 111.0 / 116.6 / 136.2.

## Amplitude dependence, sigma^2 = a^2/A^2 + b^2 (A = seed h_a in ADC; errors scaled by sqrt(chi2/ndf) when chi2/ndf > 1)
| run type | a all (ps ADC) | a e-p | b all (ps) | b e-p | chi2/ndf all | chi2/ndf e-p |
|---|---|---|---|---|---|---|
| 0.73 GeV H2 | 29,456 +- 1,436 | 39,935 +- 833 | 111.4 +- 3.5 | 98.0 +- 1.4 | 10150 / 10 | 19.2 / 5 |
| 2.24 GeV H2 | 53,849 +- 4,390 | 84,104 +- 3,208 | 80.1 +- 3.2 | 62.9 +- 1.8 | 38295 / 10 | 492.8 / 10 |
| 3.49 GeV H2 | 90,091 +- 6,947 | 117,211 +- 9,364 | 65.6 +- 2.9 | 56.1 +- 3.5 | 8339 / 10 | 648.6 / 8 |
| 3.49 GeV H2 old, per state | 125,590 +- 8,168 | 124,828 +- 18,759 | 50.9 +- 4.2 | 52.4 +- 8.2 | 297 / 3 | 219 / 3 |
| 2.24 GeV Ta X17 | 28,859 +- 2,290 | 60,548 +- 5,351 | 103.7 +- 2.8 | 68.8 +- 2.9 | 3295 / 10 | 17.8 / 3 |

(24386 pooled: fit meaningless, in the TSV.) The e-p amplitude range is narrow (about 3 times, 4 for Ta; the elastic peak sits in one energy window), so a and b are
strongly anti-correlated and the a term is poorly determined; the fit quality improves a lot (0.73 GeV and Ta reach chi2/ndf near 4 to 6) but stays poor at 2.24 and 3.49 GeV, as with all events.
sigma(A) is the same curve in both samples where the amplitudes overlap: highest amplitude bin all events 84.0 ps at A about 1900 (2.24 GeV), e-p 79.2 ps at A about 2100;
3.49 GeV 73.1 ps (A about 2900) versus 73.7 (A about 3150). The e-p sample selects the high-amplitude end (and inner modules, see the geometry check), which is why sigma_core drops; it does not change the
amplitude response. Energy dependence (TSV `energy` rows, no fit): e-p sigma_core in the highest seed-energy bin is 115 / 77 / 71 / 70 / 78 ps
(0.73 / 2.24 / 3.49 / 24386 per state / Ta) against 116 / 83 / 73 / 71 / 105 ps for all events.

## What changed qualitatively
1. Tails halve: beyond 3 sigma_core 0.5 to 0.8 % in H2 (was 1.3 to 1.7 %), Ta 1.4 % (was 1.9 %); robust sigma within 1 % of the core in H2, 1.3 % in Ta (was 2 to 3 %).
2. Ta spread collapses: 25 ps between runs becomes 1.5 ps (84.1, 82.6; 26138 at 87.2 on 1,257 clusters, error about 2 ps). Run 26230 (the 2.9 ns frame step run) is no longer an outlier. The Ta all-events excess (122 ps)
   is background and low-energy clusters, not the RF/time chain. Only 4.1 % of the Ta clusters (30 modules) survive; its a/b fit is now acceptable (chi2/ndf 5.9, like 0.73 GeV at 3.8).
3. 24386 stays bimodal: the two RF states are there in e-p events as well (46 % / 54 %, means -767 / +566 ps, valley -0.17 ns); pooled robust sigma 369 ps, tail 46 %. Per state 75.2 ps, equal to
   the 2.24 to 3.49 GeV trend. The bimodality is an RF-phase property of the run, not a selection artefact.
4. W598, W496, W661 (the 4.7 to 8 % tail modules of the all-events note) are not in the e-p sample (outside the pool geometry); the e-p modules have tails of at most 2.4 % in H2 (3.1 % in Ta, N = 358).
5. Resolutions fall with beam energy as before: 129 / 84 / 75 ps at 0.73 / 2.24 / 3.49 GeV (all events 143 / 97 / 82); b: 98 / 63 / 56 ps.
6. 24386 in e-p (pooled core 88.3, up from 85.0) is a pooled-two-state number: not comparable, use the per-state row.

## Deviations and notes
- The all-events outputs are reproduced byte-identical TSVs (`ct_seed_resolution_20261219.tsv`, `ct_seed_module_dtrf_20261219.tsv`) after the code change (`diff` clean; the PDFs were regenerated).
- Energy column of the e-p cache is the default-arm in-sample corrected energy (gains fitted on the same data); out-of-sample energies (`e_oos`) are in the dump and not used.
- The benchmark pool is limited to the inner PbWO4 modules (radius < 200 mm, outside the 6 x 6 centre block): the e-p result describes about 112 / 125 / 122 / 58 / 30 modules, not the outer ring.
- Run `source ../../setup_env.sh` first (prad2py) when a table is missing. Rebuild the dumps with `output/cluster_time/ep_report/run.sh` (about 10 min).
