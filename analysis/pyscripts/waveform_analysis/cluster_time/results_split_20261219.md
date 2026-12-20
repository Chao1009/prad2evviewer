# E-p seed-time phase against the RF, split by EVIO split (2026-12-19)

Question (user): for 3.49 GeV e-p (new and "old") and 2.24 GeV Ta X-17 the filled (per-module recentred) and thin (raw) phase histograms do not match, while 0.73 and 2.24 GeV H2 match. Is it present in every EVIO split, or only in some?

Method: `ct_split_dtrf.py`. e-p sample of `results_ep_20261219.md` (`ct_common.table(run, ep=True)` + `ep_mask`, seed time `t0 + t50`, tcal), phi = fold(t_seed - nearest RF-A edge, P_meas). Each module is recentred by its **run-level** circular mean (>= 200 clusters in the run), the modules of one split are pooled; no run is merged with another. Per split: circular mean (recentred, raw), core and robust sigma, N, discreteness k (`ts_common.discreteness`, N >= 300), peaks and weights for k = 2, per-module scatter of the split circular means (modules with >= 20 clusters; flag if > 3 x the run's median over splits).
Outputs: `ct_split_dtrf_ep_20261219.pdf` (one page per run; control runs 25228 and 25320 only), `ct_split_dtrf_ep_20261219.tsv` (run x split, 11 runs), `ct_split_dtrf_24386_20261219.tsv` (24386 RF check and correlations). Run 24937 has no e-p cluster in the pool (empty), so it is absent.

## Per-run verdicts

Spread of the split circular means over the run's splits (ns):

| run | type | splits | N total | recentred mean min..max | raw mean min..max | raw - recentred | pooled robust sigma raw / recentred (ps) | k per split | board flags |
|---|---|---|---|---|---|---|---|---|---|
| 24698 | 3.49 GeV H2 | 8 | 150,304 | -0.001..0.002 | -0.082..-0.077 | -0.080 | 132 / 76 | 1 (8/8) | 0 |
| 24911 | 3.49 GeV H2 | 8 | 144,955 | -0.002..0.002 | 1.922..1.927 | +1.925 | 132 / 76 | 1 (8/8) | 0 |
| 24386 | 3.49 GeV H2 old | 11 | 66,191 | -0.765..0.158 | -1.347..1.913 | varies | 542 / 369 | 2 (9/11), 1 (2/11) | 0 |
| 25800 | 2.24 GeV Ta | 8 | 15,170 | -0.003..0.003 | -1.988..-1.979 | -1.982 | 117 / 85 | 1 (8/8) | 0 |
| 26138 | 2.24 GeV Ta | 4 | 1,257 | -0.005..0.004 | -0.010..0.000 | -0.005 | 105 / 84 | 1 (4/4) | 0 |
| 26230 | 2.24 GeV Ta | 13 | 7,071 | -0.003..0.006 | -0.054..-0.002 | -0.026 | 119 / 85 | 1 (13/13) | 0 |
| 25228, 25257, 25260, 25299, 25320 | 2.24 GeV H2 (control) | 7-11 each | 121,919-184,058 | within +-0.002 | -1.725..-1.715 | -1.72 | 122 / 84 | 1 (all) | 0 |

Largest per-module scatter ratio (split scatter / run median): 1.8 (26138), 1.6 (24386), <= 1.3 elsewhere; **no split is flagged**, so no board-level step in any split.

**Is the mismatch in every split, and is the offset constant in the run?** Yes, whatever it is, it is the same in every split. In 24698, 24911, 25800, 26138, 26230 and all five control runs the split-to-split spread of the recentred circular mean is <= 0.006 ns; the raw one is <= 0.005 ns in the high-statistics runs, 0.01 ns in 25800 and 26138 and 0.05 ns in 26230 (N ~ 500 per split); sigma_core is 74-91 ps in every split and k = 1 in every split. Per split only the recentred sigma is computed, so the stability of the raw-vs-recentred width difference (below) is inferred from the per-module scatter about the run-level module means staying at its statistical level (about 0.01 ns, ratio <= 1.3 except 26138 at 1.8 and 24386) in every split. The raw offset is therefore a property of the **run**, not of a split: 24911 sits at +1.925 ns in all eight splits against -0.080 ns in 24698 (difference 2.005 ns = P/2 = 2.004 ns); 25800 sits at -1.982 ns in all eight splits against -0.005 and -0.026 ns in 26138 and 26230 (differences 1.98 and 1.96 ns, 27 and 48 ps below P/2, more than the statistical error of the run-pooled means; probably the different module mixes, 30, 6 and 15 seed modules, not checked). Nothing moves inside these runs, so it is a run-level frame setting (the RF-A edge to seed-time frame is fixed for a run and differs by P/2 between runs), not a drift.
The control runs all have raw - recentred = -1.72 ns, so the raw offset alone does not separate matching from mismatching runs; what differs in the pooled histograms is the width of the raw distribution against the recentred one, i.e. the module-offset spread (pooled raw robust sigma 122 ps for H2 2.24 against 132 ps for 3.49 new, and 117 ps for Ta against 85 ps recentred), which is constant over splits too.

## 24386 (3.49 GeV H2 old): two states

- 9 of 11 splits are two-state (k = 2, dBIC 8e3 to 4e4 per split; peaks at -0.77 and +0.565 ns after the run-level recentre, separation 1.335 ns = P/3 = 1.336 ns). The higher peak carries 0.54-0.62 of the weight in each of them (splits 10..60, 90..110: 0.60, 0.60, 0.57, 0.54, 0.62, 0.62, 0.59, 0.62, 0.57; mean 0.59). The run-pooled fraction is 0.546 (the 55/45).
- Splits 70 and 80 (2640 and 2850 e-p clusters, 5490 together) are **single-state**, entirely on the low peak (recentred means -0.757 and -0.765 ns, sigma_core 82-89 ps). Every other split's recentred mean (+0.05..+0.16, -0.02 in split 40) is the weighted mix of the two peaks; the split mean moves by P/3 x (change of the high fraction), 0.9 ns between the two kinds of split.
- Inside every two-state split the state is nearly random per event: first-decile and last-decile high fraction of the events (ordered by event number) are 0.575 and 0.579 (9 splits); the lag-1 same-state probability is 0.553 against 0.519 expected for independent events at each split's fraction, a weak persistence (3.4 points excess) but no blocks.
- Correlation with the split: the high fraction does not correlate with split index, e-p count, event rate or e-p rate among the 9 two-state splits (Spearman |rho| <= 0.22, p >= 0.57). The only association is the two single-state splits themselves: 70 and 80 are the splits with the lowest event rate (4.6 and 4.9 kHz against 7.0-8.8 kHz; rate assumes 4 ns `ts` ticks, only the ratio matters) and e-p rate (209 and 240 per s against 530-700 per s), and they are neighbours (a contiguous stretch of the run with different beam / trigger conditions). With two points this is an observation, not a test. No effect of split boundaries: the first-decile and last-decile fractions agree.
- **RF check (page 2 of the 24386 PDF, section rows in the 24386 TSV).** The two states do **not** collapse with RF-B or with the next or previous edge. State separation (circular mean of A-near state 1 minus state 0 in each variant): A-near 1.333 ns; B-near 1.335; A-next 1.334; B-next 1.333; A-prev 1.334; B-prev 1.334 (k = 2 in each, peak weights 0.45 / 0.55, sigma of each state 88-89 ps). The edge spacing around the seed time is 128.250 ns in both states for RF-A and RF-B (std 32 and 39 ps; state means equal to 0.01 ns), and nearest-A minus nearest-B is 1.279 and 1.272 ns in the two states (std 26 and 46 ps). So the RF-A channel is not the origin: both RF channels, with either edge convention, see the same two-state structure, and the A-B time stays fixed; the P/3 states are in the seed time relative to the RF frame (the cluster time or something common to both RF channels), not a TDC artifact of one RF channel.

## Ta X-17

All three runs are k = 1, single peak, in every split. The P/2 offset is a run property: 25800 carries it (raw -1.98 ns in all 8 splits) and 26138 and 26230 do not (raw -0.01 and -0.03 ns in all 4 and 13 splits). 26138 has only about 300 e-p clusters per split (1257 in the run), so its per-split means have errors of 6-10 ps; the flag test is the least sensitive there.

## Notes

- `frac_high` is filled only where k = 2; k and the peak columns where N >= 300 (a k = 1 row has one peak with weight 1). 24386's two single-state splits are k = 1 on the low peak.
- The run-level recentre cannot define a unique zero for 24386 (the module mean is a mixture of two states), which is why its split means differ from zero; the step between splits is still visible, which was the point.
- Not changed: selection, benchmark defaults, `timing_states/`. The test is `test_split_step_recovered` in `test_ct.py` (synthetic two-split input, P/2 step recovered).
