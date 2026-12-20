# Draft Table 21-v4 (20261219, v4_report.py)

Columns follow `tab:calibres` (Run type, Splits, sigma_E/E); sigma in percent, out of sample, control gate (0.73 GeV g20, 2.24/3.49 GeV g16, Ta g4), pool, `res_cb_oos` +- SE. No TeX is edited.

| Run type | Splits | sigma_v3 (%) | sigma_v4 (%) | a'_r (pool I1-I3, %) | sigma_v4/sigma_v3 | pull vs 1 - a' | peak shift v4 - v3 (%) | adopt |
|---|---|---|---|---|---|---|---|---|
| `0p73GeV_H2` | 16 | 3.160 +- 0.018 | 2.954 +- 0.016 | 7.37 +- 1.62 | 0.9349 +- 0.0040 | 0.51 (pass) | -0.041 +- 0.006 | v4 |
| `2p24GeV_H2` | 42 | 1.746 +- 0.004 | 1.705 +- 0.004 (v4+LMS) | 2.32 +- 0.39 | 0.9782 +- 0.0006 | 0.36 (pass) | -0.004 +- 0.001 | v4 |
| `3p49GeV_H2` | 16 | 1.470 +- 0.007 | 1.463 +- 0.007 | 0.48 +- 0.99 | 0.9955 +- 0.0003 | 0.04 (pass) | -0.002 +- 0.000 | v4 |
| `3p49GeV_H2_old` | 28 | 1.443 +- 0.007 | 1.435 +- 0.007 | 0.48 +- 0.99 | 0.9944 +- 0.0014 | -0.09 (pass) | 0.000 +- 0.001 | v4 |
| `2p24GeV_Ta_X17` | 25 | 1.987 +- 0.025 | 1.941 +- 0.025 (info only) | n/a | 0.9768 +- 0.0027 | n/a (n/a) | 0.015 +- 0.004 | v3 |

2.24 GeV H2 v4 + LMS vs v3 (paired over 42 splits): sigma 1.705 +- 0.004 %, ratio 0.9768 +- 0.0009, peak shift -0.002 +- 0.010 %. The Jacobian check uses the nonlinearity-only v4 root.

Notes

- Rows adopting v4: the H2 run types. The Ta row keeps v3 (Q2 rule: the Ta v4 arm is adopted only if its L1 closure passes; here it fails).
- Q1 (quote sigma_v4 with a'_r as a column) and Q2 (Ta term) are supervisor defaults pending the user. The check is sigma_v4/sigma_v3 = 1 - a'_r within 2 SE (D3).
- The V1 closure targets (D4) were NOT met: v4 odd-split low-cluster bins >= 300 MeV pass |bias| < 1 % in 0 of 8 H2 (run type, ring) cells; worst H2 bin 2.61 +- 0.19 % (2p24GeV_H2 ring M); Ta worst -5.47 +- 0.44 % (ring I3).
- Why the D4 targets fail: cause not established. The failing bins sit at ring edges and below the elastic peak; one R_r(E) per ring leaves a pooled fit chi2/ndf of 10.5 (7 to 18 per ring) (plan Risks: part of the L1 bias may be cluster-level, threshold loss and no position correction at 0.73 GeV, not module response; a'_r at the anchor comes from the quadratic extrapolated from the last populated L1 bin).
- Percentages without an error (sources give none; a deviation from the intervals convention): the Moller peak_pct rows (MC summary.tsv has no peak SE) and the period-gain spread rows median_sigma_g_over_g_pct and mad_cross_pct.
- E1+E2 peak minus expected (v4, all splits, %): 0p73GeV_H2 -1.01 +- 0.05; 2p24GeV_H2 -0.68 +- 0.02; 3p49GeV_H2 0.01 +- 0.02. Target |.| < 0.5 %.
- Ta: regions_splits.tsv holds only the pool region, so the I1-I3 pooled a'_r (and the Jacobian check) is n/a; the Ta row keeps v3 anyway.
- LMS: D7 verdict even_odd_cross_fit dsig -0.00249 +- 0.00150, dmu 0.0017 +- 0.0103, accept; batch_split dsig -0.00034 +- 0.00152, dmu 0.0032 +- 0.0124, accept; per D9 the 2.24 GeV H2 row quotes v4 + LMS. note (lead, 2026-12-19): batch_split halves are lopsided per run (even/odd splits: 25228 6/5, 25257 6/1, 25260 1/7, 25299 1/7, 25320 5/3), so its SE is weaker than the even/odd cross fit
- Q2 Moller arm (Ta, out of sample cluster): v3 4.095 +- 0.049 %, peak -0.61 %; v4 4.262 +- 0.049 %, peak -1.10 %. The H2-derived term over-corrects the Moller-calibrated energies (per-bin peaks v3 -2.95/-1.14/-0.39/-0.02 -> v4 -0.05/-0.35/-1.10/-1.72 %); Ta keeps v3. Peak SE is not in summary.tsv, so no peak significance is quoted.
- Gains are identical by construction (the term enters after the solve); the peak position is anchored, the width scales by 1 - a'_r.
