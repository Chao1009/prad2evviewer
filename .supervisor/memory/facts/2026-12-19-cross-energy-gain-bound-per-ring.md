---
domain: science
summary: Per-module gains differ between beam energies by 1-2 % per ring beyond run-pair scatter; the gain-table sigma_g under-states run scatter by 2-14 times.
affects: [analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/le2_gain_consistency.py, analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/L2_gain_consistency_20261121.tsv]
verified: 2026-12-19
source: analysis/pyscripts/notes/plan_low_energy_reco_20261121.md
supersedes:
---
The per-module cross-energy gain bound is sqrt(MAD_cross^2 - MAD_pair^2/2) per ring (raw MAD): 0.73 vs 3.49 GeV, rings I1-I3 = 1.94, 1.75, 1.56 %; 2.24 vs 3.49 GeV = 1.27, 0.65, 0.87 % (x1.48 for a sigma equivalent). Ring M is prior-dominated, so it has no bound; rings O and T are absent from the tables.
The gain-table sigma_g under-states run scatter by about 7.9, 13.6, 2.4 (I1-I3); chi2/ndf stays above 1 after scaling, so sigma_g is not a usable error.
Why: the bound subtracts same-energy run-pair scatter on the same module population; only drift correlated with the beam-energy period could remain in it.
