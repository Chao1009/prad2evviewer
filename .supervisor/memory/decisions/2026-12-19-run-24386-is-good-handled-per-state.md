---
domain: science
summary: Run 24386 (3.49 GeV H2) is a good run and stays in all analyses; its two-state RF timing is handled per state, not by exclusion.
affects: [analysis/pyscripts/waveform_analysis/cluster_time/, analysis/pyscripts/notes/daq_queries_20261026.md]
verified: 2026-12-19
source: user 2026-12-19
supersedes:
---
Run 24386 (3.49 GeV H2 old, E_beam 3488.43 MeV) is a good run and is kept in all analyses; timing analyses handle its two RF-phase states per state.
Why: the two states (fold(t_seed - t_RF) peaks 1.335 ns = P/3 apart, weights about 0.55/0.45, sigma about 0.09 ns each, valley at -0.17 ns) are common to all modules, per-event random, present in 9 of 11 splits (70 and 80 single-state) and independent of RF-A or RF-B; per-state e-p sigma_core is 75.2 ps. The 3.5 GeV overview sheet marks the run GOOD; no 3.5 GeV good-run list exists.
Rejected: excluding the run, as the earlier DAQ study and RF calibration did (bimodal in 78 % of modules).
Evidence: analysis/pyscripts/waveform_analysis/cluster_time/results_split_20261219.md, results_ep_20261219.md, ct_split_dtrf_24386_20261219.tsv.
