---
domain: science
summary: Elastic-only gains leave the PbWO4 cluster energy 3-7 % low at 200-700 MeV in Moller pairs; this scale bias motivates the nonlinearity term.
affects: [analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/le1_moller_closure.py, analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/L1_moller_closure_20261121.tsv]
verified: 2026-12-19
source: analysis/pyscripts/notes/plan_low_energy_reco_20261121.md
supersedes:
---
Moller-pair closure of H2 clusters against two-body kinematics shows the cluster energy 3-7 % below prediction at 200-700 MeV (worst 100 MeV bin -6.6, -6.6, -2.7 % at 0.73, 2.24, 3.49 GeV; Ta -8.5 %). Gains are fitted at the elastic energy only, with no energy-dependent term.
Why: the scale is correct at the elastic peak by construction, so peak-width metrics cannot see it; the closure metric is E/E_pred versus energy. No kinematics bug was found by an independent recompute.
