---
domain: science
summary: Same-FADC-slot crosstalk couples at most 1 % and is at most 8 % of the chi2/dof>4, E<100 MeV pulse rejection.
affects: [analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/le4_crosstalk_rejection.py, analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/L4_crosstalk_rejection_20261121.tsv]
verified: 2026-12-19
source: analysis/pyscripts/notes/plan_low_energy_reco_20261121.md
supersedes:
---
Same-slot coincident pulses (far-adjacent coupling 0.65-1.10 % of the trigger amplitude, depending on the window) account for 7.2 % (2.24 GeV H2), 8.2 % (3.49 GeV H2) and 1.6 % (Ta) of the chi2/dof>4 and E<100 MeV rejection; at 0.73 GeV under 0.05 % (upper limit). The rest of the rejection is not crosstalk. Exotic flags are not applied in this count.
Why: sizes the contamination the linearity cuts assume to be crosstalk and bad shapes.
