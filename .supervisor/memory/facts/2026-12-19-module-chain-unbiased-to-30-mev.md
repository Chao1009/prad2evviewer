---
domain: science
summary: Injected pulses are unbiased below 0.1 % to 30 MeV in the production chain, E50 is about 10 MeV, and bad_waveform rejects early pulses.
affects: [analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/le3_injection_closure.py, analysis/pyscripts/waveform_analysis/pileup_analysis/low_energy/L3_injection_closure_20261121.tsv, analysis/pyscripts/waveform_analysis/pileup_analysis/pileup_rates.py]
verified: 2026-12-19
source: analysis/pyscripts/notes/plan_low_energy_reco_20261121.md
supersedes:
---
Per-module injection of known-energy pulses through the production chain gives pooled bias at most 0.06 % at 30 MeV and 0.003 % from 100 MeV up; sigma_E/E is 1.6-1.8 % at 30 MeV, 0.5 % at 100 MeV. The 50 % efficiency point E50 is 9.4-10.1 MeV (median over modules). The chain is not the source of the low-energy scale bias.
The bad_waveform check (a zero sample, or a sample 20 ADC below the median of the first 30) rejects 43-50 % of pulses with onset t0 < 60 ns and none later, because an early pulse raises that median. This caps the Ta plateau efficiency at 96.0 % (99.4 % for t0 >= 60 ns).
Why: with the chain exonerated, the scale bias comes from the gains (elastic-only fit).
