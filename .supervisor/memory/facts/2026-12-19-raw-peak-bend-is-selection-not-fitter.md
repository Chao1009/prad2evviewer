---
domain: science
summary: The template fitter is unbiased; the raw-peak versus integral bend at low amplitude comes from threshold selection, the noise maximum and shape scatter.
affects: [analysis/pyscripts/waveform_analysis/pileup_analysis/linearity/]
verified: 2026-12-19
source: analysis/pyscripts/notes/plan_pileup_fit_validation_20261116.md (linearity S1-S7)
supersedes:
---
The template-fit amplitude and integral are unbiased in injection tests; the raw-peak/integral bend (about +8 to +12 % at integral 57-82, larger below 64) is not a fitter defect. It comes from DAQ zero-suppression plus the offline A_main >= 10 cut selecting upward-fluctuated pulses near threshold (dominant), the noise maximum over the record added to the raw peak (about 2.6 ADC), and pulse-shape scatter.
Why it matters: do not attribute the bend to the fitter or fix it there.
Verified by: linearity_S1S3 and S4S7 verdict pages; the chi2/crosstalk cut shifts the bend by at most 1.8 pp.
