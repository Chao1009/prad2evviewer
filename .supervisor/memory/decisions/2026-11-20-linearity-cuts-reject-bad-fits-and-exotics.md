---
domain: science
summary: Linearity stages S4-S7 reject pulses with template chi2/dof > 4 and E < 100 MeV, and exotic flags f1-f4, as potential crosstalk and bad shapes.
affects: [analysis/pyscripts/waveform_analysis/pileup_analysis/linearity/]
verified: 2026-12-19
source: user 2026-11-20; analysis/pyscripts/notes/plan_pileup_fit_validation_20261116.md
supersedes:
---
Linearity analyses S4-S7 (and the S3 baseline they compare to) drop pulses with template-fit chi2/dof > 4 and calibrated energy < 100 MeV, and pulses flagged f1-f4 of the exotic classes.
Why: user, verbatim: "we want to remove the cases which the fit using the tamplates are bad (chi2/dof>4 and energy<100MeV) because they are potential crosstalks" and "also reject f1-f4 in the exotic events flags".
Rejected: no cut (bad fits and crosstalk inflate the low-amplitude bend). The cut reduces the raw/integral bend but does not remove it.
