---
domain: science
summary: Table 21 H2 rows use the v4 chain (per-ring nonlinearity anchored at the elastic energy, LMS at 2.24 GeV) with a' as a column; Ta stays v3.
affects: [analysis/pyscripts/waveform_analysis/energy_resolution_benchmark.py, analysis/pyscripts/waveform_analysis/energy_resolution/v4/, analysis/pyscripts/waveform_analysis/writeup/waveform_analysis_prad2_x17.tex]
verified: 2026-12-19
source: user 2026-12-19; analysis/pyscripts/notes/plan_v4_calibration_20261219.md
supersedes:
---
The H2 rows of Table 21 quote the v4 chain: a per-ring nonlinearity term anchored at each run type's elastic energy, plus the LMS batch correction at 2.24 GeV. The table carries a column a' (dlnR/dlnE at the elastic energy); sigma_v4/sigma_v3 = 1 - a' within 2 SE is the acceptance. The Ta row stays v3 because its closure fails. Control v3 remains the default chain and the comparison baseline.
Why: the nonlinearity targets the 200-700 MeV scale bias that elastic-only gains leave. The anchor leaves per-run gains and the elastic peak unchanged, so only the width scales by 1 - a'.
Rejected: fitting the term on sigma at the elastic peak (blind to scale bias); applying it to Ta (Moller arm over-corrects).
User words: "Approve" (supervisor proposals, a' column, Ta stays v3).
