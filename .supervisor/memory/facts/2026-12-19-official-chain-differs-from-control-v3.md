---
domain: science
summary: Official C++ calibration chain differs from control v3 by nonlinearity, LMS batch tracking, calibration periods and bowl tables; local constants are an earlier round.
affects: [analysis/pyscripts/waveform_analysis/energy_resolution_benchmark.py, database/runinfo/general.json]
verified: 2026-12-19
source: .supervisor/archive/working/research/2026-12-19-calibration-chain-vs-slides.md
supersedes:
---
Differences, ranked by impact: (1) no energy nonlinearity term in control v3 (large for the low-energy scale, small for the elastic-peak width); (2) no within-run LMS gain tracking (batches of 4000 events officially; drift size unmeasured); (3) per-run gains instead of calibration periods of at least 8 h; (4) bowl-shape tables versus control v3's position and shape corrections (duplicate, not adopted). The local calibration constants for the 2.2 GeV periods are round-1 files, while the official chain is at round 3 for the same periods. Control v3 re-solves gains on top of round 1.
Why: this ranking fixed what to adopt: items 1 to 3 were adopted, the bowl tables, damped update and manual iteration were not.
