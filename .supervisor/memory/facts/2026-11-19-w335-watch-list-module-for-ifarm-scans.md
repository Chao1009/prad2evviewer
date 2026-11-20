---
domain: science
summary: W335 (PbWO4, r about 285 mm) is a watch-list module for ifarm scans at 0.73 GeV H2; flags are markers only, no masking.
affects: [analysis/pyscripts/waveform_analysis/pileup_analysis/exotic_events/, analysis/pyscripts/waveform_analysis/opens.md]
verified: 2026-11-19
source: user 2026-11-19
supersedes:
---
W335 at 0.73 GeV H2 carries 66 % of all f2 flags (5.32 % [4.92, 5.75] of its kept channels), leads f4 (0.49 %) and f5 (0.24 %), and is the known ringing channel of runs 24590 and 24603.
Why: it dominates the exotic-flag counts, so it needs attention when scanning the data on the JLab ifarm.
Any ifarm scan output reports W335's per-flag rates separately. It is not masked: flags are markers only.
Rejected: masking or dropping the channel (user decision: flags stay markers).
