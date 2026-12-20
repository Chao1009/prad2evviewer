---
domain: science
summary: The run-level RF frame phase differs by P/2 between runs 24698 and 24911 and between 25800 and 26138/26230; timing analyses recentre per run.
affects: [analysis/pyscripts/waveform_analysis/cluster_time/]
verified: 2026-12-19
source: analysis/pyscripts/waveform_analysis/cluster_time/results_split_20261219.md
supersedes:
---
The raw fold(t_seed - t_RF) offset is fixed within a run across all splits and differs by P/2 (about 2.0 ns) between 24698 and 24911 (3.49 GeV H2) and between 25800 and 26138/26230 (Ta).
Why it matters: a pooled raw phase histogram mismatches the recentred one, so timing analyses recentre each module per run and never merge runs before recentring.
