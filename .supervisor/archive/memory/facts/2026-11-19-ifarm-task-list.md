---
domain: process
summary: Open ifarm tasks: full-data exotic-flag scan, snake-scan farm pass, fetch of runs 26263 and 26266 with RCDB run types, full pile-up scan; ssh login is broken.
affects: [analysis/pyscripts/waveform_analysis/snake_scan/, analysis/pyscripts/notes/rcdb_and_fetch_20261117.md]
verified: 2026-11-19
source: user 2026-11-19
supersedes:
---
Open ifarm work: (1) scan all runs with PILEUP_EXOTIC=1, all five flags including f5 saturation statistics, per-module rates with intervals, W335 and W613/W307/W457/W398 reported separately, amplitude-carrying output so the amplitude-level numbers no longer rest on the 2-file sample; (2) the snake-scan farm pass (package in snake_scan/); (3) fetch runs 26263 (beam-off, lowered HV) and 26266 (cosmics) and the RCDB run_type per run (recipe in the notes file); (4) full-data pile-up rate and multiplicity scan beyond the local 13 runs.
Blocker: ifarm ssh login fails; the exact error was never captured, so capture it first.
superseded by: .supervisor/memory/facts/2026-12-19-ifarm-login-works-and-open-farm-tasks.md
