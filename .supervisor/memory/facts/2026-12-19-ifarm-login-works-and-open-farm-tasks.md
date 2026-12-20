---
domain: process
summary: ifarm login works via scilogin to ifarm2401; open ifarm work is the full-data scan, snake-scan pass, fetch of runs 26263 and 26266 with RCDB run types.
affects: [analysis/pyscripts/waveform_analysis/snake_scan/, analysis/pyscripts/waveform_analysis/farm_scan/, analysis/pyscripts/notes/rcdb_and_fetch_20261117.md]
verified: 2026-12-19
source: user 2026-12-19
supersedes: .supervisor/archive/memory/facts/2026-11-19-ifarm-task-list.md
---
ifarm login works: ssh to scilogin.jlab.org, then to ifarm2401, with a password at both hops. The login shell is tcsh; swif2 and jcache are in /usr/bin.
Open ifarm work: the full-data exotic, pile-up, energy and time scan (the farm_scan package), the snake-scan farm pass (package in snake_scan/), and fetching runs 26263 (beam-off, lowered HV) and 26266 (cosmics) with the RCDB run_type per run (recipe in the notes file).
