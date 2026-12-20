---
domain: process
summary: The user commits farm_scan to GitHub and runs it on ifarm himself; agents never ssh to ifarm. Farm jobs run v3; v4 is applied at stage 2 or locally.
affects: [analysis/pyscripts/waveform_analysis/farm_scan/]
verified: 2026-12-19
source: user 2026-12-19; analysis/pyscripts/notes/plan_farm_scan_20261219.md
supersedes:
---
The user commits the farm_scan code to GitHub, clones it on ifarm and runs every step there (build, swif2, rsync); no agent ssh session to ifarm is opened. Stage-1 farm jobs run the v3 chain; the v4 chain is applied only at stage 2 or on the Mac.
Why: the login needs the user's credentials; v3 keeps stage-1 outputs identical to the Mac reference, and v4 is a cheap re-reduction.
Rejected: an agent-driven tunnel to ifarm; v4 inside stage-1 jobs.
User words: "Approve"/"Yes" to the supervisor proposals.
