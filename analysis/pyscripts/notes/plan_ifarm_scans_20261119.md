# Plan: ifarm scans (full-data exotic/pile-up rates, snake-scan farm pass, fetches, control v3 inputs)

Date: 2026-11-19. Status: draft for user approval. Paths are relative to
`/Users/L00338853/work/PRad/prad2evviewer/analysis/pyscripts` unless absolute; `PA` =
`waveform_analysis/pileup_analysis`, `EX` = `PA/exotic_events`, `FARM` =
`waveform_analysis/snake_scan/farm`, `DB` = `/Users/L00338853/work/PRad/prad2evviewer/database`
(`$PRAD2_DATABASE_DIR`).

## Goal

Run the open JLab ifarm work (`.supervisor/memory/facts/2026-11-19-ifarm-task-list.md`): the
full-data exotic-flag and pile-up rate scan over the good runs of 0.73, 2.24 and 3.49 GeV H2 and
the Ta X17 production runs, the P14 snake-scan farm pass, the fetch of runs 26263 and 26266 with
the RCDB `run_type` per run, and the full-data inputs for the control v3 energy-resolution chain,
with a set of systematic checks on the rates.

Non-goals: see Scope Notes.

Expected change size: four new small scripts (run-list reader and farm driver for
`pileup_rates.py`, a Ta list builder, a rates aggregator, a systematics script), about 400 lines
in all; about 40 lines of edits in `PA/pileup_rates.py` (run-list lookup, list provenance in the
npz header); four run-list files under `DB/runlists/` (about 850 run lines: 77/116/245 H2 production
runs per the RCDB TSV, before the user's vetting, and about 420 Ta runs) plus a 10-line README; one
write-up section of about 80 lines. No change to flag logic.

## Approach

Treat the ifarm work as a program of six packages that share one bring-up step (farm build of
`prad2py`, a working login, a tested one-file job). The H2 rate scan waits for the user's good-run
lists; the Ta list is built now from RCDB and the e-log and confirmed by the user. The scan is the
existing `PA/pileup_rates.py scan` with `PILEUP_EXOTIC=1`, one job per EVIO split, over a fixed
stride of splits per good run, so that every good run contributes and the farm cost stays within a
few thousand CPU-h. Rates are aggregated on the Mac from the returned npz headers and candidate
rows. Systematics are splits of the same scan output plus three small one-run re-scans (noise
reference, template, pedestal window: IFS-5, IFS-7, IFS-8).

Rejected: filtering bad runs after the scan (convention 2026-11-19 forbids it); porting the scan to
a new framework on the farm (the P14 package already shows the Mac code runs there once `prad2py`
is built).

## Decisions

- D1 Good-run lists are a hard input. Every full-data exotic or pile-up rate scan runs only over
  runs on the user-supplied good-run list of its H2 energy
  (`.supervisor/memory/conventions/2026-11-19-ifarm-scans-use-good-run-lists-only.md`). Until the
  three lists arrive, only package IF0 (bring-up), the Ta part of IFA, IFB, IFC and the preparatory
  slices run. No H2 rate from an unvetted run is quoted anywhere, and no unlisted run is scanned.
- D2 List storage and versioning. One file per run type at
  `DB/runlists/good_runs_<run_type>_<YYYYMMDD>.txt` (`run_type` as in `PA/pileup_rates.py:116`,
  e.g. `good_runs_2p24GeV_H2_20261120.txt`), git-tracked, never edited in place: a new list is a new
  dated file. Format: `#` header lines with `source:` (user, file name or message), `date:`,
  `run_type:`, `hv:` where relevant; then one run per line, optional second column for a period tag
  (`hv_normal`, `hv_raised`, `hv_lowered`). The user's lists are converted to this format verbatim
  (no run added or removed by an agent); the conversion records the original file name in `source:`.
- D3 Provenance in every output. `pileup_rates.py scan` learns `--runlist <path>`: it refuses a run
  not on the list (instead of today's hardcoded `RUN_TYPE_OF`, `PA/pileup_rates.py:108-115`, which
  stays as a fallback for the local runs) and stores `runlist_name`, `runlist_sha256` and
  `split_stride` in the npz header next to `run`, `splits`, `run_type` (`PA/pileup_rates.py:1405`).
  Every aggregated TSV, PDF and write-up table carries the list name in its header line. A
  summary made from mixed list versions is an error, not a warning.
- D4 Sampling. The "full-data" scan is every good run, with splits `i % stride == 0, i >= stride`,
  plus split `00100` (or the last split for shorter runs) so each run contributes at least one
  file. Stride 100 for H2, 500 for Ta. Reason: production files hold about 10^5 events, so the H2
  types are about 170 k files and Ta about 330 k files (`notes/rcdb_runs_prad2_20261117.tsv`
  event counts); at the measured 0.2-0.3 CPU-h per H2 file (`output/pileup_rates/exotic_full/logs/`)
  and 2-4 CPU-h per Ta file (`wall_s` in the Ta npz there), all splits would cost about 45 k (H2)
  plus 10^6 (Ta) CPU-h, the stride pass about 500 (H2) plus 2000 (Ta) CPU-h. The local files are
  not on one grid (24590 every 10th split, 24603/24698/24937/25228/25320 every 50th,
  24911/25257/25260/25299/25800/26230 every 100th, 26138 off-grid), so comparisons with the local
  scans use the common splits only. The stride is a header field (D3) and can be lowered for a
  second pass if a systematic check needs more statistics (IFS-10 says when).
- D5 Job granularity. One farm job per EVIO split, as in `EX/run_exotic_full.sh:13-21` and the P14
  package (`FARM/README.md`), submitted with the P14 mechanism (`FARM/submit_swif2.sh`, account
  `hallb`, partition `production`, both still unconfirmed, Open Question Q3). Resources: H2 jobs 2 h,
  Ta jobs 6 h, 2 GB RAM, 3 GB disk. Jobs are idempotent (write `.part.npz`, rename on success) and a
  missing-output pass resubmits, as `FARM/farm_missing.sh` does for P14.
- D6 Output kept on the farm is the full scan npz (it already holds `ch_a`, `ch_ev` and the flag
  columns, `PA/pileup_rates.py:129-131,147-149`); the lean `.p4.pkl` reduction
  (`EX/exotic_p4_module_rates.py:558`) is not used on the farm because it drops amplitude and event
  identity, which the amplitude-level numbers and the V3 gate need. Transfer back only a per-file
  candidate npz of about 1 MB (every `ch_*` column for candidate rows, header and `mod_*` arrays,
  `ev_out`), made on the farm by a reduce step; raw npz stay on `/volatile` (regenerable).
- D7 Reported quantities. Per run type and per module: kept channels, flag counts f1-f5, exclusive
  rates with Wilson 68 % intervals (convention
  `.supervisor/memory/conventions/2026-11-18-percentages-carry-statistical-uncertainty.md`), PbWO4
  only (convention `2026-11-17-waveform-studies-look-at-pbwo4-only.md`). W335, W613, W307, W457
  and W398 appear as separate rows in every table (fact
  `.supervisor/memory/facts/2026-11-19-w335-watch-list-module-for-ifarm-scans.md`); nothing is
  masked.
- D8 Ta X17 run list. Built from the TSV: target `1 um Ta`, `run_config` in the production set
  {X17_v1, X17_v2, X17_v3, X17_v3_3p5, X17_v4, X17_v4_RawSum950}, `event_count` above 1e6, tagged
  `hv_normal` (run < 26214), `hv_raised` (26214-26262), `hv_lowered` (26263 on; non-production,
  excluded) per `notes/elog_pradlog_summary_20261117.md:176-183,226-228`. Calibration and test
  configs (`X17_ExternalsOnly`, `EmaxTest`, `v0_calib_test`, `gem_pedestal`) are excluded. The
  user confirms or replaces this list before any Ta rate is quoted (Q2); until then Ta scan output
  is produced but marked provisional.
- D9 Run 24937 stays excluded on every list (user, 2026-11-18); 24578 (random trigger) is never on
  a production list (`notes/elog_pradlog_summary_20261117.md:244`).
- D10 Division of labour. The user runs everything that needs the JLab credentials: ssh, `jcache`,
  `swif2`/`sbatch` submission, rsync back. Agents prepare and test scripts on the Mac, and work on
  ifarm only through the Claude-on-ifarm tunnel (`/Users/L00338853/work/setup_claude_ifarm.md:5-8,
  89-110`) once the user has opened it. No agent stores or types credentials.
- D11 First action on access is to capture the exact error of
  `ssh -R 28888:localhost:18888 jyzhou@ifarm2401.jlab.org` (jump host `scilogin.jlab.org` from
  `~/.ssh/config`, `setup_claude_ifarm.md:23`) and of a plain
  `ssh -J jyzhou@login.jlab.org jyzhou@ifarm2401.jlab.org` (the jump host the P14 README uses,
  `FARM/README.md:46`); the user runs both and pastes the output. Known candidates: the broken
  `~/.cshrc` line 15 and port 28888 held by another user (`setup_claude_ifarm.md:58-61,116-124`).
  Nothing else in this plan starts before this.
- D12 Benchmark on the farm (control v3, package IFD) runs only after IFA's job mechanism is proven,
  and only the `scan` step (`waveform_analysis/energy_resolution_benchmark.py:3141`); `report` and
  `moller_calib.py report` stay on the Mac because they need the Mac-side correction tables.

## Outline

Access and environment (`/Users/L00338853/work/setup_claude_ifarm.md`,
`notes/rcdb_and_fetch_20261117.md`):
- Login: `ssh -R 28888:localhost:18888 jyzhou@ifarm2401.jlab.org` with `ProxyJump scilogin.jlab.org`
  in `~/.ssh/config`; tcsh shell; home quota full, installs on `/w/hallb-scshelf2102/prad/jz`.
- Claude on ifarm: tinyproxy on the Mac (127.0.0.1:18888), reverse tunnel to 28888, `setenv
  HTTPS_PROXY http://127.0.0.1:28888`, `claude` from `/w/hallb-scshelf2102/prad/jz/claude-code`.
  Works only on the node the tunnel is attached to.
- Data: `/mss/clas12/rg-o/data/prad_0<run>/prad_0<run>.evio.<split>`, staged with `jcache get` to
  `/cache/clas12/rg-o/data/...` (`FARM/jcache.sh`, `FARM/make_filelist.sh`); about 2 GB per split.
  Scratch: `/volatile/<group>/jyzhou/` (P14 uses `/volatile/<group>/jyzhou/p14_scan`).
- Jobs: `FARM/submit_swif2.sh` (swif2, `-account hallb -partition production`, syntax untested) or
  `FARM/submit_sbatch.sh` + `FARM/farm_array.sbatch`. Jobs inherit no environment: `farm_env.sh`
  from `FARM/farm_env.sh.example` sets `PRAD2_ROOT`, `PRAD2_BINDINGS`, `PYTHON`.
- Build: `prad2py` must be rebuilt on ifarm from `python/bind_dec.cpp` (the Mac `.so` are Darwin
  only; `bind_dec.cpp` is committed, 9e3d8dc, `FARM/README.md:53-54`; rsync it);
  `FARM/check_build.sh` must print OK and `FARM/check_golden.py` "OK: identical".
- Transfer back: rsync via the jump host, summaries only (D6; P14: `merged/` only).

Files to add or change:
- `DB/runlists/good_runs_<rt>_<date>.txt` (D2); `DB/runlists/README.md` (format, 10 lines).
- `PA/runlist.py` (new, about 60 lines): `read_runlist(path) -> RunList(run_type, runs: dict[run,
  tag], name, sha256)`; `splits_for(run, n_splits, stride) -> list[int]` (D4 rule).
- `PA/pileup_rates.py`: `--runlist` option in `scan` (CLI at `:2236-2245`, run lookup at
  `:1181-1186`); header fields `runlist_name`, `runlist_sha256`, `split_stride` (`:1405-1408`);
  `report` refuses mixed `runlist_name` (`:1475`). Gotcha: trigger gate differs by run type
  (`:117-118`), so the list's `run_type` must be exact.
- `PA/farm/` (new): `make_scan_list.sh` (runlist + stride -> `/cache` file list, reusing
  `FARM/make_filelist.sh` and `FARM/jcache.sh`), `scan_job.sh` (one split: source `farm_env.sh`,
  `PILEUP_EXOTIC=1`, `pileup_rates.py scan`, then reduce to `*.cand.npz`), `submit.sh` (wrapper over
  `FARM/submit_swif2.sh` with the D5 resources), `missing.sh`. Pattern: `FARM/farm_job.sh`,
  `FARM/submit_swif2.sh`, `FARM/farm_missing.sh`.
- `EX/exotic_full_rates.py` (new, about 150 lines): reads `*.cand.npz` headers and candidate rows
  from `output/pileup_rates/exotic_farm/<rt>/`, writes `exotic_full_rates_<date>.tsv` (per run
  type, per module, per run; D7 columns) and `exotic_full_rates_<date>.pdf`. Pattern:
  `EX/exotic_p4_module_rates.py` (flag categories `:57-68,167-186`, Wilson intervals).
- `EX/exotic_full_syst.py` (new, about 100 lines): the IFS tables from the same input. Pattern:
  `EX/exotic_p12_rates_vs_energy.py` (slice tables).
- `EX/make_ta_runlist.py` (new, about 50 lines): TSV -> `good_runs_2p24GeV_Ta_X17_<date>.txt`
  per D8, prints the counts per `run_config` and HV tag.
- Write-up: new section "Full-data rates" in `waveform_analysis/writeup/waveform_analysis_prad2_x17.tex`
  (chapter `sec:exotic`), opening with the "Purpose, inputs, outputs" paragraph, then Procedure and
  Results (`.supervisor/memory/conventions/2026-11-18-writeup-sections-open-with-purpose.md`).

Data shapes: candidate rows = the scan npz `ch_*` rows that pass the P4 loose candidate set
(`EX/exotic_p4_module_rates.py:68,101`: db > 5 and tail < -3, or w50 > 2, or nm > 0 with k >= 2, or nclip >= 1)
or carry any `ex_f*` flag; the loose set is what lets IFS-6 lower the thresholds without a
re-scan. Rates TSV columns: `run_type, runlist, hv_tag, run, module, n_kept, f1..f5, any,
rate_<flag>, lo_<flag>, hi_<flag>`.

## Slices

1. Access and bring-up (IF0). Delivers: a working login, `prad2py` built on ifarm, one
   `pileup_rates.py scan` of `prad_024590.evio.00100` on ifarm with `PILEUP_EXOTIC=1`. Units: user
   (ssh error capture, cshrc fix, build), agent (fresh local scan of the same split, comparison).
   Tests: `golden: FARM/check_golden.py on 23701/00000 -> "OK: identical"`;
   `one_file_scan: ifarm npz vs a fresh Mac scan of prad_024590.evio.00100 -> identical n_pass,
   identical ch_k and ch_ex_f1..f4 arrays`. Checkpoint: both tests pass; the ssh error text is in
   the Log.
2. Run-list plumbing (IFA, Mac only). Delivers: `PA/runlist.py`, `--runlist` in `pileup_rates.py`,
   the Ta list from `EX/make_ta_runlist.py`, `DB/runlists/README.md`. Tests:
   `read_runlist: 3-line list with header -> RunList with 2 runs, sha256 set`;
   `refuse_off_list: scan of 24937 with a list lacking it -> exit with "[skip] not on runlist"`;
   `header_provenance: scan of one local split with --runlist -> npz has runlist_name, sha256,
   split_stride`; `splits_for: n_splits=1300, stride=500 -> [100, 500, 1000]`;
   `ta_list: TSV -> N production runs, no X17_ExternalsOnly, 26263+ excluded, hv tags set`.
   Checkpoint: `python3 -m pytest PA/test_runlist.py` passes and the local 13-run scan output is
   unchanged without `--runlist`.
3. Farm driver and Ta pass (IFA). Delivers: `PA/farm/*`, the Ta stride-500 scan on the farm,
   candidate npz back on the Mac. Tests: `dry_run: make_scan_list.sh on the Ta list -> file count =
   sum of splits_for per run`; `idempotent: rerun scan_job.sh on a finished split -> no work`;
   `missing: delete one output, missing.sh -> exactly one job listed`. Checkpoint: `missing.sh`
   lists zero jobs; candidate npz count equals the file list.
4. H2 passes (IFA; needs the three lists, D1). Delivers: stride-100 scans of the three H2 types.
   Tests: `list_version: every candidate npz of a run type has the same runlist_sha256`.
   Checkpoint: as slice 3 per run type.
5. Rates and watch-list report (IFA). Delivers: `EX/exotic_full_rates.py`, the TSV and PDF.
   Tests: `wilson_rows: every rate row has lo <= rate <= hi`;
   `watchlist_rows: W335, W613, W307, W457, W398 present per run type`;
   `consistency: on the splits common to the farm list and the local files, per-module flag counts
   from farm output == counts from output/pileup_rates/exotic_full/ p4 pickles`. Checkpoint: PDF
   builds; TSV header names the list per run type.
6. Systematics (IFS, below) and write-up section. Delivers: `EX/exotic_full_syst.py`,
   `EX/exotic_full_syst_<date>.{tsv,pdf}`, the write-up section. Tests:
   `syst_verdicts: exotic_full_syst_<date>.tsv -> one row per IFS id (1-8, 10-13), each with output
   path and verdict`;
   `tex_compiles: pdflatex of the write-up -> exit 0`. Checkpoint: every IFS checkbox has its
   output file and verdict line.
7. Packages IFB, IFC, IFD run as their own slices once IF0 is done; their tests and checkpoints are
   the "done when" lines of the package blocks (IFB: golden check and `merged/` present; IFC: both
   runs decode and the TSV has no empty `run_type` for production rows; IFD: `report` runs per run
   type).

## Verification

`EX/exotic_full_rates.py` run on the complete farm output produces one TSV per run type whose
header names the good-run list and stride, with W335 and the four other watch-list modules as
rows, every rate carrying an interval, 24937 absent, and the slice-5 consistency test passing;
the f5 fraction of full-energy pulses per run type is quoted with its interval (IFS-13); all IFS
checks have a verdict; the write-up section compiles.

## Risks

- `swif2` option syntax and the account/partition are untested (`FARM/submit_swif2.sh:8-10`); the
  first submission is a 3-job trial.
- Ta jobs took up to 13 816 s locally (`exotic_full` wall times); a 6 h slot may still kill the
  longest; `missing.sh` resubmits them with 12 h.
- `/cache` staging of about 1.7 k H2 plus 660 Ta splits is about 5 TB; pin only one run type at a
  time.
- Energy labels in the TSV are 3485.4 and 3488.4 MeV for 3.49 GeV H2; a list keyed on one label
  would miss half the runs. Lists are by run number, not energy.
- Runs added by the user's lists are outside `RUN_TYPE_OF`; without `--runlist` they are skipped
  silently today (`PA/pileup_rates.py:1181-1186`).
- The e-log gives dates, not run boundaries, for the 05-04, 07-03, 08-10 and 08-14 changes; the
  period splits use the inferred ranges in the IFS table and must be confirmed from RCDB
  `start_time` (IFC provides them).
- The Claude-on-ifarm tunnel binds to one node; a job that needs the agent on another node has no
  proxy.

## Scope Notes

In scope: the six packages below, the systematics list, the plumbing in the Outline. Out of scope:
any change to flag definitions, thresholds or the V3 gate (user decision 2026-11-18,
`.supervisor/memory/decisions/2026-11-18-exotic-waveforms-study-2026-11-17-18.md`); masking W335
or any module (user 2026-11-19, facts file above); lead glass; scanning all splits (D4); scanning
any H2 run that is not on a good-run list (D1); the amplitude-vs-integral linearity study
(separate plan); Ta block-H recalibration (roadmap item, separate).

## Assumptions

- Production splits hold about 10^5 events each (checked in slice 1 from `ls /mss` split counts of
  one run per type against the TSV `event_count`).
- The farm CPU is within a factor 2 of the Mac (checked by the slice-1 one-file wall time).
- The user's good-run lists are plain run-number lists per energy (Q1 asks).
- RCDB `start_time` resolves the period boundaries (checked in IFC).

## Work Packages

### IF0: Access and farm bring-up
- Goal: a working ifarm login, the Claude tunnel, `prad2py` built on ifarm, and one verified
  single-split scan; done when slice 1's checkpoint passes.
- Owns: `/Users/L00338853/work/setup_claude_ifarm.md` (notes only), `FARM/farm_env.sh`,
  `FARM/check_build.sh` results.
- Deps: none
- Stages: execute
- Status: blocked: execute: user captures the ssh errors (D11)
- Artifacts: ->

### IFA: Full-data exotic and pile-up rate scan
- Goal: stride scans over the good runs of all four run types with `PILEUP_EXOTIC=1`, per-module
  rates with intervals, watch-list rows, f5 at full statistics; done when slice 5's checkpoint
  passes for all four run types.
- Owns: `PA/runlist.py`, `PA/pileup_rates.py` (runlist option and header), `PA/farm/`,
  `EX/make_ta_runlist.py`, `EX/exotic_full_rates.py`, `DB/runlists/`,
  `output/pileup_rates/exotic_farm/`.
- Deps: IF0; the three H2 good-run lists (user) for slice 4; Q2 for the Ta rates.
- Stages: execute, write
- Status: execute (slices 2 and 3 can start; slice 4 waits for the H2 good-run lists)
- Artifacts: `EX/exotic_full_rates_<date>.{tsv,pdf}`; write-up section.

### IFB: P14 snake-scan farm pass
- Goal: run `FARM/README.md` steps 0-6 on ifarm; done when `merged/` is back on the Mac and
  `transfer.py` runs per `notes/plan_p14_snake_scan_20261114.md` P14.7.
- Owns: `waveform_analysis/snake_scan/farm/`, `/volatile/<group>/jyzhou/p14_scan`.
- Deps: IF0
- Stages: execute
- Status: execute (user submits; about 500 jobs, 160 CPU-h, 1.1 TB on /cache)
- Artifacts: `waveform_analysis/snake_scan/out/merged/`; plan `notes/plan_p14_snake_scan_20261114.md`.

### IFC: Fetch 26263, 26266 and RCDB run_type per run
- Goal: 10 splits each of 26263 (beam-off, lowered HV) and 26266 (cosmics) in
  `/Users/L00338853/work/PRad/data/evio/`, and a `run_type` plus `start_time` column for every run
  in `notes/rcdb_runs_prad2_<date>.tsv` (recipe `notes/rcdb_and_fetch_20261117.md:41-51,127-157`);
  done when both runs decode locally and the TSV has no empty `run_type` for production runs.
- Owns: `notes/rcdb_runs_prad2_<date>.tsv`, the two run directories.
- Deps: IF0
- Stages: execute
- Status: execute (user runs jcache and the rsync; agent runs the RCDB query if the MySQL route
  works from the Mac, else prepares the scrape)
- Artifacts: the TSV; a 5-line note in `notes/rcdb_and_fetch_20261117.md`.

### IFD: Full-data control v3 inputs
- Goal: `energy_resolution_benchmark.py scan` npz for every good run (stride 100) of the three H2
  types and the Ta HV windows, so `report` can give run-by-run sigma/E and the Ta HV-window
  resolutions; done when `report` runs on each run type's farm npz directory on the Mac.
- Owns: `waveform_analysis/energy_resolution/farm/` (job scripts), `output/energy_resolution_farm/`.
- Deps: IFA (job mechanism and lists), IF0
- Stages: plan, execute
- Status: plan (after IFA slice 3; Q4 confirms timing and scope)
- Artifacts: plan-ifarm-bench-<id>.md at `.supervisor/working/plans/`; `energy_resolution/<rt>/`.

### IFS: Systematic checks on the full-data rates
- Goal: the checklist below, each with an output and a verdict; done when every box has both.
- Owns: `EX/exotic_full_syst.py`, `EX/exotic_full_syst_<date>.{tsv,pdf}`.
- Deps: IFA
- Stages: execute, write
- Status: execute (after IFA slice 5)
- Artifacts: `EX/exotic_full_syst_<date>.{tsv,pdf}`; write-up subsection.

Systematic checks (each: question; output; acceptance where one exists). Period boundaries from
`notes/elog_pradlog_summary_20261117.md` (dates; run ranges inferred, confirmed by IFC):

| Period | Dates | Runs (inferred) | Change |
|---|---|---|---|
| H2 3.49 GeV early / late | 04-27 to 05-22 / 05-19 to 06-01 | 24043-24773 / 24792-24962 | 05-04 FADC window change inside "early"; 180-200 nA then 400-700 nA, `prad_v2` from 05-21 |
| H2 0.73 GeV | 05-11 to 05-18 | 24539-24662 | raw-sum threshold 250 MeV from 24603 |
| H2 2.24 GeV | 06-15 to 06-23 | 25205-25383 | 320 nA, 600 nA on 06-23; pedestal shift 06-18 |
| Ta early / mid | 07-05 to 07-14 / 07-14 to 08-08 | 25608-25830 / 25830-26171 | latency change 07-03 precedes; gain files x17_v3, X17_v4 from 26034, RawSum950 from 08-02 |
| Ta HV raised | 08-10 to 08-14 | 26214-26262 | inner two layers HV raised |
| Ta HV lowered | 08-14 on | 26263 on | non-production |

- [ ] IFS-1 Run-by-run stability: do the per-type flag rates vary with run beyond statistics?
  Output: rate vs run number and vs beam current (TSV `beam_current_na`) per flag, with intervals.
  Acceptance: chi2/ndf of a constant fit below 2 per flag and type; outliers listed by run.
- [ ] IFS-2 Half-period split: first vs second half of each run period (table above). Output: two
  rates per flag with intervals. Acceptance: difference within the combined 68 % interval times 2.
- [ ] IFS-3 Ta HV windows: rates before 08-10, raised (26214-26262) and after 08-14 (not
  production; reported only if a good-run list includes any). Output: three rows per flag and
  module class. Acceptance: none; the result feeds the Ta HV write-up.
- [ ] IFS-4 FADC window (05-04) and latency (07-03) splits: are the pre-change runs on any list? If
  yes, rates before/after. Output: a row per side. Acceptance: if no listed run precedes the
  change, the check closes as "not applicable" with the list name.
- [ ] IFS-5 Noise-reference sensitivity: per-file sigma_ref (today, `PA/pileup_rates.py:776-792`)
  vs per-run sigma_ref (median over the run's files). Output: f1 rate under each on one run per
  type (re-scan of the stride files with a `--sigma-ref-file` override). Acceptance: f1 rate
  change below its interval width.
- [ ] IFS-6 Threshold sensitivity: Delta b, tail and w50 thresholds at -20 %, 0, +20 % (uniform
  set `EX/exotic_p4_module_rates.py:63`), computed from the stored `ex_db`, `ex_tail`, `w50`
  columns of the candidate rows (loose set, Outline) without a re-scan. Output: 3x3 rate table
  per flag and type. Acceptance: none; the spread is quoted as the threshold systematic.
- [ ] IFS-7 Template choice: per-run-type template (today) vs the pooled H2 template on one run
  per type (re-scan). Output: flag rates per template. Acceptance: f2/f3 change below their
  interval widths; otherwise flagged as a model dependence.
- [ ] IFS-8 Pedestal window length: `PED_NSAMPLES` 30 (today) vs 20 and 40 on one run per type
  (re-scan). Output: f1 rate and sigma_ref per setting. Acceptance: as IFS-5.
- [ ] IFS-10 Module-class and ring splits: inner ring, watch-list modules, rest. Output: rates
  per class with intervals; this is where a lower stride is justified if a class has fewer than
  100 flags per type.
- [ ] IFS-11 Consistency with the local samples: the slice-5 consistency test, plus the 2-file
  sample (`output/pileup_rates/exotic_sample/`) on its common splits. Acceptance: identical counts
  on identical files.
- [ ] IFS-12 V3 gate on the full sample: fake-cluster rate per 1000 events vs run on 2.24 and
  3.49 GeV H2, via the P7 cluster join (`EX/exotic_p7_cluster_level.py`) on the candidate npz.
  Output: rate vs run with intervals; cost of the gate per type. Acceptance: cost within the sample
  numbers 0.0044/0.0067 % by a factor 2.
- [ ] IFS-13 Saturation f5 at full statistics: f5 fraction of full-energy pulses per type, against
  the sample bound "up to 0.1 %". Acceptance: interval width below 0.02 % absolute, else report
  "statistics still insufficient".

(IFS-9, "good runs vs all runs", was removed: it would scan runs off the good-run lists, which the
user's rule forbids.)

## Open Questions

- Q1 Good-run lists: format and source? Recommended: one plain text file per energy with run
  numbers (one per line), sent as files; the agent converts them to D2 and records the source.
- Q2 Does Ta X17 also get a user good-run list, or is the D8 list (production configs, HV-tagged,
  26263 on excluded) the Ta list? Recommended: accept D8 after the user reviews its run-config
  counts, and mark the HV-raised window as a separate row everywhere.
- Q3 Which ifarm queue and account? Recommended: `-account hallb -partition production` (the P14
  default), confirmed with `swif2 add-job -help` on the first login.
- Q4 Control v3 benchmark scan on the farm (IFD): confirm it runs after IFA slice 3 with the H2
  lists and the Ta HV windows as scope? Recommended: yes, because run-by-run sigma/E and the Ta HV
  windows are not reachable from the local runs.
- Q5 Stride (D4): 100 for H2 and 500 for Ta, about 2500 CPU-h in total? Recommended: yes; lower it
  only where IFS-10 asks.

## Log

## Todo

- [ ] IF0: slice 1 (ssh errors captured; `prad2py` built; golden OK;
      one-split scan matches a fresh local scan)
- [ ] IFA: slice 2 (`PA/runlist.py` + tests; `--runlist` and header fields; Ta list; README)
- [ ] IFA: slice 3 (`PA/farm/`; 3-job trial, Q3 confirmed; Ta stride-500 pass; `missing.sh` empty)
- [ ] IFA: slice 4 (receive and convert the three H2 lists; H2 stride-100 passes)
- [ ] IFA: slice 5 (`EX/exotic_full_rates.py`; TSV/PDF; consistency test)
- [ ] IFB: P14 farm pass per `FARM/README.md`; `merged/` back; `transfer.py`
- [ ] IFC: jcache + rsync 26263 and 26266 (10 splits each); RCDB `run_type` and `start_time`
      columns; period boundaries confirmed
- [ ] IFD: child plan; bench jobs; `report` per run type on the Mac
- [ ] IFS: slice 6 (IFS-1 to IFS-8, IFS-10 to IFS-13; `exotic_full_syst_<date>.{tsv,pdf}`;
      write-up subsection)
