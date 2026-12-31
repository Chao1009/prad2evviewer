# Plan: ifarm full-data scan of the e-p good runs (farm_scan) — 2026-12-19

Date: 2026-12-19. Status: draft for user approval; no script is written before approval. Paths are relative to
`/Users/L00338853/work/PRad/prad2evviewer/analysis/pyscripts` unless absolute. WA = `waveform_analysis`; PA =
`WA/pileup_analysis`; EX = `PA/exotic_events`; PR = `PA/pileup_rates.py`; BM = `WA/energy_resolution_benchmark.py`; CT =
`WA/cluster_time`; TS = `WA/timing_states`; FARM14 = `WA/snake_scan/farm` (P14 scripts, never run on ifarm); FS =
`WA/farm_scan` (new, all scripts of this plan); ROOT = `/Users/L00338853/work/PRad/prad2evviewer`; DB = `ROOT/database`;
DATA = `/Users/L00338853/work/PRad/data` (read-only). This plan supersedes the scan parts of
`notes/plan_ifarm_scans_20261119.md` (IF0, IFA, IFD, IFS); IFB (snake-scan farm pass) and IFC (fetch 26263/26266, RCDB
run_type) stay there. Its systematics list (IFS-1..13 minus 9) and the W335 watch-list item are carried over below.

## Goal

Purpose: scan every run on the user's e-p good-run lists (0.73, 2.24, 3.49 GeV H2) on the JLab ifarm and bring back
compact per-run tables from which the Mac produces: (a) e-p energy resolution per module and the Table 21 number per run
(`tab:calibres`: control v3, control gate, pool, out of sample, σ_E/E in %); (b) time resolution per module and per run
(CT definition: seed time minus RF, folded, σ_core of the truncated Gaussian); (c) exotic-pulse rate per run and per
module (f1–f5 exclusive, f4>f5>f1>f2>f3); (d) pile-up rate per module per run in the P12 energy slices; (e) cheap
by-products (occupancy, pedestal and noise per module per run, saturation, k-distribution, dead/hot channels).

Inputs: the good-run lists (D2), `/mss/clas12/rg-o/data/prad_0<run>/prad_0<run>.evio.<NNNNN>` (about 2.1 GB and 150–200
k events per split), the local chain code (D5). Outputs: `FS/out/<tag>/<rt>/run_<run>/*.{tsv,npz}` on the Mac (D7),
merged tables and PDFs from `FS/local/`. Non-goals: Ta runs (user brief, e-p only); changes to flag definitions,
thresholds, the V3 gate, PR or BM defaults; lead glass; plots on the farm; evio transfer; git operations; deletions.
Expected change size: about 1100 lines of new code under `FS/` (job 450, submit 250, local 400) plus `FS/README.md` (60
lines); no edit to any existing script. Farm outputs 1–3 GB in total; local caches under `FS/local/cache/`.

## Approach

One farm job per good run over a fixed set of N_s splits (D1, D3): the job stages its splits from tape through swif2
`-input` (D4), runs the two local scans on each split (PR `scan` with `PILEUP_EXOTIC=1`; BM `scan`), runs the control-v3
`report` inside the job (per-run gain solve, position map, shape factor and even/odd cross-fit as locally; D13), runs
the RF dump and the CT residuals, and writes only reductions: per-module histograms, counters and per-split fit rows
(D6). Hit-level npz stay on `/volatile`. The Mac merges the per-run tables (sums over runs for per-module quantities,
rows for per-run quantities), fits where needed (per-module Crystal Ball, σ_core cross-check), plots.

Why per run: the energy chain is non-additive across splits (BM:1679 `solve_gains` over whole-run member lists; BM:1891
`fit_pc`, BM:1978 `fit_extra`; parity halves by split ordinal), so a per-split job would need a second farm stage; a
per-run job stages each split once for both scans. Why swif2 `-input`: swif2 fetches from tape itself, throttles,
retries and reports per job; `jcache` + Slurm array is the fallback (D4).

Rejected: every split in the first pass (about 40 k CPU-h, 200 TB of tape); a pure-Python evio reader (none exists);
event lists as output.

## Decisions

- D1 Job granularity: one swif2 job per (run type, run) over N_s splits (D3); PR scan per split, BM scan and report once
  per job. Products go to `<OUT>/<rt>/run_<run>/` as `.part`, renamed on success; a rerun skips finished PR splits and BM scan.
- D2 Run lists are converted once, verbatim, to `FS/runlists/good_runs_<rt>_<YYYYMMDD>.txt` (`#` header: `source:` file,
  `date:`, `rt:`, `sha256:`; one run per line, optional tag). Sources: `DATA/2.2GeV_Long_good_run_list.xls` (56 runs
  25205–25367); `DATA/Good_run_lists_728MeV_combined.xls` (Type A base 23 H2 runs, strict 18, Type B empty-cell 6/5); no
  3.49 GeV list exists (Q1). Every output carries `runlist_name` and `runlist_sha256`; mixed versions in one merge are an
  error; 24937 is never on a list (user, 2026-11-18).
- D3 Splits per run: N_s = 10, evenly spaced (`i * n_splits // N_s`), from `ls /mss/.../prad_0<run>/` at generation time
  (the RCDB TSV has no split count). This matches the local Table 21 statistics per run (16/42/16 splits over 2/5/3
  runs), gives about 1.5 M events per run, and costs about 800 CPU-h and 4 TB of tape (table under Work Packages).
- D4 Submission: swif2 workflows, one per run type (`farm_scan_<rt>_<tag>`), each job with N_s `-input` lines naming the
  `/mss` paths (`mss:` locator), `-ram 2500MB`, `-disk 30GB`, `-time 10h` (3.49 GeV: 12 h), account and partition from
  Q4. Every swif2 option is confirmed against `swif2 add-job -help` in F0 (the P14 syntax,
  `FARM14/submit_swif2.sh:24-33`, was never run). Fallback (`jcache_fallback.sh`, `farm_array.sbatch`): `jcache get` in
  batches of 100 with `--check` polling (`FARM14/jcache.sh:13-31`), then a Slurm array reading `/cache` paths; same job
  script, same outputs.
- D5 Code reuse (binding): the job entry `FS/job/reduce_run.py` imports and calls, unchanged: `pileup_rates.scan(out,
  [evio])` (PR:1170; `PILEUP_EXOTIC=1` set before import, PR:137) once per split; `energy_resolution_benchmark.scan(out,
  evios)` (BM:886) once per run on the N_s splits; `energy_resolution_benchmark.report(scan_dir, gates, out_root)`
  (BM:2808) at the control gates (BM:228, 20/16/16 ns) with `BM.THR_DUMP = True` (BM:132, :2550), whose
  `thr_clusters.npz` (run, split, seed, e, e_oos, used, ref per pool cluster) feeds both reducers;
  `exotic_p4_module_rates.flags_of` (EX:166), `exclusive_category` (EX:158, `CAT_ORDER=(4,5,1,2,3)`);
  `exotic_p7_cluster_level.row_categories` (EX:87) and `exotic_p10_yield_impact.veto_masks` (EX:122, V3 = clipped seed
  with `f_seed > 0.95`) for the V3-gate counts; `rf_time_dump.py` (pyscripts root; TDC pass per split),
  `ts_common.period`, `ts_common.phi` (TS:96, :611), `ct_common.select_ep`, `ct_common.residuals`,
  `ct_common.gauss_core` (CT:153, :242, :296). Nothing is reimplemented; no threshold, gate or cut is set in `FS/`. The
  farm checkout is the same git commit as the Mac (hash in every header).
- D6 Per-job output (all additive except the per-run rows): `energy_mod.npz` — per PbWO4 module (1152) the corrected
  cluster-energy histogram of pool seeds in the `module_set` prefit range (BM:1537; bin 20·√kE MeV) and the pooled
  spectrum in ref ± 800·kE MeV; `energy_run.tsv` — the report's per-split rows (res_cb, res_cb_oos, s_pi, tails, leak,
  eff, yield) and the run's mean ± SE, plus per-module `mu_M, sigma_M, N` from `module_cb` (BM:1519); `time_mod.npz` —
  per module the histogram of the RF residual r in ±2 ns at 10 ps bins, for all clusters and for the e-p selection, plus
  Σsin, Σcos, N; `time_run.tsv` — σ_core, robust σ, FWHM/2.355, tail fraction per run (all and e-p), P_meas per split;
  `pileup_mod.npz` — per module: n_kept, k = 0..6 counts, and per P12 energy slice (EX/exotic_p12:43 edges 10, 50, 100,
  300, 500, 1000, 1500, 2500, 3500, 4000, ∞ MeV) counts of kept, k ≥ 2, cut pile-up (PR docstring `CUT_*`), f1..f5
  exclusive, n_clip, n_trunc; `mod_b_ref`, `mod_sig_ref`, n_bad, n_digit; `events.tsv` — n_seen, n_trig, n_lms, n_pass,
  V3-vetoed clusters, n_kept histogram, wall seconds per step; `candidates.npz` — the P4 loose candidate rows
  (EX:68,101), all `ch_*` columns, about 1 MB per split. Every file carries a JSON header (run, rt, splits, runlist, git hash).
- D7 Outputs live in `/volatile/<group>/jyzhou/farm_scan/<tag>/` (`work/` hit-level npz, `out/` reductions); only `out/`
  is rsynced through the jump host to `FS/out/<tag>/` (never evio); `FS/out/`, `FS/local/cache/` are git-ignored.
- D8 Every rate carries a Wilson 68 % interval (`exotic_p4_module_rates.wilson`, EX:246; convention 2026-11-18); rows
  with fewer than 100 kept channels are marked `small_n` (EX/p12 `SMALL_N`).
- D9 W335, W613, W307, W457, W398 are separate rows in every merged table; nothing is masked
  (`ROOT/.supervisor/memory/facts/2026-11-19-w335-watch-list-module-for-ifarm-scans.md`).
- D10 The user runs everything needing JLab credentials (ssh, build, `swif2`, rsync); agents work on ifarm only through
  the Claude tunnel once open; no credential is stored or typed.
- D11 Environment: a venv on `/w/hallb-scshelf2102/prad/jz/farm_scan_env` (home quota is full), conda 3.13 env (py313) seeded venv, with numpy, scipy, matplotlib (PR imports it at
  module top); `prad2py` built with `-DBUILD_PYTHON=ON -DBUILD_ANALYSIS=OFF` (no ROOT). Jobs source `FS/job/farm_env.sh`
  (pattern `FARM14/farm_env.sh.example`, `farm_job.sh:11-27`: no inherited environment, threads = 1, `MPLBACKEND=Agg`,
  `PRAD2_DATABASE_DIR`). Mac reference: Python 3.13.13, numpy 2.4.6, scipy 1.18.0.
- D12 Gate: before any full workflow, the smoke job on 24590 (10 splits, local copies 00010–00100) must reproduce the
  Mac run of `reduce_run.py` on the same splits: identical counters and histograms, `res_cb` within 1e-6.
- D13 Table 21 and the ring regions: the pool rows of a one-run `report` equal the multi-run chain by construction
  (BM:237-238), so the in-job per-run res_cb_oos is the Table 21 quantity; the H/M ring calibration (BM:237, :2851-2854)
  needs ≥ 2 runs and is skipped in-job. Stage 2: one swif2 job per rt (`farm_report_<rt>_<tag>`) after stage 1 runs
  `BM.report` over the BM scan npz of all listed runs kept under `work/`, in chunks of about 5 runs, writing to
  `out/<rt>/report_<chunk>/` (chunk column; `merge.py` keeps chunk rows, sums histograms): per-module histograms and
  `mu_M, sigma_M, N` for every PbWO4 module plus the per-split rows (`energy_run.tsv`); in-job values are the cross-check.

## Outline

- `FS/runlists/`: `good_runs_<rt>_<date>.txt` (D2); `make_runlists.py` (reads the xls with openpyxl after a one-off
  `soffice --convert-to xlsx` into `FS/runlists/src/`, or a plain text list; writes the three files and prints counts).
- `FS/job/reduce_run.py`: `main(argv)`; `stage_inputs(run, splits, src_dir) -> list[Path]`; `scan_split(evio, workdir)
  -> pr_npz`; `scan_run_bm(evios, workdir) -> bm_npz`; `energy_reduce(report_dir, bm_npz) -> (mod_hist, run_rows)`;
  `time_reduce(bm_npz, rf_npz, report_dir) -> (mod_hist, run_rows)`; `pileup_reduce(pr_npzs, gains) -> (mod_counts,
  events, candidates)`; `write_outputs(outdir, ...)` with `.part` rename. BM `scan` takes all evios of a run in one call
  (names `prad_0<run>.evio.<split>`): the job calls it once with the N_s staged files. Per-cluster corrected energies
  and seed modules come from the report's `thr_clusters.npz` (D5), the file `ct_common.select_ep` reads (CT:88, :194).
  Gotchas: `scan` skips runs absent from `RUN_TYPE_OF` (PR:108-115, :1182), so the job sets `PR.RUN_TYPE_OF[run] = rt`
  and `BM.RUN_TYPE_OF[run] = rt` (BM:65, :895-897) at runtime (no file edit); the trigger gate differs by run type
  (PR:117-118); the noise reference is per file (PR `read_reference`), so per-split products match the local per-run
  scan; BM:240 excludes 24937 too.
- `FS/job/farm_job.sh`: `bash`, sources `farm_env.sh`, resolves inputs (swif2 cwd, or `/cache` path in fallback), calls
  `reduce_run.py`, exits non-zero on any missing output (swif2 then marks the job failed). Pattern `FARM14/farm_job.sh`.
- `FS/submit/make_workflow.py`: runlist + `ls /mss` → `jobs_<rt>_<tag>.tsv` (run, splits, mss paths) and
  `swif2_<rt>_<tag>.sh` (create, add-job per run, run); options `--dry-run` (prints commands, stages nothing),
  `--splits-per-run`, `--account`, `--partition`, `--tag`. `status.sh` (`swif2 status`, failed list, `retry-jobs`),
  `missing.sh` (runs without `events.tsv`), `jcache_fallback.sh` + `farm_array.sbatch` (pattern
  `FARM14/submit_sbatch.sh:22`, `farm_array.sbatch:6-8`), `fetch_outputs.sh` (rsync, D7).
- `FS/local/`: `merge.py` (sum `*_mod.npz` over runs per rt, concatenate `*_run.tsv`, check list hash and git hash);
  `fit_energy.py` (per-module Crystal Ball on merged histograms via BM `cb_single`/`module_cb`; Table 21 row per run
  from `energy_run.tsv`); `fit_time.py` (binned `gauss_core` per module; per-run cross-check against the in-job value);
  `rates.py` (exotic and pile-up rates with Wilson intervals per run, module, slice; watch-list rows); `systematics.py`;
  `plots.py` (per rt: resolutions vs run, module maps via `WA/hycal_module_map.py`, rates vs run and current);
  `fs_common.py` (headers, module list, Wilson wrapper, naming `<name>_<date>.{tsv,pdf}`).
- `FS/README.md`: user steps (build, venv, dry run, submit, status, fetch, merge) and the output schema.

## Slices

1. Run lists and dry run (Mac only). Delivers `FS/runlists/*`, `make_runlists.py`, `make_workflow.py --dry-run` on a
   fake `/mss` listing. Tests: `runlist_counts: 2.2 GeV xls -> 56 runs`; `runlist_073: base A -> 23 runs, strict 18,
   type B tagged empty_cell`; `splits_for: n_splits=700, N_s=10 -> 10 indices, first 0, spacing 70`; `dry_run: 3 fake
   runs -> 3 add-job lines with 10 -input each`. Checkpoint: `pytest FS/test_farm_scan.py -k runlist`.
2. Job code on the Mac (F1). Delivers `reduce_run.py`, `farm_job.sh`, `farm_env.sh`. Tests: `pileup_reduce: run 24590
   splits 00010,00020 -> per-module f1..f5 counts equal to flags_of + exclusive_category applied to the npz; k-counts
   sum to n_kept`; `energy_reduce: 24590 10 local splits -> res_cb_oos mean within 1e-6 of a direct BM report run on the
   same npz; per-module histogram sums equal n_pool`; `time_reduce: same -> σ_core per run within 0.1 ps of
   ct_seed_resolution.py`; `idempotent: rerun -> no split rescanned, same outputs`. Checkpoint: `FS/job/farm_job.sh
   24590 <10 local paths> <outdir>` finishes and `events.tsv` has wall seconds per step.
3. Farm bring-up and smoke job (F0; user on ifarm). Delivers venv, `prad2py` build, `FARM14/check_build.sh` OK and
   `check_golden.py` "OK: identical" on 23701/00000, swif2 syntax confirmed, one swif2 job on 24590. Tests: `golden:
   identical`; `smoke: farm run_24590 output vs the slice-2 Mac output -> identical counters, histograms, candidate
   rows; res_cb within 1e-6`. Checkpoint: `FS/local/compare_farm_local.py` prints PASS.
4. Full workflows (F2). Delivers three stage-1 workflows (2.24 and 0.73 first; 3.49 after Q1), the stage-2 jobs (D13),
   `status.sh`, `missing.sh`, fetched `FS/out/<tag>/`. Tests: `complete: missing.sh -> 0 runs`; `provenance: one list hash
   and one git hash per rt`; `stage2: per run, stage-2 pool res_cb_oos within 1e-6 of in-job`. Checkpoint: `merge.py` runs per rt.
5. Local merge, fits, rates, plots (F3). Delivers `FS/local/*`, `farm_scan_<rt>_<date>.{tsv,pdf}`. Tests: `wilson_rows:
   lo <= rate <= hi`; `watchlist_rows: 5 modules per rt`; `table21: res_cb_oos ± SE per run; 24590/24603 within 2 SE of
   3.160 ± 0.018`; `time_consistency: binned σ_core per run within 2 ps of the in-job value`. Checkpoint: PDFs build.
6. Validation and systematics (F4, F5). Tests: `farm_vs_local: local runs on the lists -> identical counters on common
   splits`; `syst_verdicts: one row per IFS id with output path and verdict`. Checkpoint: `farm_scan_syst_<date>.tsv`
   full.

## Verification

Per run type: `missing.sh` lists no run; `merge.py` accepts the outputs (one list hash, one git hash); `fit_energy.py`
gives a Table 21-style row per run and a per-module σ_M/μ_M map; `fit_time.py` gives σ_core per run and module;
`rates.py` gives rates per run, module and slice with intervals and watch-list rows; F4 passes; every IFS row has a verdict.

## Risks

- swif2 `-input mss:` syntax, account, partition and cache quota are unverified (F0 confirms; fallback D4). ifarm ssh
  login was broken on 2026-11-19, error never captured; the user captures it first
  (`/Users/L00338853/work/setup_claude_ifarm.md:58-61,116-124`).
- `prad2py` build needs cmake ≥ 3.14, C++17, python-devel, zlib and GitHub access for the pybind11 fetch
  (`ROOT/python/CMakeLists.txt:13-17`).
- A truncated evio segfaults the decoder (exit 139): split scans run in subprocesses; the split is recorded.
- BM must be the 14 Nov tree that produced Table 21 (tex line 14); the git hash in every header and the `table21` test catch drift.
- At N_s = 10 a module sees about 18 k kept channels per run (2.24 GeV), about 13 exotic flags at 0.07 %: per-module
  rows are meaningful merged over runs; a larger N_s pass is the remedy (Q3).

## Scope Notes

In: the six packages, the systematics list, the run-list conversion. Out: Ta runs (user brief); changes to PR, BM, EX,
CT, TS (`ROOT/.supervisor/memory/decisions/2026-11-18-exotic-waveforms-study-2026-11-17-18.md`); masking any module
(D9); runs off the lists (convention `2026-11-19-ifarm-scans-use-good-run-lists-only.md`); lead glass (convention
`2026-11-17-waveform-studies-look-at-pbwo4-only.md`); IFB, IFC of the 11/19 plan; plots on the farm.

## Assumptions

- Each good run has at least 10 splits on `/mss` (generator checks; shorter runs take all splits); farm CPU within a
  factor 2 of the Mac (smoke-job wall seconds); swif2 stages 30 GB per job (F0, `add-job -help`).

## Work Packages

Cost basis (Mac, one core): PR exotic scan 811/1028/1166 s per split at 0.73/2.24/3.49 GeV (`output/pileup_rates/
exotic_full/logs`), BM scan 330/450/275 s (`output/energy_resolution/scan` `wall_s`), report 43–231 s per run, RF dump
about 60 s per split (estimate); stage 2 about 10 CPU-h per rt. Runs: 23 / 56 / about 114 (Q1).

| rt | runs | splits (N_s=10) | CPU-h | wall per job | tape read | output |
|---|---|---|---|---|---|---|
| 0.73 GeV H2 | 23 | 230 | 77 | 3.3 h | 0.5 TB | 0.3 GB |
| 2.24 GeV H2 | 56 | 560 | 240 | 4.3 h | 1.2 TB | 0.7 GB |
| 3.49 GeV H2 | 114 | 1140 | 478 | 4.2 h | 2.4 TB | 1.4 GB |

### F0: Environment and smoke test
- Goal: venv, `prad2py` build, swif2 syntax confirmed, one swif2 job on 24590 identical to the Mac run; done when slice
  3's checkpoint passes.
- Owns: `/w/hallb-scshelf2102/prad/jz/farm_scan_env`, `FS/job/farm_env.sh`, `FS/README.md` (farm section).
- Deps: F1 (job code to smoke-test); user: ssh login fixed (D10).
- Stages: execute
- Status: user-run (checklist ready)
- Artifacts: ->
- Acceptance: golden "OK: identical"; smoke output identical to Mac (D12); wall per split within 2× Mac. Cost: 3 CPU-h.

### F1: Job code
- Goal: `reduce_run.py` and `farm_job.sh` producing the D6 outputs from N_s splits of one run; done when slice 2 passes.
- Owns: `FS/job/`, `FS/test_farm_scan.py`.
- Deps: none
- Stages: execute
- Status: done
- Artifacts: ->
- Inputs: D5 functions, DB, `WA/pulse_templates/<rt>/`, `WA/energy_resolution/tables/{below_thr,phase_resid}`,
  `DB/hycal_time_offsets/time_calib.json`. Acceptance: slice-2 tests; output per run under 15 MB; nothing written
  outside `<outdir>`. Cost: 24590 on the Mac, about 30 min with 8 workers over splits.

### F2: Submission
- Goal: workflow generator, status, missing, fetch and fallback scripts; done when the three workflows ran and
  `missing.sh` is empty.
- Owns: `FS/submit/`, `FS/runlists/`, `FS/out/`.
- Deps: F0; Q1 for 3.49 GeV; Q4 for account and partition.
- Stages: execute
- Status: done
- Artifacts: ->
- Acceptance: dry run prints one add-job line per run with N_s inputs; all jobs succeed after at most one `retry-jobs`
  round; stage-2 jobs succeed; fetched volume under 3 GB. Cost: table above; wall time set by tape staging (1–2 days).

### F3: Local merge, fits, plots
- Goal: `FS/local/` producing the per-rt TSVs and PDFs; done when slice 5 passes.
- Owns: `FS/local/`, `FS/farm_scan_<rt>_<date>.{tsv,pdf}`.
- Deps: F2 (slice 5 is developed on the slice-2 Mac output of 24590 and 24603).
- Stages: execute, write
- Status: done
- Artifacts: `FS/farm_scan_<rt>_<date>.{tsv,pdf}`; write-up section "Full-data scan" in
  `WA/writeup/waveform_analysis_prad2_x17.tex` (opens with purpose, inputs, outputs; convention 2026-11-18).
- Acceptance: slice-5 tests; Table 21 rows of the local runs within 2 SE; every rate has an interval. Cost: minutes.

### F4: Farm-vs-local validation
- Goal: farm numbers equal local numbers on the local runs that are on the lists (24590, 24603; 25228, 25257, 25260,
  25299, 25320; 24698, 24911 if listed) on common splits; done when `compare_farm_local.py` passes for all.
- Owns: `FS/local/compare_farm_local.py`, `FS/validation_<date>.tsv`.
- Deps: F2
- Stages: execute
- Status: done (Mac part); farm part blocked: F0
- Artifacts: `FS/validation_<date>.tsv`
- Acceptance: identical counters on identical splits; res_cb per common split within 1e-6; σ_core within 0.1 ps; N_s =
  10 run numbers vs the local all-split numbers within 2 combined SE (stride check). Cost: minutes.

### F5: Systematics (carried over from the 11/19 plan)
- Goal: every check below has an output and a verdict in `farm_scan_syst_<date>.tsv`.
- Owns: `FS/local/systematics.py`, `FS/farm_scan_syst_<date>.{tsv,pdf}`.
- Deps: F3
- Stages: execute, write
- Status: execute
- Artifacts: `FS/farm_scan_syst_<date>.{tsv,pdf}`
- Checks (ids as in `notes/plan_ifarm_scans_20261119.md:326-371`; period table there): IFS-1 run-by-run stability vs run
  and beam current (χ²/ndf of a constant < 2); IFS-2 half-period split (within 2× combined interval); IFS-4 FADC-window
  change 05-04 (before/after rows, or "not applicable" if no listed run precedes); IFS-5 noise reference per file vs per
  run (one run per rt re-reduced; f1 change below its interval); IFS-6 threshold ±20 % from `candidates.npz` without a
  re-scan; IFS-7 template choice (one run per rt re-scanned); IFS-8 `PED_NSAMPLES` 20/30/40 (one run per rt); IFS-10
  module-class and ring splits (inner ring, watch-list, rest; marks where N_s must rise); IFS-11 consistency with the
  local samples (= F4); IFS-12 V3-gate fake-cluster rate per 1000 events vs run (cost within 2× of 0.0044/0.0067 %);
  IFS-13 f5 at full statistics (interval width below 0.02 % absolute, else "insufficient"). IFS-3 (Ta HV) dropped; IFS-9
  stays removed. New: IFS-14 energy and time resolution vs run (χ²/ndf of a constant < 2; outliers listed, W335
  separate). Cost: IFS-5/7/8 re-reductions, 3 runs × 3 variants, about 40 CPU-h (farm or Mac).

## Questions

- Q1 3.49 GeV good-run list: none exists; `DATA/PRad2_overview_024000_025100_3.5GeV_combined.xls` is a run overview (253
  runs, all types, 3485.4/3488.4 MeV, no good/bad column). Recommended: you provide a one-column list, or the generator
  applies "type A, plain H2, ≥ 10 min, not 24937" to the overview (about 114 runs; 24381 precedes the old window and is
  flagged) for your check; 24386–24512 stay `3p49GeV_H2_old`.
- Q2 0.73 GeV: Type A base (23 runs) or strict (18)? Type B empty-cell runs (6) as a separate rt? Recommended: base A;
  Type B as `0p73GeV_Empty` in the rate tables only.
- Q3 N_s = 10 splits per run (about 800 CPU-h, 4 TB tape) for the first pass; a larger N_s (50, about 4 k CPU-h, 20 TB)
  only for the pile-up chain if IFS-10 asks. Recommended: yes.
- Q4 swif2 account and partition (`-account hallb -partition production` is the unverified P14 guess), the `/volatile`
  group (`hallb` inferred), and the cache quota for 30 GB per job. Recommended: read them from `swif2 add-job -help`,
  `sacctmgr show assoc user=jyzhou` and `ls /volatile` on first login.
- Q5 Keep `candidates.npz` (about 2 GB; enables IFS-6 and the V3 join)? Which free by-products: occupancy and f4/f5
  saturation per module per slice, pedestal/σ_ref per module per run, k-distribution, dead/hot lists, n_kept per event,
  V3-vetoed clusters, LMS events, P_meas and RF-state flag per run. Recommended: keep candidates; add all but RF state.

## Log
- 2026-12-19 decision: supervisor defaults pending the user: Q1 3.49 GeV list = rule "type A, plain H2, >= 10 min, not 24937" -> `FS/runlists/h2_3p49.txt` (112 runs: overview type A and RCDB target H2; 24690, 24815 dropped on RCDB target; runs <= 24512 tagged old_window, skipped); Q2 0.73 = base list A (23 runs; strict 18 tagged); Q3 N_s = 10 (`--nsplits`, `--all-splits`; user confirmed); Q4 swif2 account/partition, /volatile root, venv line = SET_ME in `FS/farm_config.sh`, submission refused while unset (`-account hallb` likely, not verified); Q5 candidates.npz stays in work/ on /volatile; by-products (occupancy, pedestal and sigma_ref sums, f4/f5, dead splits, k-distribution) in pileup_mod.npz. User 2026-12-19: empty-target run types empty_0p73 (6), empty_2p24 (0: the 2.2 GeV list marks none), empty_3p49 (31 after skip) ON; user runs everything on ifarm from a GitHub clone (F0 user-run).
- 2026-12-19 F1, F2, F3: done (FS = waveform_analysis/farm_scan; job/, submit/, runlists/, local/, env/, smoke_test.sh, reference/, HOWTORUN.md, README.md; 45+ pytest). Mac runtime per split (one core, 16 jobs on 18 cores): PR 590/860/970 s, BM 370/420/350 s, RF 5 s at 0.73/2.24/3.49 GeV (unloaded 24590: PR 317, BM 163 s) = 0.80-0.86 of the plan basis, cost table kept (README: 730 CPU-h, 4.3 TB tape, 165 GB /volatile work for 205 runs incl. empty). deferred: V3-vetoed cluster count (needs BM clusters; flagged-row keys kept in candidates.npz for a local join); F3 write-up section (out of scope).
- 2026-12-19 F4 (Mac part): done; FS/validation_20261219.tsv: 24603 (6 splits) identical in every energy split row (res_cb, res_cb_oos, mu_ep, yield; diff 0), exotic f1-f5 per module and candidates, pile-up cut/big/k counts per module vs the Nov-11 scan (n_cut 20165), sigma_core 146.052 vs 146.05 ps (e-p 129.467 vs 129.47); 25257 and 24911: exotic, pile-up (n_cut 11391 / 7520) identical, sigma_core all within 0.001 ps, e-p within 0.03 ps; energy per-run in-job rows 1.774 vs 1.744 % (25257) and 1.492 vs 1.466 % (24911): D13 deviation, the one-run report skips the ring calibration at 2.24/3.49; stage 2 over the local runs reproduces Table 21 split rows exactly (max diff 0; 2.24: 5 runs, 3.49: 2 runs, 0.73: 2 runs, rt 3.160 +- 0.018). 24590 N_s = 2 stride: time and exotic within 2 SE, res_cb_oos 3.253 vs 3.176 (fails 2 SE: module set depends on N_s). deferred: farm part (F0).
- 2026-12-25 executor (farm_scan runtime): done; outputs bit-identical (F4 24603/25257 and 24590 s10 trees vs the 2026-12-24 code, reference --check PASS, check_v4 77/77); BM scan per split in parallel (merged per run, identity checked on 13 splits), `-cores 4 --workers 4 -ram 13000MB -time 5h`, `swif2 run -max-concurrent 40`, Bank.shape / MF.variance / flush micro-optimizations (PR -12.9 %, BM -9.2 % per split), fetch via ssh -J; 25257 7-split job 1113 s at 4 workers on the Mac; FS/CHANGES_20261225.md. deferred: decoder EventData allocation (C++ binding, out of scope), double decode (brief), swif2 flag names / sacct MaxRSS and the farm serial-vs-parallel BM check (F0, user on ifarm).
- 2026-12-30 F0: stage-2 layouts c2/c8/cAll (--chunk-runs, per-layout names and resources, stage2_layout_compare.py, HOWTORUN block) committed 06df014; time cap raised to 36 h for cAll; deferred: farm run of the three layouts and sacct MaxRSS/Elapsed to refit fs_stage2 rule, pre-existing test_red_time full-suite errors
## Todo

- [x] F2: slice 1 (run lists, `make_runlists.py`, generator dry run)
- [x] F1: slice 2 (`reduce_run.py`, `farm_job.sh`, `farm_env.sh`, tests on 24590)
- [ ] F0: slice 3 (login fixed, venv, build, golden, swif2 syntax, smoke job, `compare_farm_local.py` PASS)
- [ ] F2: slice 4 (2.24 and 0.73 workflows; 3.49 after Q1; `missing.sh` empty; outputs fetched)
- [ ] F3: slice 5 (`FS/local/*`, TSVs, PDFs, write-up section)
- [ ] F4, F5: slice 6 (`validation_<date>.tsv`, `farm_scan_syst_<date>.{tsv,pdf}`)
- 2026-12-26 executor: ifarm smoke FAIL explained (3 fit histograms with equal totals, L1 2/8/216 = bin migration; 6 sigma_M cells <= 6.4e-5 rel, Mac rerun matches reference) and `reference --check --platform` added (exact counters, fit hists L1 <= max(4, 1e-3 total), float fit cells 1e-3; smoke_test.sh auto off Darwin); ifarm tree PASS (platform) / FAIL strict, Mac strict PASS, tests 50 passed 6 skipped; deferred: fit_hists.npz in the committed reference (user's call, L1 tier inactive until reference --make is rerun); F0 smoke tick left to user
- 2026-12-26 executor: ifarm SITE_LAUNCH_FAIL fixed (add-job -stdout/-stderr /dev/null via FS_SWIF_LOG; jobs tee to work/logs/*.log via job/job_log.sh; HOWTORUN/CHANGES updated); deferred: user reruns on ifarm (swif2 cancel <wf> -delete, regenerate, submit)
- 2026-12-26 executor: F5 partial, 0.73 GeV H2 pass-1 22 of 23 runs analysed locally (merge, fit_energy v3, fit_time, rates, plots + stability) into waveform_analysis/farm_scan/out/local_pass1_20261219_0p73GeV_H2_22runs/ (summary_0p73GeV_H2_22runs.md): central e-p 3.177 +- 0.005 % (21 runs, chi2/ndf 1.43, vs local Table 21 3.160 +- 0.018), e-p time 128.9 ps, exotic 0.0736 % and cut pile-up 0.259 % (20 normal runs); flagged 24597 (short, no e-p), 24645 (hot channels), all-hits time in three run-period groups; deferred: run 24583, stage 2 / Table 21 proper, --chain v4, bitwise platform check on production splits (no overlapping local files), compare_farm_local.py local mode crashes on the production tree (ZeroDivisionError, check_exotic)
- 2026-12-28 executor (F0, pass-1 failure modes): A hang fixed (fit_map sys.exit in a report Pool worker left Pool.map waiting to the 5 h TIMEOUT; BM.Workers re-raises worker errors as WorkerError, detects dead workers in 1 s, bounded terminate; reduce_run exits 1), B sparse position correction skipped with R = 1 under BM.PC_SPARSE_SKIP (set by reduce_run) and flagged in manifest `calib` (poscorr/gains), C nearest_next / build_clusters empty guards, D OOM hint in the bm_split "no manifest" message; tests 63 passed 6 skipped, Mac smoke strict PASS; HOWTORUN resubmission (`--suffix _fix1228`) for 3p49GeV_H2 24918 and 2p24GeV_H2 25285; deferred: empty_3p49 24678 24683 24688 24745 24764 24935 on hold (user 2026-12-28), no resource change for empties
- 2026-12-28 executor (F5, pass-1 analyses 0.73/2.24/3.49): out/local_pass1_20261219_{0p73GeV_H2_23runs,2p24GeV_H2_55runs,3p49GeV_H2_88runs}/ (+ cross-energy md local_pass1_20261219_summary_3energies_20261228.md) via local/{merge..plots}.py and new tracked local/scan_summary.py (reproduces the 22-run stability TSVs byte for byte; fs_common --axis-majority); central e-p sigma_E/E 3.176 +- 0.005 / 1.7654 +- 0.0012 / 1.4790 +- 0.0009 % (Table 21: 3.160 +- 0.018 / 1.746 +- 0.004 / 1.470 +- 0.007; 2.24 is +4.4 sigma, D13 job-report effect), e-p time 128.96 +- 0.07 / 84.03 +- 0.02 / 75.51 +- 0.01 ps, exotic 0.0744 / 0.0919 / 0.0813 %, cut pile-up 0.259 / 0.0715 / 0.0295 %; 3.49 no_ep runs 24798-24812 (7) are GEM-only runs (prad_v2_scint, HyCal down until 24817; 0 kept channels), 24920 split 0 failed (23.7 %), 24529-24532 have another beam-energy axis; deferred: stage 2 / Table 21 proper, runs 24918 and 25285, drop GEM-only runs from h2_3p49.txt (user), beam energy of 24671-24771 (3485.4 farm vs 3488.43 RCDB)
- 2026-12-28 executor: 7 GEM-only 3.49 GeV runs (24798, 24799, 24801, 24805, 24806, 24807, 24812; RCDB run_config prad_v2_scint) tagged gem_only in h2_3p49.txt and skipped via FS_SKIP_TAGS (now "old_window gem_only"), so the 3p49GeV_H2 dry-run gives 82 jobs; make_runlists.py now tags prad_v2_scint runs gem_only, and a regeneration matches the tracked list apart from the xls sha256 header line; tests updated, suite 64 passed (commit e8f7b41); deferred: none
- 2026-12-28 writer (full-scan report, pass 1, three energies): waveform_analysis/farm_scan/results/waveform_analysis_full_scan/waveform_analysis_full_scan.tex (summary table, scope, energy, timing, exotic, pile-up, money plots and publication highlight, open issues; figures/ holds the per-energy plots.py and stability pages plus four cross-energy figures from new tracked local/scan_report_figures.py, every plotted value in figures/scan_report_figures_numbers.tsv); numbers trace to the 20261228 summaries and TSVs; 3.49 GeV stated as 81 runs after the gem_only exclusion, runs 24671-24771 marked for the 3485.4 vs 3488.43 MeV beam energy; no TeX engine on the Mac, so the .tex is uncompiled (syntax checked); two critic rounds; deferred: compile and page-count check, stage-2 Table 21 rows for the resolution money plot, angle-correction and current-dependence studies (open issues 4 and 5)
- 2026-12-29 executor (F5, stage-2 Table 21 at 0.73 and reruns 24918/25285): stage-2 Table 21 0.73 GeV (5 chunks, 220 splits, 22 runs) 3.1760 +- 0.0048 % = job rows 3.1760 +- 0.0048 (215 of 220 split rows bit-identical; paired -0.8e-5 +- 0.6e-5) vs local 3.160 +- 0.018 (+0.016 +- 0.019, 0.8 sigma; same two runs 24590 + 24603 in the farm sample 3.162 +- 0.017): no gap at 0.73 GeV, pool rows blind to the M ring; the 2.24 GeV +4.4 sigma ring (D13) attribution is doubtful (control: pool rows ring-independent at all H2 types), cause open; products local_pass1_20261219_{2p24GeV_H2_56runs,3p49GeV_H2_82runs}/ and ..._summary_3energies_20261229.md (20261228 dirs untouched): 2.24 central 1.7652 +- 0.0012 (560 splits), 3.49 unchanged 1.4790 +- 0.0009; 24918 (RCDB normal 1 h 53 M events, our files 6x smaller, 4618 clusters, poscorr skipped) and 25285 (RCDB 'Veto scintillator test', no RF/trigger comment, 3x larger evio files, no RF edge) flagged; fit_energy --stage2-table, --allow-mixed-provenance, table21 calib column, scan_summary honours calib flags and empty time samples (byte-identical on unflagged data); deferred: 2.24/3.49 stage-2 chunks, cause of 24918 small files and 25285 missing RF edge (data question)
- 2026-12-29 executor (F5, same-run Table 21 comparison at 2.24/3.49): farm job rows of the local Table 21's own runs (stride splits, no split overlap): 2.24 five runs 1.7590 +- 0.0039 vs local 1.7458 +- 0.0043 (+0.013 +- 0.006, 2.3 sigma; the five runs are 0.006 below the other 51 farm runs, so a third of the +0.019 is run sample; 25257/25260/25299 carry the rest), 3.49 24698+24911 1.4829 +- 0.0055 vs 1.4698 +- 0.0071 (+0.013 +- 0.009, 1.5 sigma); split-matched Mac validation +0.026 to +0.030 remains a pipeline difference (candidates listed in the summary_3energies_20261229.md section); deferred: matched-split n_pool/yield check, 2.24 stage-2 chunks
- 2026-12-29 writer (full-scan report revised to the 20261229 results): waveform_analysis/farm_scan/results/waveform_analysis_full_scan/waveform_analysis_full_scan.tex dated 2026-12-29, pass 1 complete: data set 56 / 82 runs with the 25285 (no RF edge, no time sample) and 24918 (near-empty, gains=unity/poscorr=skipped, no e-p) reruns described; stage-2 Table 21 at 0.73 GeV (3.1760 +- 0.0048 = job rows, pool rows blind to the ring solve) added to the headline table, text and Figure 1 (hollow square, from the stage-2 TSV via scan_report_figures.py, per-energy product dates, 24918 flagged); D13 ring-skip attribution of the 2.24 GeV excess withdrawn everywhere and replaced by the same-run comparison (+0.013 +- 0.006, 2.3 sigma; run sample about 0.006 of +0.019; 3.49 +0.013 +- 0.009 agrees); every changed number per the delta table; open issues: 2.24 pipeline difference (matched-split n_pool/yield next), two data questions (24918 files, 25285 RF), stage 2 at 2.24/3.49 as the formal check; figures/ and scan_report_figures_numbers.tsv regenerated, 20261229 per-energy pages added (20261228 pages left in place, no deletions); three critic rounds, PASS; .tex syntax-checked, not compiled; deferred: compile and page count (about +700 words), matched-split check, stage-2 rows at 2.24/3.49 and v4 chain
- 2026-12-30 executor (F5, per-module spectra): new tracked local/module_spectra.py (+ tests/test_module_spectra.py, README section) writes out/local_pass1_20261219_<rt>_<N>runs/module_spectra_<rt>_20261230.pdf (cover + 4x6 A4 pages, energy pages then time pages): per PbWO4 module the run-summed out-of-sample hist_mod_oos with the cb_single Crystal Ball (mu_x, sigma/mu +- err from the curve_fit covariance, chi2/ndf) and the e-p time hist with the fit_time.core Gaussian core (sigma_t +- err), run set from the table headers; all 6912 checked numbers per energy equal the module tables; 18 pages, 1.2-1.3 MB, about 15 s per energy; 0 failed energy fits and 0 sparse time fits at 0.73/2.24/3.49 (modules without events, about 890 energy and 1020 time, counted not drawn); deferred: none
- 2026-12-30 decision: user rule on the per-module energy spectra: "apparently some of the energy spectra fits are off due to the secondary peak from Molly, from now on, use Gaussian fit within two sigma to do the fits. Update the pdf files." Supervisor reading: the per-module energy fit (energy_module tables, per-module map, module_spectra PDFs) is the iterated Gaussian within 2 sigma (`--module-fit gauss2s`, default); the central per-split Table 21 resolution stays on the Crystal Ball definition for comparability, with the Gaussian within 2 sigma (res_g2_oos) listed beside it in the table21 and stability products.
- 2026-12-30 executor (F5, per-module energy fit = iterated Gaussian +-2 sigma): new fit_energy.gauss2s (seed = highest-x prominent peak of the 3-bin-smoothed histogram, sigma0 from the high-x half-maximum, window not below the valley to the Moller peak, bin-integrated Gaussian, re-window on mu +- 2 sigma until |d mu| < 0.05 sigma and |d sigma| < 1 % or 10 iterations, flags nonconv / few / nofit); `--module-fit cb|gauss2s` (default gauss2s); energy_module carries both fits (res_pct_cb[_oos], res_pct_g2[_oos], res_err, chi2/ndf, iterations, status); products, spectra PDFs (Crystal Ball PDFs kept as module_spectra_<rt>_20261230_cb.pdf), stability (res_g2_oos constant fit) and per-energy / cross-energy summaries regenerated with date 20261230. Per-module median CB -> Gaussian: 0.73 3.071 -> 3.280 %, 2.24 1.803 -> 1.825 %, 3.49 1.556 -> 1.595 %; modules moved by more than 3 sigma 114 of 263 at 0.73 (105 up: clean peaks, CB core narrower than the Gaussian +-2 sigma width, this drives the median; 9 down: Moller hump 2-3 sigma below the elastic peak, CB 7-8 % -> 4-5 %), 0 of 264, 0 of 264; not converged 12 / 4 / 2 (flagged); central Table 21 unchanged (CB), Gaussian 3.825 / 1.808 / 1.525 %; deferred: 0.73 GeV double-hump modules fit one flank only (large errors), a two-peak fit would resolve them; module_spectra_<rt>_20261230.pdf is now the Gaussian version (the earlier Crystal Ball one is module_spectra_<rt>_20261230_cb.pdf)
- 2026-12-30 executor (F0, stage-2 v4 submission, v4 inputs, stage-2 memory): make_workflow.py `--stage 2 --chain v4` (workflow farm_report_<rt>_v4_<tag>, jobs fr_<rt>_<k>_v4, `--chain v4` to farm_stage2.sh -> report_<k>_v4, script swif2_report_<rt>_v4_<tag>.sh; a 1-run tail chunk joins the previous one); FS_STAGE2_CHUNK 2, FS_RAM_STAGE2 32000MB; v4 inputs are tracked (nonlin_v4_20261219.json; database/gain_factor/gain_correction, 60 ROOT files, 14 MB; no LMS file for 25272/25285/25341) but lms_corr.py needs uproot, now in env/requirements.txt with a loud stop in v4_sets; stage2_report.py runs without the P7 ring calibration by default (`--ring-calib`): energy_mod.npz / energy_run.tsv bit-identical on Mac 2-run chunks at all three energies, peak RSS 9.7 -> 2.0 GB (2.24), 6.7 -> 2.3 GB (3.49), 3.4 -> 2.3 GB (0.73); HOWTORUN section 6 and move-aside block updated; deferred: 0.73 chunk 4 not reproduced (its BM scan files are on /volatile only), FS_RAM_STAGE2 left at 32000MB until sacct shows the ring-off peak
- 2026-12-30 executor (F5, ring-skip test): farm 2-run chunks (archive_stage2_chunk2) vs stage-1 job rows, res_cb_oos: 2.24 -0.0127 +- 0.0008 pp (16 chunks, 320 pairs), 3.49 -0.0228 +- 0.0006 pp (24 chunks, 480 pairs); ring on vs off on the Mac: pool rows bit-identical, so the shift is the position correction and shape factor pooled over the runs of the call (hybrid at 2.24/3.49, none at 0.73), not the ring skip; this corrects "stage-2 chunks would equal the job rows at 2.24 GeV" (summary_3energies_20261229/30.md, table21_stage2_0p73GeV_H2_20261229.md: dated notes added) and HOWTORUN 185's ring attribution; note out/local_pass1_20261219_ring_skip_test_20261230.md, script local/ring_skip_test.py; deferred: report .tex lines 71/78/80 to the writer; open decision: runs per call that define the 2.24/3.49 stage-2 Table 21
- 2026-12-30 writer (full-scan report revision): results/waveform_analysis_full_scan/waveform_analysis_full_scan.tex dated 2026-12-30, energy resolution everywhere = iterated Gaussian +-2 sigma (normal-run fits 3.650 +- 0.012 / 1.8075 +- 0.0008 / 1.5226 +- 0.0008 %, split means 3.825 / 1.8076 / 1.5227 %, per-module medians 3.280 / 1.825 / 1.595 %), Crystal Ball only in the labelled CB rows and the same-run Table 21 comparison; pooling finding replaces the "pipeline difference" text (ring calibration zero; position correction/shape factor pooled at 2.24/3.49; 2-run chunk - job rows CB -0.0127 +- 0.0008 / -0.0228 +- 0.0006 pp, Gaussian -0.0119 +- 0.0006 / -0.0190 +- 0.0004 pp from ring_skip_test.compare on res_g2_oos; stage-2 layouts will lower the 2.24/3.49 central values by at least that); figure 1 two panels (Gaussian + CB/Table 21 comparison) and stability figure on res_g2_oos via scan_report_figures.py (dates 20261230; time and rate values unchanged); per-energy 20261230 plot PDFs added; appendix per-module longtables (263/264/264 modules, nc and wide flags) from new tracked local/report_module_tables.py -> results/.../tables/; Overleaf zip results/waveform_analysis_full_scan.zip 1.25 MB (gitignored *.zip, left untracked); 3 critic rounds (PASS round 3); deferred: README.md line 75 says res_g2_oos is "seeded from the CB fit" but the code seeds from gauss_fixed (argmax window) -> fix in README; no TeX engine, page count unverified (estimate 11-12 pages body + 6 pages appendix); per-energy plots.py page 1 (CB per run) dropped from the report
- 2026-12-30 executor (F5, energy-dependent time resolution, NPS Hamdi et al. Fig. 11 / Eq. 11): new waveform_analysis/timing_vs_energy/ (sigma_t_vs_energy.py, 8 synthetic tests, README, results_20261230.md/.tsv, sigma_t_vs_energy_20261230.pdf 126 kB) on the cluster_time e-p sample (0.73: 24590+24603 159,009 clusters; 2.24: 5 runs 723,622; 3.49: 24698+24911 295,259; 24937 none): NPS pair method (same-cluster PbWO4 pairs, same energy bin, Gaussian+const / sqrt 2) 10 MeV-1.5 GeV and RF method (seed - RF sigma_core vs seed energy) agree within about 10 ps where they overlap; power law 50-700 MeV p = -0.506 +- 0.012 / -0.681 +- 0.004 / -0.434 +- 0.004 vs NPS -0.845; at 100 MeV 283 +- 7 / 369 +- 2 / 438 +- 3 ps vs Eq. 11 784 ps, at 500 MeV 138-158 ps (RF 124) vs 201, at 1 GeV 124 +- 5 (RF 105) vs 112; deferred: beam-energy dependence at fixed module energy and the non-Gaussian low-energy bins at 2.24/3.49 GeV (accidental-bunch shoulders) unexplained, per-module offset refit not adopted
