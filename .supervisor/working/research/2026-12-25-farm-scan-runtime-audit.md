# farm_scan runtime and job-layout audit (2026-12-25)

Scope: a read-only audit of `analysis/pyscripts/waveform_analysis/farm_scan/` (job/reduce_run.py, red_*.py, farm_job.sh,
submit/make_workflow.py, farm_config.sh, README, HOWTORUN) and the entry points it calls: `pileup_rates.scan` with
`PILEUP_EXOTIC=1` (PR), `energy_resolution_benchmark.scan` and `.report` (BM), and `rf_time_dump.py` and `ts_common` (RF and time).
Profiles were taken on the Mac (18 cores, load about 3, otherwise idle) on run 25257, split 100 (2p24GeV_H2). This is the F4 validation split
(`out/mac_20261219/2p24GeV_H2/run_25257/events.tsv`, split 100). No script was modified.
FS = `analysis/pyscripts/waveform_analysis/farm_scan`, WA = `analysis/pyscripts/waveform_analysis`.

## 1. What one job does

One swif2 job covers one run, for example 2.24 GeV run 25257. It handles that run's 10 evenly spaced 2.1 GB evio splits, which swif2 stages from tape into the job directory.
1. `farm_job.sh` resolves each split's path (job directory, falling back to /cache) and calls `reduce_run.py` (FS/job/farm_job.sh:24-37).
2. Pile-up/exotic scan, once per split, each in its own subprocess (reduce_run.py:242). It decodes every event, fits each PbWO4
   waveform with the matched filter (pulse count k, times, amplitudes, quality and exotic flags) and writes
   `WORK/pr/run_<run>_s<split>.npz`, about 100 MB.
3. RF dump, once per split (reduce_run.py:244). It reads only the TDC RF hits and writes `WORK/rf/<run>_<split>.npz`, which is small.
4. Energy scan, once for the whole run, in one subprocess over all 10 splits in sequence (reduce_run.py:252). It decodes every event again and
   fits the PbWO4 waveforms with BM's own copy of the matched filter. It writes `WORK/bm/<rt>/run_<run>.npz` (about 30 MB per split).
5. Energy report at the control gate with THR_DUMP (reduce_run.py:270). It clusters the hits, fits sigma/E per split and writes
   `WORK/report/<rt>/` including `thr_clusters.npz`.
6. Reducers (reduce_run.py:286-290):
   - `red_pileup` writes per-module pile-up and exotic counts.
   - `red_energy` writes per-module energy histograms and per-split resolution rows.
   - `red_time` re-clusters the BM hits through `ts_common` and joins the RF times, giving per-module time residuals and sigma_core.
7. Outputs: `OUT/<rt>/run_<run>/{pileup_mod.npz, energy_mod.npz, energy_run.tsv, time_mod.npz, time_run.tsv, events.tsv}`
   (about 0.3 MB), `WORK/candidates.npz`, then `manifest.json`, written last; it marks the job as complete. Each step is skipped on a rerun if its output exists. A failed split ends the job with no manifest. Stage 2 (a separate workflow) re-reports the
energy in chunks of 5 runs.

## 2. Runtime profile, one split (25257 s100, 161 438 events)

Verified (measured here, unloaded Mac, one core per process):

| step | wall s | peak RSS | notes |
|---|---|---|---|
| PR scan (PILEUP_EXOTIC=1) | 377 (cProfiled run 373; pstats sees 266 s) | 2.75 GB (`time -l`) | user 224 s, sys 153 s |
| BM scan, 1 split | 206 (cProfile 280) | 2.38 GB | |
| BM scan, 2 splits (s100+s200) | 384 | 2.59 GB | about 0.2 GB more per extra split |
| RF dump | 2.6 | 0.21 GB | no FADC decode (rf_time_dump.py:72-89) |
| BM report, 1 split, NPROC=1 | 15.8 | 0.81 GB (worker) | clustering about 6 s |
| red_time, 1 split | 8.7 | 1.08 GB | worker-reported, not logged; re-clusters twice |
| decode only (EvChannel loop, no fits) | 74-79 | - | BM loop: read+scan+decode 79 s, read+scan 0.65 s (dec.log); PR loop 74 s (unlogged) |

Compare the F4 Mac reference for the same split: `wall_pr_s` 831 s, RF 6 s. That run had 16 jobs sharing 18 cores. The README's cost basis (PR 860, BM 420 s per split)
is that loaded figure, about 2.2× the unloaded one.

Time buckets per split (decode from the separate decode-only loop, fits from cProfile cumulative time; nanobind calls are invisible to cProfile):

| bucket | PR s (%) | BM s (%) |
|---|---|---|
| evio decode (C++ `decode_event`) plus the Python channel walk | about 74-107 (20-29) | about 75 (36) |
| waveform fitting (matched filter: `fit`/`run_ref`) | 200 (54) | about 125 (61) |
| exotic and quality flags | 36 (10) | - |
| clustering | 0 (none in the scan) | 0 (none in the scan) |
| other flush work | about 18 (5) | about 5 (2) |
| output I/O (`savez_compressed`) | 3.9 (1) | about 1 (<1) |

Top cumulative, PR (WA/pileup_analysis/pileup_rates.py):

| rank | function | line | s |
|---|---|---|---|
| 1 | `flush` | :1222 | 254 |
| 2 | `fit` | :862 | 200 |
| 3 | `run_ref` | :795 | 150 |
| 4 | `find_pulses` | :707 | 147 |
| 5 | `shape` | :255 | 81 |
| 6 | `fit_all` | :553 | 72 |
| 7 | `fit_rows` | :571 | 46 |
| 8 | `fit_group` | :608 | 44 |
| 9 | `add_shoulders` | :673 | 44 |
| 10 | `variance` | :300 | 43 |

Top cumulative, BM (WA/energy_resolution_benchmark.py; profiled seconds, inflated by 35%):

| rank | function | line | s |
|---|---|---|---|
| 1 | `run_ref` | :739 | 158 |
| 2 | `find_pulses` | :653 | 155 |
| 3 | `fit_all` | :510 | 80 |
| 4 | `fit_rows` | :528 | 50 |
| 5 | `fit_group` | :564 | 48 |
| 6 | `add_shoulders` | :624 | 46 |
| 7 | `shape` | :329 | 44 |
| 8 | `find_candidates` | :411 | 39 |
| 9 | `score` | :381 | 35 |
| 10 | `shoulder_candidate` | :608 | 32 |

Double-decode verdict: confirmed, and it is slightly worse than twice.
- Both PR and BM run the full `dec.EvChannel` → `decode_event(i, with_ssp=False)` → `cd.samples` walk on every split. BM does it at
  energy_resolution_benchmark.py:959-969 and :1033-1050; PR does it at pileup_rates.py:1342-1380.
- Each scan also re-decodes the first `N_REF_EVENTS=20000` events for its noise reference (BM:974, PR:1286, PR:761).
- RF reads the file a third time but only scans TDC banks, so that pass costs 2.6 s.
- Nothing decoded leaves a scan. Waveforms live only in the per-block `rows` list, so there is no hook to share them.
- The two files keep separate copies of `Bank`/`MF`/`run_ref`; the MF regions differ by about 266 diff lines. PR also fits only rows that pass PRECUT_ADC.
  Sharing the decode alone would save at most about 75 s of the 586 s per split (13%), and it needs a refactor of two standalone scan loops.

Memory:
- PR peak is 2.75 GB on one split (macOS ru_maxrss). It is driven by the per-block `rec` arrays, which grow with the event count until the final concatenate (:1391).
- BM is 2.38 GB at 1 split and 2.59 GB at 2 splits. Linear extrapolation (inference) gives about 4.2 GB at 10 splits, because BM holds the hits of every split until
  `savez`.
- Both exceed the requested `-ram 2500MB`. Linux RSS may differ from macOS, so read MaxRSS from `sacct` on the F0 smoke job.
- PR's 153 s of sys time (41% of wall) is unexplained. A plausible cause is allocator page churn from about 1.1 M `astype` temporaries per split. This is a Mac-specific guess and unverified on Linux.

## 3. Parallelism

- `--workers N` (reduce_run.py:198) feeds a `ThreadPoolExecutor` that launches N per-split subprocesses at a time for the PR and RF steps
  (:227-240). It also sets `BM.NPROC = N` for the report's process pool (:128). The BM scan stays one serial process over all splits (:252).
- `farm_job.sh` exposes `--workers` (default 1, :8, :34). `make_workflow.py` never passes it and hard-codes `-cores 1` (:80).
- Splits are already independent processes with independent outputs. Running them in parallel changes only the wall-second columns of
  `events.tsv`, so the science outputs stay bit-identical. Memory is about 2.8 GB per PR worker.
- With N=4 and unloaded Mac numbers:
  - PR+RF: 3 waves × 380 s.
  - BM: a serial tail of about 2 000 s, which dominates.
  - Job total: about 0.9 h instead of 1.7 h.

## 4. Farm layout

Current request (make_workflow.py:80, farm_config.sh:39-43): `-cores 1 -ram 2500MB -disk 30GB -time 10h` (12h at 3.49 GeV). Each job has 10 `-input`s,
and each run type gets one workflow. No `-max-concurrent` or `-phase` is set.

JLab practice (the CLI pages render with JavaScript, so flag names come from search snippets). Verified documentation:
- swif2 creates the job directory only "when all of the inputs required by a job attempt are available"
  (scicomp.jlab.org/docs/swif2, dispatch loop). A 10-input job therefore waits for its slowest tape read.
- Inputs are stored under `$SWIF_DIR/input`.
- Slurm: "The default and maximum walltime are 4 and 24 hours"; "Requesting a walltime tighter than the default can
  improve your throughput" (scicomp.jlab.org/docs/node/678, possibly dated).
- Tape: "multiple files submitted at the same time ... are grouped in one request"; the optimal file size is 2-20 GB (docs/storage).

Secondhand (search snippets):
- Input space counts toward `-disk`, so 21 GB of the 30 GB request is inputs. The work products go to /volatile, so 30 GB is enough.
- `-max-concurrent` on `swif2 create/run` defaults to 500 active attempts. It is "the only way to constrain" /cache use (GlueX list).
- `-phase` gates launch order.

Estimates for 2.24 GeV (56 runs, 560 files, 1.2 TB). These are inferences.
Assumptions:
- A farm core runs at 1.0-2.0× the unloaded Mac time, so about 1.5× → one current job takes about 2.5 h (1.7-3.4 h).
- Tape staging of 1.2 TB takes S = 12-36 h (the plan says 1-2 days).
- At least 60 single-core slots are free.
- CPU is about 56 × 2.5 = 140 CPU-h (the README's 204 uses the loaded basis).

| layout | per-job wall | time to finish | queue and risk |
|---|---|---|---|
| A current (run job, 1 core, 2.5 GB, 10 h) | 2.5 h | S + 2.5 h if nothing fails; jobs start only when all 10 files are present | 10 h request hurts backfill; RAM below the measured peak means a likely OOM, and a full retry costs +2.5 h plus a requeue |
| A' current layout, fixed resources (1 core, 6 GB, 5 h, max-concurrent 30) | 2.5 h | S + 2.5 h | lower queue time; /cache bounded |
| B run job, `-cores 4 --workers 4`, 14 GB | 1.4 h | S + 1.4 h | 4-core 14 GB slots wait longer; saves about 1 h |
| C phase 1 split jobs (PR+RF, 1 input, 1 core, 4 GB, 1 h); phase 2 run job (BM+report+reduce, 10 inputs re-read from /cache) | 0.25 h + 0.9 h | about S + 1 h; PR overlaps staging | 560+56 jobs; the BM job restages from /cache (pinned 10 d); needs reduce_run changes |

The whole run type is bound by staging, so the layout moves the finish by only 1-2 h out of a total of about 1-2 days. The resource fixes matter more,
because they avoid a lost cycle to OOM kills and improve backfill.

## 5. Ranked optimizations

Safe now (bit-identical by construction; config or flags only):

| # | change | gain | cost | identity risk | recommendation |
|---|---|---|---|---|---|
| 1 | `FS_RAM_*` 2500MB → about 6000MB (PR 2.75 GB, BM about 4.2 GB at 10 splits); confirm with `sacct` MaxRSS on F0 | avoids OOM kills, i.e. one lost cycle of 56 jobs (about 140 CPU-h, +S wall) | 1 line, farm_config.sh:40 | none | do it before submit |
| 2 | `-time` 10h → about 5h (2× the estimated job wall; set after F0 measures it) | backfill and queue (per the doc) | 2-3 lines, farm_config.sh | none; a timeout is retried with `modify-jobs -time` | do it after the F0 timing |
| 3 | `swif2 run -max-concurrent 30-60` (verify the flag) | bounds /cache and pins, and staging for other users | 1 line, make_workflow.py:97 | none | do it |
| 4 | `-cores 2-4` plus `--workers` passed through the generator | job wall 2.5 → 1.4-1.8 h, no CPU-h change; RAM about 2.8 GB × N | 2-3 lines, make_workflow.py:80, :94 | none (separate processes) | optional; small gain because staging dominates |

Needs validation (changes the scan path or the job structure):

| # | change | gain | cost | identity risk | recommendation |
|---|---|---|---|---|---|
| 5 | Layout C or per-split BM scans (report already globs `run_<run>*.npz`, BM:2483) | finish S + 0.3-1 h; failure radius of one split | about 60-100 lines: reduce_run, red_time, bm_scan_current | BM `flush` blocks count events across splits (BM:1050), and `h_ev` indices shift, so per-split output must equal the 10-split scan; test on 2 splits | later, only if staging turns out fast |
| 6 | One decode feeding both scans | ≤13% CPU (about 20 CPU-h at 2.24 GeV) | refactor of 2 standalone scan loops (100+ lines), against D5 "imported unchanged" | high | no |
| 7 | Investigate the PR sys time (41% on the Mac) | up to about 30% of PR on the Mac; unknown on Linux | profile only | none until a change | check `sacct` user vs sys on F0 first |
| 8 | Avoid the triple clustering (report plus 2× in red_time; ct_cache deleted at reduce_run.py:289) | about 15 s per run | small | low | no (negligible) |

## Gaps and risks

- Every timing is from the Mac. The farm per-core speed and the Linux RSS are unmeasured, and the F0 smoke job is the place to measure them.
- The BM 10-split memory is extrapolated from 1 and 2 splits.
- The swif2 flag names (`-max-concurrent`, `-phase`) and whether inputs count toward `-disk` come from search snippets. Confirm them with `swif2 add-job -help` and `swif2 run -help`.
- The tape staging rate S is assumed. It is the dominant term, and no JLab figure was found.
