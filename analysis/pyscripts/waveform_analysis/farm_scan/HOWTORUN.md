# farm_scan: how to run, step by step

Scans the good runs (0.73 / 2.24 / 3.49 GeV H2 and the empty-target runs) on the JLab ifarm with swif2, one job per run over
N_s = 10 splits, and brings back small reductions that the Mac merges, fits and plots. Plan: `notes/plan_farm_scan_20261219.md`.
`FS` below is `analysis/pyscripts/waveform_analysis/farm_scan` of your clone. Commands marked **(farm, untested)** could not be run
from the Mac; every other command was run on the Mac on 2026-12-19.

## 0. On the Mac: commit and push

The job imports the analysis code of the clone, so everything it imports must be committed. Two directories it imports are still
untracked: `waveform_analysis/cluster_time/` (ct_common.py) and `waveform_analysis/timing_states/` (ts_common.py).

```bash
cd ~/work/PRad/prad2evviewer
git status --short analysis/pyscripts/waveform_analysis/{farm_scan,cluster_time,timing_states}
git add analysis/pyscripts/waveform_analysis/farm_scan analysis/pyscripts/waveform_analysis/cluster_time/*.py \
        analysis/pyscripts/waveform_analysis/timing_states/*.py
git commit -m "farm_scan: ifarm scan of the good runs"
git push origin waveform_jz
```

The pulse-template banks are `*.npz` and gitignored, but the job needs them. Copy them once (about 125 MB; step 1 says where):
`waveform_analysis/pulse_templates/{0p73GeV_H2,2p24GeV_H2,3p49GeV_H2}/templates_<rt>.npz`.

## 1. On ifarm: clone, environment, config (farm, untested)

```tcsh
ssh scilogin ; ssh ifarm2401          # login shell is tcsh; run every script below with `bash ...`
cd /w/hallb-scshelf2102/prad/jz
git clone -b waveform_jz <your GitHub URL> prad2evviewer
```

From the Mac, copy the template banks into the clone (your usual JLab ssh route; nothing else goes this way):

```bash
cd ~/work/PRad/prad2evviewer/analysis/pyscripts/waveform_analysis/pulse_templates
rsync -avR 0p73GeV_H2/templates_0p73GeV_H2.npz 2p24GeV_H2/templates_2p24GeV_H2.npz 3p49GeV_H2/templates_3p49GeV_H2.npz \
  <user>@<ifarm host>:/w/hallb-scshelf2102/prad/jz/prad2evviewer/analysis/pyscripts/waveform_analysis/pulse_templates/
```

ifarm's system `python3` is 3.9.25, the shared `/work/hallb/prad/prad2_software/venv` is 3.9 without scipy, and no python modulefile is on cvmfs, so the pins (numpy 2.4 needs >= 3.11) and the 3.13 validation need your own Python 3.13 from miniforge. Install it once:

```tcsh
cd /w/hallb-scshelf2102/prad/jz
curl -L -o Miniforge3.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3.sh -b -p /w/hallb-scshelf2102/prad/jz/miniforge3
/w/hallb-scshelf2102/prad/jz/miniforge3/bin/conda create -y -p /w/hallb-scshelf2102/prad/jz/py313 python=3.13
/w/hallb-scshelf2102/prad/jz/py313/bin/python3 --version   # expect 3.13.x; matches the Mac validation (3.13.13)
```

The miniforge base python is 3.14 (3.14.11), which our pins and pybind11 are not validated on, so the venv is built from the py313 env, not from the base; the base line above only runs the conda install.

`setup_ifarm.sh` picks the py313 env up on its own (`PY=` overrides it).

Then on ifarm build the venv and the decoder bindings (about 10 min); the last line prints the `FS_PY_SETUP` value:

```tcsh
cd /w/hallb-scshelf2102/prad/jz/prad2evviewer/analysis/pyscripts/waveform_analysis/farm_scan
bash env/setup_ifarm.sh               # venv /w/hallb-scshelf2102/prad/jz/farm_scan_env, prad2py in <clone>/build/python
```

Verified on ifarm 2026-12-25:
- `FS_ACCOUNT` = `hallb` (`clas12` is also allowed); `FS_PARTITION` = `production`.
- Tape root `/mss/clas12/rg-o/data`: run directories `prad_0<run>/` holding files `prad_0<run>.evio.NNNNN` (about 119 per run).
- The login shell is tcsh: run scripts as `bash <script>`, and at the prompt pipe stderr with `|&`, not `2>&1`.

Edit `FS/farm_config.sh`: the only key you must set is `FS_VOLATILE` (`mkdir -p /volatile/hallb/prad/jyzhou/farm_scan` and use that path); `FS_ACCOUNT`, `FS_PARTITION`, `FS_PY_SETUP` and `FS_MSS_ROOT` already carry verified defaults, so leave them:

| key | example | how to find it |
|---|---|---|
| `FS_ACCOUNT` | `hallb` (verified; `clas12` also allowed) | `sacctmgr show assoc user=$USER format=account,partition` |
| `FS_PARTITION` | `production` (verified) | same command, or `sinfo -s` |
| `FS_VOLATILE` | `/volatile/hallb/prad/jyzhou/farm_scan` | `ls /volatile` for the group directory |
| `FS_PY_SETUP` | `source /w/hallb-scshelf2102/prad/jz/farm_scan_env/bin/activate` | printed by `setup_ifarm.sh` |
| `FS_FETCH_HOST` | `jyzhou@ifarm` (default) | only `submit/fetch_outputs.sh` uses it; `FS_SSH_JUMP` (default `jyzhou@login.jlab.org`) is its ssh jump host |

Staged `-input` files count toward `-disk` (verified `swif2 add-job -help` 2026-12-25: default 110 % of the inputs; `-disk-scratch` excludes them): 10 x 2.15 GB of the 30GB request.
Until all keys are set, the generator and the submit scripts refuse to submit.

Resources of one stage-1 job (`farm_config.sh`, `CHANGES_20261225.md`): `-cores 4` with `--workers 4` (`FS_CORES`), `-ram 13000MB`
(`fs_ram_mb`: max(2800 MB per PR / 2400 MB per BM split process x 4 workers, 8700 MB of the reducers at 10 splits) + 1800 MB headroom; 10500MB at `FS_CORES=1`), `-disk 30GB`, `-time 5h` (placeholder).
After the smoke job, read the real numbers and adjust `FS_MB_*` / `FS_TIME_<rt>`:
`sacct -j <slurm id> --format=JobID,Elapsed,TotalCPU,UserCPU,SystemCPU,MaxRSS,ReqMem,AllocCPUS` (MaxRSS of the batch step; user vs system CPU
tells whether the decoder's per-event allocation shows up on Linux as it does on the Mac).

## 2. Smoke test (farm, untested)

One split (run 24590, split 00010) through the whole job, then checked against the Mac reference in `FS/reference/`:

```tcsh
bash smoke_test.sh                    # fetches the split with jcache; or: bash smoke_test.sh --evio-dir <dir holding the file>
```

Pass on ifarm = the last line reads `PASS (platform)` (the script adds `--platform` off the Mac; `FS_REF_PLATFORM=0|1` overrides), exit code 0: integer
counters and arrays identical, fit-derived histograms with the same total and L1 <= max(4, 1e-3 total), float fit cells within 1e-3 (rule and measured numbers:
`CHANGES_20261225.md`, "ifarm smoke 2026-12-26").  Same-platform job-to-job checks stay strict (last line `PASS`). On the Mac the job took 15 min for this split (PR scan 533 s, BM scan 341 s, report 32 s, reductions 14 s).
A FAIL lists the differing items; do not submit before it passes (see the troubleshooting table).

Then, once, check that the per-split BM scan merged by the job equals the serial BM scan on the farm (verified on the Mac only; `CHANGES_20261225.md`).
With two splits of run 24590 in `<dir>` (jcache or /cache) and an absolute scratch directory `<R>`, in bash (`bash` first; the login shell is tcsh):

```bash
bash
export FS_OUT_ROOT=<R>/out FS_WORK_ROOT=<R>/work
bash job/farm_job.sh --rt 0p73GeV_H2 --run 24590 --splits 10,60 --evio-dir <dir> --n-s 2 --workers 2
source job/job_env.sh                 # venv, PRAD2_DATABASE_DIR, prad2py on PYTHONPATH (bash)
python3 job/reduce_run.py --child bm 24590 0p73GeV_H2 <R>/serial_24590.npz <dir>/prad_024590.evio.00010 <dir>/prad_024590.evio.00060
python3 -c "import numpy as np, sys; a, b = (np.load(f) for f in sys.argv[1:]); bad = [k for k in a.files if k != 'wall_s' and (a[k].dtype, a[k].shape, a[k].tobytes()) != (b[k].dtype, b[k].shape, b[k].tobytes())]; print('PASS' if not bad and set(a.files) == set(b.files) else f'FAIL {bad}')" \
    <R>/serial_24590.npz <R>/work/0p73GeV_H2/run_24590/bm/0p73GeV_H2/run_24590.npz
```

FAIL: do not submit; report it (the job then needs the serial BM step back).

## 3. Dry run for one energy

```bash
python3 submit/make_workflow.py --rt 2p24GeV_H2 --dry-run          # farm: lists /mss itself
python3 submit/make_workflow.py --rt 2p24GeV_H2 --runs 25257 --listing-file <file of evio names> --out-dir /tmp/gen --dry-run   # tested on the Mac
```

Runs whose run-list tag is in `FS_SKIP_TAGS` (`farm_config.sh`: `old_window`, `gem_only`) are not submitted; the note on stderr lists them, `--skip-tags ''` includes them.

It prints `swif2_2p24GeV_H2_<tag>.sh` and writes `jobs_2p24GeV_H2_<tag>.tsv` (run, splits available, chosen splits, /mss paths) under
`submit/generated/<tag>/`. Check: one `swif2 add-job` line per run of the list, ten `-input` pairs per line (fewer only for runs with
fewer splits), the account and partition you set, `-stdout /dev/null -stderr /dev/null` (FS_SWIF_LOG; the farm filter rejects other non-/farm_out paths); job output goes to `<FS_VOLATILE>/<tag>/work/logs/`.

## 4. Submit one energy (farm, untested)

```bash
python3 submit/make_workflow.py --rt 2p24GeV_H2      # writes the script and runs it: swif2 create, add-job per run, run
```

Start with one energy (56 runs at 2.24 GeV). For a single test run add `--runs 25257`.

## 5. Monitor and recover (farm, untested)

```bash
swif2 status -workflow farm_scan_2p24GeV_H2_pass1_20261219
bash submit/status.sh 2p24GeV_H2 [--failed]      # summary of stage 1 and stage 2 workflows
bash submit/missing.sh 2p24GeV_H2                # runs without out/<rt>/run_<run>/manifest.json; exit 0 when none
bash submit/resubmit.sh retry 2p24GeV_H2         # swif2 retry-jobs for failed jobs
bash submit/resubmit.sh missing 2p24GeV_H2       # new workflow ..._re<N> with only the missing runs
```

A job is complete when `manifest.json` exists; a rerun skips every finished step (scans, report, RF dumps), so retrying is cheap.
The header's git_hash is the commit of the reduction; reused scans in `work/` may predate it.
Job logs: `<FS_VOLATILE>/<tag>/work/logs/fs_<rt>_<run>.log` (stage 2: `fr_<rt>_<chunk>.log`; a failure while sourcing farm_config/farm_env/FS_PY_SETUP:
`early_<host>_<pid>.log`), and and `<FS_VOLATILE>/<tag>/work/<rt>/run_<run>/logs/`.
swif-level failures (input staging, launch) leave no job log: read them with `swif2 show-job -jid <id>` (`job_attempt_problem`, `job_attempt_problem_details`).
`/farm_out/$USER` cannot be created by the user (mkdir: Permission denied), hence the /dev/null default; set `FS_SWIF_LOG=""` in farm_config.sh to use swif's
`/farm_out/$USER/swif/<workflow>/` default once scicomp has created the directory.

### Resubmit failed runs only (new workflow, succeeded jobs untouched)

`--suffix` is appended to the workflow name (`farm_scan_<rt>_<FS_TAG><suffix>`), the job names and the generated script
(`submit/generated/<FS_TAG>/swif2_<rt>_<FS_TAG><suffix>.sh`); `FS_TAG` stays, so the outputs go to the same `out/<rt>/run_<run>/` and the finished
steps of the failed run in `work/` are reused (a run whose report never finished reruns it). Succeeded runs have a manifest and are not in `--runs`.
First pull the commit with the fix into the ifarm clone the jobs run from (`git pull`; jobs run the code of that clone). Then, in `farm_scan/`, with the venv active:

```bash
# pass 1, 2026-12-28: the two failed full-target runs (empty_3p49 failures on hold, CHANGES_20261225.md)
python3 submit/make_workflow.py --rt 3p49GeV_H2 --runs 24918 --suffix _fix1228 --dry-run   # check: one add-job, workflow farm_scan_3p49GeV_H2_pass1_20261219_fix1228
python3 submit/make_workflow.py --rt 3p49GeV_H2 --runs 24918 --suffix _fix1228             # writes and submits it
python3 submit/make_workflow.py --rt 2p24GeV_H2 --runs 25285 --suffix _fix1228
swif2 status -workflow farm_scan_3p49GeV_H2_pass1_20261219_fix1228
swif2 status -workflow farm_scan_2p24GeV_H2_pass1_20261219_fix1228
bash submit/missing.sh 3p49GeV_H2; bash submit/missing.sh 2p24GeV_H2       # once both are done: no run left (apart from other open failures)
```

Do not also `resubmit.sh retry` these jobs in the original workflow (it would run the same run twice). The job log is appended to the same
`work/logs/fs_<rt>_<run>.log`. A run whose position correction was skipped finishes with `[WARN] position correction skipped` in its log and
`"calib": {"poscorr": "skipped", ...}` in `manifest.json`.

## 6. Stage 2: run-type energy report (farm: 0.73 GeV chunk of 3 runs 34 min at 4 GB cap)

After stage 1 of a run type is complete (`missing.sh` empty), one job per chunk of `FS_STAGE2_CHUNK` runs (2, at `FS_RAM_STAGE2` 32000MB) re-runs
the energy report over all runs; a 1-run tail joins the previous chunk:

```bash
python3 submit/make_workflow.py --rt 2p24GeV_H2 --stage 2 --dry-run   # check, then without --dry-run
```

Outputs: `out/<rt>/report_<K>/{energy_mod.npz, energy_run.tsv, manifest.json}`. These are the Table 21 numbers: on the Mac,
stage 2 over the local runs reproduced the v3 Table 21 split rows exactly (2.24 GeV, 5 runs; 3.49 GeV, 2 runs; 0.73 GeV, 2 runs).
The stage-1 per-run rows agree with them at 0.73 GeV only: at 2.24 and 3.49 GeV the one-run report trains the position correction and its
shape factor (`PC_SETTING` hybrid, `PC_EXTRA_BY_RT`; 0.73 GeV has none) on one run instead of all runs of the call, and its pool sigma_E/E is
higher (25257: 1.774 vs 1.744 % against the 5-run local report; 2-run chunks: 0.0127 +- 0.0008 / 0.0228 +- 0.0006 pp below the job rows at
2.24 / 3.49 GeV, `out/local_pass1_20261219_ring_skip_test_20261230.md`). The P7 ring calibration is not the cause: it changes the ring rows only
(pool rows bit-identical with and without it, same note). Quote stage 2. Stage-2 rows depend on which runs share a chunk (the position
correction pools them), so two runs per chunk is the minimum: a 1-run chunk reproduces the stage-1 job rows and adds nothing.
stage2_report.py runs without the ring calibration by default (`--ring-calib` turns it on): energy_mod.npz and energy_run.tsv are bit-identical
either way, and the ring clusters were what made 2.24/3.49 GeV chunks large (sacct MaxRSS 2026-12-30 with it: completed 2-run chunks 8.3-15.9 GB,
others killed at 16 GB; on the Mac a 2-run 2.24 GeV chunk peaks at 9.7 GB with it and about 2 GB without). `FS_RAM_STAGE2` 32000MB is the
with-ring margin, kept until sacct confirms the lower figure.

`--chain v4` (stage 2 only; the stage-1 jobs and the default stay v3): `python3 job/stage2_report.py ... --chain v4` (or `farm_stage2.sh ... --chain v4`)
re-runs the report with the v4 constants of `energy_resolution/v4` (`CHAIN="v4"`, `NONLIN_TABLE`, and `LMS_CORR=True` at 2.24 GeV H2 when every run has an
LMS file; `--nonlin-table`, `--no-lms`) into `report_<K>_v4` beside `report_<K>`. It changes only the stage-2 energy rows (res_cb, mu_ep, per-module
fits); the job rows, exotic, pile-up and timing are untouched. Ta run types are always v3 (user decision): `--chain v4` on a Ta run type writes the
plain v3 `report_<K>`. Run one chunk per process (as `farm_stage2.sh` does): BM keeps state between run types in one process. The chunk header records `chain`, `chain_effective` and `chain_sets`.

v4 on the farm: its own workflow beside the v3 one (same chunks, outputs `report_<K>_v4`, so the two never collide and need no move-aside of each other):

```bash
git pull                                   # in the ifarm clone: v4 inputs are tracked (energy_resolution/v4/nonlin_v4_20261219.json, lms_corr.py,
                                           # <clone>/database/gain_factor/gain_correction/prad_0<run>_gain_corr.root, 60 files, 14 MB)
pip install -r env/requirements.txt        # in the job venv: uproot, which lms_corr.py needs at 2.24 GeV (the job stops with a message without it)
python3 submit/make_workflow.py --rt 2p24GeV_H2 --stage 2 --chain v4 --dry-run   # workflow farm_report_2p24GeV_H2_v4_<tag>, jobs fr_<rt>_<K>_v4,
python3 submit/make_workflow.py --rt 2p24GeV_H2 --stage 2 --chain v4             # script submit/generated/<tag>/swif2_report_<rt>_v4_<tag>.sh
```

`LMS_CORR` is on for a 2.24 GeV chunk only when every run of the chunk has an LMS file; 25272, 25285 and 25341 have none, so their chunks
(with chunk 2: 25268+25272, 25283+25285, 25339+25341) run v4 without LMS (`chain_sets` in the header says which).

### Stage-2 layouts (2 runs, 8 runs, whole run type per call; compared)

User decision 2026-12-30: run stage 2 (v3) at 2.24 and 3.49 GeV in three layouts and compare the Table 21 rows (`--chunk-runs 2|8|all`;
`all` = the whole run type in one call: 56 runs at 2.24 GeV, 82 at 3.49 GeV). Each layout has its own workflow, job, log and output names
(`farm_report_<rt>_c<N>_<tag>`, `fr_<rt>_c<N>_<k>`, `out/<rt>/report_c<N>_<k>[_v4]`, `work/<rt>/report_c<N>_<k>[_v4]`; `cAll` for the whole run type), so the
layouts and the default `report_<K>` never collide and nothing is moved aside. `-ram`/`-time` per job come from its run count
(`fs_stage2_ram_mb` / `fs_stage2_time` in `farm_config.sh`, from the Mac measurement with the ring calibration off: peak RSS 2.0-2.7 GB for 1 and 2 runs, 145-220 s per run; 1.5x margin, linear extrapolation; 2 runs 8000MB/3h, 8 runs 10350MB/4h, 56 runs 53550MB/12h (estimate 18 h), 82 runs 64000MB/12h (estimate 26 h): the cAll layouts hit the time cap; raise `FS_S2_TIME_CAP_H` for that layout if sacct Elapsed of c8 says so). Stage 1 must be complete (`missing.sh` empty). On ifarm, from `farm_scan/` of the clone (bash):

```bash
bash                                                         # ifarm login shell is tcsh
cd <clone>/analysis/pyscripts/waveform_analysis/farm_scan; git pull
T=$(bash -c 'source farm_config.sh; echo $FS_TAG'); G=submit/generated/$T
for rt in 2p24GeV_H2 3p49GeV_H2; do
  for n in 2 8 all; do
    python3 submit/make_workflow.py --rt $rt --stage 2 --chunk-runs $n --dry-run | grep -c '^swif2 add-job'   # writes $G/swif2_report_${rt}_c${n}_<tag>.sh; prints the job count (c2: 28 / 41, c8: 7 / 11, all: 1)
  done
done
ls $G/swif2_report_*_c*_*.sh                                 # six scripts (cAll for "all"); check the -ram / -time of one add-job line
# submit (each script: swif2 create, one add-job per chunk, swif2 run):
for rt in 2p24GeV_H2 3p49GeV_H2; do
  bash $G/swif2_report_${rt}_c2_$T.sh        # v4: ..._c2_v4_$T.sh
  bash $G/swif2_report_${rt}_c8_$T.sh        # v4: ..._c8_v4_$T.sh
  bash $G/swif2_report_${rt}_cAll_$T.sh        # v4: ..._cAll_v4_$T.sh
done
swif2 status farm_report_2p24GeV_H2_c2_<tag>                 # likewise _c8_ / _cAll_ and 3p49GeV_H2
```

Do not run `make_workflow.py` without `--dry-run` as well: it runs the script itself and a second `swif2 run`/`add-job` submits every chunk twice.
Add `--chain v4` to both commands for the v4 chain (names `..._c<N>_v4_...`, `report_c<N>_<k>_v4`). Logs: `work/logs/fr_<rt>_c<N>_<k>[_v4].log`.
On the Mac, after `rsync` of `out/<rt>/report_c*` (and `run_*` for the stage-1 job rows) into `out/<tag>/`:

```bash
for rt in 2p24GeV_H2 3p49GeV_H2; do
  python3 local/stage2_layout_compare.py out/pass1_20261219 --rt $rt --out-dir local/cache/layouts   # optional: --layouts c2 c8 cAll, --chain v4
done                                                         # stage2_layouts_<rt>_<date>.{tsv,md}: Table 21 rows per layout, paired differences, vs the job rows
```

`fit_energy.py` and the other local tools read the default `report_<K>` only (layout directories are ignored), so the layouts never enter the
production Table 21 until one is chosen.

## 7. Fetch out/ to the Mac

Only `out/` comes back (about 0.3 MB per run); evio and `work/` (about 0.8 GB per run of hit-level files) stay on /volatile.

```bash
bash submit/fetch_outputs.sh       # on the Mac: prints the two rsync commands (dry run -n first), you run them
# rsync -avP --exclude='*.part' -e "ssh -J jyzhou@login.jlab.org" jyzhou@ifarm:<FS_VOLATILE>/pass1_20261219/out/ FS/out/pass1_20261219/
bash submit/missing.sh 2p24GeV_H2 FS/out/pass1_20261219            # on the Mac copy
```

## 8. Merge, fit, rates, plots on the Mac (tested)

```bash
cd ~/work/PRad/prad2evviewer/analysis/pyscripts && source setup_env.sh
O=waveform_analysis/farm_scan/out/pass1_20261219
D=waveform_analysis/farm_scan            # final products; omit --out-dir for a scratch run into FS/local/cache/<tag>/
for t in merge fit_energy fit_time rates plots; do python3 waveform_analysis/farm_scan/local/$t.py $O --out-dir $D || break; done
```

Add `--chain v4` to `fit_energy.py` to fit the `report_<K>_v4` chunks: products `farm_scan_<rt>_table21_v4_<date>.tsv` and `_energy_module_v4_`, tag `<tag>_v4`,
a `chain` column (`v3` job rows, `v4` stage-2 rows, `v3 (Ta)` for the Ta run types), next to the v3 files. Check the v4 rows with
`python3 local/compare_farm_local.py v4 [--make-stage2 SCAN_DIR --work-root W] --out-root O` (valid for one chunk holding every local run of the run type, as `--make-stage2` writes: split rows vs the BM v4 report, run-type mean +- SE vs
`energy_resolution/v4/v4_calibration_20261219.tsv`; exit 1 on a mismatch).

Per run type `<rt>` and date `<YYYYMMDD>`:
`farm_scan_<rt>_table21_<date>.tsv` (sigma_E/E per run, out of sample, +- SE; rt row),
`farm_scan_<rt>_energy_module_<date>.tsv` (sigma/mu per module: iterated Gaussian +-2 sigma since 20261230, Crystal Ball columns alongside; README "Per-module energy fit"), `farm_scan_<rt>_time_run_<date>.tsv` and
`_time_module_` (sigma_core per run and module, all and e-p), `farm_scan_<rt>_rates_run_<date>.tsv`, `_rates_module_`,
`_rates_slice_` (exotic f1-f5 and pile-up rates with 68 % Wilson intervals, P12 slices, watch-list rows),
`farm_scan_<rt>_modrun_slice_<date>.npz` (per module per run per slice counts) and `farm_scan_<rt>_<date>.pdf`.
`merge.py` refuses a run type whose runs carry different git hashes or run-list hashes: all jobs of one pass must run from one commit.

## 9. Empty-target run types

`empty_0p73` (6 runs), `empty_2p24` (0 runs: the 2.2 GeV list marks no empty runs) and `empty_3p49` (31 runs, rule in the list
header) are on by default and run the same job with the code path of the H2 run type of the same energy. Their exotic, pile-up,
occupancy, pedestal and all-cluster time rows are normal; the e-p energy and e-p time rows carry `status = no_ep` or `sparse`.
To drop them, remove them from `FS_RUN_TYPES` in `farm_config.sh`.

## 10. Fallback when swif2 cannot stage from tape (farm, untested)

```bash
python3 submit/make_workflow.py --rt 2p24GeV_H2 --dry-run          # writes jobs_<rt>_<tag>.tsv
bash submit/jcache_fallback.sh get 2p24GeV_H2                       # jcache get in batches of 100
bash submit/jcache_fallback.sh check 2p24GeV_H2 --wait              # polls until every file is on /cache
bash submit/jcache_fallback.sh submit 2p24GeV_H2                    # Slurm array, same job script, same outputs
```

## 11. Troubleshooting

| symptom | cause | fix |
|---|---|---|
| `farm_config.sh: set these keys first: ...` | SET_ME keys | step 1 table |
| `ModuleNotFoundError: prad2py` | bindings not built or `FS_PY_SETUP` wrong | rerun `bash env/setup_ifarm.sh`; check `<clone>/build/python` |
| `ModuleNotFoundError: ct_common` / `ts_common` | cluster_time/ or timing_states/ not committed | step 0 |
| error naming `templates_<rt>.npz` | template bank not copied (gitignored) | step 1 rsync |
| job exit 1, `no manifest.json`, a split marked failed | truncated evio (decoder segfault, exit 139) or tape error | `resubmit.sh retry`; if it repeats, note the split from the job log and report it (no automatic split substitution) |
| `merge.py` refuses: git hash differs | jobs ran from different commits | rerun the odd runs from the pass commit (finished scans are reused; only reductions rerun) |
| every job `SITE_LAUNCH_FAIL`, details `sbatch: error: lua: --output and --error, if specified, must begin with /farm_out/ or be /dev/null.` | the add-job lines passed `-stdout/-stderr` under /volatile (fixed 2026-12-26: now /dev/null) | regenerate with the fixed `make_workflow.py`; cancel the failed workflow and resubmit (below) |
| swif2 rejects an option | option names unverified | `swif2 add-job -help`, edit `stage1_script` in `submit/make_workflow.py` |
| job TIMEOUT at low CPU, last log line `[ERROR] ...` (e.g. `position correction: no populated map bin`) | an error in a report pool worker left the pool waiting (fixed 2026-12-28: the job now exits 1 at once) | pull the fix, resubmit the run (step 5, failed runs only) |
| `[reduce_run] FAILED splits [('bm_split', ...)]: no manifest`, nothing in `logs/bm_<split>.log` | the BM split scans were killed for memory (sacct State `OUT_OF_MEMORY`) | as the next row |
| job killed for memory or time | limits too low | raise `FS_MB_PR_WORKER` / `FS_MB_BM_WORKER` / `FS_MB_REDUCE` / `FS_MB_HEADROOM` (RAM = `fs_ram_mb`) or `FS_TIME_<rt>` in `farm_config.sh` (or lower `FS_CORES`), `resubmit.sh retry` |
| smoke test FAIL on float items only | different numpy/scipy build | check `env/requirements.txt` versions in the venv; a platform-mode FAIL line names its tier (`[platform:exact]` = a real difference) |
| /volatile quota | about 0.8 GB per run in `work/` | the hit-level `work/` files may be removed after the outputs are fetched and checked |

### Workflow whose jobs all failed at launch

```
swif2 cancel <workflow> -delete            # cancels running jobs, deletes the workflow; the name can then be re-used
python3 submit/make_workflow.py <same arguments as before>   # without --dry-run this also runs the generated script and its final swif2 run
```

If `swif2 status` still shows the jobs undispatched after a minute, `swif2 run -workflow <wf>` is safe to repeat.

`swif2 pause -workflow <wf>` pauses a workflow; `swif2 retry-jobs -workflow <wf> -problems SITE_LAUNCH_FAIL` retries launch failures, but the stored add-job
options (the bad `-stdout`) stay, so it does not fix this failure: regenerate instead. Finished outputs are reused, so rerunning is cheap.

### Stage-2 chunks OUT_OF_MEMORY

A stage-2 chunk killed for memory (sacct `OUT_OF_MEMORY`) needs more RAM: it grows with the runs per chunk (with the ring calibration, which
stage2_report.py no longer runs by default, about 8 GB per run at 2.24/3.49 GeV). Fewer runs per chunk is not a lever below 2 (a 1-run chunk
reproduces the job rows, section 6): raise `FS_RAM_STAGE2` instead (now chunk 2 at 32000MB; the 0.73 GeV stage 2 ran with chunk 5 / 10 GB;
a 1-run layout at 24000MB was tried on 2026-12-30 and abandoned).

Before regenerating with a different chunk size, the existing `out/<rt>/report_*` directories must be moved aside (chunk numbering changes; e.g. `mv` into `out/<rt>_report_chunk<old>_archive/`), never deleted. The same applies to `WORK/<rt>/report_*`: stage2_report.py only relinks the listed runs into `scan/` and BM.report globs `*.npz` there, so stale links from a previous layout would join the chunk.
This applies at every change of `FS_STAGE2_CHUNK`, including going back from chunk 1 to chunk 2 (a `report_<K>` left from chunk 1 has a manifest, so the
chunk-2 job K would skip itself and keep the 1-run rows):

```bash
V=<FS_VOLATILE>/<FS_TAG>; A=$V/archive_stage2_chunk1
for rt in 2p24GeV_H2 3p49GeV_H2; do
  mkdir -p $A/out/$rt $A/work/$rt
  mv $V/out/$rt/report_* $A/out/$rt/ 2>/dev/null; mv $V/work/$rt/report_* $A/work/$rt/ 2>/dev/null
done
ls -d $V/out/*/report_* $V/work/*/report_* 2>/dev/null | grep -E '2p24|3p49'   # nothing left
```

```
swif2 cancel farm_report_<rt>_<tag> -delete          # deletes the failed stage-2 workflow; the name can then be re-used
# raise FS_RAM_STAGE2 in farm_config.sh
python3 submit/make_workflow.py --rt <rt> --stage 2  # writes submit/generated/<tag>/swif2_report_<rt>_<tag>.sh and runs it (add-job per chunk, then swif2 run); --dry-run only writes it
```

Do not also run the generated script or `swif2 run` by hand: without `--dry-run` the generator has already run them, and a second add-job submits every chunk twice. `swif2 retry-jobs` keeps the RAM stored with the old add-job (4000MB for this workflow), so it does not fix this: regenerate.
