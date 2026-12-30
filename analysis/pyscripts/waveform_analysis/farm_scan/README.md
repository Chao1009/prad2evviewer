# farm_scan

Full-data scan of the good-run lists on the JLab ifarm (plan: `notes/plan_farm_scan_20261219.md`). One swif2 job per run reads
N_s = 10 evenly spaced splits from tape and writes small reductions (no plots on the farm); the Mac merges, fits and plots.
Step-by-step instructions: **[HOWTORUN.md](HOWTORUN.md)**.

## What runs where

| where | what | code |
|---|---|---|
| ifarm, per run | PR exotic scan, RF dump and BM scan per split (`FS_CORES` = 4 in parallel; BM merged per run), control-v3 report, reductions -> `out/<rt>/run_<run>/` | `job/farm_job.sh` -> `job/reduce_run.py`, `job/red_{pileup,energy,time}.py` |
| ifarm, per run type | stage-2 energy report over all runs in chunks of 5 (D13) | `job/farm_stage2.sh` -> `job/stage2_report.py` |
| ifarm, by hand | setup, smoke test, generate/submit/monitor | `env/setup_ifarm.sh`, `smoke_test.sh`, `submit/*` |
| Mac | fetch `out/`, merge, fits, rates, plots, farm-vs-local checks | `submit/fetch_outputs.sh`, `local/*.py` |

The job imports the analysis code unchanged (`pileup_rates.py` with `PILEUP_EXOTIC=1`, `energy_resolution_benchmark.py`, the
`exotic_events` helpers, `rf_time_dump.py`, `cluster_time/ct_common.py`, `timing_states/ts_common.py`); farm_scan sets no cut.
Configuration: `farm_config.sh` (SET_ME keys refuse submission). Run lists: `runlists/` (provenance headers; `make_runlists.py`
regenerates them from the xls on the Mac). Every output file carries a header with run, splits, N_s, run-list name and sha256,
git hash and code versions; a rerun skips finished steps, and `manifest.json` (written last) marks a complete job.

## Outputs per run (`out/<rt>/run_<run>/`, about 0.3 MB)

`energy_mod.npz` / `energy_run.tsv` (per-module corrected-energy histograms; per-split Table 21 rows, run mean +- SE, per-module
mu/sigma), `time_mod.npz` / `time_run.tsv` (per-module RF-residual histograms, all and e-p; sigma_core per run and split, P_meas),
`pileup_mod.npz` (per module: kept, k = 1..6, f1-f5, cut pile-up, P12 slices, saturation, bad/truncated, pedestal and noise
reference sums, dead splits), `events.tsv` (per-split event counters and wall seconds), `manifest.json`. Hit-level files and
`candidates.npz` stay in `work/` on /volatile (about 0.8 GB per run).

## Cost (measured on the Mac, 2026-12-19)

Per split, one core, with 16 jobs sharing 18 cores: PR scan 590 / 860 / 970 s, BM scan 370 / 420 / 350 s, RF dump 5 s at 0.73 /
2.24 / 3.49 GeV; per run: report 35-90 s and reductions 10-140 s. Unloaded (24590): PR 317 s, BM 163 s per split. Splits are
about 2.1 GB of tape each. Estimate for N_s = 10 (runs after the `old_window` skip):

| run type | runs | CPU-h | wall per job | tape read | /volatile work | out/ |
|---|---|---|---|---|---|---|
| 0p73GeV_H2 | 23 | 63 | 2.7 h | 0.48 TB | 18 GB | 7 MB |
| 2p24GeV_H2 | 56 | 204 | 3.6 h | 1.18 TB | 45 GB | 17 MB |
| 3p49GeV_H2 | 89 | 330 | 3.7 h | 1.87 TB | 71 GB | 27 MB |
| empty_0p73 | 6 | 16 | 2.7 h | 0.13 TB | 5 GB | 2 MB |
| empty_2p24 | 0 | 0 | - | - | - | - |
| empty_3p49 | 31 | 115 | 3.7 h | 0.65 TB | 25 GB | 9 MB |
| total | 205 | 730 | | 4.3 TB | 165 GB | 62 MB |

The empty-target rows assume the H2 cost per split (same split size). Stage 2 adds about 10 min per chunk of 5 runs.
The wall per job above is the 2026-12-19 one-core layout. Since 2026-12-25 a stage-1 job requests `-cores 4 -ram 13000MB -disk 30GB -time 5h`
and runs 4 splits at a time in every scan step, the BM scan included (bit-identical outputs; CPU-h unchanged up to the hot-loop gain):
`CHANGES_20261225.md` has the per-change timings, the resource derivation and what to confirm on ifarm.

v4 energy chain: the jobs stay on the v3 default. `stage2_report.py --chain v4` and `local/fit_energy.py --chain v4` apply the v4 calibration
(`energy_resolution/v4`: per-ring nonlinearity, LMS correction at 2.24 GeV H2) to the stage-2 energy rows only, written as `report_<K>_v4` and `*_v4` tables so
v3 and v4 rows coexist; Ta rows are always v3. `compare_farm_local.py v4` checks them against the BM v4 report and `v4_calibration_20261219.tsv`. HOWTORUN.md steps 6 and 8.

Local tools (`local/`): `fit_energy.py --stage2-table` writes only the stage-2 Table 21 (`table21_stage2`); `--allow-mixed-provenance` (all local tools) accepts reruns and chunks made by another commit or runlist version, recording them in the header (`mixed_provenance`); `table21` run rows carry the manifest `calib` flags (the job `energy_module` sums leave those runs out) and `scan_summary.py` excludes poscorr-skipped runs from the resolution fits and runs without a time sample from the timing tables (`notes_<date>.txt`).

### Per-module spectra (`local/module_spectra.py`)

`module_spectra.py --rt <rt> --in-dir out/local_pass1_<tag>_<rt>_<N>runs [--tree out/pass1_20261219] [--date YYYYMMDD] [--axis-majority] [--allow-mixed-provenance]`
writes `module_spectra_<rt>_<date>.pdf` into the products directory: a cover page (run set, fit definitions, colour code, counts of failed and excluded
modules), then A4 pages of 4 x 6 panels ordered by module number, energy pages first and time pages after. Energy panel: the run-summed out-of-sample
histogram of x = E - E'_M that `fit_energy.py` fits (`res_pct_oos`), Crystal Ball overlaid, mu_x, sigma/mu with error and chi2/ndf. Time panel: the e-p RF
residual with the `fit_time.py` core Gaussian, sigma_t with error. The fits are the tables' own functions (`cb_single`, `gauss_core`), the run set comes from
the table header and each panel number is checked against the table entry (cover page; `--strict` exits 1 on a difference). Modules without events are counted,
not drawn; red frames mark failed or excluded fits, grey frames empty ones. About 15 s per energy, about 1.2 MB, 18 pages. Needs `prad2py` on `PYTHONPATH`.

## Not in git, needed at runtime

`waveform_analysis/pulse_templates/<rt>/templates_<rt>.npz` (gitignored `*.npz`): copy them to the clone once (HOWTORUN step 1).
The `prad2py` bindings are built on the farm by `env/setup_ifarm.sh`.

## Tests

`cd analysis/pyscripts && source setup_env.sh && python3 -m pytest -q waveform_analysis/farm_scan/tests` (the slow tests skip when
the local evio, scans or reference outputs are absent).
