# waveform_timing

Quality of the waveform-method time fit on e-p PbWO4 pulses: chi2/dof of the matched-filter template fit that gives the PbWO4 hit
time (energy_resolution_benchmark.py scan; red_time and cluster_time use that time), with good (chi2/dof < 3) and bad example
waveforms per H2 beam energy.  Run from `analysis/pyscripts` after `source setup_env.sh`.

```bash
python3 waveform_analysis/waveform_timing/wf_chi2_samples.py fit            # a few minutes per energy
python3 waveform_analysis/waveform_timing/wf_chi2_samples.py report         # about 20 s
python3 -m pytest waveform_analysis/waveform_timing/test_wf_chi2_samples.py -q
```

- `fit [<run type> ...]` takes one local EVIO split per energy (0p73GeV_H2: 24590 split 10, 2p24GeV_H2: 25228 split 50,
  3p49GeV_H2: 24698 split 50; `RUNS`) and every e-p cluster of the split from the cluster_time e-p selection (`ct_common.ep_mask`
  on the cached tables under `output/cluster_time/`), joined to the BM report dump for energies and members (checked: seed is the
  highest-energy member, window and Moller cuts hold).  It refits the seed waveform of every cluster (the e-p pulse) and the other
  PbWO4 members of the first `N_MEMBER_CLUSTERS` (800) clusters with the BM matched filter and the run type's template bank, and
  writes `output/waveform_timing/fits_<run type>.npz` (gitignored).  Needs prad2py, the BM scans under
  `output/energy_resolution/scan/` and the e-p report dumps under `output/cluster_time/ep_report/`.
- `report [--members]` writes `wf_chi2_samples_ep_seed_<date>.pdf` (cover with the selection in full, cut flow, checks, files and
  events; per energy the chi2/dof distribution of the seed pulses and up to 100 good and 100 bad examples drawn with a fixed
  seed, 20 per page, each panel with E_cl, E', the window check, seed module, E_seed/E_cl, fit, time, amplitude and chi2/dof) and
  `results_<date>.md` (the numbers; sections from `## Observations` on are hand-written and kept on a rerun).  `--members` adds
  the page sets of all PbWO4 members of the member clusters (`..._members.pdf`).

Fit, chi2/dof and dof (N_window - 2 k - 1), the selection and the bad-fit categories are defined in the script's docstring.
Results of 2026-12-30: `results_20261230.md`, `wf_chi2_samples_ep_seed_20261230.pdf` (seed pulses); the first version,
all cluster members, is `wf_chi2_samples_20261230.pdf` (superseded, kept).
