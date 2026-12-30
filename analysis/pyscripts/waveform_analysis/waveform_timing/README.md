# waveform_timing

Quality of the waveform-method time fit on e-p PbWO4 pulses: chi2/dof of the matched-filter template fit that gives the PbWO4 hit
time (energy_resolution_benchmark.py scan; red_time and cluster_time use that time), with good (chi2/dof < 3) and bad example
waveforms per H2 beam energy.  Run from `analysis/pyscripts` after `source setup_env.sh`.

```bash
python3 waveform_analysis/waveform_timing/wf_chi2_samples.py fit            # about 15 min, three energies
python3 waveform_analysis/waveform_timing/wf_chi2_samples.py report         # about 20 s
python3 -m pytest waveform_analysis/waveform_timing/test_wf_chi2_samples.py -q
```

- `fit [--n-clusters N] [<run type> ...]` takes one local EVIO split per energy (0p73GeV_H2: 24590 split 10, 2p24GeV_H2: 25228
  split 50, 3p49GeV_H2: 24698 split 50; `RUNS`), the first N e-p clusters of the split (`N_CLUSTERS`: 4500 at 0.73 GeV, where only about 0.4 % of
  the fits are bad, 800 at 2.24 and 3.49 GeV) from the cluster_time e-p selection
  (`ct_common.ep_mask` on the cached tables under `output/cluster_time/`), and refits every PbWO4 member waveform with the BM matched
  filter and the run type's template bank.  It writes `output/waveform_timing/fits_<run type>.npz` (gitignored).  Needs prad2py,
  the BM scans under `output/energy_resolution/scan/` and the e-p report dumps under `output/cluster_time/ep_report/`.
- `report` writes `wf_chi2_samples_<date>.pdf` (cover with files, events, fit and selection; per energy the chi2/dof distribution
 , 100 good and 100 bad examples drawn with a fixed seed, 20 per page, with the fit, time,
  amplitude and chi2/dof) and `results_<date>.md` (the numbers; its `## Observations` section is hand-written and kept on a rerun).

Fit, chi2/dof and dof (N_window - 2 k - 1), the selection and the bad-fit categories are defined in the script's docstring.
Results of 2026-12-30: `results_20261230.md`, `wf_chi2_samples_20261230.pdf`.
