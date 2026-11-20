# Open questions and pending items (as of 2026-11-11, end of day) — reviewed 2026-11-19

State of the code: everything under `waveform_analysis/` and `crosstalk_study/` is standalone,
untracked and uncommitted (also `mf_pulse.py` and `notes/PbWO4_energy_resolution_20261108.md`).
Nothing has been committed all week. [done 2026-11-18: committed in 0e031ef (2026-11-12), 4b8c1af and ab544bf (2026-11-18); `mf_pulse.py` and `notes/PbWO4_energy_resolution_20261108.md` are tracked; large data files stay uncommitted by convention]

## Running / just launched (results not yet read)
> Reviewed 2026-11-19: 2 answered/done, 0 superseded, 0 still open (open ones collected in notes/open_questions_20261119.md).

1. Energy benchmark comparison with the old chain (`benchmark_hycal_timing_test_20261021.py`): [done 2026-11-11: item 3a below (old chain on run 25320 gives 2.015 %, new 2.004 %)]
   reference numbers from the notes, item-by-item difference table, old chain rerun on run 25320
   (gain refinement off, position correction off) for an apples-to-apples number.
2. Time-gate scan of the benchmark, 2–24 ns in 0.5 ns steps (report-only rerun on the existing [done 2026-11-12: item 3e below (45 gates); later calibrated-gate scan notes/plan_energy_resolution_improvement_20261112.md Log 2026-11-13 "calibrated-time gate scan"]
   scans); driver `run_energy_resolution.sh`, `GATES` line.

## Energy resolution benchmark (`waveform_analysis/energy_resolution_benchmark.py`)
> Reviewed 2026-11-19: 7 answered/done, 2 superseded, 1 still open (open ones collected in notes/open_questions_20261119.md).

3. Resolutions are worse than the previous studies (2.24 GeV: 2.004 % legacy; run 25320 alone gave [answered 2026-11-13: notes/plan_energy_resolution_improvement_20261112.md Log 2026-11-13 P1 "Møller rejection worse"; gains and position correction in control v3, waveform_analysis/energy_resolution/improvement/P1_reconcile.md]
   1.959 % yesterday before the 10 ADC hit threshold, the 1 sigma baseline clip, the noise
   reference and the sigma(t, A) scaling). Suspects, in order: per-crystal gain refinement and the
   position correction are not implemented (parked as a later package because the reference
   output trees were deleted); no amplitude correction f(A) (energy scale +0.6 %); the hit
   threshold; the baseline clip. Decide what to add after item 1 reports.
   11-11 late: per-crystal gains (on by default, `GAIN_REFINE`) and the position correction added to
   `report` (gate 8/12/16 check, scratch output): legacy sigma/E CB none -> gains + position 2.004 ->
   1.878 % (2.24 GeV H2; 25320 alone 1.894 %), 2.320 -> 1.700 % (3.49), 3.744 -> 3.385 % (0.73), 2.408 ->
   2.132 % (Ta); mu/E' - 1 after the gains -0.01 to +0.14 %; still above the 11-05 reference (1.794 /
   1.591 % at 2.24 / 3.49 GeV, with Moller rejection). The X17 runs need a rescan (new physics-any gate).
4. Energy scale sits 2–4 % high in every run type (mu/E' - 1): calibration basis / amplitude [answered 2026-11-12: item 3e below "Energy scale within +-0.2 %" after gains and position correction]
   correction, not a pulse-chain effect.
5. At 0.73 GeV the Gaussian +-2 sigma width (8–10 %) disagrees with the Crystal Ball (3.7 %): the [open 2026-11-19 -> notes/open_questions_20261119.md]
   Gaussian fit is unstable there; check the fit range.
6. The benchmark's hit list has no clipped-sample count and no chi-squared, so the saturated [answered 2026-11-13: waveform_analysis/energy_resolution/improvement/P5_budget.md row "LMS drift, clipping, saturation" (measured null, 0.014 % of clusters)]
   (>= 3 clipped samples) and bad-fit (chi-squared per degree of freedom > 1000) exclusions of the
   pile-up study are not applied there yet: a scan-level change.
7. Benchmark has no 10 ADC hit floor (hits down to the matched filter's own 5 ADC); decided to [superseded 2026-11-14: notes/plan_energy_resolution_improvement_20261112.md Log 2026-11-13 P12 "threshold = TET 10 ADC" and Log 2026-11-14 "P16 below-threshold correction adopted"]
   leave it, revisit if the Moller-energy clusters need it.

3a. Comparison result (2026-11-11 night): old chain on run 25320 with the same selection [answered 2026-11-13: notes/plan_energy_resolution_improvement_20261112.md Log 2026-11-13 P1 "res_cb 1.882"; waveform_analysis/energy_resolution/improvement/P1_reconcile.md names the residual 0.088 pp]
    (no gains, no position correction, no Moller rejection) gives 2.015 +- 0.009 %, new chain
    2.004 %: the pulse chain is equivalent. The 1.794 % reference had gains + position correction
    + Moller rejection. Gap decomposition at 2.24 GeV: gains ~ +0.18 pp, position correction
    ~ +0.05 pp (+0.14 pp at 3.49 GeV), Moller rejection -0.01 pp. Both corrections being added
    (gains enabled, replacing f(A)); evidence /tmp/sup-bench/research-energy-resolution-gap.md.
3b. X17 benchmark scans are starved (55-90 k events per run vs ~1 M for H2): the benchmark gates [done 2026-11-12: item 3e below "X17 gate fixed: 2.52 M of 2.54 M X17 events now used"]
    on the exact physics bit 0x100 while X17 triggers on other physics bits (template extraction
    uses "physics-any" for X17). Make the gate run-type dependent, rescan the three X17 runs.
3c. 3.49 GeV: run 24937 (4 splits) yields no usable modules in the benchmark; runs 24698 and [answered 2026-11-13: notes/plan_energy_resolution_improvement_20261112.md Log 2026-11-13 "run 24937 dropped from D4"; control v3 drops it]
    24911 differ by 2.3 % in peak position (gain epoch, absorbed by the gain refinement); the
    reference used the old runs 24386/24503/24512, so the numbers are not directly comparable.
3d. Non-linearity per-member correction (`--nl-members on` in the old chain) matters only at [answered 2026-11-13: notes/plan_energy_resolution_improvement_20261112.md Log 2026-11-13 P1 "NL worse at 3.49"; NL stays OFF in control v3]
    0.73 and 3.49 GeV (June7 calibration file).  The new script's clusterer already applied it
    (HyCalCluster non_linear_corr is on by default; no separate per-member step is missing); since
    2026-11-12 the `NONLINEAR` switch and the arms of `report` show its effect, and `MOLLER_REJECT`
    adds the old chain's kinematic Moller rejection.

3e. Full benchmark rerun (2026-11-12 02:38, X17 gate fixed: 2.52 M of 2.54 M X17 events now [superseded 2026-11-14: control v3 numbers in waveform_analysis/energy_resolution/improvement/control_phase2_v3.md (.supervisor/memory/decisions/2026-11-14-control-v3-is-the-energy-resolution-chain.md)]
    used; gains + position correction; 45 gates): Crystal Ball sigma/E, both corrections,
    legacy -> best gate: 0.73 GeV 3.385 -> 3.351 % (12.5 ns); 2.24 GeV 1.878 -> 1.857 % (15.5 ns);
    3.49 GeV 1.700 -> 1.679 % (20.5 ns, but yield 96.9 %); X17 2.364 -> 2.087 % (7.5 ns, yield
    107 %). Energy scale within +-0.2 % (legacy); the gated arms shift mu by +0.1 to -0.5 %.
    Caveats: yield is reported for the uncorrected arm only; "best gate" = minimum sigma/E, no
    significance test; the remaining gap to the old references (1.794 / 1.591 %) is the Moller
    rejection, not applied here.

## Pile-up study (`waveform_analysis/pileup_analysis/`)
> Reviewed 2026-11-19: 1 answered/done, 2 superseded, 3 still open (open ones collected in notes/open_questions_20261119.md).

8. The free-baseline offset hits the +-1 sigma clip for 13–24 % of channels (expected ~16 % from [superseded 2026-11-17: notes/plan_pileup_fit_validation_20261116.md Log 2026-11-17 "BASE_SLOPE and CLIP_SINGLE stay off, flags are event markers only" (f1 baseline flag defined in the exotic study)]
   statistics, so partly real offsets, e.g. tails of pulses before the window); a flag instead of
   a clip may be the better treatment. Map of the clipped fraction not yet looked at.
9. H2 cut rates (0.96 / 0.55 / 0.28 %) are upper limits: the surviving extras sit 10–14 ns after [open 2026-11-19 -> notes/open_questions_20261119.md]
   the main pulse with r just above 0.1, the tail of the pulse-to-pulse shape fluctuation.
10. Synthetic efficiency at r = 0.05 is 52–82 % at |dt| = 12 ns and 0 at 8 ns (per-pulse 5 sigma [open 2026-11-19 -> notes/open_questions_20261119.md]
    significance); r = 0.1 at +8 ns is 77 %. Accepted for now; quote 12 ns as the first resolved
    gap for small secondaries.
11. W335 (0.73 GeV runs 24590/24603) is a ringing channel: dead-list candidate for those runs [answered 2026-11-19: .supervisor/memory/facts/2026-11-19-w335-watch-list-module-for-ifarm-scans.md (watch-list, no masking, not a dead-list entry)]
    (database edit, user decision pending).
12. X17 beam-hole ring: 9 % truncated main pulses, 1.2 % bad waveforms (W527/W528/W563); the [superseded 2026-11-18: .supervisor/memory/decisions/2026-11-18-exotic-waveforms-study-2026-11-17-18.md (f5 saturation flag, V3 veto, per-module rates in waveform_analysis/pileup_analysis/exotic_events/exotic_P4_module_rates_20261117.pdf)]
    hot_modules.pdf ring example with chi-squared 839 (saturated pulse at 330 ns) — now excluded
    by the saturation flag; worth a look at what remains.
13. The generator shares one smear realisation between main and secondary pulse (the secondary's [open 2026-11-19 -> notes/open_questions_20261119.md]
    relative scatter is that of A1, not A2); the matched filter is conservative on the secondary.

## Templates (`waveform_analysis/template_extract.py`, `pulse_templates/`)
> Reviewed 2026-11-19: 2 answered/done, 0 superseded, 4 still open (open ones collected in notes/open_questions_20261119.md).

14. Pool selection order (elastic >= 20 -> general 200–1000 ADC band >= 20 -> small elastic -> [open 2026-11-19 -> notes/open_questions_20261119.md]
    single largest -> run-type average) "still needs some thought" (user). Measured effect: pools
    change the fall time by ~1 ns and the 20–45 ns flank by <= 1–2 % of peak; rise time unchanged;
    the user accepts a 1 % difference for now.
15. Single-pulse templates (50 / 5 / 29 / 118 modules per run type) are noisy by construction; the [open 2026-11-19 -> notes/open_questions_20261119.md]
    run-type average would be smoother for those.
16. Borrowed sigma(t) for ~500 outer modules at 0.73 GeV and X17 (fewer than 50 band pulses): [open 2026-11-19 -> notes/open_questions_20261119.md]
    data-limited.
17. The 4 ns shoulder in W493/W661/W663/W664 is real (confirmed by the sample-phase split); the [answered 2026-11-11: confirmed real by the sample-phase split; wiggle check documented in waveform_analysis/pulse_templates/README.md step 5]
    wiggle check is skipped for pools >= 100.
18. Per-pulse rise time on raw 4 ns samples is 6.6 ns vs 5.35 ns for the template (sampling [answered 2026-11-11: sampling effect, jitter maps documented in waveform_analysis/pulse_templates/README.md (templates_<RT>.pdf)]
    interpolation); the rise/fall jitter maps carry that effect.
19. A full critic review of the final `template_extract.py` has not been run (each step was [open 2026-11-19 -> notes/open_questions_20261119.md]
    reviewed lightly); a last concision pass before freezing/committing.

## Cross-talk study (`crosstalk_study/`)
> Reviewed 2026-11-19: 0 answered/done, 1 superseded, 6 still open (open ones collected in notes/open_questions_20261119.md).

20. Established: the late component (constant-fraction time lagging the matched-filter onset by [open 2026-11-19 -> notes/open_questions_20261119.md]
    > 8 ns) is an induced signal from the electronically adjacent digitizer channel (same crate
    and slot, channel +-1), ~1.1–1.3 % of the aggressor, peaking ~20 ns after its onset, ~15 ns
    wide; two boards (crate 2 slot 5, crate 4 slot 8) carry 33–40 % of late hits with fixed
    partner pairs on a crate-3 board (W667<-W664, W693<-W661, W761<-W729, W829<-W797,
    W660<-W662): coupling upstream of the digitizers (cables/patch panel), inferred, not tested.
21. 24–40 % of late hits have no identified partner: a full partner scan over all module pairs, [open 2026-11-19 -> notes/open_questions_20261119.md]
    then check the pairs against the cable/patch-panel map.
22. Possible veto for the analysis: partner (adjacent digitizer channel) > ~500 ADC and victim [open 2026-11-19 -> notes/open_questions_20261119.md]
    delay 10–19 ns; affects 10–20 ADC hits and isolated 10–100 MeV clusters, not elastic seeds.
23. The 10–50 MeV seed chi-squared second population at 2.24 / 3.49 GeV (2.7 / 6.6 % of seeds, [open 2026-11-19 -> notes/open_questions_20261119.md]
    4–5 ns late, adjacent channel firing 3–4x more often) matches the cross-talk signature; raw
    waveforms of these seeds next to their adjacent channel would confirm it.
24. The two one-off analyses (`seed_chi2_two_peaks_10_50MeV.*`, `late_component.*`) are not [open 2026-11-19 -> notes/open_questions_20261119.md] (crosstalk_study/README.md only labels both as one-off analyses; the fold-in decision was never taken)
    produced by `crosstalk_study.py`; fold them in if they should be reproducible.
25. Slices above the beam energy (few hundred entries, chi-squared 6–135) are artefacts; add a [open 2026-11-19 -> notes/open_questions_20261119.md]
    cut or a note in the figure.
26. The lone-channel veto is nearly inert at the 10 ADC threshold (2 085 / 10 490 / 20 438 / 3 [superseded 2026-11-15: waveform_analysis/pileup_analysis/pileup_multiplicity.py:228 "no lone-channel / array-wide-event veto"; burst channels now flagged by the exotic flags f1-f5]
    channels per run type); the burst modules are now caught by other flags — check that the
    hot-module list no longer needs it.

## Reference

- Beam hole = 2x2 PbWO4 positions (rows 17-18, cols 17-18 of the 34x34 grid).
  Ring 1 (12): W526 W527 W528 W529 W560 W563 W594 W597 W628 W629 W630 W631.
  Ring 2 (20): W491-W496, W525, W530, W559, W564, W593, W598, W627, W632, W661-W666.
  No dead module in either ring (source: database/hycal_map.json, general.json).

## Other
> Reviewed 2026-11-19: 1 answered/done, 0 superseded, 2 still open (open ones collected in notes/open_questions_20261119.md).

27. time_study/ rebuild parked (its inputs `output/module_timing_20261030` were deleted). [open 2026-11-19 -> notes/open_questions_20261119.md]
28. Cleanup block of 2026-11-11 evening (scratch dirs under /tmp/sup-*, `output/*_prev*`, [open 2026-11-19 -> notes/open_questions_20261119.md]
    chain scripts and watch logs) not yet run.
29. Commit everything (user to say when). [done 2026-11-18: commits 0e031ef (2026-11-12), 4b8c1af, ab544bf, 7b1a34c (2026-11-18); large data files stay uncommitted by .supervisor/memory/conventions/2026-11-19-git-never-commits-large-data-files.md]
