# Hamdi et al. (NPS): energy-dependent intrinsic time resolution (Fig. 11, Eq. 11)

Scope: identify the "JINST paper by Wassim Hamdi" the user cites, and extract Fig. 11, Eq. 11,
the timing method and energy binning, so that an equivalent sigma_t(E) can be built for PRad-II HyCal.
Researched 2026-12-30 from the local PDF (text extraction + page-7 render) and one web search.

## 1. Citation (verified)
- W. Hamdi et al. (NPS Collaboration), "Intrinsic energy and time resolution of the Jefferson Lab
  Hall C Neutral Particle Spectrometer", **Nucl. Instrum. Meth. A 1086 (2026) 171323**,
  DOI 10.1016/j.nima.2026.171323 (received 15 Jan 2026, online 29 Jan 2026).
- **Not JINST.** The PDF masthead reads "Nuclear Inst. and Methods in Physics Research, A", and its
  Fig. 11 / Eq. (11) match the user's description exactly. A web search found no JINST paper by Hamdi.
  Earlier project notes record that no arXiv version exists (docs/prior_art_citations.md:568, :751).
- Local PDF: `/Users/jingyi.zhou/research/PRad-II/Waveform_Wassim/1-s2.0-S0168900226000495-main.pdf`
  (Sec. 4.2 and Figs. 10–11 are on p. 7). Precursor slide deck: `.../Waveform_Wassim/Waveform_Analysis.pdf`.

## 2. Fig. 11 and Eq. 11 (verified, p. 7)
- Caption: "Intrinsic time resolution sigma_t(E) as a function of energy. The different marker
  colors correspond to two different elastic scattering settings. The dotted red curve represents
  the parametrization from Eq. (11)."
- Axes (from the render): log-log; x = "Energy (GeV)", 10^-2 to ~3 GeV; y = sigma_t (ns), ~0.05 to >=3 ns (top cropped in render).
  Data sets: "Elastic setting 1" (blue up-triangles), "Elastic setting 2" (green down-triangles);
  about 20 bins per setting from ~0.012 to ~2.5 GeV; the two settings overlap within markers.
- Equation, verbatim: `σ_t(E) = (0.112 ns)[E/(1 GeV)]^−0.845.   (11)`
  Fit range stated: "follows a power law between 50 MeV and 700 MeV". **No parameter uncertainties,
  no chi2, no quadrature terms are printed.**
- Text values: sigma_t > 1 ns at the lowest energies (~10 MeV), < 1 ns above 70 MeV, < 200 ps above
  500 MeV. Inference from the render: above ~0.7 GeV the points flatten (~0.13 ns at 1 GeV,
  ~0.08 ns at 2.5 GeV) and lie well above the extrapolated power law, i.e. a constant term the
  pure power law omits; the paper does not discuss it.

## 3. Method and binning (verified, Secs. 3.1–3.3, 4.2)
- Pulse time: per-channel reference shape (clean elastic pulses, normalised to 1 mV, cubic-spline
  interpolated over 110 samples = 440 ns); an 11-sample matched filter finds the pulses; then a fit
  of the whole waveform with a superposition of reference shapes (free: baseline, A_i, t_i).
- Corrected time t_corr = t_raw + t_offset(channel) + t_HMS (Eq. 2); offsets from Gaussian fits of
  the coincidence peak; start time from the HMS hodoscope (~200 ps). The intrinsic method cancels
  the reference, because it uses only differences between blocks.
- Intrinsic resolution: all block pairs **within the same cluster** (5x5 around a seed; blocks pass
  |t_corr| < 5 sigma_i and a 1 mV threshold, about 10 MeV); Delta_t = t1 - t2; Gaussian + constant fit;
  **sigma_t(E) = sigma_Delta_t / sqrt(2)** (assumes equal, independent contributions).
- Energy axis = **per-block deposited energy E_i = C_i A_i** (calibrated amplitude, not cluster
  energy). Bins are "narrow energy intervals, each with comparable statistics", and **both blocks of
  a pair lie in the same bin** (Fig. 10: "both pulses have an energy between 650 and 800 MeV").
- Data: elastic H(e,e'p) with the electron in NPS and the proton in HMS; Fig. 11 uses 2 of the 9
  settings (Table 1; which two is not stated).

## 4. Other items worth replicating
- Fig. 10: example Delta_t histogram (650–800 MeV) with a Gaussian + constant fit.
- Fig. 6: coincidence time for amplitude > 50 mV (~> 500 MeV); multi-Gaussian with common sigma,
  2 ns spacing (beam bunches), sigma = 0.35 ns. The analogue in PRad-II would use the RF reference.
- No timing-vs-amplitude (walk) figure in the paper. The "noise/stochastic/constant decomposition
  left to future work" refers to the **energy** resolution (Sec. 4.1), not to sigma_t. The note in
  `/Users/L00338853/work/PRad/waveform_analysis/docs/references_summary.md` (§A, last bullet)
  misattributes it to sigma_t(E); so does `docs/prior_art_citations.md:582-583`.

## Prior work in this project (verified)
- `/Users/L00338853/work/PRad/waveform_analysis/reports/timing_phase2_2026-08-21.md`: NPS-style
  neighbour-pair study on run 025308 (`pipeline/timing_study.C`), binned in **ADC amplitude of the
  fainter hit**, not energy: sigma_t = sqrt(a^2/A + b^2), a = 0.353 ns, b = 0.535 ns (floor-limited).
  `/Users/L00338853/work/PRad/waveform_analysis/reports/energy_calib_2026-08-21.md:60-72` already put
  that curve on an energy axis with a single global 1.29 MeV/ADC scale (still min-amplitude binning):
  sigma_t 0.85 -> 0.72 ns over ~300-700 MeV, 2.7-9.3x above Eq. (11); figure
  `out_studies/timing_wide2/fig_timing_vs_energy_nps.png`. Not yet done: per-module calibration,
  same-bin pairing, and the ~10-300 MeV range.
  A `pairs` tree (3.46M rows) in `out_studies/timing_wide2/prad_025308_timing.root` permits rebinning
  without a rescan.

## Inferences / recommendations
- To match Fig. 11: convert each pulse to deposited energy with the per-module calibration (farm_scan
  Moller-peak gains), require both hits of a same-cluster pair in the same E bin (equal-statistics
  bins, ~10 MeV to a few GeV), fit Gaussian + constant, divide by sqrt(2), and plot log-log. Fit both
  Eq. (11) over 50–700 MeV for a direct comparison, and sigma_t = a/E ⊕ b/sqrt(E) ⊕ c over the full range,
  since NPS's own data show a floor above 0.7 GeV.
- Same-bin pairing differs from the earlier "bin by min(a1,a2)" choice; they are not directly
  comparable, and same-bin pairing starves the high-E bins (two blocks at > 1 GeV in one cluster are rare).

## Risks, gaps
- Exact axis tick values and point values were read from a render: approximate only.
- The user said "JINST". If a separate JINST paper by Hamdi exists, it was not found (one standard web
  search; the result named no journal). Confirm with the user that the NIM A paper is the intended one.
- HyCal PbWO4 (PRad-II, fADC250 4 ns sampling) gave a 0.535 ns floor in amplitude bins, far above
  NPS's ~0.1 ns. The E-binned curve may therefore flatten much earlier than NPS's.
