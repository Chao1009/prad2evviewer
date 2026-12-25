# prad2det — C++ API Reference

Static library that consumes decoded front-end data from
[`prad2dec`](PRAD2DEC_API.md) and produces physics-level outputs:
HyCal per-module hits, GEM strip clusters, 2-D GEM hits, and lab-frame
geometry transforms.

For a high-level usage walkthrough see [`prad2det/README.md`](../prad2det/README.md).
This document is the symbol reference: every public class, struct, free
function, and namespace constant exported by the library.

| Header | Namespace | Public symbols |
|---|---|---|
| [`HyCalSystem.h`](#hycalsystemh) | `fdec` | `HyCalSystem`, `Module`, `ModuleType`, `Sector`, `SectorInfo`, `NeighborInfo`, `DaqAddr`, `LayoutFlag` |
| [`HyCalCluster.h`](#hycalclusterh) | `fdec` | `HyCalCluster`, `ClusterConfig`, `ModuleHit`, `ModuleCluster`, `ClusterHit`, `IClusterProfile`, `SimpleProfile`, `Geant4Profile`, `shower_depth()` |
| `HyCalEnergyBias.h` | `fdec` | `HyCalEnergyBias`, `HyCalEnergyBiasSet`, `SelectHyCalEnergyBiasSet()`, `LoadHyCalEnergyBias()` |
| `HyCalDeadModules.h` | `prad2` | `HyCalDeadModuleSummary`, `ApplyHyCalDeadModules()` |
| `HyCalModuleTable.h` | `prad2` | `HyCalModuleTableStats`, `LoadHyCalModuleTable()`, `ParseHyCalTableNumber()` |
| `HyCalTimeCalib.h` | `prad2` | `HyCalTimeCalibSummary`, `LoadHyCalTimeCalib()` |
| `HyCalTimeCuts.h` | `prad2` | `HyCalTimeCuts`, `LoadHyCalTimeCuts()` |
| `HyCalRfOffsets.h` | `prad2` | `HyCalRfOffsets`, `LoadHyCalRfOffsets()` |
| `RfTime.h` | `prad2` | `RF_PERIOD_NS`, `RF_DIVIDER`, `RF_DIV_NS`, `FoldRfDelta()`, `ClusterDeltaRf()` |
| [`GemSystem.h`](#gemsystemh) | `gem` | `GemSystem`, `DetectorConfig`, `PlaneConfig`, `ApvConfig`, `ApvPedestal`, `ClusterConfig`, `StripHit`, `StripCluster`, `GEMHit`, `MapStrip()`, `MapApvStrips()` |
| [`GemCluster.h`](#gemclusterh) | `gem` | `GemCluster` |
| [`GemPedestal.h`](#gempedestalh) | `gem` | `GemPedestal` |
| [`GemEventJson.h`](#gemeventjsonh) | `gem` | `ZsApvsToJson()`, `DetectorsToJson()` |
| [`GemTracking.h`](#gemtrackingh) | `gem` | `TrackLine`, `SeedLine()`, `FitWeightedLine1D()`, `FitWeightedLine()` |
| [`DetectorTransform.h`](#detectortransformh) | (global) | `DetectorTransform` |
| [`RunInfoConfig.h`](#runinfoconfigh) | `prad2` | `RunConfig`, `LoadRunConfig()`, `WriteRunConfig()` |
| [`PipelineBuilder.h`](#pipelinebuilderh) | `prad2` | `PipelineBuilder`, `Pipeline` |
| [`EventData.h`](#eventdatah) | `prad2` | `RawEventData`, `ReconEventData`, `RawScalerData`, `RawEpicsData`, `ModuleType`, capacity constants |
| [`EventData_io.h`](#eventdata_ioh) | `prad2` | `SetRawWriteBranches`, `SetRawReadBranches`, `SetReconWriteBranches`, `SetReconReadBranches`, `SetScalerWriteBranches`, `SetScalerReadBranches`, `SetEpicsWriteBranches`, `SetEpicsReadBranches`, `FillScalerRow`, `FillEpicsRow`, `RawReadStatus`, `ReconReadStatus` |

---

## `HyCalSystem.h`

`fdec::HyCalSystem` — geometry, calibration, and neighbour lookup for the
HyCal calorimeter. Initialized once from JSON; immutable per event.

### Constants

| Constant | Value | Meaning |
|---|---|---|
| `HYCAL_MAX_MODULES` | 1800 | hard cap on module array (1728 real + margin) |
| `MAX_NEIGHBORS`    | 12   | max cross-sector neighbours per module |
| `PWO_ID0`          | 1000 | PRimEx ID offset for crystal modules (W) |
| `SECTOR_GRID_MAX_CELLS` | 34×34 | sector-grid capacity |

### Enums

| Enum | Values |
|---|---|
| `ModuleType` | `PbGlass=0`, `PbWO4=1`, `LMS=2`, `Veto=3`, `Unknown=-1` |
| `Sector`     | `Center=0`, `Top=1`, `Right=2`, `Bottom=3`, `Left=4`, `Max=5` |
| `LayoutFlag` (bit positions) | `kPbGlass`, `kPbWO4`, `kTransition`, `kInnerBound`, `kOuterBound`, `kDeadModule`, `kDeadNeighbor`, `kSplit`, `kLeakCorr`, `kLeakage` |

Helpers: `set_bit`, `clear_bit`, `test_bit` operate on the packed `Module::flag`.

### Structs

`Module` — one calorimeter cell.

| Field | Description |
|---|---|
| `name`, `id`, `index` | identity (`id` is PRimEx 1..900 G / 1001..2156 W; `index` is contiguous) |
| `type` | `ModuleType` |
| `x`, `y`, `size_x`, `size_y` | geometry (mm) |
| `flag`, `sector`, `row`, `column` | layout |
| `daq` | `DaqAddr{crate, slot, channel}` |
| `cal_factor`, `cal_base_energy`, `cal_non_linear_1`, `cal_non_linear_2` | per-module calibration |
| `time_offset` | per-module time offset (ns); calibrated time = raw time − `time_offset` |
| `neighbors[]`, `neighbor_count` | pre-computed cross-sector neighbours |

Member helpers: `energize(adc)` → MeV (`cal_factor · adc`, 0 for negative ADC; no non-linear term);
`is_pwo4()`, `is_glass()`, `is_hycal()`; `is_neighbor(other, include_corners=true)`.

`SectorInfo` — per-sector geometry. `set_boundary(x1,y1,x2,y2)` /
`get_boundary(...)`.

`NeighborInfo { index, dx, dy, dist }` — quantized neighbour entry.

`DaqAddr { crate, slot, channel }`.

`SectorGrid` — flat 2-D grid for O(1) same-sector neighbour lookup.

### `HyCalSystem` methods

| Method | Description |
|---|---|
| `bool Init(const std::string &map_path)` | Load merged HyCal map JSON (one record per module: `n,t,geo,daq`). Returns `false` on error. |
| `int LoadCalibration(const std::string &calib_path)` | Load `[{name,factor,base_energy,nl1,nl2}, …]`. Returns matched count or `-1`. |
| `int module_count() const` | |
| `const Module &module(int index) const` / `Module &module(int)` | |
| `const Module *module_by_name(const std::string&) const` | |
| `const Module *module_by_id(int primex_id) const` | |
| `const Module *module_by_daq(int crate, int slot, int ch) const` | |
| `double GetCalibConstant(int primex_id) const` | |
| `void SetCalibConstant(int primex_id, double)` | also `SetCalibBaseEnergy`, `SetCalibNonLinearity(id, nl1, nl2 = 0)` |
| `void PrintCalibConstants(const std::string &output_file) const` | |
| `const SectorInfo &sector_info(int s) const` | |
| `int get_sector_id(double x, double y) const` | |
| `void qdist(x1,y1,s1, x2,y2,s2, &dx,&dy) const` / `qdist(m1, m2, &dx,&dy)` | quantized inter-module distance |
| `template<typename Fn> void for_each_neighbor(int idx, bool include_corners, Fn) const` | walks ±1 grid + cross-sector list |
| `void SetPositionResolutionParams(float A, float B, float C)` | |
| `float GetPositionResolutionA/B/C() const` | |
| `float PositionResolution(float energy_mev) const` | σ(E) = √((A/√Eg)² + (B/Eg)² + C²), in mm |
| `void SetEnergyResolutionParams(float A, float B, float C)`, `float GetEnergyResolutionA/B/C() const`, `float EnergyResolution(float energy_mev) const` | energy-resolution model |
| `static int name_to_id(const std::string&)` | |
| `int id_to_index(int id) const` | |
| `static std::string id_to_name(int id)` | |
| `static ModuleType parse_type(const std::string&)` | |

---

## `HyCalCluster.h`

`fdec::HyCalCluster` — Island clustering on top of a `HyCalSystem`.
Algorithm details: `docs/technical_notes/hycal_clustering/`.

### `ClusterConfig`

| Field | Default | Meaning |
|---|---|---|
| `min_module_energy` | 0 MeV | hit threshold |
| `min_center_energy` | 10 MeV | seed threshold |
| `min_cluster_energy`| 50 MeV | total-energy cut |
| `min_cluster_size`  | 1 | minimum hit count |
| `corner_conn`       | false | include diagonal neighbours in grouping |
| `split_iter`        | 6 | shower-split fixed-point iterations |
| `least_split`       | 0.01 | minimum split fraction |
| `log_weight_thres`  | 3.6 | W = max(0, thres + ln(E_i / E_tot)) |
| `non_linear_corr`   | true | apply per-module energy non-linearity correction |
| `energy_bias_correction` | false | apply the beam- and position-dependent PbWO4 energy correction (5x5, 8x8, or 10x10) |
| `bias_corr_interpolation` | false | bilinearly interpolate bias between cell centres within each module; clamp at outermost centres |
| `energy_bias`, `profile` | null | shared `HyCalEnergyBias` tables / cluster profile (`SetConfig` installs a non-null `profile`) |
| `leakage_correction` | false | apply the leakage correction |
| `leakage_iterations` | 6 | |
| `least_leakage_fraction` | 0.01 | |
| `max_leakage_fraction` | 0.30 | |
| `leakage_convergence_rel` | 0.001 | |
| `seed_time_window` | −1 ns | when > 0, multiple pulses per module may be added and a neighbour joins an island only with its largest unconsumed pulse within ±window of the seed; ≤ 0 ignores the time |

### Per-event types

`ModuleHit { index, energy, time }`.

`ModuleCluster { center, hits, energy, energy_square, leakage, flag,
has_leakage_position, leakage_x, leakage_y, leakage_npos }` with `add_hit(h)`.

`ClusterHit { center_id, x, y, energy, time, nblocks, npos, flag,
linear_corr, bias_corr, energy_square, leakage }` — reconstructed cluster
output (`energy_square`: raw module-energy sum in the 5x5 area around the
center; `leakage`: leakage correction in MeV). `linear_corr`
contains only the non-linearity factor and `bias_corr` contains only the
position-dependent energy-bias factor.

`shower_depth(int center_id, float energy_mev)` — shower-max depth (mm)
discriminating PWO4 vs PbGlass via `PWO_ID0`.

### Cluster profile

`IClusterProfile` — abstract interface; one pure virtual
`ProfileValue GetFractionValue(ModuleType, dist, energy)` (`ProfileValue
{ frac, err }`), plus the non-virtual `GetFraction(...)` returning `.frac`.

`SimpleProfile` — analytical fall-off (default).

`Geant4Profile` — tabulated profile read per module type with
`Load(ModuleType, path)`; falls back to `SimpleProfile` for a type without a
table.

### `HyCalCluster` methods

| Method | Description |
|---|---|
| `explicit HyCalCluster(const HyCalSystem &sys)` | |
| `void SetConfig(const ClusterConfig&)` / `const ClusterConfig &GetConfig() const` | |
| `void SetProfile(std::shared_ptr<const IClusterProfile>)` / `void SetProfile(IClusterProfile *prof)` | the raw-pointer overload takes ownership |
| `void Clear()` | |
| `void AddHit(int module_index, float energy, float time)` | |
| `void FormClusters()` | |
| `void ReconstructHits(std::vector<ClusterHit> &out) const` | |
| `void ReconstructMatched(std::vector<RecoResult> &out) const` | pairs `{const ModuleCluster*, ClusterHit}` for clusters passing thresholds |
| `const std::vector<ModuleCluster> &GetClusters() const` | |

Non-copyable (owns the profile pointer).

`SPLIT_MAX_HITS = 100`, `SPLIT_MAX_MAXIMA = 10`, `SplitContainer` —
internal split buffers, exposed for embedding.

---

## `GemSystem.h`

`gem::GemSystem` — GEM detector hierarchy and the per-event chain
(pedestal subtraction → common-mode → ZS → strip mapping). Auto-detects
full-readout vs online-ZS data per APV.

### Per-event types

`StripHit { strip, charge, max_timebin, position, cross_talk, ts_adc }`.

`StripCluster { position, peak_charge, total_charge, max_timebin,
cross_talk, hits, seed_time, seed_peak_adc, seed_sum_adc, max_strip_dt,
min_ts_corr, ts_adc_sum }` — see comment in header about value-init importance.
The last six are SBS-style quality variables filled by
`GemCluster::FormClusters` for every cluster (seed = first strip with the
max `charge`; `NaN` = undefined):

| Field | |
|---|---|
| `seed_time` | `StripMeanTime` of the seed strip (ns) |
| `seed_peak_adc` | max `ts_adc` of the seed strip (equals `peak_charge` when strip `charge` = max sample, as on every PRad path; SBS naming) |
| `seed_sum_adc` | sum of the seed's `ts_adc`, all samples |
| `max_strip_dt` | max over non-seed strips of \|t_i − seed_time\| (ns); `NaN` for 1-strip clusters |
| `min_ts_corr` | min over non-seed strips of `TimeSampleCorrelation(seed, i)`; `NaN` for 1-strip clusters |
| `ts_adc_sum` | cluster-summed samples `Σ_i w_i·ts_adc_i[s]`, `w_i = charge_i / max ts_adc_i` (1, or ½ for the valley strip `splitCluster` halved; 1 without a positive sample); empty if the strips have no samples or differ in count |

`GEMHit { x, y, z, det_id, x_charge, y_charge, x_peak, y_peak,
x_max_timebin, y_max_timebin, x_size, y_size, x_time, y_time, time_diff,
adc_asym, x_max_strip_dt, y_max_strip_dt, x_min_ts_corr, y_min_ts_corr,
xy_ts_corr }`.
The quality fields are filled in both match modes: `x_time`/`y_time` =
cluster `seed_time`, `time_diff = x_time − y_time` (signed ns),
`adc_asym = (x_peak − y_peak)/(x_peak + y_peak)` (signed, `NaN` if the sum
≤ 0; its magnitude is what `match_adc_asymmetry` cuts),
`xy_ts_corr = TimeSampleCorrelation(X ts_adc_sum, Y ts_adc_sum)` (the X/Y
cluster time-sample correlation ρ_cl, SBS-offline `corrcoeff_clust`; what
`match_ts_corr_min` cuts), the rest copied from the X / Y cluster.

### Configuration types

`ApvPedestal { offset = 0, noise = 5000 }` (large default ⇒ no hits until calibrated).

`ApvConfig` — DAQ address (`crate_id, mpd_id, adc_ch`), detector mapping
(`det_id, plane_type ∈ {0=X,1=Y}, orient, plane_index, det_pos`), strip
mapping (`pin_rotate, shared_pos, hybrid_board, match`), per-strip
pedestal table, and per-APV CM range.

`PlaneConfig { type, size, n_apvs, pitch=0.4 mm }`.

`DetectorConfig { name, id, type="PRADGEM", planes[2] }`.

`ClusterConfig` — per-detector knobs consumed by `GemCluster`:

| Field | Default | |
|---|---|---|
| `min_cluster_hits`  | 1   | |
| `max_cluster_hits`  | 20  | |
| `consecutive_thres` | 1   | max gap between strips |
| `split_thres`       | 14  | charge-valley depth for splitting |
| `cross_talk_width`  | 2 mm | |
| `charac_dists`      | {} | cross-talk characteristic distances |
| `match_mode`        | 1 | 0 = ADC-sorted 1:1, 1 = Cartesian-with-cuts |
| `match_adc_asymmetry` | 0.8 | max \|Qx-Qy\|/(Qx+Qy); <0 disables |
| `match_time_diff`     | 50 ns | <0 disables |
| `match_ts_corr_min`   | −1 | reject X/Y pair if `xy_ts_corr` < value (mode 1, `NaN` passes); ≤−1 disables (off in the shipped configs, see gem_clustering.md) |
| `ts_period`           | 25 ns | also the period for strip mean times; JSON `match_ts_period` |
| `strip_time_min`, `strip_time_max` | −∞, +∞ | strip mean-time window (inclusive), active if either is finite; JSON `strip_mean_time_range: [lo, hi]` (`[]`/`null` = off) |
| `strip_unimodal`      | false | strip must pass `IsUnimodalPulse`; JSON `strip_unimodal_shape` |
| `seed_min_peak_adc`   | 0 | reject cluster if `seed_peak_adc` < value; ≤0 disables |
| `seed_min_sum_adc`    | 0 | reject cluster if `seed_sum_adc` < value; ≤0 disables |
| `strip_time_agreement` | −1 ns | reject cluster if `max_strip_dt` > value; <0 disables |
| `strip_ts_corr_min`   | −1 | reject cluster if `min_ts_corr` < value; ≤−1 disables (SBS never applies its 0.7; not recommended as a cluster cut, see gem_clustering.md) |

The last six are SBS-style (`mpd_gem_view_ssp` Cuts) quality cuts, all
off by default and in the shipped database configs. Strip-level cuts drop
the failing strip and end the current run of consecutive strips (the plane
hits keep it); cluster-level cuts run in the filter step, and `NaN`
quality values pass. JSON keys other than those noted equal the field
names (`reconstruction_config.json:gem.default` / per-detector
`"0".."3"`). Details: `docs/technical_notes/gem_clustering/`.

### Strip-mapping helpers (pure)

```cpp
int MapStrip(int ch, int plane_index, int orient,
             int pin_rotate=0, int shared_pos=-1,
             bool hybrid_board=true, int apv_channels=128,
             int readout_center=32);

std::vector<int> MapApvStrips(int plane_index, int orient,
                              int pin_rotate=0, int shared_pos=-1,
                              bool hybrid_board=true, int apv_channels=128,
                              int readout_center=32);
```

Both are stateless — Python bindings reproduce the layout without
instantiating a `GemSystem`. `GemSystem::buildStripMap()` delegates to
`MapStrip` (single source of truth).

### `GemSystem` methods

| Method | Description |
|---|---|
| `void Init(const std::string &map_file)` | Load `gem_map.json` (detectors + APVs). Comment-only entries in the `apvs` array (no `crate`/`mpd`/`adc`) are skipped, so `GetNApvs()` counts real APVs only. |
| `void LoadPedestals(const std::string &ped_file, const std::map<int,int> &crate_remap = {})` | Upstream APV-block text format. `crate_remap` maps file-side hardware crate IDs to logical IDs (e.g. 146→1, 147→2). Slot field in headers is ignored. |
| `void LoadCommonModeRange(const std::string &cm_file, const std::map<int,int> &crate_remap = {})` | Per-APV CM bounds into `ApvConfig::cm_range_min/max`; not used by the reconstruction. |
| `void SetReconConfigs(std::vector<ClusterConfig>)` | Per-detector cluster/match parameters; vector clamped/padded to `GetNDetectors()`. |
| `const std::vector<ClusterConfig>& GetReconConfigs() const` | |
| `void Clear()` | |
| `void ProcessEvent(const ssp::SspEventData&)` | pedestal/CM/ZS + APV→strip mapping |
| `void Reconstruct(GemCluster &)` | applies per-detector config, fills `det_hits_` and `all_hits_` |
| `int GetNDetectors() const` | |
| `const std::vector<DetectorConfig>& GetDetectors() const` | |
| `const std::vector<StripHit>& GetPlaneHits(int det, int plane) const` | |
| `const std::vector<StripCluster>& GetPlaneClusters(int det, int plane) const` | |
| `const std::vector<GEMHit>& GetHits(int det) const` | |
| `const std::vector<GEMHit>& GetAllHits() const` | |
| `int FindApvIndex(int crate, int mpd, int adc) const` | O(1) |
| `int GetNApvs() const`, `const ApvConfig& GetApvConfig(int idx) const` | |
| `float GetHoleXOffset() const` | beam-hole X offset from match-APV strip positions, `0` if absent |
| `std::pair<float,float> GetActiveExtent(int det_id, int plane) const` | tight bbox of mapped strips |
| `bool IsChannelHit(int apv_idx, int ch) const`, `bool HasApvZsHits(int apv_idx) const`, `float GetProcessedAdc(int apv_idx, int ch, int ts) const` | per-APV ZS results, valid after `ProcessEvent` |
| `Get/Set CommonModeThreshold`, `ZeroSupThreshold`, `Get CrossTalkThreshold`, `RejectFirstTimebin`, `RejectLastTimebin`, `MinPeakAdc`, `MinSumAdc` | |

Internal capacity: `APV_STRIP_SIZE = 128`, `SSP_TIME_SAMPLES = 6`,
`NUM_HIGH_STRIPS = 20` (sorting CM).

---

## `GemCluster.h`

`gem::GemCluster` — per-plane strip clustering and X/Y matching.
Algorithm details: `docs/technical_notes/gem_clustering/`.

| Method | Description |
|---|---|
| `void SetConfig(const ClusterConfig&)` / `const ClusterConfig &GetConfig() const` | |
| `void FormClusters(std::vector<StripHit>&, std::vector<StripCluster>&) const` | sorts hits by strip, groups, splits, charge-weights, and filters |
| `void CartesianReconstruct(const std::vector<StripCluster>& xc, const std::vector<StripCluster>& yc, std::vector<GEMHit>& hits, int det_id) const` | match X/Y to 2-D hits |

`ClusterConfig` is shared with `GemSystem.h`.

Free helpers (namespace `gem`), reusable on any `ts_adc` vector:

| Function | Description |
|---|---|
| `float StripMeanTime(const std::vector<float>& ts_adc, float ts_period = 25.f)` | ADC-weighted mean time (ns) over positive samples only, sample `i` at `(i+1)·ts_period`; `NaN` if no positive sample. The seed mean time used by the X/Y time cut. |
| `float TimeSampleCorrelation(const std::vector<float>& a, const std::vector<float>& b)` | Pearson r of two sample vectors; `NaN` if sizes differ, size < 2, or either is flat. |
| `float TimeSampleCorrelation(const float* a, const float* b, size_t n)` | Same on `n` samples of two arrays, e.g. two rows of the recon-tree `gem_cl_ts_adc[n_gem_cl][6]` (gives `gem_xy_corr` for any X/Y cluster pair). |
| `bool IsUnimodalPulse(const std::vector<float>& ts_adc)` | SBS "concave shape": strictly rising to the first maximum, strictly falling after; peaks in the first/last sample pass; empty → false. |

---

## `GemPedestal.h`

`gem::GemPedestal` — per-strip pedestal accumulator. Its common mode is
computed on the raw samples (per time sample, the mean of the middle 72 of
the 128 sorted strip ADCs); the live `GemSystem` path instead subtracts the
loaded pedestal and then the mean of the strips excluding the
`NUM_HIGH_STRIPS` highest.

| Method | Description |
|---|---|
| `void Clear()` | drop accumulators |
| `int Accumulate(const ssp::SspEventData &evt)` | fold one event's full-readout APVs (online-ZS APVs are skipped); returns the number folded |
| `int NumApvs() const`, `int NumStrips() const` | |
| `int Write(const std::string &output_path) const` | APV-block text in the format `GemSystem::LoadPedestals` reads (slot written as -1). Returns APV count or `<0` on failure. |

Non-copyable (`std::unique_ptr<Impl>`).

---

## `GemEventJson.h`

```cpp
nlohmann::json gem::ZsApvsToJson(const GemSystem &sys, bool round = false,
                                 const ssp::SspEventData *evt = nullptr);
nlohmann::json gem::DetectorsToJson(const GemSystem &sys, bool round = false);
```

JSON view of one processed event (after `ProcessEvent()`, plus
`Reconstruct()` for the detector block) in the `zs_apvs` / `detectors`
schema that `gem_dump -m evdump` writes and `gem_event_viewer` draws.
`ZsApvsToJson` lists every APV with at least one strip that survived zero
suppression (GemSystem order, or the readout order of `evt`), with
per-channel charge, max time bin, cross-talk flag and the 6 samples.
`DetectorsToJson` gives per detector the strip pitches and counts, X/Y
clusters and 2-D hits.  `round = true` rounds ADC values to 0.1 and
positions to 0.01 mm (file dumps).

---

## `GemTracking.h`

Header-only straight-line track primitives, templated on the scalar type
(`float` in the online GEM efficiency monitor, `double` in the Python
bindings); the fit sums are always `double`.

```cpp
template <class T> struct TrackLine { T ax, bx, ay, by, chi2_per_dof; };   // x = ax + bx*z, y = ay + by*z
template <class T> TrackLine<T> SeedLine(T x1, T y1, T z1, T x2, T y2, T z2);
template <class T> bool FitWeightedLine1D(int N, const T *z, const T *v, const T *w,
                                          double &a, double &b);
template <class T> bool FitWeightedLine(int N, const T *z, const T *x, const T *y,
                                        const T *wx, const T *wy, TrackLine<T> &out);
```

`SeedLine` is the line through two points (the flat line through point 1
when `|z2 - z1| < 1e-6`).  `FitWeightedLine` does independent weighted
least-squares fits in (z, x) and (z, y), with `chi2_per_dof` over
`2N - 4` degrees of freedom; it returns `false`, leaving `out` untouched,
when `N < 2` or a fit is singular.

---

## `DetectorTransform.h`

Header-only POD. 3×3 rotation (Rx · Ry · Rz, intrinsic) + translation.
Cached internally; mutators auto-invalidate.

```cpp
DetectorTransform t;
t.set(x, y, z, rx_deg, ry_deg, rz_deg);   // preferred — set + cache rebuild
t.toLab(dx, dy, lx, ly, lz);              // 2-D point on detector plane
t.toLab(dx, dy, dz, lx, ly, lz);          // 3-D (e.g. shower depth)
t.labToLocal(lx, ly, lz, dx, dy, dz);     // inverse
t.rotate(dx, dy, ox, oy);                 // rotation only (drawing)
t.normal(nx, ny, nz);                     // surface normal in lab
const auto &m = t.matrix();               // cached 3×3 + translation
t.invalidate();                           // call after raw field writes
```

Direct field access (`x, y, z, rx, ry, rz`) is allowed but the caller
must `invalidate()` afterwards. `set()` does both in one shot.

---

## `RunInfoConfig.h`

Header-only loader for the run-period JSON (`{ "defaults": {...},
"configurations": [...], "gem_pedestals": [...], ... }`). `LoadRunConfig`
starts from `defaults` and overlays every `configurations` entry with
`from_run` ≤ the requested run in ascending order (all entries if `< 0`);
the independent tables `gem_pedestals`, `beam_target_positions` and
`hycal_dead_modules` each contribute only their single entry with the
largest `from_run` ≤ the run. `run_number` is accepted as an alias for
`from_run`. The HyCal and GEM positions returned are shifted by the target
position.

### `prad2::RunConfig` fields

| Field | Default | |
|---|---|---|
| `energy_calib_file` | "" | HyCal calibration file path |
| `default_adc2mev` | 0.12 | fallback gain |
| `Ebeam` | 0 | MeV |
| `target_x/y/z` | 0,0,0 | mm |
| `hycal_x/y/z` | 0, 0, 6225 | mm |
| `hycal_tilt_x/y/z` | 0,0,0 | deg |
| `gem_x[4], gem_y[4], gem_z[4]` | (-252.8, +252.8, -252.8, +252.8) / 0 / (5423, 5384, 5823, 5784) | mm |
| `gem_tilt_x/y/z[4]` | 0 / 0 / (0, 180, 0, 180) | deg |
| `gem_pedestal_file`, `gem_common_mode_file` | "" | per-run paths |
| `hc_time_win_lo`, `hc_time_win_hi` | 100, 200 | ns |
| `matching_radius` | 15 mm | |
| `matching_use_square` | true | square vs circular cut |
| `matching_energy_dependent`, `matching_sigma` | true, 5 | |
| `gain_data_dir` | "" | `gain_factor.data_dir`; when empty, `LoadRunConfig` sets `<database>/gain_factor/gain_correction` (two levels above the runinfo file) |
| `gain_ref_run` | 23915 | reference run for gain factors |
| `gain_ref_pmt` | 23 | `gain_factor.ref_PMT`: PbWO4 reference PMTs to average (`1`, `2`, `3`, `12`, `13`, `23`, `123`) |
| `hycal_time_cut_file`, `hycal_rf_offset_file` | "" | `time_cuts.hycal_module_file` / `time_cuts.hycal_rf_offsets` |
| `hycal_dead_modules` | {} | module names from the `hycal_dead_modules` table |

### Functions

```cpp
RunConfig LoadRunConfig(const std::string &path, int run_num);
bool      WriteRunConfig(const std::string &path, int run_num, const RunConfig &);
```

`WriteRunConfig` updates an existing run entry or appends a new one,
keeping the array sorted, and writes atomically via `<path>.tmp` rename.

---

## `PipelineBuilder.h`

`prad2::PipelineBuilder` — fluent helper that consolidates the
`Init` → `LoadCalibration` → `LoadPedestals` → `LoadCommonModeRange` →
`SetReconConfigs` sequence. Three callers (analysis scripts, the live
server, Python bindings) share the same wiring.

### `prad2::Pipeline` (build result)

| Field | Description |
|---|---|
| `daq_cfg` | `evc::DaqConfig` from prad2dec |
| `run_cfg` | `prad2::RunConfig` |
| `run_number` | resolved run (from `set_run_number*`) |
| `hycal` | initialized + calibrated `fdec::HyCalSystem` |
| `gem`   | initialized GEM with pedestals / CM / per-detector configs installed |
| `hycal_cluster_cfg` | `fdec::ClusterConfig` (caller wires into `HyCalCluster::SetConfig`) |
| `hycal_profile` | shared cluster profile (`Geant4Profile` from `cluster_profiles/prof_pwo.dat` + `prof_lg.dat`, else `SimpleProfile`) |
| `hycal_energy_res[3]` | energy-resolution (A,B,C); default {3.3, 0, 0} |
| `hycal_energy_bias` | shared ee/ep 5x5, 8x8, or 10x10 bias tables loaded when the correction is enabled |
| `hycal_energy_bias_nominal` | selected nominal parameter energy in MeV (700, 2200, or 3500) |
| `hycal_time_cuts` | `HyCalTimeCuts`, per-module peak-time windows, sized to `hycal.module_count()` |
| `hycal_rf_offsets` | `HyCalRfOffsets`, per-module HyCal→RF offsets, sized to `hycal.module_count()` |
| `hycal_transform`, `gem_transforms[4]` | poses already `set()`, matrices cached |
| `hycal_pos_res[3]` | (A,B,C) face σ; default {2.6, 0, 0} |
| `gem_pos_res` | per-detector σ (mm) |
| `target_pos_res[3]` | (σx, σy, σz) at target |
| `match_method` | post-match selector from `reconstruction_config.json:matching.match_method` (branches of `MatchingTools::PostMatch`: `1` = per GEM pair, the hit closest to the HyCal cluster; other = the GEM-hit pair with minimum ΔR between the two hits) |
| `gem_crate_remap` | derived from `daq_cfg.roc_tags[type=="gem"]` |
| `daq_config_path`, `recon_config_path`, `runinfo_path`, `hycal_map_path`, `gem_map_path`, `hycal_calib_path`, `hycal_energy_bias_ee_path`, `hycal_energy_bias_ep_path`, `hycal_time_calib_path`, `hycal_time_cut_path`, `hycal_rf_offset_path`, `gem_pedestal_path`, `gem_common_mode_path` | resolved absolute paths (empty if step skipped) |

Move-only — `HyCalSystem` and `GemSystem` hold large internal buffers.

### `PipelineBuilder` setters

All return `*this` for chaining. Empty paths fall back to defaults; non-empty
paths go through the resolver (default joins with `database_dir`).

```cpp
PipelineBuilder &set_database_dir(std::string);
PipelineBuilder &set_daq_config(std::string);
PipelineBuilder &set_loaded_daq_config(evc::DaqConfig);   // skip parse step
PipelineBuilder &set_recon_config(std::string);
PipelineBuilder &set_runinfo(std::string);
PipelineBuilder &set_hycal_map(std::string);
PipelineBuilder &set_gem_map(std::string);
PipelineBuilder &set_hycal_calib(std::string);
PipelineBuilder &set_hycal_time_calib(std::string);
PipelineBuilder &set_hycal_time_cut(std::string);
PipelineBuilder &set_hycal_rf_offset(std::string);
PipelineBuilder &set_gem_pedestal(std::string);
PipelineBuilder &set_gem_common_mode(std::string);

PipelineBuilder &set_run_number(int);
PipelineBuilder &set_run_number_from_evio(const std::string &evio_path);

PipelineBuilder &set_log_stream(std::ostream *);   // nullptr to silence
PipelineBuilder &set_log_pedestal_checksum(bool);

PipelineBuilder &set_path_resolver(std::function<std::string(const std::string&)>);

Pipeline build();   // throws std::runtime_error if the DAQ config cannot be loaded
```

Hard failure (throws): the DAQ config cannot be loaded (not checked when
`set_loaded_daq_config` was used). Everything else is soft (warns):
missing recon_config / runinfo / maps / calibration / pedestal /
common-mode files leave the corresponding fields at their defaults and
the `Pipeline` paths empty.

---

## `EventData.h`

Plain-data structs that define the branch layout of the ROOT trees
produced by `analysis/Replay`. No ROOT headers — pure C++ types.

### Capacity constants

| Constant | Value |
|---|---|
| `kDscChannels` | 16 (DSC2 TRG + TDC channels per slot) |
| `kMaxChannels` | `fdec::MAX_ROCS · MAX_SLOTS · 16` |
| `kMaxGemStrips` | `ssp::MAX_MPDS · MAX_APVS_PER_MPD · APV_STRIP_SIZE` |
| `kMaxClusters` | 100 |
| `kMaxGemHits` | 400 |
| `kMaxGemClusters` | 400 (1-D GEM clusters, all detectors + planes) |

### Trigger-bit masks

| Constant | Bit | Meaning |
|---|---:|---|
| `TBIT_sum` | 8 | Total-energy/raw-sum trigger |
| `TBIT_1cl` | 9 | One-cluster trigger |
| `TBIT_2cl` | 10 | Two-cluster trigger |
| `TBIT_3cl` | 11 | Three-cluster trigger |
| `TBIT_lms` | 24 | LMS light-monitoring trigger |
| `TBIT_alpha` | 25 | Alpha/pulser trigger |

These constants are masks, not bit indexes; test them with
`(trigger_bits & TBIT_*) != 0`.

### `prad2::ModuleType` (data-tree level)

`MOD_UNKNOWN = 0`, `MOD_PbGlass = 1`, `MOD_PbWO4 = 2`, `MOD_VETO = 3`,
`MOD_LMS = 4`. `module_id` ranges:

| Type | id range |
|---|---|
| MOD_PbGlass | 1..900 |
| MOD_PbWO4   | 1001..2156 |
| MOD_VETO    | 3001..3004 (V1..V4) |
| MOD_LMS     | 3100..3103 (LMSPin, LMS1..3) |

### `RawEventData` ("events" tree)

Per-event header (`event_num`, `trigger_type`, `trigger_bits`,
`timestamp`), unified FADC250 channel array
(`nch`, `module_id`, `module_type`, `nsamples`, `samples`,
`gain_factor`), optional soft-analyzer peaks (`ped_*`, `npeaks`,
`peak_*`), optional firmware-mode peaks (`daq_npeaks`, `daq_peak_*`),
GEM strip data (`gem_nch`, `gem_det`, `gem_plane`, `gem_strip`,
`gem_charge`, `gem_max_tb`, `gem_pos`, `gem_xtalk`, `gem_ts_adc[][6]`), and
the raw trigger / DAQ bank words as `std::vector<uint32_t>`: `ssp_raw`
(0xE10C SSP), `vtp_roc_tags` / `vtp_nwords` / `vtp_words` (0xE122 VTP) and
`tdc_roc_tags` / `tdc_nwords` / `tdc_words` (0xE107 TDC).

### `ReconEventData` ("recon" tree)

`total_energy`, HyCal clusters (`n_clusters`,
`cl_x/y/z/energy/time/nblocks/npos/center/flag`, `cl_linear_corr`,
`cl_bias_corr`, `cl_dt_rf`),
HyCal↔GEM matches (`matchFlag`, `match_cl_idx`, `match_det_id`,
`match_gem_x/y/z`), quick-access matched pairs (`match_num`, `mHit_*`),
GEM hits (`n_gem_hits`, `det_id`, `gem_*` incl. the per-hit quality
variables and `gem_xy_corr`) and 1-D clusters (`n_gem_cl`, `gem_cl_*` incl.
`gem_cl_ts_adc[][6]`), Veto (optional) and LMS soft-peak summaries,
`ssp_raw`, the raw VTP bank words and decoded VTP clusters (`vtp_cl_*`), and
the RF reference times (`rf_n_a/b`, `rf_ns_a/b`).

### `RawScalerData` ("scalers" tree)

DSC2 scaler row written when a physics event with a SYNC flag arrives.
Counts accumulate from GO; differencing two rows gives a windowed
live-time. Carries the wrapping physics event's `event_number` and
`ti_ticks` as join keys.

### `RawEpicsData` ("epics" tree)

One row per EPICS event (top-level tag 0x001F). Channel readings as
parallel `channel`/`value` vectors. `event_number_at_arrival` and
`ti_ticks_at_arrival` are the join keys to the events tree.

---

## `EventData_io.h`

Header-only TTree branch I/O — included only by ROOT-aware consumers
(replay tools, viewer's root data source, sim2replay). The library has
no link-time ROOT dependency.

### Writers

```cpp
SetRawWriteBranches(TTree*, RawEventData&, bool with_peaks,
                    bool Ecalib = false, bool noWaveform = false);
SetReconWriteBranches(TTree*, ReconEventData&, bool x17_mode,
                      bool with_gem_hits = false,
                      const ReconReadStatus *layout = nullptr);
SetScalerWriteBranches(TTree*, RawScalerData&);
SetEpicsWriteBranches(TTree*, RawEpicsData&);
```

For recon trees, `x17_mode=true` omits the Veto branch group
(`veto_nch`, `veto_id`, `veto_npeaks`, and `veto_peak_*`).
`with_gem_hits` (`replay_recon -gem_hit`) books the GEM hits, their
quality variables (incl. `gem_xy_corr`) and the `gem_cl_*` block (incl.
`gem_cl_ts_adc`); off by default. `layout` books only the GEM quality /
cluster / time-sample groups it flags: `replay_filter` passes the read
status of the tree it copies (it also passes `noWaveform` when the raw
input has no waveforms), the simulation converters a status with only
`has_gem_hits`. LMS, HyCal cluster, trigger-bank, and RF branches are
always written.

### Readers (skip missing branches; return optional-group flags)

```cpp
RawReadStatus   SetRawReadBranches(TTree*, RawEventData&);
ReconReadStatus SetReconReadBranches(TTree*, ReconEventData&);
SetScalerReadBranches(TTree*, RawScalerData&);   // void
SetEpicsReadBranches(TTree*, RawEpicsData&);     // void
```

`RawReadStatus { has_peaks, has_daq_peaks, has_gem, has_ssp_raw, has_vtp_raw, has_tdc_raw,
has_waveform }`.
`ReconReadStatus { has_match_num, has_per_cl_match, has_veto, has_lms, has_ssp_raw,
has_vtp_raw, has_vtp_cl, has_rf, has_gem_hits, has_gem_qa, has_gem_cl, has_gem_ts }`
(`has_gem_ts`: `gem_xy_corr` + `gem_cl_ts_adc`; missing GEM quality arrays read as NaN).

`ssp_raw` and the `vtp_*` / `tdc_*` word vectors are `std::vector<uint32_t>`
branches that `Set*ReadBranches` does not bind; readers bind them with
`BindRawVectorBranches(tree, ev, RawVectorBindings&)` (works for both
`RawEventData` and `ReconEventData`; recon trees have no `tdc_*`).

### Fillers — copy decoded `prad2dec` records into the side-tree PODs

```cpp
FillScalerRow(const dsc::DscEventData&, const psync::SyncInfo&,
              const fdec::EventInfo&, const evc::DaqConfig::DscScaler&,
              RawScalerData&);

FillEpicsRow(const epics::EpicsRecord&, RawEpicsData&);
```

Schema reference: [`REPLAYED_DATA.md`](REPLAYED_DATA.md) is the human-readable
counterpart; this header is the executable schema.

---

## Dependencies

- [`prad2dec`](PRAD2DEC_API.md) — provides SSP / FADC / DSC / EPICS
  event-data types, `evc::DaqConfig`, and the `evc::EvChannel` reader.
- [nlohmann/json](https://github.com/nlohmann/json) — fetched
  automatically; used by every JSON-backed loader.
- ROOT — only needed by callers of `EventData_io.h`; the library itself
  has no ROOT link-time dependency.
