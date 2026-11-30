#pragma once
//=============================================================================
// HyCalEnergyBias.h — position-dependent HyCal cluster-energy correction.
//
// Each input JSON contains one 5x5, 8x8, or 10x10 bias map per PbWO4 module:
//   "W1": { "y0": { "x0": bias, ... }, ... }
// where bias = E_rec / E_expected - 1.  The correction factor is therefore
// 1 / (1 + bias).  The optional top-level "grid_size" selects the map
// resolution; files without it retain the legacy 5x5 format.
//
// Two maps are loaded per module: "ee" (Möller showers, lower energy) and
// "ep" (elastic clusters near the beam energy).  For each module the blend
// runs between the ee and ep kinematic centres; the transition band is
// [ee_center + x*sigma, ep_center - x*sigma], where x is reduced (down to 1)
// when the two x*sigma ranges would overlap.  This keeps the correction
// continuous across the ee/ep boundary.
//=============================================================================

#include "HyCalSystem.h"
#include "JsonUtil.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace fdec {

struct HyCalEnergyBiasSet {
    float nominal_mev;
    const char *file_prefix;
};

inline HyCalEnergyBiasSet SelectHyCalEnergyBiasSet(float beam_energy)
{
    static constexpr std::array<HyCalEnergyBiasSet, 3> sets = {{
        {700.f,  "0p7GeV"},
        {2200.f, "2p2GeV"},
        {3500.f, "3p5GeV"}
    }};
    return *std::min_element(sets.begin(), sets.end(),
        [beam_energy](const HyCalEnergyBiasSet &left,
                      const HyCalEnergyBiasSet &right) {
            return std::fabs(beam_energy - left.nominal_mev) <
                   std::fabs(beam_energy - right.nominal_mev);
        });
}

struct HyCalEnergyBias {
    static constexpr int GRID_SIZE = 5;
    static constexpr int MEDIUM_GRID_SIZE = 8;
    static constexpr int MAX_GRID_SIZE = 10;
    using Grid = std::array<float, MAX_GRID_SIZE * MAX_GRID_SIZE>;

    static constexpr bool supports_grid_size(int grid_size)
    {
        return grid_size == GRID_SIZE || grid_size == MEDIUM_GRID_SIZE ||
               grid_size == MAX_GRID_SIZE;
    }

    float beam_energy = 0.f;
    // Distance from the target to the HyCal plane (mm). Needed for the
    // per-module kinematic centres; when zero the band collapses to a hard
    // switch at ep_threshold().
    float hycal_z = 6260.f;
    // Number x of resolution sigmas kept away from each kinematic centre when
    // building the transition band. Reduced automatically (down to 1) for
    // modules whose ee and ep bands would otherwise overlap.
    float ep_transition_sigma = 3.5f;
    std::vector<Grid> ee;
    std::vector<Grid> ep;
    int ee_grid_size = GRID_SIZE;
    int ep_grid_size = GRID_SIZE;
    int ee_cells_loaded = 0;
    int ep_cells_loaded = 0;
    // Per-module transition band [band_lower, band_upper] in MeV, indexed by
    // Module::index. Filled by BuildTransitionBands().
    std::vector<float> band_lower;
    std::vector<float> band_upper;

    // Absolute energy resolution sigma_E (MeV) for a cluster of `energy`.
    static float energy_sigma(float energy)
    {
        if (!(energy > 0.f)) return 0.f;
        return 0.03f * energy / std::sqrt(energy / 1000.f);
    }

    static float energy_loss(float theta_deg)
    {
        constexpr float kPi = 3.14159265358979f;
        const float theta = theta_deg * kPi / 180.f;
        const float sec = (std::cos(theta) > 0.01f) ? 1.f / std::cos(theta) : 100.f;
        return (0.500f * 1.6f + 0.120f * 1.6f +
                0.100f * 2.0f + 0.480f * 1.8f) * sec;
    }

    // Expected cluster energy (MeV) for elastic e-p (`elastic = true`) or
    // Möller (`elastic = false`) scattering at `theta_deg`; mirrors
    // analysis::PhysicsTools::ExpectedEnergy.
    static float expected_energy(float theta_deg, float beam, bool elastic)
    {
        constexpr float kPi = 3.14159265358979f;
        constexpr float kProtonMass = 938.272f;
        constexpr float kElectronMass = 0.51099895f;
        if (!(beam > 0.f)) return 0.f;
        const float theta = theta_deg * kPi / 180.f;
        const float cos_t = std::cos(theta);
        float energy;
        if (elastic) {
            energy = beam * kProtonMass /
                     (kProtonMass + beam * (1.f - cos_t));
        } else {
            const float gamma = beam / kElectronMass;
            const float num = (gamma + 1.f) + (gamma - 1.f) * cos_t * cos_t;
            const float den = (gamma + 1.f) - (gamma - 1.f) * cos_t * cos_t;
            if (!(den > 0.f)) return 0.f;
            energy = kElectronMass * num / den;
        }
        return energy - energy_loss(theta_deg);
    }

    // Legacy single-value boundary, used only when kinematics are unavailable.
    float ep_threshold() const
    {
        if (beam_energy <= 0.f) return 0.f;
        return beam_energy - 3.5f * energy_sigma(beam_energy);
    }

    // Precompute each PbWO4 module's transition band from its scattering
    // angle: blend from (ee centre + x*sigma) up to (ep centre - x*sigma).
    // x starts at ep_transition_sigma and is reduced one sigma at a time while
    // the two x*sigma ranges overlap (down to 1 sigma).
    void BuildTransitionBands(const HyCalSystem &hycal)
    {
        const int n = hycal.module_count();
        band_lower.assign(n, 0.f);
        band_upper.assign(n, 0.f);
        const float fallback = ep_threshold();
        const float x_start = std::max(ep_transition_sigma, 1.f);
        for (int i = 0; i < n; ++i) {
            const auto &module = hycal.module(i);
            if (!module.is_pwo4()) continue;
            if (!(beam_energy > 0.f) || !(hycal_z > 0.f)) {
                band_lower[i] = band_upper[i] = fallback;
                continue;
            }
            const float r = std::sqrt(module.x * module.x +
                                      module.y * module.y);
            const float theta = std::atan2(r, hycal_z) *
                                180.f / 3.14159265358979f;
            const float ep_centre = expected_energy(theta, beam_energy, true);
            const float ee_centre = expected_energy(theta, beam_energy, false);
            const auto edges = [&](float x, float &lo, float &hi) {
                hi = ep_centre - x * energy_sigma(ep_centre);
                lo = ee_centre + x * energy_sigma(ee_centre);
            };
            float x = x_start;
            float lower, upper;
            edges(x, lower, upper);
            while (lower >= upper && x > 1.f) {
                x = std::max(1.f, x - 1.f);
                edges(x, lower, upper);
            }
            if (lower >= upper)
                lower = upper = 0.5f * (lower + upper);
            band_lower[i] = lower;
            band_upper[i] = upper;
        }
    }

    // Weight of the ep map for a cluster of `cluster_energy` in the module at
    // `module_index`: 0 at/below the ee edge (pure ee), 1 at/above the ep edge
    // (pure ep), linear in between.
    float ep_weight(int module_index, float cluster_energy) const
    {
        float lower, upper;
        if (module_index >= 0 &&
            module_index < static_cast<int>(band_lower.size())) {
            lower = band_lower[module_index];
            upper = band_upper[module_index];
        } else {
            lower = upper = ep_threshold();
        }
        if (!(upper > lower)) {
            const float mid = 0.5f * (lower + upper);
            return cluster_energy > mid ? 1.f : 0.f;
        }
        return std::clamp((cluster_energy - lower) / (upper - lower),
                          0.f, 1.f);
    }

    bool is_ep(const Module &module, float cluster_energy) const
    {
        return ep_weight(module.index, cluster_energy) > 0.5f;
    }

    // Grid cell of a hit at (x, y) on `module`; the bias-table producer
    // (hycal_energy_bowl_shape) bins with the same rule. False for an invalid
    // position, unsupported grid size, or module without size.
    static bool cell(const Module &module, float x, float y,
                     int grid_size, int &column, int &row)
    {
        if (!std::isfinite(x) || !std::isfinite(y) ||
            module.size_x <= 0. || module.size_y <= 0. ||
            !supports_grid_size(grid_size))
            return false;
        const auto [local_x, local_y] = module.cell_offset(x, y);
        column = std::clamp(
            static_cast<int>(std::floor((local_x + 0.5f) * grid_size)),
            0, grid_size - 1);
        row = std::clamp(
            static_cast<int>(std::floor((local_y + 0.5f) * grid_size)),
            0, grid_size - 1);
        return true;
    }

    static bool cell(const Module &module, float x, float y,
                     int &column, int &row)
    {
        return cell(module, x, y, GRID_SIZE, column, row);
    }

    float sample(const std::vector<Grid> &table, int grid_size,
                 const Module &module, float x, float y) const
    {
        int column, row;
        if (!cell(module, x, y, grid_size, column, row))
            return std::numeric_limits<float>::quiet_NaN();
        if (module.index >= static_cast<int>(table.size()))
            return std::numeric_limits<float>::quiet_NaN();
        return table[module.index][row * grid_size + column];
    }

    float bias(const Module &module, float x, float y,
               float cluster_energy) const
    {
        if (!module.is_pwo4() || module.index < 0 ||
            !std::isfinite(cluster_energy))
            return 0.f;

        const float weight = ep_weight(module.index, cluster_energy);
        if (weight <= 0.f) {
            const float value = sample(ee, ee_grid_size, module, x, y);
            return std::isfinite(value) ? value : 0.f;
        }
        if (weight >= 1.f) {
            const float value = sample(ep, ep_grid_size, module, x, y);
            return std::isfinite(value) ? value : 0.f;
        }

        // Inside the transition band blend both maps; a map whose cell cannot
        // be sampled falls back to the other one.
        const float ee_value = sample(ee, ee_grid_size, module, x, y);
        const float ep_value = sample(ep, ep_grid_size, module, x, y);
        const bool ee_ok = std::isfinite(ee_value);
        const bool ep_ok = std::isfinite(ep_value);
        if (ee_ok && ep_ok)
            return (1.f - weight) * ee_value + weight * ep_value;
        if (ee_ok) return ee_value;
        if (ep_ok) return ep_value;
        return 0.f;
    }

    float correction_factor(const Module &module, float x, float y,
                            float cluster_energy) const
    {
        const float denominator = 1.f + bias(module, x, y, cluster_energy);
        if (!std::isfinite(denominator) || denominator <= 0.f) return 1.f;
        return 1.f / denominator;
    }
};

namespace detail {

inline int LoadHyCalEnergyBiasFile(const std::string &path,
                                   const HyCalSystem &hycal,
                                   std::vector<HyCalEnergyBias::Grid> &table,
                                   int &grid_size)
{
    table.assign(hycal.module_count(), {});
    if (path.empty()) return 0;

    nlohmann::json j;
    std::string err;
    if (!prad2::read_json_file(path, j, &err)) {
        std::cerr << "Warning: " << err << ", using zero bias.\n";
        return 0;
    }
    if (!j.is_object()) {
        std::cerr << "Warning: HyCal energy-bias file " << path
                  << " is not a JSON object, using zero bias.\n";
        return 0;
    }

    grid_size = HyCalEnergyBias::GRID_SIZE;
    const auto grid_size_it = j.find("grid_size");
    if (grid_size_it != j.end()) {
        if (!grid_size_it->is_number_integer()) {
            std::cerr << "Warning: HyCal energy-bias file " << path
                      << " has an invalid grid_size, using zero bias.\n";
            return 0;
        }
        grid_size = grid_size_it->get<int>();
        if (!HyCalEnergyBias::supports_grid_size(grid_size)) {
            std::cerr << "Warning: unsupported grid_size " << grid_size
                      << " in HyCal energy-bias file " << path
                      << ", using zero bias.\n";
            grid_size = HyCalEnergyBias::GRID_SIZE;
            return 0;
        }
    }

    int loaded = 0;
    for (int module_index = 0; module_index < hycal.module_count(); ++module_index) {
        const auto &module = hycal.module(module_index);
        if (!module.is_pwo4()) continue;
        auto module_it = j.find(module.name);
        if (module_it == j.end() || !module_it->is_object()) continue;

        for (int row = 0; row < grid_size; ++row) {
            auto row_it = module_it->find("y" + std::to_string(row));
            if (row_it == module_it->end() || !row_it->is_object()) continue;
            for (int column = 0; column < grid_size; ++column) {
                auto cell_it = row_it->find("x" + std::to_string(column));
                if (cell_it == row_it->end() || !cell_it->is_number()) continue;
                const float value = cell_it->get<float>();
                if (!std::isfinite(value)) continue;
                table[module_index][row * grid_size + column] = value;
                ++loaded;
            }
        }
    }
    return loaded;
}

} // namespace detail

inline std::shared_ptr<const HyCalEnergyBias> LoadHyCalEnergyBias(
    const std::string &ee_path, const std::string &ep_path,
    const HyCalSystem &hycal, float beam_energy, float hycal_z = 0.f)
{
    auto result = std::make_shared<HyCalEnergyBias>();
    result->beam_energy = beam_energy;
    result->hycal_z = hycal_z;
    result->ee_cells_loaded = detail::LoadHyCalEnergyBiasFile(
        ee_path, hycal, result->ee, result->ee_grid_size);
    result->ep_cells_loaded = detail::LoadHyCalEnergyBiasFile(
        ep_path, hycal, result->ep, result->ep_grid_size);
    result->BuildTransitionBands(hycal);
    return result;
}

} // namespace fdec
