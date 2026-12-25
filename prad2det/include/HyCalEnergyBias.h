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
// "ep" (elastic clusters near the beam energy).  BuildExpectedEnergy()
// precomputes both kinematic centres per module, and a cluster is corrected
// with the map whose centre is closer to its energy and do interpolation in between the 2 regions.
//=============================================================================

#include "HyCalSystem.h"
#include "JsonUtil.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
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
    // Distance from the target to the HyCal plane (mm), used for the
    // per-module scattering angles.
    float hycal_z = 6260.f;
    std::vector<Grid> ee;
    std::vector<Grid> ep;
    int ee_grid_size = GRID_SIZE;
    int ep_grid_size = GRID_SIZE;
    int ee_cells_loaded = 0;
    int ep_cells_loaded = 0;
    // Per-module expected Möller (ee) and elastic e-p (ep) cluster energies in
    // MeV, indexed by Module::index. Zero means no expectation (non-PbWO4 or
    // unknown kinematics). Filled by BuildExpectedEnergy().
    std::vector<float> ee_expected;
    std::vector<float> ep_expected;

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

    // Expected cluster energy (MeV) for elastic e-p (`ep = true`) or
    // Möller (`ep = false`) scattering at `theta_deg`; mirrors
    // analysis::PhysicsTools::ExpectedEnergy.
    static float expected_energy(float theta_deg, float beam, bool ep)
    {
        constexpr float kPi = 3.14159265358979f;
        constexpr float kProtonMass = 938.272f;
        constexpr float kElectronMass = 0.51099895f;
        if (!(beam > 0.f)) return 0.f;
        const float theta = theta_deg * kPi / 180.f;
        const float cos_t = std::cos(theta);
        float energy;
        if (ep) {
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

    float ep_threshold() const
    {
        if (beam_energy <= 0.f) return 0.f;
        return beam_energy - 3.5f * energy_sigma(beam_energy);
    }

    // Precompute each PbWO4 module's expected Möller and elastic e-p cluster
    // energy from its scattering angle.
    void BuildExpectedEnergy(const HyCalSystem &hycal)
    {
        const int n = hycal.module_count();
        ee_expected.assign(n, 0.f);
        ep_expected.assign(n, 0.f);
        if (!(beam_energy > 0.f) || !(hycal_z > 0.f)) return;
        for (int i = 0; i < n; ++i) {
            const auto &module = hycal.module(i);
            if (!module.is_pwo4()) continue;
            const float r = std::sqrt(module.x * module.x +
                                      module.y * module.y);
            const float theta = std::atan2(r, hycal_z) *
                                180.f / 3.14159265358979f;
            ee_expected[i] = expected_energy(theta, beam_energy, false);
            ep_expected[i] = expected_energy(theta, beam_energy, true);
        }
    }

    bool is_ep(float cluster_energy) const
    {
        return cluster_energy > ep_threshold();
    }

    // True when `cluster_energy` is closer to the module's precomputed ep
    // expectation than to its ee one.
    bool is_ep(const Module &module, float cluster_energy) const
    {
        const int index = module.index;
        if (index < 0 || index >= static_cast<int>(ep_expected.size()))
            return is_ep(cluster_energy);
        const float ee_centre = ee_expected[index];
        const float ep_centre = ep_expected[index];
        if (!(ee_centre > 0.f) || !(ep_centre > 0.f))
            return is_ep(cluster_energy);
        return std::fabs(cluster_energy - ep_centre) <
               std::fabs(cluster_energy - ee_centre);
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

    // Table values live at cell centres. Clamp to the outermost centres so
    // interpolation never extrapolates or samples a neighboring module.
    static float grid_bias(const Grid &grid, const Module &module,
                           float x, float y, int grid_size, bool interpolate)
    {
        int column, row;
        if (!cell(module, x, y, grid_size, column, row)) return 0.f;
        if (!interpolate) return grid[row * grid_size + column];

        const auto [local_x, local_y] = module.cell_offset(x, y);
        const float u = std::clamp((local_x + 0.5f) * grid_size - 0.5f,
                                   0.f, static_cast<float>(grid_size - 1));
        const float v = std::clamp((local_y + 0.5f) * grid_size - 0.5f,
                                   0.f, static_cast<float>(grid_size - 1));
        const int x0 = static_cast<int>(std::floor(u));
        const int y0 = static_cast<int>(std::floor(v));
        const int x1 = std::min(x0 + 1, grid_size - 1);
        const int y1 = std::min(y0 + 1, grid_size - 1);
        const float tx = u - x0, ty = v - y0;
        const float lower = (1.f - tx) * grid[y0 * grid_size + x0]
                          + tx * grid[y0 * grid_size + x1];
        const float upper = (1.f - tx) * grid[y1 * grid_size + x0]
                          + tx * grid[y1 * grid_size + x1];
        return (1.f - ty) * lower + ty * upper;
    }

    float bias(const Module &module, float x, float y,
               float cluster_energy, bool interpolate = false) const
    {
        if (!module.is_pwo4() || module.index < 0 ||
            !std::isfinite(cluster_energy))
            return 0.f;

        if (module.index >= static_cast<int>(ep.size()) ||
            module.index >= static_cast<int>(ee.size()) ||
            module.index >= static_cast<int>(ep_expected.size()) ||
            module.index >= static_cast<int>(ee_expected.size()))
            return 0.f;
        const float bias_ep = grid_bias(ep[module.index], module, x, y,
                                        ep_grid_size, interpolate);
        float bias_ee;
        //for the modules within 1.05 deg, only use the e-p region bias factors (0.7GeV runs)
        if (beam_energy < 1000.0f && std::sqrt(module.x * module.x + module.y * module.y) < 5.89f)
            bias_ee = bias_ep;
        else 
            bias_ee = grid_bias(ee[module.index], module, x, y,
                                ee_grid_size, interpolate);

        float bias_factor = 0, boundary = 3.f;
        float ep_band = ep_expected[module.index] - boundary * energy_sigma(ep_expected[module.index]);
        float ee_band = ee_expected[module.index] + boundary * energy_sigma(ee_expected[module.index]);
        if (ep_band - ee_band < 40.0f) {
            ep_band = 0.5f * (ep_expected[module.index] + ee_expected[module.index]) + 20.f;
            ee_band = 0.5f * (ep_expected[module.index] + ee_expected[module.index]) - 20.f;
        }

        if (cluster_energy >= ep_band) bias_factor = bias_ep;
        if (cluster_energy <= ee_band) bias_factor = bias_ee;
        
        if (cluster_energy < ep_band && cluster_energy > ee_band)
        {
            float ep_weight = bias_ep * (cluster_energy - ee_band) / (ep_band - ee_band);
            float ee_weight = bias_ee * (ep_band - cluster_energy) / (ep_band - ee_band);
            bias_factor = ep_weight + ee_weight;
        }

        return bias_factor;
    }

    float correction_factor(const Module &module, float x, float y,
                            float cluster_energy, bool interpolate = false) const
    {
        const float denominator = 1.f + bias(module, x, y, cluster_energy, interpolate);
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
    const HyCalSystem &hycal, float beam_energy, float hycal_z = 6260.f)
{
    auto result = std::make_shared<HyCalEnergyBias>();
    result->beam_energy = beam_energy;
    result->hycal_z = hycal_z;
    result->ee_cells_loaded = detail::LoadHyCalEnergyBiasFile(
        ee_path, hycal, result->ee, result->ee_grid_size);
    result->ep_cells_loaded = detail::LoadHyCalEnergyBiasFile(
        ep_path, hycal, result->ep, result->ep_grid_size);
    result->BuildExpectedEnergy(hycal);
    return result;
}

} // namespace fdec
