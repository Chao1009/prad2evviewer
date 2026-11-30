#include "HyCalCluster.h"
#include "HyCalEnergyBias.h"
#include "HyCalSystem.h"
#include "PipelineBuilder.h"
#include "test_util.h"

#include <nlohmann/json.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>

namespace fs = std::filesystem;
using nlohmann::json;
using namespace testutil;

namespace {

json make_grid(int grid_size, float center, float upper_left)
{
    json module = json::object();
    for (int row = 0; row < grid_size; ++row) {
        json values = json::object();
        for (int column = 0; column < grid_size; ++column)
            values["x" + std::to_string(column)] = 0.f;
        module["y" + std::to_string(row)] = std::move(values);
    }
    module["y" + std::to_string(grid_size / 2)]
          ["x" + std::to_string(grid_size / 2)] = center;
    module["y" + std::to_string(grid_size - 1)]["x0"] = upper_left;
    return module;
}

void write_fixture(const fs::path &path, float center, float upper_left,
                   int grid_size = fdec::HyCalEnergyBias::GRID_SIZE)
{
    json root = {
        {"comment", "test fixture"},
        {"W1", make_grid(grid_size, center, upper_left)}
    };
    if (grid_size != fdec::HyCalEnergyBias::GRID_SIZE)
        root["grid_size"] = grid_size;
    std::ofstream output(path);
    output << root.dump(2) << '\n';
}

} // namespace

int main()
{
    fdec::HyCalSystem hycal;
    check(hycal.Init(std::string(DATABASE_DIR) + "/hycal_map.json"),
          "load HyCal map");
    const auto *w1 = hycal.module_by_name("W1");
    const auto *g1 = hycal.module_by_name("G1");
    check(w1 != nullptr, "find W1");
    check(g1 != nullptr, "find G1");
    if (!w1 || !g1) return 1;

    const fs::path fixture_dir = make_temp_dir("prad2_energy_bias_");
    const fs::path ee_path = fixture_dir / "ee.json";
    const fs::path ep_path = fixture_dir / "ep.json";
    write_fixture(ee_path, 0.10f, 0.25f);
    write_fixture(ep_path, -0.20f, -0.30f);

    const float hycal_z = 6225.f;
    auto bias = fdec::LoadHyCalEnergyBias(
        ee_path.string(), ep_path.string(), hycal, 2200.f, hycal_z);
    check(bias->ee_cells_loaded == 25, "load 25 ee cells");
    check(bias->ep_cells_loaded == 25, "load 25 ep cells");

    const int w1_index = w1->index;
    const float band_lower = bias->band_lower[w1_index];
    const float band_upper = bias->band_upper[w1_index];
    const float width = band_upper - band_lower;
    check(band_upper > band_lower, "W1 transition band is non-degenerate");

    const float ee_energy = band_lower - 10.f;
    const float ep_energy = band_upper + 10.f;

    check(!bias->is_ep(*w1, band_lower - 1.f), "below band selects ee");
    check(bias->is_ep(*w1, band_upper + 1.f), "above band selects ep");

    check(close_to(bias->bias(*w1, static_cast<float>(w1->x),
                              static_cast<float>(w1->y), ee_energy), 0.10f),
          "center ee cell lookup");
    check(close_to(bias->bias(*w1,
                              static_cast<float>(w1->x - 0.49 * w1->size_x),
                              static_cast<float>(w1->y + 0.49 * w1->size_y),
                              ee_energy), 0.25f),
          "columns increase with +x and rows increase with +y");
    check(close_to(bias->bias(*w1,
                              static_cast<float>(w1->x - 2.0 * w1->size_x),
                              static_cast<float>(w1->y + 2.0 * w1->size_y),
                              ee_energy), 0.25f),
          "out-of-cell positions clamp to edge bin");
    check(close_to(bias->bias(*w1, static_cast<float>(w1->x),
                              static_cast<float>(w1->y), ep_energy), -0.20f),
          "center ep cell lookup above transition band");

    // Linear ee->ep blend across the module's transition band.
    check(close_to(bias->bias(*w1, static_cast<float>(w1->x),
                              static_cast<float>(w1->y),
                              0.5f * (band_lower + band_upper)),
                   -0.05f, 1e-4f),
          "transition midpoint blends ee and ep equally");
    check(close_to(bias->bias(*w1, static_cast<float>(w1->x),
                              static_cast<float>(w1->y),
                              band_lower + 0.25f * width),
                   0.10f + 0.25f * (-0.20f - 0.10f), 1e-4f),
          "transition lower quarter favours ee");
    check(close_to(bias->bias(*w1, static_cast<float>(w1->x),
                              static_cast<float>(w1->y),
                              band_lower + 0.75f * width),
                   0.10f + 0.75f * (-0.20f - 0.10f), 1e-4f),
          "transition upper quarter favours ep");
    check(close_to(bias->bias(*w1, static_cast<float>(w1->x),
                              static_cast<float>(w1->y),
                              band_lower - 1.f), 0.10f),
          "below the band uses pure ee");
    check(close_to(bias->bias(*w1, static_cast<float>(w1->x),
                              static_cast<float>(w1->y),
                              band_upper + 1.f), -0.20f),
          "above the band uses pure ep");
    check(close_to(bias->correction_factor(*g1, static_cast<float>(g1->x),
                                           static_cast<float>(g1->y), 2100.f), 1.f),
          "PbGlass uses identity correction");

    // Adaptive x reduction: a central module's ee/ep x*sigma ranges overlap at
    // the default x=3.5 sigma, so the band is rebuilt at x=1 sigma.
    const auto *central = hycal.module_by_name("W527");
    check(central != nullptr && central->is_pwo4(), "find central module W527");
    if (central) {
        const auto sigma_at = fdec::HyCalEnergyBias::energy_sigma;
        const float r = std::sqrt(central->x * central->x +
                                  central->y * central->y);
        const float theta = std::atan2(r, hycal_z) *
                            180.f / 3.14159265358979f;
        const float ep_c =
            fdec::HyCalEnergyBias::expected_energy(theta, 2200.f, true);
        const float ee_c =
            fdec::HyCalEnergyBias::expected_energy(theta, 2200.f, false);
        const float default_lo = ee_c + 3.5f * sigma_at(ee_c);
        const float default_hi = ep_c - 3.5f * sigma_at(ep_c);
        check(default_lo >= default_hi,
              "default x=3.5 sigma ranges overlap for central module");
        check(close_to(bias->band_lower[central->index],
                       ee_c + sigma_at(ee_c), 0.5f) &&
              close_to(bias->band_upper[central->index],
                       ep_c - sigma_at(ep_c), 0.5f),
              "central module band rebuilt at x=1 sigma");
    }
    check(close_to(bias->correction_factor(*w1, static_cast<float>(w1->x),
                                           static_cast<float>(w1->y), 2100.f), 1.25f),
          "ep bias converts to reciprocal correction factor");

    const fs::path ee10_path = fixture_dir / "ee10.json";
    const fs::path ep10_path = fixture_dir / "ep10.json";
    write_fixture(ee10_path, 0.11f, 0.37f, 10);
    write_fixture(ep10_path, -0.21f, -0.31f, 10);
    auto bias10 = fdec::LoadHyCalEnergyBias(
        ee10_path.string(), ep10_path.string(), hycal, 2200.f, hycal_z);
    check(bias10->ee_grid_size == 10 && bias10->ep_grid_size == 10,
          "load 10x10 grid sizes");
    check(bias10->ee_cells_loaded == 100 && bias10->ep_cells_loaded == 100,
          "load 100 cells from each 10x10 table");
    check(close_to(bias10->bias(*w1, static_cast<float>(w1->x),
                                static_cast<float>(w1->y), ee_energy), 0.11f),
          "10x10 center cell lookup");
    check(close_to(bias10->bias(*w1,
                                static_cast<float>(w1->x - 0.49 * w1->size_x),
                                static_cast<float>(w1->y + 0.49 * w1->size_y),
                                ee_energy), 0.37f),
          "10x10 edge cell lookup");

    const fs::path ee8_path = fixture_dir / "ee8.json";
    const fs::path ep8_path = fixture_dir / "ep8.json";
    write_fixture(ee8_path, 0.13f, 0.38f, 8);
    write_fixture(ep8_path, -0.23f, -0.32f, 8);
    auto bias8 = fdec::LoadHyCalEnergyBias(
        ee8_path.string(), ep8_path.string(), hycal, 2200.f, hycal_z);
    check(bias8->ee_grid_size == 8 && bias8->ep_grid_size == 8,
          "load 8x8 grid sizes");
    check(bias8->ee_cells_loaded == 64 && bias8->ep_cells_loaded == 64,
          "load 64 cells from each 8x8 table");
    check(close_to(bias8->bias(*w1, static_cast<float>(w1->x),
                               static_cast<float>(w1->y), ee_energy), 0.13f),
          "8x8 center cell lookup");
    check(close_to(bias8->bias(*w1,
                               static_cast<float>(w1->x - 0.49 * w1->size_x),
                               static_cast<float>(w1->y + 0.49 * w1->size_y),
                               ee_energy), 0.38f),
          "8x8 edge cell lookup");

    check(close_to(fdec::SelectHyCalEnergyBiasSet(728.9f).nominal_mev, 700.f),
          "select nearest 0.7 GeV parameter set");
    check(close_to(fdec::SelectHyCalEnergyBiasSet(2108.8f).nominal_mev, 2200.f),
          "select nearest 2.2 GeV parameter set");
    check(close_to(fdec::SelectHyCalEnergyBiasSet(3488.43f).nominal_mev, 3500.f),
          "select nearest 3.5 GeV parameter set");

    fdec::ClusterConfig config;
    config.min_module_energy = 0.f;
    config.min_center_energy = 10.f;
    config.min_cluster_energy = 50.f;
    config.non_linear_corr = false;
    config.energy_bias_correction = true;
    config.energy_bias = bias;

    fdec::HyCalCluster clusterer(hycal);
    clusterer.SetConfig(config);
    clusterer.AddHit(w1->index, 2100.f, 0.f);
    clusterer.FormClusters();
    std::vector<fdec::ClusterHit> hits;
    clusterer.ReconstructHits(hits);
    check(hits.size() == 1, "reconstruct one W1 cluster");
    if (hits.size() == 1) {
          check(close_to(hits[0].linear_corr, 1.f),
              "energy bias does not change non-linearity factor");
          check(close_to(hits[0].bias_corr, 1.25f),
              "cluster reports energy-bias correction separately");
        check(close_to(hits[0].energy, 2625.f, 0.01f),
              "cluster applies energy-bias correction before output");
    }

    config.energy_bias_correction = false;
    clusterer.SetConfig(config);
    clusterer.Clear();
    clusterer.AddHit(w1->index, 2100.f, 0.f);
    clusterer.FormClusters();
    clusterer.ReconstructHits(hits);
        check(hits.size() == 1 && close_to(hits[0].bias_corr, 1.f) &&
            close_to(hits[0].energy, 2100.f),
          "disabled correction preserves cluster energy");

        const fs::path recon_path = fixture_dir / "reconstruction_config.json";
        {
          std::ofstream output(recon_path);
          output << json({
            {"runinfo", "runinfo/general.json"},
            {"hycal", {{"energy_bias_correction", true}}}
          }).dump(2) << '\n';
        }
        auto pipeline = prad2::PipelineBuilder()
          .set_database_dir(DATABASE_DIR)
          .set_recon_config(recon_path.string())
          .set_run_number(24560)
          .set_log_stream(nullptr)
          .build();
        check(close_to(pipeline.run_cfg.Ebeam, 728.9f),
            "PipelineBuilder loads representative 0.7 GeV run");
        check(close_to(pipeline.hycal_energy_bias_nominal, 700.f),
            "PipelineBuilder selects 0.7 GeV energy-bias files");
        check(pipeline.hycal_energy_bias != nullptr &&
            pipeline.hycal_energy_bias->ee_cells_loaded > 0 &&
            pipeline.hycal_energy_bias->ep_cells_loaded > 0,
            "PipelineBuilder loads both ee and ep tables");
        check(pipeline.hycal_cluster_cfg.energy_bias == pipeline.hycal_energy_bias,
            "PipelineBuilder propagates table into ClusterConfig");
        check(pipeline.hycal_energy_bias_ee_path.find("0p7GeV_ee.json") !=
              std::string::npos &&
            pipeline.hycal_energy_bias_ep_path.find("0p7GeV_ep.json") !=
              std::string::npos,
            "PipelineBuilder exposes resolved ee and ep paths");

    fs::remove_all(fixture_dir);
    return finish("energy-bias", "HyCal energy-bias");
}
