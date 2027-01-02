// hycal_energy_bowl_shape.cpp : to correct the reconstructed energy non-uniformity depending on
// the position of the cluster within the calorimeter modules.
//
// Measure the reconstructed-energy response at different positions within each
// module, normalize to the module-centre expected energy, and compare its
// fitted peak with that same reference. Each module is divided into
// a 5x5, 8x8, or 10x10 grid with one reconstructed-energy histogram per cell
// (map below). The diagram shows the default 5x5 layout; larger grids use the
// same orientation.
// The histograms use h1_energy_grid_allModule[module][column][row]. Columns increase
// with the local HyCal X coordinate, and rows increase with local HyCal Y.
// column   0   1   2   3   4
// row     +---+---+---+---+---+     beam top (+Y) ^
//  4      |   |   |   |   |   |                   |
//  3      |   |   |   |   |   |
//  2      |   |   |   |   |   |     beam right (+X) ->
//  1      |   |   |   |   |   |
//  0      |   |   |   |   |   |
//         +---+---+---+---+---+

#include "PhysicsTools.h"
#include "HyCalSystem.h"
#include "HyCalCluster.h"
#include "HyCalEnergyBias.h"
#include "MatchingTools.h"
#include "EventData.h"
#include "EventData_io.h"
#include "InstallPaths.h"
#include "ConfigSetup.h"
#include "ToolUtils.h"

#include <TFile.h>
#include <TTree.h>
#include <TH1.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TString.h>
#include <TCanvas.h>

#include <iostream>
#include <array>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <atomic>
#include <memory>
#include <mutex>
#include <getopt.h>
#include <nlohmann/json.hpp>

using namespace analysis;

using EventVars_Recon = prad2::ReconEventData;

int energy_bins = 400; double energy_min = 0., energy_max = 4000.;

// Modules map that want to draw
// W456 W457 W458 W459 W460 W461 W462 W463
// W490 W491 W492 W493 W494 W495 W496 W497
// W524 W525                     W530 W531
// W558 W559                     W564 W565
// W592 W593                     W598 W599
// W626 W627                     W632 W633
// W660 W661 W662 W663 W664 W665 W666 W667
// W694 W695 W696 W697 W698 W699 W700 W701
const std::array<int, 48> module_numbers = {
    456, 457, 458, 459, 460, 461, 462, 463,
    490, 491, 492, 493, 494, 495, 496, 497,
    524, 525, 530, 531,
    558, 559, 564, 565,
    592, 593, 598, 599,
    626, 627, 632, 633,
    660, 661, 662, 663, 664, 665, 666, 667,
    694, 695, 696, 697, 698, 699, 700, 701
};
const std::array<int, 48> module_canvas_pads = {
     1,  2,  3,  4,  5,  6,  7,  8,
     9, 10, 11, 12, 13, 14, 15, 16,
    17, 18, 23, 24,
    25, 26, 31, 32,
    33, 34, 39, 40,
    41, 42, 47, 48,
    49, 50, 51, 52, 53, 54, 55, 56,
    57, 58, 59, 60, 61, 62, 63, 64
};
const int module_count = module_numbers.size();

struct HistResult {
    std::unique_ptr<TH2F> h2_hit_module_hycal;
    std::unique_ptr<TH2F> h2_hit_module_gem;
    std::vector<std::vector<std::vector<std::unique_ptr<TH1F>>>> h1_energy_grid_allModule;
    long long events_processed = 0;
};

struct SharedFillLocks {
    std::array<std::mutex, 1156> module;
    std::mutex hit_maps;
    std::atomic<long long> events_processed{0};
};

enum class EnergyMode { Ep, Ee };

static bool useCrystalBallForModule(const fdec::Module &module,
                                    const RunConfig &run_config,
                                    EnergyMode mode)
{
    // Ee always uses GEM kinematics, independently of the ep-only option.
    return mode == EnergyMode::Ep && run_config.Ebeam < 1000.f
        && std::atan2(std::hypot(module.x, module.y), run_config.hycal_z) * 180.f / M_PI < 1.270f;
}

// Return zero when neither the fit nor the expected-energy window is usable.
// Keep source binning/content intact: neighboring cells may reuse these spectra.
static double fitCellEnergy(HistResult &result, int module_index,
                            int column, int row, int grid_size,
                            double expected_energy, bool use_crystal_ball,
                            bool &used_fit)
{
    used_fit = false;
    if (!std::isfinite(expected_energy) || expected_energy <= 0.) return 0.;

    const auto &module_grids = result.h1_energy_grid_allModule[module_index];
    TH1F *hist = module_grids[column][row].get();
    std::unique_ptr<TH1F> neighborhood;
    if (hist->GetEntries() < 300) {
        neighborhood.reset(static_cast<TH1F *>(hist->Clone(
            Form("h1_energy_neighborhood_W%d_%d_%d", module_index + 1, column, row))));
        neighborhood->SetDirectory(nullptr);
        // A centered 5x5 window, clipped (not shifted) at module boundaries.
        for (int col = std::max(0, column - 2);
             col <= std::min(grid_size - 1, column + 2); ++col) {
            for (int r = std::max(0, row - 2);
                 r <= std::min(grid_size - 1, row + 2); ++r) {
                if (col == column && r == row) continue;
                neighborhood->Add(module_grids[col][r].get());
            }
        }
        hist = neighborhood.get();
    }
    if (hist->GetEntries() < 100) return 0.;

    if (hist->GetEntries() >= 300) {
        TH1F *fit_hist = hist;
        const auto fit = analysis::PhysicsTools::fitPeak(
            fit_hist, static_cast<float>(expected_energy), true, use_crystal_ball);
        if (std::isfinite(fit[0]) && fit[0] > 0.) {
            used_fit = true;
            return fit[0];
        }
    }

    // Low statistics or a failed fit: use the unrebinned peak core rather
    // than allowing a broad tail/background to dominate the fallback mean.
    const double half_window = std::min(
        0.2 * expected_energy,
        2.5 * fdec::HyCalEnergyBias::energy_sigma(static_cast<float>(expected_energy)));
    double counts = 0., energy_sum = 0.;
    for (int bin = 1; bin <= hist->GetNbinsX(); ++bin) {
        const double energy = hist->GetBinCenter(bin);
        if (std::abs(energy - expected_energy) > half_window)
            continue;
        const double count = hist->GetBinContent(bin);
        counts += count;
        energy_sum += count * energy;
    }
    return counts >= 200. ? energy_sum / counts : 0.;
}

static std::unique_ptr<HistResult> makeHistResult(const std::string &suffix,
                                                  int grid_size);
static bool processRootFile(const std::string &input_file, const RunConfig &run_config,
                            const std::string &db_dir, long long max_events,
                            int grid_size, EnergyMode mode,
                            bool use_gem_hit,
                            HistResult *result, SharedFillLocks *fill_locks);
static bool loadSeedBias(const std::string &seed_file,
                         int &seed_grid_size,
                         std::vector<std::vector<std::vector<float>>> &seed_bias);
static double expectedEnergyForModule(const fdec::Module &module,
                                      const RunConfig &run_config, EnergyMode mode);

int main(int argc, char *argv[])
{
    std::string db_dir = prad2::database_dir();

    // ── Argument parsing ─────────────────────────────────────────────────────
    std::string output_name;
    std::string seed_file;
    int  max_events  = -1;
    int  num_threads = 4;
    int  num_files   = -1;
    int  grids       = fdec::HyCalEnergyBias::GRID_SIZE;
    bool grid_option_set = false;
    EnergyMode mode = EnergyMode::Ep;
    bool use_gem_hit = false;

    // getopt_long_only reports an unknown word option such as '-xyz' as one
    // unrecognized option instead of splitting it into short options.
    static option long_options[] = {
        {"ep_mode", no_argument, nullptr, 1000},
        {"ee_mode", no_argument, nullptr, 1001},
        {"gem_hit", no_argument, nullptr, 1002},
        {nullptr, 0, nullptr, 0}
    };
    int opt;
    while ((opt = getopt_long_only(argc, argv, "o:n:f:j:g:s:m:",
                                   long_options, nullptr)) != -1) {
        switch (opt) {
            case 'o': output_name = optarg; break;
            case 's': seed_file     = optarg; break;
            case 'n': max_events       = std::atoi(optarg); break;
            case 'f': num_files        = std::atoi(optarg); break;
            case 'j': num_threads     = std::atoi(optarg); break;
            case 'm':
                if (std::string(optarg) == "ep") mode = EnergyMode::Ep;
                else if (std::string(optarg) == "ee") mode = EnergyMode::Ee;
                else {
                    std::cerr << "Invalid energy mode '" << optarg
                              << "'. Choose ep or ee.\n";
                    return 1;
                }
                break;
            case 1000: mode = EnergyMode::Ep; break;
            case 1001: mode = EnergyMode::Ee; break;
            case 1002: use_gem_hit = true; break;
            case 'g':
                grid_option_set = true;
                if (!ParseIntOption(optarg, grids) ||
                    !fdec::HyCalEnergyBias::supports_grid_size(grids)) {
                    std::cerr << "Invalid grid size: " << optarg
                              << " (supported values: 5, 8, or 10).\n";
                    return 2;
                }
                break;
        }
    }

    std::vector<std::string> root_files =
        CollectInputs(argc, argv, optind, IsReconRootName, num_files);
    if (root_files.empty()) {
        std::cerr << "No input files specified.\n";
        std::cerr << "Usage: hycal_energy_bowl_shape <input_recon.root|dir> [more...] "
                 "-o <output_name> [-n max_events] [-f nfiles] [-j threads] "
                 "[-g 5|8|10] [-s seed_bias.json] [-m ep|ee] "
                 "[--ep_mode|--ee_mode] [--gem_hit]\n";
        return 1;
    }

    if (output_name.empty()) {
        std::cerr << "No output prefix provided. Please pass -o <output_prefix>.\n";
        return 1;
    }

    std::vector<std::vector<std::vector<float>>> seed_bias(
        1156, std::vector<std::vector<float>>(
            grids, std::vector<float>(grids, 0.f)));
    int seed_grid_size = grids;
    if (!seed_file.empty()) {
        if (!loadSeedBias(seed_file, seed_grid_size, seed_bias)) return 1;
        if (!grid_option_set) {
            grids = seed_grid_size;
        } else if (grids != seed_grid_size) {
            std::cerr << "Seed grid size " << seed_grid_size
                      << " does not match requested grid size " << grids << ".\n";
            return 1;
        }
        std::cout << "Using seed bias JSON: " << seed_file
                  << " (" << grids << "x" << grids << ")\n";
    }

    InitRootThreading();

    int run_num = get_run_int(root_files.front());
    gRunConfig = LoadRunConfig(db_dir + "/runinfo/general.json", run_num);

    if (gRunConfig.Ebeam < 3000.0f) {
        energy_bins = 300; energy_max = 3000.;
    }
    if (gRunConfig.Ebeam < 1000.0f) {
        energy_bins = 120; energy_max = 900.;
    }

    const auto file_limits = DistributeEventBudget(root_files, "recon", max_events);

    auto merged = makeHistResult("", grids);
    SharedFillLocks fill_locks;
    RunFilesInRounds(root_files, num_threads, [&](int idx, int) {
        return processRootFile(root_files[idx], gRunConfig, db_dir, file_limits[idx],
                               grids, mode, use_gem_hit, merged.get(), &fill_locks);
    });
    merged->events_processed = fill_locks.events_processed.load();

    fdec::HyCalSystem hycal;
    hycal.Init(db_dir + "/hycal_map.json");

    // Copies of the drawn modules' grids for energy_grids_W<N>/, so the
    // display fits below attach their functions to the copies only.
    std::vector<std::vector<std::vector<std::unique_ptr<TH1F>>>> energy_grids(
        module_count);
    for (auto &module_grids : energy_grids) {
        module_grids.resize(grids);
        for (auto &column_grids : module_grids)
            column_grids.resize(grids);
    }
    std::array<std::unique_ptr<TH2F>, module_count> bowl_shapes;
    for (int m = 0; m < module_count; ++m) {
        const int module_number = module_numbers[m];
        bowl_shapes[m] = std::make_unique<TH2F>(
            Form("h2_bowl_shape_W%d", module_number),
            Form("Bowl Shape W%d;X;Y;E_{norm}/E_{expect,module}", module_number),
            grids, 0, grids, grids, 0, grids);
        const auto *module = hycal.module_by_id(1000 + module_number);
        if (!module) {
            std::cerr << "Cannot find HyCal module W" << module_number << "\n";
            return 1;
        }
        const double expected_energy = expectedEnergyForModule(
            *module, gRunConfig, mode);
        for (int i = 0; i < grids; ++i) {
            for (int j = 0; j < grids; ++j) {
                auto &grid = energy_grids[m][i][j];
                grid.reset(static_cast<TH1F *>(
                    merged->h1_energy_grid_allModule[module_number - 1][i][j]->Clone(
                        Form("h1_energy_grid_W%d_%d_%d", module_number, i, j))));
                grid->SetTitle(Form("Energy Grid W%d;E_{norm} [MeV];Counts", module_number));
                const bool use_crystal_ball = useCrystalBallForModule(
                    *module, gRunConfig, mode);
                auto fit = analysis::PhysicsTools::fitPeak(
                    grid.get(), static_cast<float>(expected_energy), true,
                    use_crystal_ball);
                
                // Use the histogram mean when the fit failed or there are too few entries.
                if (grid->GetEntries() < 200) fit[0] = 0;
                const double energy = fit[0] != 0 ? fit[0] : grid->GetMean();
                bowl_shapes[m]->SetBinContent(
                    i + 1, j + 1, energy / expected_energy);
            }
        }
    }

    TCanvas bowl_modules("bowl_modules", "HyCal Module Bowl Shapes", 3200, 3200);
    bowl_modules.Divide(8, 8, 0.002, 0.002);
    for (int m = 0; m < module_count; ++m) {
        bowl_modules.cd(module_canvas_pads[m]);
        gPad->SetLeftMargin(0.10);
        gPad->SetRightMargin(0.10);
        gPad->SetBottomMargin(0.05);
        bowl_shapes[m]->SetStats(0);
        bowl_shapes[m]->SetMinimum(0.98);
        bowl_shapes[m]->SetMaximum(1.02);
        bowl_shapes[m]->GetXaxis()->SetTitleSize(0.05);
        bowl_shapes[m]->GetYaxis()->SetTitleSize(0.05);
        bowl_shapes[m]->GetZaxis()->SetTitleSize(0.05);
        bowl_shapes[m]->GetXaxis()->SetTitleOffset(1.8);
        bowl_shapes[m]->GetYaxis()->SetTitleOffset(2.0);
        bowl_shapes[m]->GetZaxis()->SetTitleOffset(1.3);
        bowl_shapes[m]->GetXaxis()->CenterTitle();
        bowl_shapes[m]->GetYaxis()->CenterTitle();
        bowl_shapes[m]->GetZaxis()->CenterTitle();
        bowl_shapes[m]->Draw("LEGO2");
        gPad->SetTheta(30.);
        gPad->SetPhi(40.);
        gPad->Update();
    }
    bowl_modules.Update();

    // fit the grids histograms for each module
    std::vector<std::vector<std::vector<float>>> energy_bias(
        1156, std::vector<std::vector<float>>(
            grids, std::vector<float>(grids, 0.f)));
    if (!seed_file.empty()) {
        energy_bias = seed_bias;
    }
    int fit_count = 0, mean_count = 0, analyzed_module_count = 0;
    for (int m = 0; m < 1156; ++m) {
        const auto *module = hycal.module_by_id(1001 + m);
        if (!module) continue;
        if (!InHyCalRing(module->x, module->y, 2.0, 16.)) continue;
        ++analyzed_module_count;
        const double expected_energy = expectedEnergyForModule(
            *module, gRunConfig, mode);
        for (int i = 0; i < grids; ++i) {
            for (int j = 0; j < grids; ++j) {
                const bool use_crystal_ball = useCrystalBallForModule(
                    *module, gRunConfig, mode);
                bool used_fit = false;
                const double energy = fitCellEnergy(
                    *merged, m, i, j, grids, expected_energy,
                    use_crystal_ball, used_fit);
                if (!std::isfinite(energy) || energy <= 0.) continue;
                if (used_fit) ++fit_count;
                else ++mean_count;
                const double residual_bias =
                    std::clamp(energy / expected_energy - 1.0, -0.1, 0.2);
                if (!seed_file.empty()) {
                    const double cumulative_bias =
                        (1.0 + seed_bias[m][i][j]) *
                        (1.0 + residual_bias) - 1.0;
                    energy_bias[m][i][j] =
                        static_cast<float>(std::clamp(cumulative_bias, -0.1, 0.2));
                } else {
                    energy_bias[m][i][j] =
                        static_cast<float>(residual_bias);
                }
            }
        }
    }
    std::cout << "Fit count: " << fit_count << ", Mean count: " << mean_count << ", Module count: " << analyzed_module_count << ", Grids: " << analyzed_module_count * grids * grids << "\n";

    // output energy bias for each module and grid to a json file to put in database
    // structure of the JSON file:
    // {
    //     "grid_size": 5, 8, or 10,
    //     "W555": { "yN": { "xN": bias, ... }, ... }
    // }
    const std::string output_json_name = output_name + ".json";
    std::ofstream json_output(output_json_name);
    if (!json_output) {
        std::cerr << "Cannot create output file " << output_json_name << "\n";
        return 1;
    }
    json_output << std::fixed << std::setprecision(6)
                << "{\n  \"grid_size\": " << grids << ",\n";
    bool first_module = true;
    for (int m = 0; m < 1156; ++m) {
        if (!hycal.module_by_id(1001 + m)) continue;
        if (!first_module) json_output << ",\n";
        first_module = false;
        json_output << "  \"W" << m + 1 << "\": {\n";
        for (int row = grids - 1; row >= 0; --row) {
            json_output << "    \"y" << row << "\": {";
            for (int col = 0; col < grids; ++col) {
                if (col > 0) json_output << ",";
                json_output << " \"x" << col << "\": "
                            << energy_bias[m][col][row];
            }
            json_output << " }" << (row > 0 ? "," : "") << "\n";
        }
        json_output << "  }";
    }
    json_output << "\n}\n";
    json_output.close();
    std::cout << "Wrote energy-bias JSON to " << output_json_name << "\n";

    // TH1::Fit draws into the active pad, which is pad 64 after the loop above.
    // Restore W701 after all fits before persisting the combined canvas.
    bowl_modules.cd(module_canvas_pads.back());
    gPad->Clear();
    bowl_shapes.back()->Draw("LEGO2");
    bowl_modules.Modified();
    bowl_modules.Update();

    const std::string output_file_name = output_name + ".root";
    TFile output_file(output_file_name.c_str(), "RECREATE");
    if (output_file.IsZombie()) {
        std::cerr << "Cannot create output file " << output_file_name << "\n";
        return 1;
    }
    merged->h2_hit_module_hycal->Write();
    merged->h2_hit_module_gem->Write();

    for (int m = 0; m < module_count; ++m) {
        const std::string directory = Form("energy_grids_W%d", module_numbers[m]);
        output_file.mkdir(directory.c_str());
        output_file.cd(directory.c_str());
        for (int i = 0; i < grids; ++i) {
            for (int j = 0; j < grids; ++j) {
                energy_grids[m][i][j]->Write();
            }
        }
    }
    output_file.cd();
    for (const auto &bowl_shape : bowl_shapes) bowl_shape->Write();
    bowl_modules.Write("bowl_shapes_8x8");
    output_file.mkdir("energy_grids_allModule");
    output_file.cd("energy_grids_allModule");
    for (int m = 0; m < 1156; ++m) {
        for (int i = 0; i < grids; ++i) {
            for (int j = 0; j < grids; ++j) {
                merged->h1_energy_grid_allModule[m][i][j]->Write();
            }
        }
    }
    output_file.Close();

}

static double expectedEnergyForModule(const fdec::Module &module,
                                      const RunConfig &run_config, EnergyMode mode)
{
    const double radius = std::hypot(module.x, module.y);
    const double z_position = run_config.hycal_z;
    double angle = std::atan2(
        radius, z_position) *
        180.0 / 3.14159265358979323846;
    double expect_energy = analysis::PhysicsTools::ExpectedEnergy(
        angle, run_config.Ebeam, mode == EnergyMode::Ep ? "ep" : "ee");
    angle = std::atan2(radius, z_position + fdec::shower_depth(module.id, expect_energy)) *
        180.0 / 3.14159265358979323846;
    return analysis::PhysicsTools::ExpectedEnergy(
        angle, run_config.Ebeam, mode == EnergyMode::Ep ? "ep" : "ee");
}

static bool loadSeedBias(const std::string &seed_file,
                         int &seed_grid_size,
                         std::vector<std::vector<std::vector<float>>> &seed_bias)
{
    std::ifstream input(seed_file);
    if (!input) {
        std::cerr << "Cannot open seed bias JSON: " << seed_file << "\n";
        return false;
    }

    nlohmann::json root;
    try {
        input >> root;
    } catch (const nlohmann::json::exception &error) {
        std::cerr << "Cannot parse seed bias JSON " << seed_file
                  << ": " << error.what() << "\n";
        return false;
    }
    if (!root.is_object()) {
        std::cerr << "Seed bias JSON is not an object: " << seed_file << "\n";
        return false;
    }

    seed_grid_size = fdec::HyCalEnergyBias::GRID_SIZE;
    if (root.contains("grid_size")) {
        const auto &grid_node = root["grid_size"];
        if (!grid_node.is_number_integer()) {
            std::cerr << "Seed bias JSON has invalid grid_size: " << seed_file << "\n";
            return false;
        }
        seed_grid_size = grid_node.get<int>();
    }
    if (!fdec::HyCalEnergyBias::supports_grid_size(seed_grid_size)) {
        std::cerr << "Seed bias JSON has unsupported grid_size " << seed_grid_size
                  << ": " << seed_file << "\n";
        return false;
    }

    seed_bias.assign(
        1156, std::vector<std::vector<float>>(
            seed_grid_size, std::vector<float>(seed_grid_size, 0.f)));

    int loaded = 0;
    for (int m = 0; m < 1156; ++m) {
        const std::string module_name = "W" + std::to_string(m + 1);
        const auto module_it = root.find(module_name);
        if (module_it == root.end() || !module_it->is_object()) continue;
        for (int row = 0; row < seed_grid_size; ++row) {
            const auto row_it = module_it->find("y" + std::to_string(row));
            if (row_it == module_it->end() || !row_it->is_object()) continue;
            for (int col = 0; col < seed_grid_size; ++col) {
                const auto cell_it = row_it->find("x" + std::to_string(col));
                if (cell_it == row_it->end() || !cell_it->is_number()) continue;
                const double value = cell_it->get<double>();
                if (!std::isfinite(value)) continue;
                seed_bias[m][col][row] =
                    static_cast<float>(std::clamp(value, -0.1, 0.2));
                ++loaded;
            }
        }
    }
    if (loaded == 0) {
        std::cerr << "Seed bias JSON contains no usable W1..W1156 cells: "
                  << seed_file << "\n";
        return false;
    }
    std::cout << "Loaded " << loaded << " seed bias cells\n";
    return true;
}

static std::unique_ptr<HistResult> makeHistResult(const std::string &suffix,
                                                  int grid_size)
{
    auto result = std::make_unique<HistResult>();
    const std::string name_suffix = suffix.empty() ? "" : "_" + suffix;
    result->h2_hit_module_hycal = std::make_unique<TH2F>(
        Form("h2_hit_module_hycal%s", name_suffix.c_str()),
        "HyCal Hit Distribution (Module);(X_{hycal}-X_{cell center})/d_{cell size};(Y_{hycal}-Y_{cell center})/d_{cell size}",
        100, -0.5, 0.5, 100, -0.5, 0.5);
    result->h2_hit_module_gem = std::make_unique<TH2F>(
        Form("h2_hit_module_gem%s", name_suffix.c_str()),
        "GEM Hit Distribution (Module);(X_{gem}-X_{cell center})/d_{cell size};(Y_{gem}-Y_{cell center})/d_{cell size}",
        100, -0.5, 0.5, 100, -0.5, 0.5);
    result->h1_energy_grid_allModule.resize(1156);
    for (int m = 0; m < 1156; ++m) {
        result->h1_energy_grid_allModule[m].resize(grid_size);
        for (int i = 0; i < grid_size; ++i) {
            result->h1_energy_grid_allModule[m][i].resize(grid_size);
            for (int j = 0; j < grid_size; ++j) {
                result->h1_energy_grid_allModule[m][i][j] = std::make_unique<TH1F>(
                    Form("h1_energy_grid_allModule_W%d_%d_%d%s",
                        m + 1, i, j, name_suffix.c_str()),
                    Form("Energy Grid All Module W%d;E_{norm} [MeV];Counts",
                        m + 1),
                    energy_bins, energy_min, energy_max);
            }
        }
    }
    return result;
}

static bool processRootFile(const std::string &input_file, const RunConfig &run_config,
                            const std::string &db_dir, long long max_events,
                            int grid_size, EnergyMode mode,
                            bool use_gem_hit,
                            HistResult *result, SharedFillLocks *fill_locks)
{
    TFile input(input_file.c_str(), "READ");
    if (input.IsZombie() || !input.IsOpen()) {
        std::cerr << "Cannot open input file " << input_file << "\n";
        return false;
    }
    auto *tree = dynamic_cast<TTree *>(input.Get("recon"));
    if (!tree) {
        std::cerr << "Input file has no 'recon' tree: " << input_file << "\n";
        return false;
    }

    EventVars_Recon event;
    prad2::SetReconReadBranches(tree, event);
    prad2::ReconMatchVectorBindings match_bindings;
    prad2::BindReconMatchVectorBranches(tree, event, match_bindings);
    fdec::HyCalSystem hycal;
    hycal.Init(db_dir + "/hycal_map.json");

    Long64_t entries = tree->GetEntries();
    if (max_events >= 0) entries = std::min(entries, max_events);
    long long events_processed = 0;
    for (Long64_t entry = 0; entry < entries; ++entry) {
        tree->GetEntry(entry);
        if ((event.trigger_bits & prad2::TBIT_sum) == 0) continue;

        if (mode == EnergyMode::Ep) {
            if (event.n_clusters != 1) continue;
            if (event.cl_nblocks[0] < 3) continue;
            if (fabs(event.cl_energy[0] - run_config.Ebeam) >
                4.0 * 0.03 * std::sqrt(run_config.Ebeam * 1000.))
                continue;

            HCHit hc_hit;
            hc_hit.x = event.cl_x[0];
            hc_hit.y = event.cl_y[0];
            hc_hit.z = event.cl_z[0];
            hc_hit.energy = event.cl_energy[0];
            if (!std::isfinite(hc_hit.z) || hc_hit.z <= 0.f) continue;

            GEMHit gem_hit;
            bool has_gem_hit = false;
            for (int did = 3; did >= 0; --did) {
                if (event.first_match(0, did, gem_hit.x, gem_hit.y, gem_hit.z)
                    && std::isfinite(gem_hit.x) && std::isfinite(gem_hit.y)
                    && std::isfinite(gem_hit.z) && gem_hit.z > 0.f) {
                    has_gem_hit = true;
                    break;
                }
            }
            if (use_gem_hit && !has_gem_hit) continue;
            if (use_gem_hit && event.matchNum != 1) continue;
            // Preserve the beam/target-frame angle before the local shift.
            const double gem_theta = has_gem_hit
                ? std::atan2(std::hypot(gem_hit.x, gem_hit.y), gem_hit.z)
                    * 180.0 / 3.14159265358979323846
                : 0.;
            // Project to HyCal surface
            if (has_gem_hit)
                GetProjection(gem_hit, hc_hit.z);

            // Get the raw reconstructed position before shower depth and beam center correction
            GetProjection(hc_hit, hc_hit.z + fdec::shower_depth(event.cl_center[0], event.cl_energy[0]));

            hc_hit.x -= event.hycal_center_x;
            hc_hit.y -= event.hycal_center_y;
            gem_hit.x -= event.hycal_center_x;
            gem_hit.y -= event.hycal_center_y;

            if (!InHyCalRing(hc_hit.x, hc_hit.y, 2.0, 16.)) continue;

            VetoHits veto_results[4];
            if (run_config.Ebeam < 1000.f){
                FillVetoResult(event, event.cl_time[0], veto_results);
            }

            const float theta = use_gem_hit ? gem_theta : std::atan2(
                std::sqrt(hc_hit.x * hc_hit.x + hc_hit.y * hc_hit.y), hc_hit.z)
                * 180.0f / M_PI;

            if (run_config.Ebeam < 1000.f && theta < 1.3f && Veto_Moller(hc_hit.x, hc_hit.y, veto_results)) continue;

            const auto *mod = hycal.module_by_id(event.cl_center[0]);
            if (!mod) continue;
            // Normalize using the selected beam/target-frame direction.
            const double event_theta = use_gem_hit ? gem_theta : std::atan2(
                std::hypot(event.cl_x[0], event.cl_y[0]), event.cl_z[0])
                * 180.0 / 3.14159265358979323846;
            const double event_expected = analysis::PhysicsTools::ExpectedEnergy(
                event_theta, run_config.Ebeam, "ep");
            const double module_expected = expectedEnergyForModule(*mod, run_config, mode);
            if (!std::isfinite(event_expected) || event_expected <= 0. ||
                !std::isfinite(module_expected) || module_expected <= 0.)
                continue;
            hc_hit.energy *= module_expected / event_expected;
            if (!std::isfinite(hc_hit.energy) || hc_hit.energy <= 0.f) continue;
            const auto [xd_hycal, yd_hycal] =
                mod->cell_offset(hc_hit.x, hc_hit.y);
            const auto [xd_gem, yd_gem] =
                mod->cell_offset(gem_hit.x, gem_hit.y);

            int col, row;
            if (!fdec::HyCalEnergyBias::cell(
                    *mod, hc_hit.x, hc_hit.y, grid_size, col, row))
                continue;
            const int all_module_index = mod->id - 1001;
            {
                std::lock_guard<std::mutex> lock(fill_locks->module[all_module_index]);
                result->h1_energy_grid_allModule[all_module_index][col][row]
                    ->Fill(hc_hit.energy);
            }

            {
                std::lock_guard<std::mutex> lock(fill_locks->hit_maps);
                result->h2_hit_module_hycal->Fill(xd_hycal, yd_hycal);
                if (has_gem_hit)
                    result->h2_hit_module_gem->Fill(xd_gem, yd_gem);
            }
            ++events_processed;
        }

        if (mode == EnergyMode::Ee) {
            if (event.n_clusters > 2) continue;

            if (event.n_clusters == 2) {
                const MollerEvent moller(
                    {event.cl_x[0], event.cl_y[0], event.cl_z[0], event.cl_energy[0]},
                    {event.cl_x[1], event.cl_y[1], event.cl_z[1], event.cl_energy[1]});
                const float theta1 = PhysicsTools::GetThetaAngle(
                    moller.first.x, moller.first.y, moller.first.z);
                const float theta2 = PhysicsTools::GetThetaAngle(
                    moller.second.x, moller.second.y, moller.second.z);
                const bool is_moller =
                    std::isfinite(theta1) && std::isfinite(theta2)
                    && PhysicsTools::isMoller_kinematic(
                        theta1, moller.first.E, theta2, moller.second.E, run_config.Ebeam, 0.03f * 2.0f)
                    && PhysicsTools::isBackToBack(moller, 8.f);
                if (!is_moller) continue;
            }

            for (int j = 0; j < event.n_clusters; ++j) {
                if (event.cl_nblocks[j] < 3) continue;
                if (event.matchFlag[j] == 0) continue;
                if (run_config.Ebeam > 1000.f && event.cl_energy[j] > run_config.Ebeam -
                    3.0f * 0.03f / std::sqrt(run_config.Ebeam / 1000.f) * run_config.Ebeam)
                    continue;

                HCHit hc_hit;
                GEMHit gem_hit;
                hc_hit.x = event.cl_x[j];
                hc_hit.y = event.cl_y[j];
                hc_hit.z = event.cl_z[j];
                hc_hit.energy = event.cl_energy[j];

                VetoHits veto_results[4];
                if (run_config.Ebeam < 1000.f){
                    FillVetoResult(event, event.cl_time[j], veto_results);
                }

                float theta = std::atan2(
                    std::sqrt(hc_hit.x * hc_hit.x + hc_hit.y * hc_hit.y), hc_hit.z)
                    * 180.0f / M_PI;

                if (run_config.Ebeam < 1000.f && theta < 1.3f && !Veto_Moller(hc_hit.x, hc_hit.y, veto_results)) continue;

                bool has_gem_hit = false;
                for (int did = 3; did >= 0; --did) {
                    if (event.first_match(j, did, gem_hit.x, gem_hit.y, gem_hit.z)) {
                        has_gem_hit = true;
                        break;
                    }
                }
                if (!has_gem_hit) continue;
                if (event.matchNum > 0) 
                for (int m = 0; m < event.matchNum; m++){
                    if (event.mHit_cl_index[m] == j){
                        gem_hit.x = event.mHit_gx[m][1];
                        gem_hit.y = event.mHit_gy[m][1];
                        gem_hit.z = event.mHit_gz[m][1];
                    }
                }
                GetProjection(gem_hit, hc_hit.z);

                const auto *mod = hycal.module_by_id(event.cl_center[j]);
                if (!mod) continue;

                // The GEM direction supplies the event expectation; all cells
                // in this module share one module-centre energy reference.
                theta = std::atan2(
                    std::sqrt(gem_hit.x * gem_hit.x + gem_hit.y * gem_hit.y), gem_hit.z) * 180.0f / M_PI;
                const double expect_energy = analysis::PhysicsTools::ExpectedEnergy(
                    theta, run_config.Ebeam, "ee");

                // Get the raw reconstructed position before shower depth and beam center correction
                GetProjection(hc_hit, hc_hit.z + fdec::shower_depth(event.cl_center[j], event.cl_energy[j]));

                hc_hit.x -= event.hycal_center_x;
                hc_hit.y -= event.hycal_center_y;
                gem_hit.x -= event.hycal_center_x;
                gem_hit.y -= event.hycal_center_y;
                if (!InHyCalRing(hc_hit.x, hc_hit.y, 2.0, 16.)) continue;

                const auto [xd_hycal, yd_hycal] =
                    mod->cell_offset(hc_hit.x, hc_hit.y);
                const auto [xd_gem, yd_gem] =
                    mod->cell_offset(gem_hit.x, gem_hit.y);

                int col, row;
                if (!fdec::HyCalEnergyBias::cell(
                        *mod, hc_hit.x, hc_hit.y, grid_size, col, row))
                    continue;
                const double module_expected = expectedEnergyForModule(*mod, run_config, mode);
                if (!std::isfinite(expect_energy) || expect_energy <= 0. ||
                    !std::isfinite(module_expected) || module_expected <= 0.)
                    continue;
                hc_hit.energy *= module_expected / expect_energy;
                if (!std::isfinite(hc_hit.energy) || hc_hit.energy <= 0.f) continue;

                const int all_module_index = mod->id - 1001;
                {
                    std::lock_guard<std::mutex> lock(
                        fill_locks->module[all_module_index]);
                    result->h1_energy_grid_allModule[all_module_index][col][row]
                        ->Fill(hc_hit.energy);
                }

                {
                    std::lock_guard<std::mutex> lock(fill_locks->hit_maps);
                    result->h2_hit_module_hycal->Fill(xd_hycal, yd_hycal);
                    result->h2_hit_module_gem->Fill(xd_gem, yd_gem);
                }
                ++events_processed;
            }
        }
    }
    fill_locks->events_processed.fetch_add(events_processed, std::memory_order_relaxed);
    return true;
}
