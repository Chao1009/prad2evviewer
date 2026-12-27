// gain_refinement.cpp — calculate per-module EP gain ratios from check ROOT files.
//
// Reads E_modules/h1_E_mod_<id> histograms. Consecutive runs are combined
// until a module histogram has more than 500 entries; the fitted ratio is
// written for every run in that group. A final under-threshold group reuses
// the module's latest successful fit, if one exists. Expected peaks use each
// run's beam energy and the shower-depth-corrected module angle.
//
// Usage:
//   prad2ana_gain_refinement <check_RUN_ep.root|dir> [more...] [-o output.json]
//       [-b base.json] [-i] [-l module_list.txt]
//       [-m W_MODULE[,W_MODULE...]] [-a] [-d database_dir]
//   --all-runs  fit the sum of all input runs once per module
//   Target runs come from input filenames and the base JSON.
//   Uses the first target run as reference; beam energy and HyCal z must agree
//   within 1% across targets (allowing small run-to-run survey/beam changes).
//   -o  output JSON file (default: gain_refinement.json)
//   -b  base JSON; add missing ratios (all-runs mode also replaces existing ratios)
//   -i  iterate existing ratios by multiplying with the fitted ratio (requires -b)
//   -l  update only modules listed in the file (one module name per entry)
//   -m  update only the specified W module numbers (1-1156; may combine with -l)
//   -a  explicitly update all W modules (default if -l and -m are not used)
//   -d  database directory (default: compiled-in database path)
// Example:
//   prad2ana_gain_refinement check_025655_ep.root check_025656_ep.root
//       -b old_gain.json -i -a -o gain.json

#include "ConfigSetup.h"
#include "HyCalCluster.h"
#include "HyCalSystem.h"
#include "InstallPaths.h"
#include "PhysicsTools.h"
#include "ToolUtils.h"

#include <TFile.h>
#include <TH1F.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <regex>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>
#include <unordered_set>
#include <getopt.h>

namespace {

constexpr int kModuleIdFirst = 1001;
constexpr int kModuleCount = 1156;
constexpr double kMinimumEntries = 500.0;

struct InputRun {
    std::string path;
    std::string run_text;
    int run_number = -1;
    prad2::RunConfig config;
    std::vector<std::unique_ptr<TH1F>> module_hists;
};

bool parseRunNumber(const std::string &path, std::string &run_text, int &run_number)
{
    static const std::regex pattern(R"(^check_([0-9]+)\_ep.root$)");
    const std::string filename = std::filesystem::path(path).filename().string();
    std::smatch match;
    if (!std::regex_match(filename, match, pattern)) return false;

    run_text = match[1].str();
    try {
        size_t parsed = 0;
        const long value = std::stol(run_text, &parsed);
        if (parsed != run_text.size() || value < 0
                || value > std::numeric_limits<int>::max())
            return false;
        run_number = static_cast<int>(value);
    } catch (const std::exception &) {
        return false;
    }
    return true;
}

bool loadModuleHistograms(InputRun &run,
                          const std::vector<const fdec::Module *> &modules)
{
    TFile input(run.path.c_str(), "READ");
    if (!input.IsOpen() || input.IsZombie()) {
        std::cerr << "Cannot open ROOT file: " << run.path << "\n";
        return false;
    }

    run.module_hists.resize(kModuleCount);
    for (int index = 0; index < kModuleCount; ++index) {
        if (!modules[index]) continue;

        const int module_id = kModuleIdFirst + index;
        const std::string hist_path =
            "E_modules/h1_E_mod_" + std::to_string(module_id);
        auto *hist = dynamic_cast<TH1F *>(input.Get(hist_path.c_str()));
        if (!hist) {
            std::cerr << "Missing or invalid histogram '" << hist_path
                      << "' in " << run.path << "\n";
            return false;
        }

        auto *copy = dynamic_cast<TH1F *>(hist->Clone(hist_path.c_str()));
        if (!copy) {
            std::cerr << "Cannot clone histogram '" << hist_path
                      << "' from " << run.path << "\n";
            return false;
        }
        copy->SetDirectory(nullptr);
        run.module_hists[index].reset(copy);
    }
    return true;
}

float expectedPeak(const fdec::Module &module, const prad2::RunConfig &config)
{
    const float mod_x = module.x;
    const float mod_y = module.y;
    float theta = std::atan2(
        std::sqrt(mod_x * mod_x + mod_y * mod_y), config.hycal_z)
        * 180.0f / M_PI;
    float expected_energy = analysis::PhysicsTools::ExpectedEnergy(
        theta, config.Ebeam, "ep");
    theta = std::atan2(std::sqrt(mod_x * mod_x + mod_y * mod_y),
        config.hycal_z + fdec::shower_depth(module.id, expected_energy))
        * 180.0f / M_PI;
    expected_energy = analysis::PhysicsTools::ExpectedEnergy(
        theta, config.Ebeam, "ep");
    return expected_energy;
}

void printUsage(const char *program)
{
    std::cerr << "Usage: " << program
              << " <check_RUN_ep.root|directory> [more...]"
                 " [-o output.json] [-b base.json] [-i]"
                 " [-l module_list.txt] [-m W_MODULE[,W_MODULE...]]"
                 " [-a] [-d database_dir] [--all-runs]\n";
}

bool loadModuleList(const std::string &path,
                    std::unordered_set<std::string> &module_names)
{
    std::ifstream input(path);
    if (!input) {
        std::cerr << "Cannot open module list: " << path << "\n";
        return false;
    }

    std::string line;
    while (std::getline(input, line)) {
        const size_t comment = line.find('#');
        if (comment != std::string::npos) line.erase(comment);
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream entries(line);
        std::string name;
        while (entries >> name) module_names.insert(name);
    }
    if (input.bad()) {
        std::cerr << "Failed reading module list: " << path << "\n";
        return false;
    }
    if (module_names.empty()) {
        std::cerr << "Module list is empty: " << path << "\n";
        return false;
    }
    return true;
}

bool parseModuleNumbers(const std::string &text,
                        std::unordered_set<std::string> &module_names)
{
    if (text.empty()) return false;

    size_t start = 0;
    while (start < text.size()) {
        const size_t comma = text.find(',', start);
        const std::string token = text.substr(
            start, comma == std::string::npos ? std::string::npos : comma - start);
        int module_number = 0;
        const auto result = std::from_chars(
            token.data(), token.data() + token.size(), module_number);
        if (result.ec != std::errc{} || result.ptr != token.data() + token.size()
                || module_number < 1 || module_number > kModuleCount)
            return false;

        module_names.insert("W" + std::to_string(module_number));
        if (comma == std::string::npos) return true;
        start = comma + 1;
    }
    return false;
}

bool normalizeRun(const nlohmann::ordered_json &run, std::string &normalized)
{
    if (!run.is_string()) return false;

    const std::string value = run.get<std::string>();
    if (value.empty() || !std::all_of(value.begin(), value.end(),
            [](char ch) { return ch >= '0' && ch <= '9'; }))
        return false;

    const size_t first_nonzero = value.find_first_not_of('0');
    normalized = first_nonzero == std::string::npos
        ? "0" : value.substr(first_nonzero);
    return true;
}

bool parseRatioValue(const nlohmann::ordered_json &value, double &parsed)
{
    if (!value.is_string()) return false;

    const std::string text = value.get<std::string>();
    size_t consumed = 0;
    try {
        parsed = std::stod(text, &consumed);
    } catch (const std::invalid_argument &) {
        return false;
    } catch (const std::out_of_range &) {
        return false;
    }
    return consumed == text.size() && std::isfinite(parsed) && parsed > 0.0;
}

bool mergeBaseJson(const std::string &base_path, nlohmann::ordered_json &output,
                   bool iteration_mode, bool replace_existing = false)
{
    if (base_path.empty()) return true;

    std::ifstream base_file(base_path);
    if (!base_file) {
        std::cerr << "Cannot open base JSON file: " << base_path << "\n";
        return false;
    }

    nlohmann::ordered_json base;
    try {
        base_file >> base;
    } catch (const nlohmann::json::exception &error) {
        std::cerr << "Cannot parse base JSON file " << base_path
                  << ": " << error.what() << "\n";
        return false;
    }
    if (!base.is_array()) {
        std::cerr << "Base JSON must be an array of module objects: "
                  << base_path << "\n";
        return false;
    }

    std::unordered_set<std::string> module_names;
    for (const auto &module : base) {
        if (!module.is_object() || !module.contains("name")
                || !module["name"].is_string()
                || !module.contains("ratio") || !module["ratio"].is_array()) {
            std::cerr << "Invalid module entry in base JSON: " << base_path << "\n";
            return false;
        }

        const std::string name = module["name"].get<std::string>();
        if (!module_names.insert(name).second) {
            std::cerr << "Duplicate module '" << name
                      << "' in base JSON: " << base_path << "\n";
            return false;
        }

        std::unordered_set<std::string> run_numbers;
        for (const auto &ratio : module["ratio"]) {
            std::string run_number;
            if (!ratio.is_object() || !ratio.contains("run")
                    || !ratio.contains("value")
                    || !ratio["value"].is_string()
                    || !normalizeRun(ratio["run"], run_number)) {
                std::cerr << "Invalid run ratio for module '" << name
                          << "' in base JSON: " << base_path << "\n";
                return false;
            }
            if (!run_numbers.insert(run_number).second) {
                std::cerr << "Duplicate run " << ratio["run"]
                          << " for module '" << name
                          << "' in base JSON: " << base_path << "\n";
                return false;
            }
        }
    }

    for (const auto &new_module : output) {
        const std::string name = new_module["name"].get<std::string>();
        auto module = std::find_if(base.begin(), base.end(),
            [&](const nlohmann::ordered_json &entry) {
                return entry["name"] == name;
            });
        if (module == base.end()) {
            base.push_back(new_module);
            continue;
        }

        auto &base_ratios = (*module)["ratio"];
        for (const auto &new_ratio : new_module["ratio"]) {
            std::string new_run_number;
            if (!normalizeRun(new_ratio["run"], new_run_number)) {
                std::cerr << "Invalid run in generated ratios for module '"
                          << name << "'.\n";
                return false;
            }
            auto ratio = base_ratios.end();
            for (auto existing = base_ratios.begin();
                 existing != base_ratios.end(); ++existing) {
                std::string existing_run_number;
                if (!normalizeRun((*existing)["run"], existing_run_number)) {
                    std::cerr << "Invalid run in base ratios for module '"
                              << name << "'.\n";
                    return false;
                }
                if (existing_run_number == new_run_number) {
                    ratio = existing;
                    break;
                }
            }
            if (ratio == base_ratios.end()) {
                base_ratios.push_back(new_ratio);
            } else if (iteration_mode) {
                double base_value = 0.0;
                double fitted_value = 0.0;
                if (!parseRatioValue((*ratio)["value"], base_value)
                        || !parseRatioValue(new_ratio["value"], fitted_value)) {
                    std::cerr << "Invalid ratio value for module '" << name
                              << "', run " << (*ratio)["run"] << ".\n";
                    return false;
                }

                const double iterated_value = base_value * fitted_value;
                if (!std::isfinite(iterated_value) || iterated_value <= 0.0) {
                    std::cerr << "Invalid iterated ratio for module '" << name
                              << "', run " << (*ratio)["run"] << ".\n";
                    return false;
                }
                std::ostringstream value;
                value << std::fixed << std::setprecision(4) << iterated_value;
                (*ratio)["value"] = value.str();
            } else if (replace_existing) {
                (*ratio)["value"] = new_ratio["value"];
            }
        }
    }

    output = std::move(base);
    return true;
}

bool sortRunRatios(nlohmann::ordered_json &output)
{
    for (auto &module : output) {
        std::vector<std::pair<std::string, nlohmann::ordered_json>> ratios;
        for (const auto &ratio : module["ratio"]) {
            std::string run_number;
            if (!normalizeRun(ratio["run"], run_number)) {
                std::cerr << "Invalid run in output ratios for module '"
                          << module["name"].get<std::string>() << "'.\n";
                return false;
            }
            ratios.emplace_back(std::move(run_number), ratio);
        }

        std::stable_sort(ratios.begin(), ratios.end(),
            [](const auto &left, const auto &right) {
                if (left.first.size() != right.first.size())
                    return left.first.size() < right.first.size();
                return left.first < right.first;
            });

        module["ratio"] = nlohmann::ordered_json::array();
        for (auto &ratio : ratios)
            module["ratio"].push_back(std::move(ratio.second));
    }
    return true;
}

} // namespace

int main(int argc, char *argv[])
{
    std::string output_path = "gain_refinement.json";
    std::string base_path;
    std::string module_list_path;
    std::string module_numbers_arg;
    std::string db_dir = prad2::database_dir();
    bool iteration_mode = false;
    bool all_runs_mode = false;
    bool module_selection_requested = false;
    bool all_modules_requested = false;

    const option long_options[] = {
        {"all-runs", no_argument, nullptr, 'A'},
        {nullptr, 0, nullptr, 0}
    };
    int option = 0;
    while ((option = getopt_long(argc, argv, "o:b:d:l:m:iahA",
                                 long_options, nullptr)) != -1) {
        switch (option) {
            case 'A': all_runs_mode = true; break;
            case 'o': output_path = optarg; break;
            case 'b': base_path = optarg; break;
            case 'd': db_dir = optarg; break;
            case 'l':
                module_list_path = optarg;
                module_selection_requested = true;
                break;
            case 'm':
                module_numbers_arg = optarg;
                module_selection_requested = true;
                break;
            case 'a': all_modules_requested = true; break;
            case 'i': iteration_mode = true; break;
            case 'h':
                printUsage(argv[0]);
                return 0;
            default:
                printUsage(argv[0]);
                return 2;
        }
    }

    if (iteration_mode && base_path.empty()) {
        std::cerr << "Option -i requires a base JSON file via -b.\n";
        printUsage(argv[0]);
        return 2;
    }
    if (all_modules_requested && module_selection_requested) {
        std::cerr << "Option -a cannot be combined with -l or -m.\n";
        printUsage(argv[0]);
        return 2;
    }

    std::unordered_set<std::string> selected_module_names;
    if (module_selection_requested
            && !module_list_path.empty()
            && !loadModuleList(module_list_path, selected_module_names))
        return 2;
    if (!module_numbers_arg.empty()
            && !parseModuleNumbers(module_numbers_arg, selected_module_names)) {
        std::cerr << "Invalid W module list: " << module_numbers_arg
                  << " (expected comma-separated numbers from 1 to "
                  << kModuleCount << ").\n";
        printUsage(argv[0]);
        return 2;
    }
    if (module_selection_requested && selected_module_names.empty()) {
        std::cerr << "No modules selected; provide a non-empty -l file or -m list.\n";
        printUsage(argv[0]);
        return 2;
    }

    const auto inputs = analysis::CollectInputs(
        argc, argv, optind, [](const std::string &name) {
            static const std::regex pattern(R"(^check_[0-9]+\_ep.root$)");
            return std::regex_match(name, pattern);
        });
    if (inputs.empty()) {
        std::cerr << "No check_RUN_ep.root input files found.\n";
        printUsage(argv[0]);
        return 2;
    }

    // Validate the base before fitting; it also supplies the target run inventory.
    nlohmann::ordered_json base = nlohmann::ordered_json::array();
    if (!mergeBaseJson(base_path, base, false)) return 1;
    std::vector<InputRun> targets;
    auto add_target = [&](const std::string &text) {
        InputRun target;
        if (!parseRunNumber("check_" + text + "_ep.root",
                            target.run_text, target.run_number)) return false;
        if (std::none_of(targets.begin(), targets.end(), [&](const auto &existing) {
                return existing.run_number == target.run_number;
            }))
            targets.push_back(std::move(target));
        return true;
    };
    if (all_runs_mode) {
        for (const auto &module : base)
            for (const auto &ratio : module["ratio"])
                if (!add_target(ratio["run"].get<std::string>())) {
                    std::cerr << "Base JSON run number is out of range.\n";
                    return 2;
                }
    }
    std::vector<InputRun> runs;
    runs.reserve(inputs.size());
    for (const std::string &path : inputs) {
        InputRun run;
        run.path = path;
        if (!parseRunNumber(path, run.run_text, run.run_number)) {
            std::cerr << "Input filename must match check_<run>_ep.root: "
                      << path << "\n";
            return 2;
        }
        if (all_runs_mode) add_target(run.run_text);
        runs.push_back(std::move(run));
    }
    std::sort(runs.begin(), runs.end(), [](const InputRun &left, const InputRun &right) {
        return left.run_number < right.run_number;
    });
    for (size_t i = 1; i < runs.size(); ++i) {
        if (runs[i - 1].run_number == runs[i].run_number) {
            std::cerr << "Duplicate input files for run " << runs[i].run_number
                      << ": " << runs[i - 1].path << " and " << runs[i].path << "\n";
            return 2;
        }
    }

    std::sort(targets.begin(), targets.end(), [](const auto &left, const auto &right) {
        return left.run_number < right.run_number;
    });
    fdec::HyCalSystem hycal;
    if (!hycal.Init(db_dir + "/hycal_map.json")) {
        std::cerr << "Cannot load HyCal map from " << db_dir << "/hycal_map.json\n";
        return 1;
    }

    std::vector<const fdec::Module *> modules(kModuleCount, nullptr);
    if (module_selection_requested) {
        for (const std::string &name : selected_module_names) {
            const auto *module = hycal.module_by_name(name);
            if (!module || !module->is_pwo4()
                    || module->id < kModuleIdFirst
                    || module->id >= kModuleIdFirst + kModuleCount) {
                std::cerr << "Unknown PbWO4 module in module list: "
                          << name << "\n";
                return 2;
            }
        }
    }
    for (int index = 0; index < kModuleCount; ++index) {
        const auto *module = hycal.module_by_id(kModuleIdFirst + index);
        if (module && module->is_pwo4()
                && (!module_selection_requested
                    || selected_module_names.count(module->name) > 0))
            modules[index] = module;
    }

    const std::string run_config_path = db_dir + "/runinfo/general.json";
    if (all_runs_mode) {
        for (auto &target : targets) {
            target.config = analysis::LoadRunConfig(run_config_path, target.run_number);
            const auto &reference = targets.front().config;
            if (!(target.config.Ebeam > 0.f) || !(target.config.hycal_z > 0.f)
                    || !std::isfinite(target.config.Ebeam)
                    || !std::isfinite(target.config.hycal_z)
                    || std::abs(target.config.Ebeam - reference.Ebeam) > 0.01f * reference.Ebeam
                    || std::abs(target.config.hycal_z - reference.hycal_z) > 0.01f * reference.hycal_z) {
                std::cerr << "All-runs mode requires compatible positive beam energy and "
                             "HyCal z (within 1%) for every target run; mismatch at run "
                          << target.run_text << "\n";
                return 1;
            }
        }
        std::cout << "All-runs fit: " << inputs.size() << " file(s), "
                  << targets.size() << " target run(s), reference run "
                  << targets.front().run_text << "\n";
    }
    for (auto &run : runs) {
        run.config = analysis::LoadRunConfig(run_config_path, run.run_number);
        if (!(run.config.Ebeam > 0.f) || !(run.config.hycal_z > 0.f)) {
            std::cerr << "Invalid run configuration for run " << run.run_text
                      << " (beam energy or HyCal z is not positive).\n";
            return 1;
        }
        if (!loadModuleHistograms(run, modules)) return 1;
    }

    nlohmann::ordered_json output = nlohmann::ordered_json::array();
    size_t insufficient_count = 0;
    size_t reused_count = 0;
    size_t failed_fit_count = 0;
    for (int index = 0; index < kModuleCount; ++index) {
        const auto *module = modules[index];
        if (!module) continue;

        if (!analysis::InHyCalRing(module->x, module->y, 2.0, 16.)) continue;

        nlohmann::ordered_json module_result = nlohmann::ordered_json::object();
        module_result["name"] = module->name;
        module_result["ratio"] = nlohmann::ordered_json::array();
        std::string last_successful_value;

        size_t start = 0;
        while (start < runs.size()) {
            const std::string merged_name =
                "gain_refinement_" + std::to_string(module->id) + "_"
                + runs[start].run_text;
            auto *merged_raw = dynamic_cast<TH1F *>(
                runs[start].module_hists[index]->Clone(merged_name.c_str()));
            if (!merged_raw) {
                std::cerr << "Cannot create a working histogram for module "
                          << module->name << ", run " << runs[start].run_text << "\n";
                return 1;
            }
            std::unique_ptr<TH1F> merged(merged_raw);
            merged->SetDirectory(nullptr);

            size_t end = start;
            double entries = merged->GetEntries();
            while ((all_runs_mode || entries <= kMinimumEntries) && end + 1 < runs.size()) {
                ++end;
                if (!merged->Add(runs[end].module_hists[index].get())) {
                    std::cerr << "Cannot merge incompatible histograms for module "
                              << module->name << "\n";
                    return 1;
                }
                entries += runs[end].module_hists[index]->GetEntries();
            }
            if (entries <= kMinimumEntries) {
                if (last_successful_value.empty()) {
                    insufficient_count += all_runs_mode ? targets.size() : runs.size() - start;
                } else {
                    for (size_t run_index = start; run_index < runs.size();
                         ++run_index) {
                        nlohmann::ordered_json ratio =
                            nlohmann::ordered_json::object();
                        ratio["run"] = runs[run_index].run_text;
                        ratio["value"] = last_successful_value;
                        module_result["ratio"].push_back(std::move(ratio));
                    }
                    reused_count += runs.size() - start;
                }
                break;
            }

            const float expected = expectedPeak(*module, all_runs_mode
                ? targets.front().config : runs[start].config);
            if (!(expected > 0.0) || !std::isfinite(expected)) {
                failed_fit_count += all_runs_mode ? targets.size() : end - start + 1;
                start = end + 1;
                continue;
            }
            bool use_crystal_ball =
                runs[start].config.Ebeam < 1000.f
                && std::atan2(std::hypot(module->x, module->y), runs[start].config.hycal_z) * 180.f / M_PI < 1.270f;
            use_crystal_ball = false;
            const auto fit = analysis::PhysicsTools::fitPeak(
                merged.get(), expected, true, use_crystal_ball);
            if (!(fit[0] > 0.0) || !std::isfinite(fit[0])) {
                failed_fit_count += all_runs_mode ? targets.size() : end - start + 1;
                start = end + 1;
                continue;
            }

            std::ostringstream value;
            float ratio = fit[0] / expected;
            ratio = (ratio - 1.0f) * 1.1f + 1.0f;
            value << std::fixed << std::setprecision(4) << ratio;
            last_successful_value = value.str();
            const auto &result_runs = all_runs_mode ? targets : runs;
            const size_t result_start = all_runs_mode ? 0 : start;
            const size_t result_end = all_runs_mode ? targets.size() - 1 : end;
            for (size_t run_index = result_start; run_index <= result_end; ++run_index) {
                nlohmann::ordered_json ratio = nlohmann::ordered_json::object();
                ratio["run"] = result_runs[run_index].run_text;
                ratio["value"] = last_successful_value;
                module_result["ratio"].push_back(std::move(ratio));
            }
            start = end + 1;
        }
        output.push_back(std::move(module_result));
    }

    if (!mergeBaseJson(base_path, output, iteration_mode, all_runs_mode)
            || !sortRunRatios(output))
        return 1;

    std::ofstream json_file(output_path);
    if (!json_file) {
        std::cerr << "Cannot create output JSON file: " << output_path << "\n";
        return 1;
    }
    json_file << output.dump(2) << '\n';
    if (!json_file) {
        std::cerr << "Failed writing output JSON file: " << output_path << "\n";
        return 1;
    }

    std::cout << "Wrote module gain ratios to " << output_path << "\n";
    if (insufficient_count > 0) {
        std::cerr << "Warning: " << insufficient_count
                  << " module/run ratios omitted because the combined histogram "
                     "did not exceed " << kMinimumEntries << " entries.\n";
    }
    if (reused_count > 0) {
        std::cerr << "Warning: " << reused_count
                  << " module/run ratios reused the last successful fit because "
                     "the combined histogram did not exceed " << kMinimumEntries << " entries.\n";
    }
    if (failed_fit_count > 0) {
        std::cerr << "Warning: " << failed_fit_count
                  << " module/run ratios omitted because the expected peak or fit "
                     "was invalid.\n";
    }
    return 0;
}
