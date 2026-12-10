#include "InstallPaths.h"
#include "RunInfoConfig.h"

#include <TDirectory.h>
#include <TFile.h>
#include <TKey.h>
#include <TTree.h>

#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <getopt.h>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace {

namespace fs = std::filesystem;

constexpr int kNumWModules = 1156;
constexpr int kNumLms = 3;

struct ReferenceGains {
    std::map<int, std::array<float, kNumLms>> modules;
};

struct RunPlan {
    int run_number;
    int ref_run;
    std::string gain_file;
    std::string ref_file;
};

bool parse_integer(const std::string &text, int &value)
{
    if (text.empty()) return false;
    const char *begin = text.data();
    const char *end = begin + text.size();
    const auto result = std::from_chars(begin, end, value);
    return result.ec == std::errc{} && result.ptr == end;
}

bool parse_modules(const std::string &text, std::set<int> &modules)
{
    std::size_t start = 0;
    while (start < text.size()) {
        const auto comma = text.find(',', start);
        const std::string token = text.substr(
            start, comma == std::string::npos ? std::string::npos : comma - start);
        int id = 0;
        if (!parse_integer(token, id) || id < 1 || id > kNumWModules)
            return false;
        modules.insert(id);
        if (comma == std::string::npos) return true;
        start = comma + 1;
    }
    return false;
}

std::string gain_file_path(const std::string &dir, int run_number)
{
    char name[64];
    std::snprintf(name, sizeof(name), "prad_%06d_gain_corr.root", run_number);
    return (fs::path(dir) / name).string();
}

bool read_reference_gains(const RunPlan &plan, const std::set<int> &modules,
                          ReferenceGains &result, std::string &error)
{
    std::unique_ptr<TFile> file(TFile::Open(plan.ref_file.c_str(), "READ"));
    if (!file || file->IsZombie()) {
        error = "cannot open reference gain file " + plan.ref_file;
        return false;
    }

    TTree *tree = nullptr;
    file->GetObject("gain_corr", tree);
    if (!tree || !tree->GetBranch("gain_W")) {
        error = "missing gain_corr tree or gain_W branch in " + plan.ref_file;
        return false;
    }
    if (tree->GetEntries() <= 0) {
        error = "reference gain tree has no entries in " + plan.ref_file;
        return false;
    }

    float gain_w[kNumWModules][kNumLms] = {};
    if (tree->SetBranchAddress("gain_W", gain_w) < 0) {
        error = "cannot read gain_W branch in " + plan.ref_file;
        return false;
    }

    std::map<int, std::array<float, kNumLms>> sums;
    std::map<int, std::array<int, kNumLms>> counts;
    for (const int id : modules) {
        sums[id].fill(0.0);
        counts[id].fill(0);
    }

    for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
        if (tree->GetEntry(entry) <= 0) {
            error = "failed reading entry " + std::to_string(entry)
                  + " from reference file " + plan.ref_file;
            return false;
        }
        for (const int id : modules) {
            for (int lms = 0; lms < kNumLms; ++lms) {
                const float value = gain_w[id - 1][lms];
                if (!std::isfinite(value) || value <= 0.f) continue;
                sums[id][lms] += value;
                ++counts[id][lms];
            }
        }
    }

    for (const int id : modules) {
        std::array<float, kNumLms> averages{};
        for (int lms = 0; lms < kNumLms; ++lms) {
            if (counts[id][lms] == 0) {
                error = "reference run " + std::to_string(plan.ref_run)
                      + " has no valid gain_W for W" + std::to_string(id)
                      + ", LMS" + std::to_string(lms + 1);
                return false;
            }
            averages[lms] = sums[id][lms] /
                            static_cast<float>(counts[id][lms]);
        }
        result.modules.emplace(id, averages);
    }
    return true;
}

bool copy_directory(TDirectory *source, TDirectory *destination,
                    const std::set<int> &modules,
                    const ReferenceGains &reference,
                    Long64_t &entries_updated,
                    bool top_level, std::string &error)
{
    TIter next(source->GetListOfKeys());
    while (TKey *key = static_cast<TKey *>(next())) {
        std::unique_ptr<TObject> object(key->ReadObj());
        if (!object) {
            error = "cannot read ROOT key " + std::string(key->GetName());
            return false;
        }

        if (object->InheritsFrom(TDirectory::Class())) {
            auto *source_subdir = static_cast<TDirectory *>(object.get());
            destination->cd();
            TDirectory *destination_subdir =
                destination->mkdir(key->GetName(), source_subdir->GetTitle());
            if (!destination_subdir ||
                !copy_directory(source_subdir, destination_subdir, modules,
                                reference, entries_updated, false, error))
                return false;
            continue;
        }

        auto *tree = dynamic_cast<TTree *>(object.get());
        if (top_level && tree && std::string(key->GetName()) == "gain_corr") {
            if (!tree->GetBranch("gain_W")) {
                error = "missing gain_W branch in gain_corr tree";
                return false;
            }

            float gain_w[kNumWModules][kNumLms] = {};
            float gain_corr_w[kNumWModules][kNumLms] = {};
            if (tree->SetBranchAddress("gain_W", gain_w) < 0) {
                error = "cannot bind gain_W branch in gain_corr tree";
                return false;
            }
            const bool has_precomputed = tree->GetBranch("gain_corr_W") != nullptr;
            if (has_precomputed &&
                tree->SetBranchAddress("gain_corr_W", gain_corr_w) < 0) {
                error = "cannot bind gain_corr_W branch in gain_corr tree";
                return false;
            }

            destination->cd();
            std::unique_ptr<TTree> output_tree(tree->CloneTree(0));
            if (!output_tree) {
                error = "cannot clone gain_corr tree";
                return false;
            }
            output_tree->SetName(key->GetName());
            output_tree->SetTitle(tree->GetTitle());

            for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
                if (tree->GetEntry(entry) <= 0) {
                    error = "failed reading gain_corr entry " + std::to_string(entry);
                    return false;
                }
                for (const int id : modules) {
                    const auto &values = reference.modules.at(id);
                    for (int lms = 0; lms < kNumLms; ++lms) {
                        gain_w[id - 1][lms] = values[lms];
                        if (has_precomputed) gain_corr_w[id - 1][lms] = 1.f;
                    }
                }
                if (output_tree->Fill() < 0) {
                    error = "failed writing gain_corr entry " + std::to_string(entry);
                    return false;
                }
                ++entries_updated;
            }
            destination->cd();
            if (output_tree->Write(key->GetName(), TObject::kOverwrite) <= 0) {
                error = "failed writing updated gain_corr tree";
                return false;
            }
            continue;
        }

        destination->cd();
        if (object->Write(key->GetName(), TObject::kOverwrite) <= 0) {
            error = "failed copying ROOT key " + std::string(key->GetName());
            return false;
        }
    }
    return true;
}

bool rewrite_gain_file(const RunPlan &plan, const std::set<int> &modules,
                       const ReferenceGains &reference, Long64_t &entries_updated,
                       std::string &error)
{
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const std::string temporary =
        plan.gain_file + ".tmp." + std::to_string(stamp) + ".root";

    std::unique_ptr<TFile> input(TFile::Open(plan.gain_file.c_str(), "READ"));
    if (!input || input->IsZombie()) {
        error = "cannot open gain correction file " + plan.gain_file;
        return false;
    }
    TTree *tree = nullptr;
    input->GetObject("gain_corr", tree);
    if (!tree || !tree->GetBranch("gain_W") || tree->GetEntries() <= 0) {
        error = "missing gain_corr tree, gain_W branch, or entries in "
              + plan.gain_file;
        return false;
    }

    std::unique_ptr<TFile> output(TFile::Open(temporary.c_str(), "RECREATE"));
    if (!output || output->IsZombie()) {
        error = "cannot create temporary ROOT file " + temporary;
        return false;
    }
    const bool copied = copy_directory(input.get(), output.get(), modules,
                                       reference, entries_updated, true, error);
    output->Close();
    input->Close();
    if (!copied) {
        std::error_code ignored;
        fs::remove(temporary, ignored);
        return false;
    }

    {
        std::unique_ptr<TFile> check(TFile::Open(temporary.c_str(), "READ"));
        TTree *updated_tree = nullptr;
        if (!check || check->IsZombie()) {
            error = "cannot reopen temporary ROOT file " + temporary;
            std::error_code ignored;
            fs::remove(temporary, ignored);
            return false;
        }
        check->GetObject("gain_corr", updated_tree);
        if (!updated_tree || updated_tree->GetEntries() != entries_updated) {
            error = "temporary ROOT file failed verification: " + temporary;
            check->Close();
            std::error_code ignored;
            fs::remove(temporary, ignored);
            return false;
        }
    }

    std::error_code ec;
    const auto permissions = fs::status(plan.gain_file, ec).permissions();
    if (!ec) fs::permissions(temporary, permissions, fs::perm_options::replace, ec);
    if (ec) {
        error = "cannot preserve file permissions for " + plan.gain_file
              + ": " + ec.message();
        fs::remove(temporary);
        return false;
    }

    fs::rename(temporary, plan.gain_file, ec);
    if (ec) {
        error = "cannot replace " + plan.gain_file
              + " with updated file: " + ec.message();
        std::error_code ignored;
        fs::remove(temporary, ignored);
        return false;
    }
    return true;
}

void usage(const char *program)
{
    std::cerr << "Usage: " << program
              << " -s START_RUN -e END_RUN -m W_MODULE[,W_MODULE...]\n"
              << "  Updates each existing gain_corr file in the inclusive run range.\n"
              << "  Selected W module gain_W values are set to the configured ref run's\n"
              << "  per-module, per-LMS average over valid batches. Files are replaced in place.\n";
}

} // namespace

int main(int argc, char *argv[])
{
    int start_run = -1;
    int end_run = -1;
    std::string module_arg;

    int option = 0;
    while ((option = getopt(argc, argv, "s:e:m:")) != -1) {
        switch (option) {
            case 's':
                if (!parse_integer(optarg, start_run)) {
                    std::cerr << "Error: invalid start run number\n";
                    return 1;
                }
                break;
            case 'e':
                if (!parse_integer(optarg, end_run)) {
                    std::cerr << "Error: invalid end run number\n";
                    return 1;
                }
                break;
            case 'm':
                module_arg = optarg;
                break;
            default:
                usage(argv[0]);
                return 1;
        }
    }

    std::set<int> modules;
    if (optind != argc || start_run < 0 || start_run > 999999 ||
        end_run < start_run || end_run > 999999 ||
        !parse_modules(module_arg, modules) || modules.empty()) {
        usage(argv[0]);
        return 1;
    }

    const std::string db_dir = prad2::database_dir();
    const std::string runinfo = db_dir + "/runinfo/general.json";
    if (!fs::is_regular_file(runinfo)) {
        std::cerr << "Error: run config not found: " << runinfo << "\n";
        return 1;
    }

    std::vector<RunPlan> plans;
    std::vector<std::string> errors;
    int missing_files = 0;
    for (int run = start_run; run <= end_run; ++run) {
        const prad2::RunConfig config = prad2::LoadRunConfig(runinfo, run);
        const std::string current_file = gain_file_path(config.gain_data_dir, run);
        std::error_code ec;
        const bool exists = fs::is_regular_file(current_file, ec);
        if (ec == std::errc::no_such_file_or_directory ||
            ec == std::errc::not_a_directory) {
            ++missing_files;
            std::cout << "Skip run " << run << ": gain_corr file not found at "
                      << current_file << "\n";
            continue;
        }
        if (ec) {
            errors.push_back("run " + std::to_string(run) + ": cannot inspect "
                             + current_file + ": " + ec.message());
            continue;
        }
        if (!exists) {
            ++missing_files;
            std::cout << "Skip run " << run << ": gain_corr file not found at "
                      << current_file << "\n";
            continue;
        }
        if (config.gain_ref_run < 0) {
            errors.push_back("run " + std::to_string(run) + ": no valid gain_ref_run");
            continue;
        }
        plans.push_back({run, config.gain_ref_run, current_file,
                         gain_file_path(config.gain_data_dir, config.gain_ref_run)});
    }

    struct ReferenceCache {
        ReferenceGains gains;
        std::string error;
    };
    std::map<std::string, ReferenceCache> references;
    for (const auto &plan : plans) {
        auto [it, inserted] = references.try_emplace(plan.ref_file);
        if (inserted)
            read_reference_gains(plan, modules, it->second.gains, it->second.error);
    }

    int files_updated = 0;
    for (const auto &plan : plans) {
        const auto &reference = references.at(plan.ref_file);
        if (!reference.error.empty()) {
            errors.push_back("run " + std::to_string(plan.run_number)
                             + " (" + plan.gain_file + "): reference run "
                             + std::to_string(plan.ref_run) + " failed: "
                             + reference.error);
            continue;
        }

        Long64_t entries_updated = 0;
        std::string error;
        if (!rewrite_gain_file(plan, modules, reference.gains,
                               entries_updated, error)) {
            errors.push_back("run " + std::to_string(plan.run_number)
                             + " (" + plan.gain_file + "): " + error);
            continue;
        }
        ++files_updated;
        std::cout << "Updated run " << plan.run_number << " (ref run "
                  << plan.ref_run << "): " << entries_updated
                  << " batches in " << plan.gain_file << "\n";
    }
    std::cout << "Summary: updated " << files_updated << " file(s), skipped "
              << missing_files << " missing run(s), " << errors.size()
              << " error(s).\n";
    if (!errors.empty()) {
        std::cerr << "Errors:\n";
        for (const auto &error : errors) std::cerr << "  - " << error << "\n";
    }
    if (files_updated == 0 && errors.empty())
        std::cerr << "No gain_corr files found in the requested run range.\n";
    return errors.empty() && files_updated > 0 ? 0 : 1;
}
