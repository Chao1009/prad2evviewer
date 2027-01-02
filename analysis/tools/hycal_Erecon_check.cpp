// hycal_Erecon_check.cpp — compare reconstructed HyCal energy with elastic
// scattering expectations and save per-module and angular diagnostics.
//
// Usage:
//   hycal_Erecon_check <input_recon.root|dir> [more...] -o <output_prefix>
//       [-n max_events] [-f nfiles] [-j threads] [-m ep|ee]
//       [--ep_mode|--ee_mode] [-g]
//   -o  output prefix; writes <output_prefix>.root (required)
//   -n  maximum number of events to process (default: all)
//   -f  maximum number of input files (default: all)
//   -j  number of worker threads (default: 4)
//   -m  energy mode: ep or ee (default: ep)
//   -g  require a matched GEM hit and use its scattering angle in ep mode
//       (default: use HyCal angle without requiring GEM; ee always uses GEM)

#include "PhysicsTools.h"
#include "HyCalSystem.h"
#include "HyCalCluster.h"
#include "EventData.h"
#include "EventData_io.h"
#include "MatchingTools.h"
#include "InstallPaths.h"
#include "ConfigSetup.h"
#include "ToolUtils.h"

#include <TFile.h>
#include <TTree.h>
#include <TH1.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TH2Poly.h>
#include <TGraphErrors.h>
#include <TString.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>

#include <iostream>
#include <array>
#include <string>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <memory>
#include <limits>
#include <getopt.h>

using namespace analysis;

using EventVars_Recon = prad2::ReconEventData;

// scattering-angle bin edges (deg)
const int Nbins = 33;
const Double_t binEdge[Nbins+1] = {
    0.500, 0.550, 0.600, 0.650, 0.700, 0.750, 0.775, 0.800, 0.825, 0.850,
    0.875, 0.900, 0.940, 0.975, 1.014, 1.057, 1.105, 1.157, 1.211, 1.270,
    1.338, 1.417, 1.514, 1.634, 1.787, 2.000, 2.213, 2.492, 2.792, 3.092,
    3.392, 3.692, 3.992, 4.292
};
int energy_bins = 500; double energy_min = 0., energy_max = 5000.;

struct HistResult {
    std::unique_ptr<TH2F> h2_hit_module_hycal;
    std::unique_ptr<TH2F> h2_hit_hycal;
    std::unique_ptr<TH1F> h1_yield_theta;
    std::unique_ptr<TH2F> h2_Erecon_theta;
    std::unique_ptr<TH2F> h2_Erecon_theta_center;
    std::unique_ptr<TH2F> h2_Erecon_theta_edge;
    std::vector<std::unique_ptr<TH1F>> h1_Erecon_theta;
    std::vector<std::unique_ptr<TH1F>> h1_Erecon_theta_center;
    std::vector<std::unique_ptr<TH1F>> h1_Erecon_theta_edge;
    std::vector<std::unique_ptr<TH1F>> h1_E_modules;
    std::array<std::unique_ptr<TH1F>, 4> h1_veto_delta_time;
    std::array<std::unique_ptr<TH1F>, 4> h1_veto_integral;
    std::array<std::unique_ptr<TH1F>, 4> h1_veto_height;
    HistList all;
    long long events_processed = 0;
};

static std::unique_ptr<HistResult> makeHistResult(const std::string &suffix);
enum class EnergyMode { Ep, Ee };
static bool processRootFile(const std::string &input_file, const RunConfig &run_config,
                            const std::string &db_dir, long long max_events, EnergyMode mode,
                            bool use_gem_hit, HistResult *result);

static void mergeHistResult(HistResult &destination, const HistResult &source)
{
    AddAll(destination.all, source.all);
    destination.events_processed += source.events_processed;
}

int main(int argc, char *argv[])
{
    std::string db_dir = prad2::database_dir();

    // ── Argument parsing ─────────────────────────────────────────────────────
    std::string output_name;
    int  max_events  = -1;
    int  num_threads = 4;
    int  num_files   = -1;
    EnergyMode mode = EnergyMode::Ep;
    bool use_gem_hit = false;

    // getopt_long_only reports an unknown word option such as '-xyz' as one
    // unrecognized option instead of splitting it into short options.
    static option long_options[] = {
        {"ep_mode", no_argument, nullptr, 1000},
        {"ee_mode", no_argument, nullptr, 1001},
        {nullptr, 0, nullptr, 0}
    };
    int opt;
    while ((opt = getopt_long_only(argc, argv, "o:n:f:j:m:g",
                                   long_options, nullptr)) != -1) {
        switch (opt) {
            case 'o': output_name = optarg; break;
            case 'n': max_events       = std::atoi(optarg); break;
            case 'f': num_files        = std::atoi(optarg); break;
            case 'j': num_threads     = std::atoi(optarg); break;
            case 'g': use_gem_hit = true; break;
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
        }
    }

    std::vector<std::string> root_files =
        CollectInputs(argc, argv, optind, IsReconRootName, num_files);
    if (root_files.empty()) {
        std::cerr << "No input files specified.\n";
        std::cerr << "Usage: hycal_Erecon_check <input_recon.root|dir> [more...] "
                 "-o <output_name> [-n max_events] [-f nfiles] [-j threads] "
                 "[-m ep|ee] [--ep_mode|--ee_mode] [-g (use gem_hit in ep mode)]\n";
        return 1;
    }

    if (output_name.empty()) {
        std::cerr << "No output prefix provided. Please pass -o <output_prefix>.\n";
        return 1;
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

    auto merged = makeHistResult("");
    std::vector<std::unique_ptr<HistResult>> results(root_files.size());
    RunFilesInRounds(root_files, num_threads,
        [&](int idx, int slot) {
            auto result = makeHistResult(Form("worker%d", slot));
            const bool ok = processRootFile(root_files[idx], gRunConfig, db_dir,
                                            file_limits[idx], mode, use_gem_hit, result.get());
            results[idx] = std::move(result);
            return ok;
        },
        [&](int first, int last) {
            for (int i = first; i < last; ++i) {
                if (!results[i]) continue;
                mergeHistResult(*merged, *results[i]);
                results[i].reset();
            }
        });

    // Fit the merged histograms, fill new histograms with the fit results
    fdec::HyCalSystem hycal;
    hycal.Init(db_dir + "/hycal_map.json");

    // Both maps get the same polygon bins, so one bin table serves both.
    std::vector<int> map_bins;
    auto h1_deltaE_module = std::make_unique<TH1F>("h1_deltaE_module", "Delta E (Module);#Delta E [MeV];Modules",
        1000, -50, 50);
    std::unique_ptr<TH2Poly> h2_deltaE_module_map(analysis::PhysicsTools::MakeModuleMap(
        hycal, "h2_deltaE_module_map", "Delta E (Module) Map;X [mm];Y [mm];#Delta E [MeV]",
        360., map_bins));
    auto h1_resolution_module = std::make_unique<TH1F>("h1_resolution_module", "Resolution (Module);#sigma_{E}/E*#sqrt{E} [%];Modules",
        50, 2.5, 3.5);
    std::unique_ptr<TH2Poly> h2_resolution_module_map(analysis::PhysicsTools::MakeModuleMap(
        hycal, "h2_resolution_module_map", "Resolution (Module) Map;X [mm];Y [mm];#sigma_{E}/E*#sqrt{E} [%]",
        360., map_bins));
    analysis::PhysicsTools physics(hycal);

    h2_deltaE_module_map->GetZaxis()->SetTitle("#Delta E [MeV]");
    h2_deltaE_module_map->SetMinimum(-10.);
    h2_deltaE_module_map->SetMaximum(10.);
    h2_deltaE_module_map->SetOption("colz");
    h2_resolution_module_map->GetZaxis()->SetTitle("#sigma_{E}/E*#sqrt{E} [%]");
    h2_resolution_module_map->SetMinimum(2.5);
    h2_resolution_module_map->SetMaximum(3.5);
    h2_resolution_module_map->SetOption("colz text");

    for (int i = 0; i < 1156; i++) {
        const auto *mod = hycal.module_by_id(i + 1001);
        if (!mod) continue;

        TH1F *energy_histogram = merged->h1_E_modules[i].get();
        if (energy_histogram->GetEntries() < 200) continue;

        float mod_x = mod->x;
        float mod_y = mod->y;

        float theta = std::atan2(
            std::sqrt(mod_x * mod_x + mod_y * mod_y),
            gRunConfig.hycal_z) * 180.0f / M_PI;
        float expected_energy = analysis::PhysicsTools::ExpectedEnergy(
            theta, gRunConfig.Ebeam, mode == EnergyMode::Ep ? "ep" : "ee");
        theta = std::atan2(std::sqrt(mod_x * mod_x + mod_y * mod_y),
            gRunConfig.hycal_z + fdec::shower_depth(mod->id, expected_energy)) * 180.0f / M_PI;
        expected_energy = analysis::PhysicsTools::ExpectedEnergy(
            theta, gRunConfig.Ebeam, mode == EnergyMode::Ep ? "ep" : "ee");
        auto fit_result = physics.fitPeak(energy_histogram, expected_energy, true, false);
        if (gRunConfig.Ebeam < 1000.f && mode == EnergyMode::Ep
                && std::atan2(std::hypot(mod_x, mod_y), gRunConfig.hycal_z) * 180.f / M_PI < 1.270f)
            fit_result = physics.fitPeak(energy_histogram, expected_energy, true, true);
        const float peak = static_cast<float>(fit_result[0]);
        const float sigma = static_cast<float>(fit_result[1]);
        const float chi2 = static_cast<float>(fit_result[2]);
        const float peak_error = static_cast<float>(fit_result[3]);
        const float sigma_error = static_cast<float>(fit_result[4]);
        const float expected_sigma = peak > 0.f
            ? 0.03f * peak / std::sqrt(peak / 1000.f) : 0.f;
        const bool fit_good = peak > 0.f && expected_sigma > 0.f
            && sigma > 0.5f * expected_sigma
            && sigma < 2.5f * expected_sigma;
        if (fit_good) {
            const float delta_energy = peak - expected_energy;
            float resolution = sigma / peak * std::sqrt(peak / 1000.f) * 100.f;
            h1_deltaE_module->Fill(delta_energy);
            h1_resolution_module->Fill(resolution);
            resolution = std::round(resolution * 100.f) / 100.f;

            // Each module has its own polygon bin; assign rather than accumulate.
            const int polygon_bin = map_bins[mod->index];
            if (polygon_bin > 0) {
                h2_deltaE_module_map->SetBinContent(polygon_bin, delta_energy);
                h2_resolution_module_map->SetBinContent(polygon_bin, resolution);
            }
        }
    }
    // Per angle bin fits of all clusters (0), center hits (1) and edge hits (2).
    struct FitSeries {
        std::vector<double> angle, energy, energy_error, expected_energy;
        std::vector<double> resolution, resolution_error;
    };
    std::array<FitSeries, 3> series;
    std::vector<double> expected_angle_points;
    std::vector<double> expect_energy_points;
    for (int i = 0; i < Nbins; ++i) {
        const double angle = 0.5 * (binEdge[i] + binEdge[i + 1]);
        const double expected_energy = analysis::PhysicsTools::ExpectedEnergy(
            angle, gRunConfig.Ebeam, mode == EnergyMode::Ep ? "ep" : "ee");
        
        TH1F *const hists[3] = {merged->h1_Erecon_theta[i].get(),
                                merged->h1_Erecon_theta_center[i].get(),
                                merged->h1_Erecon_theta_edge[i].get()};
        bool has_fit = false;
        for (int k = 0; k < 3; ++k) {
            if (hists[k]->GetEntries() < 200) continue;
            auto fit = physics.fitPeak(hists[k], static_cast<float>(expected_energy), true, false);
            if (gRunConfig.Ebeam < 1000.f && angle < 1.270 && mode == EnergyMode::Ep)
                fit = physics.fitPeak(hists[k], static_cast<float>(expected_energy), true, true);
            if (fit[0] <= 0. || fit[1] <= 0.) continue;
            FitSeries &s = series[k];
            s.angle.push_back(angle);
            s.energy.push_back(fit[0]);
            s.energy_error.push_back(fit[3]);
            s.expected_energy.push_back(expected_energy);
            s.resolution.push_back(100.0 * fit[1] / fit[0] * std::sqrt(fit[0] / 1000.0));
            s.resolution_error.push_back(100.0 * fit[4] / fit[0] * std::sqrt(fit[0] / 1000.0));
            has_fit = true;
        }
        if (has_fit) {
            expected_angle_points.push_back(angle);
            expect_energy_points.push_back(expected_energy);
        }
    }
    TCanvas c_reconE("c_reconE", "Reconstructed energy and resolution vs angle", 900, 800);
    TPad upper_pad("upper_pad", "Reconstructed energy", 0.0, 0.35, 1.0, 1.0);
    TPad lower_pad("lower_pad", "Resolution", 0.0, 0.0, 1.0, 0.35);
    upper_pad.SetTopMargin(0.08);
    upper_pad.SetBottomMargin(0.0);
    lower_pad.SetTopMargin(0.0);
    lower_pad.SetBottomMargin(0.20);
    upper_pad.Draw();
    lower_pad.Draw();

    const auto sized_graph = [&](int k) {
        return TGraphErrors(static_cast<int>(series[k].angle.size()));
    };
    TGraphErrors gErecon_vs_theta[3] = {sized_graph(0), sized_graph(1), sized_graph(2)};
    TGraphErrors gResolution_vs_theta[3] = {sized_graph(0), sized_graph(1), sized_graph(2)};
    TGraph gExpectedE_vs_theta(static_cast<int>(expected_angle_points.size()));
    for (size_t i = 0; i < expected_angle_points.size(); ++i) {
        gExpectedE_vs_theta.SetPoint(i, expected_angle_points[i], expect_energy_points[i]);
    }
    for (int k = 0; k < 3; ++k) {
        const FitSeries &s = series[k];
        for (size_t i = 0; i < s.angle.size(); ++i) {
            gErecon_vs_theta[k].SetPoint(i, s.angle[i], s.energy[i]);
            gErecon_vs_theta[k].SetPointError(i, 0.0, s.energy_error[i]);
            gResolution_vs_theta[k].SetPoint(i, s.angle[i], s.resolution[i]);
            gResolution_vs_theta[k].SetPointError(i, 0.0, s.resolution_error[i]);
        }
    }

    // Extend [lo, hi] over values +- errors padded by 8% of their span, or
    // over [0, 1] when they span nothing.
    const auto include_range = [](double &lo, double &hi,
                                  const std::vector<double> &values,
                                  const std::vector<double> &errors) {
        double min_value = std::numeric_limits<double>::max();
        double max_value = std::numeric_limits<double>::lowest();
        for (size_t i = 0; i < values.size(); ++i) {
            const double error = i < errors.size() ? std::abs(errors[i]) : 0.0;
            min_value = std::min(min_value, values[i] - error);
            max_value = std::max(max_value, values[i] + error);
        }
        double range_min = 0.0, range_max = 1.0;
        if (max_value > min_value) {
            const double padding = 0.08 * (max_value - min_value);
            range_min = min_value - padding;
            range_max = max_value + padding;
        }
        lo = std::min(lo, range_min);
        hi = std::max(hi, range_max);
    };

    double energy_min_value = std::numeric_limits<double>::max();
    double energy_max_value = std::numeric_limits<double>::lowest();
    double resolution_min_value = std::numeric_limits<double>::max();
    double resolution_max_value = std::numeric_limits<double>::lowest();
    for (const FitSeries &s : series) {
        include_range(energy_min_value, energy_max_value, s.energy, s.energy_error);
        include_range(resolution_min_value, resolution_max_value, s.resolution, s.resolution_error);
    }
    include_range(energy_min_value, energy_max_value, expect_energy_points, {});
    if (!(energy_max_value > energy_min_value)) {
        energy_min_value = 0.0;
        energy_max_value = 1.0;
    }
    if (!(resolution_max_value > resolution_min_value)) {
        resolution_min_value = 0.0;
        resolution_max_value = 1.0;
    }

    struct SeriesStyle {
        Style_t marker;
        Color_t color;
        const char *label;
        const char *legend_option;
    };
    const SeriesStyle series_style[3] = {
        {20, kBlue + 1, "All", "ep"},
        {21, kGreen + 2, "Center", "p"},
        {22, kOrange + 1, "Edge", "p"}};
    const auto draw_series = [&](TGraphErrors *graphs, const char *title,
                                 double y_min, double y_max, bool upper) {
        int frame_index = -1;
        for (int k = 0; k < 3; ++k) {
            graphs[k].SetMarkerStyle(series_style[k].marker);
            graphs[k].SetMarkerColor(series_style[k].color);
            graphs[k].SetLineColor(series_style[k].color);
            if (frame_index < 0 && graphs[k].GetN() > 0)
                frame_index = k;
        }

        TH1 *hist_frame = nullptr;
        if (frame_index >= 0) {
            TGraphErrors &frame = graphs[frame_index];
            frame.SetTitle(title);
            frame.GetXaxis()->SetLimits(binEdge[0], binEdge[Nbins]);
            frame.SetMinimum(y_min);
            frame.SetMaximum(y_max);
            frame.Draw("AP");
        } else {
            hist_frame = gPad->DrawFrame(
                binEdge[0], y_min, binEdge[Nbins], y_max, title);
            hist_frame->GetXaxis()->SetLimits(binEdge[0], binEdge[Nbins]);
        }

        for (int k = 0; k < 3; ++k) {
            if (k != frame_index && graphs[k].GetN() > 0)
                graphs[k].Draw("P SAME");
        }

        TAxis *x_axis = frame_index >= 0
            ? graphs[frame_index].GetXaxis() : hist_frame->GetXaxis();
        TAxis *y_axis = frame_index >= 0
            ? graphs[frame_index].GetYaxis() : hist_frame->GetYaxis();
        if (upper) {
            x_axis->SetLabelSize(0.0);
            x_axis->SetTitleSize(0.0);
            y_axis->SetLabelSize(0.045);
            y_axis->SetTitleSize(0.045);
            y_axis->SetTitleOffset(0.81);
        } else {
            x_axis->SetLabelSize(0.060);
            x_axis->SetTitleSize(0.070);
            x_axis->SetTitleOffset(1.05);
            y_axis->SetLabelSize(0.08);
            y_axis->SetTitleSize(0.08);
            y_axis->SetTitleOffset(0.58);
        }
        y_axis->CenterTitle();
    };

    upper_pad.cd();
    draw_series(gErecon_vs_theta,
                "Reconstructed energy vs angle; ;E_{recon} [MeV]",
                energy_min_value, energy_max_value, true);
    gExpectedE_vs_theta.SetLineColor(kRed + 1);
    gExpectedE_vs_theta.SetLineWidth(2);
    if (gExpectedE_vs_theta.GetN() > 0)
        gExpectedE_vs_theta.Draw("L SAME");
    TLegend energy_legend(0.62, 0.78, 0.93, 0.92);
    bool has_energy_legend_entries = false;
    for (int k = 0; k < 3; ++k) {
        if (gErecon_vs_theta[k].GetN() == 0) continue;
        energy_legend.AddEntry(&gErecon_vs_theta[k], series_style[k].label,
                               series_style[k].legend_option);
        has_energy_legend_entries = true;
    }
    if (gExpectedE_vs_theta.GetN() > 0) {
        energy_legend.AddEntry(&gExpectedE_vs_theta, "Expected E", "l");
        has_energy_legend_entries = true;
    }
    if (has_energy_legend_entries)
        energy_legend.Draw();

    lower_pad.cd();
    draw_series(gResolution_vs_theta,
                "Energy resolution vs angle;Scattering angle [deg];#sigma / E * #sqrt{E[GeV]} [%]",
                resolution_min_value, resolution_max_value, false);
    c_reconE.Update();

    std::array<TGraphErrors, 3> gRelativeEnergy_vs_theta;
    double relative_energy_min = std::numeric_limits<double>::max();
    double relative_energy_max = std::numeric_limits<double>::lowest();
    for (int k = 0; k < 3; ++k) {
        const FitSeries &s = series[k];
        std::vector<double> relative_energy;
        std::vector<double> relative_energy_error;
        for (size_t i = 0; i < s.angle.size(); ++i) {
            if (s.expected_energy[i] <= 0.0) continue;
            const double residual = (s.energy[i] - s.expected_energy[i])
                                  / s.expected_energy[i];
            const double error = s.energy_error[i] / s.expected_energy[i];
            const int point = gRelativeEnergy_vs_theta[k].GetN();
            gRelativeEnergy_vs_theta[k].SetPoint(point, s.angle[i], residual);
            gRelativeEnergy_vs_theta[k].SetPointError(point, 0.0, error);
            relative_energy.push_back(residual);
            relative_energy_error.push_back(error);
        }
        include_range(relative_energy_min, relative_energy_max,
                      relative_energy, relative_energy_error);
    }
    if (!(relative_energy_max > relative_energy_min)) {
        relative_energy_min = -0.1;
        relative_energy_max = 0.1;
    }

    TCanvas c_relative_energy(
        "c_relative_energy", "Relative reconstructed energy difference vs angle", 900, 600);
    c_relative_energy.SetGrid();
    draw_series(gRelativeEnergy_vs_theta.data(),
                "Relative reconstructed energy difference vs angle;"
                "Scattering angle [deg];(E_{recon}-E_{expect})/E_{expect}",
                relative_energy_min, relative_energy_max, false);
    TLine expected_energy_line(binEdge[0], 0.0, binEdge[Nbins], 0.0);
    expected_energy_line.SetLineColor(kRed + 1);
    expected_energy_line.SetLineStyle(2);
    expected_energy_line.SetLineWidth(2);
    expected_energy_line.Draw("SAME");
    TLegend relative_energy_legend(0.72, 0.78, 0.93, 0.92);
    for (int k = 0; k < 3; ++k) {
        if (gRelativeEnergy_vs_theta[k].GetN() == 0) continue;
        relative_energy_legend.AddEntry(&gRelativeEnergy_vs_theta[k],
                                        series_style[k].label,
                                        series_style[k].legend_option);
    }
    relative_energy_legend.AddEntry(&expected_energy_line, "Zero difference", "l");
    relative_energy_legend.Draw();
    c_relative_energy.Update();

    const std::string output_file_name = output_name + ".root";
    TFile output_file(output_file_name.c_str(), "RECREATE");
    if (output_file.IsZombie()) {
        std::cerr << "Cannot create output file " << output_file_name << "\n";
        return 1;
    }
    merged->h2_hit_hycal->Write();
    merged->h2_hit_module_hycal->Write();
    merged->h1_yield_theta->Write();
    h1_deltaE_module->Write();
    h2_deltaE_module_map->Write();
    h1_resolution_module->Write();
    h2_resolution_module_map->Write();
    c_reconE.Write("recon_energy_resolution_vs_angle");
    c_relative_energy.Write("relative_energy_difference_vs_angle");
    output_file.cd();
    output_file.mkdir("Erecon_theta");
    output_file.cd("Erecon_theta");
    for (int i = 0; i < Nbins; ++i) {
        merged->h1_Erecon_theta[i]->Write();
        merged->h1_Erecon_theta_center[i]->Write();
        merged->h1_Erecon_theta_edge[i]->Write();
    }
    output_file.cd();
    merged->h2_Erecon_theta->Write();
    merged->h2_Erecon_theta_center->Write();
    merged->h2_Erecon_theta_edge->Write();
    output_file.mkdir("E_modules");
    output_file.cd("E_modules");
    for (int i = 0; i < 1156; ++i) {
        merged->h1_E_modules[i]->Write();
    }
    output_file.cd();
    output_file.mkdir("Veto");
    output_file.cd("Veto");
    for (int veto = 0; veto < 4; ++veto) {
        merged->h1_veto_delta_time[veto]->Write();
        merged->h1_veto_integral[veto]->Write();
        merged->h1_veto_height[veto]->Write();
    }
    output_file.cd();
    output_file.Close();

}

static std::unique_ptr<HistResult> makeHistResult(const std::string &suffix)
{
    auto result = std::make_unique<HistResult>();
    const std::string name_suffix = suffix.empty() ? "" : "_" + suffix;
    result->h2_hit_module_hycal = Book<TH2F>(result->all,
        Form("h2_hit_module_hycal%s", name_suffix.c_str()),
        "HyCal Hit Distribution (Module);(X_{hycal}-X_{cell center})/d_{cell size};(Y_{hycal}-Y_{cell center})/d_{cell size}",
        100, -0.5, 0.5, 100, -0.5, 0.5);
    result->h2_hit_hycal = Book<TH2F>(result->all,
        Form("h2_hit_hycal%s", name_suffix.c_str()),
        "HyCal Hit Distribution;X [mm];Y [mm]", 720, -360, 360, 720, -360, 360);
    result->h1_yield_theta = Book<TH1F>(result->all,
        Form("h1_yield_theta%s", name_suffix.c_str()),
        "Yield vs Theta;#theta [deg];Yield/binWidth", Nbins, binEdge);

    result->h2_Erecon_theta = Book<TH2F>(result->all,
        Form("h2_Erecon_theta%s", name_suffix.c_str()),
        "Reconstructed Energy vs Scattering Angles;#theta [deg];E_{recon} [MeV]", 320, 0, 8, 10000, 0, 5000);
    result->h2_Erecon_theta_center = Book<TH2F>(result->all,
        Form("h2_Erecon_theta_center%s", name_suffix.c_str()),
        "Reconstructed Energy vs Scattering Angles (Center);#theta [deg];E_{recon} [MeV]", 320, 0, 8, 10000, 0, 5000);
    result->h2_Erecon_theta_edge = Book<TH2F>(result->all,
        Form("h2_Erecon_theta_edge%s", name_suffix.c_str()),
        "Reconstructed Energy vs Scattering Angles (Edge);#theta [deg];E_{recon} [MeV]", 320, 0, 8, 10000, 0, 5000);

    result->h1_Erecon_theta.reserve(Nbins);
    result->h1_Erecon_theta_center.reserve(Nbins);
    result->h1_Erecon_theta_edge.reserve(Nbins);
    for (int i = 0; i < Nbins; ++i) {
        result->h1_Erecon_theta.push_back(Book<TH1F>(result->all,
            Form("h1_Erecon_theta_%d%s", i, name_suffix.c_str()),
            Form("Reconstructed Energy in angles [%.3f-%.3f deg];E_{recon} [MeV];Counts", binEdge[i], binEdge[i+1]),
            energy_bins, energy_min, energy_max));
        result->h1_Erecon_theta_center.push_back(Book<TH1F>(result->all,
            Form("h1_Erecon_theta_center_%d%s", i, name_suffix.c_str()),
            Form("Reconstructed Energy in angles [%.3f-%.3f deg] (Center);E_{recon} [MeV]; Counts", binEdge[i], binEdge[i+1]),
            energy_bins, energy_min, energy_max));
        result->h1_Erecon_theta_edge.push_back(Book<TH1F>(result->all,
            Form("h1_Erecon_theta_edge_%d%s", i, name_suffix.c_str()),
            Form("Reconstructed Energy in angles [%.3f-%.3f deg] (Edge);E_{recon} [MeV]; Counts", binEdge[i], binEdge[i+1]),
            energy_bins, energy_min, energy_max));
    }

    result->h1_E_modules.reserve(1156);
    for (int i = 0; i < 1156; ++i) {
        const int mod_id = i + 1001;
        result->h1_E_modules.push_back(Book<TH1F>(result->all,
            Form("h1_E_mod_%d%s", mod_id, name_suffix.c_str()),
            Form("Module W%d cluster energy;E (MeV);Counts", mod_id - 1000),
            energy_bins, energy_min, energy_max));
    }
    for (int veto = 0; veto < 4; ++veto) {
        result->h1_veto_delta_time[veto] = Book<TH1F>(result->all,
            Form("h1_veto%d_delta_time%s", veto + 1, name_suffix.c_str()),
            Form("Veto %d cluster-veto time difference;#Delta t [ns];Counts", veto + 1),
            400*3, -100, 100);
        result->h1_veto_integral[veto] = Book<TH1F>(result->all,
            Form("h1_veto%d_integral%s", veto + 1, name_suffix.c_str()),
            Form("Veto %d peak integral;Integral;Counts", veto + 1),
            1000, 0, 100000);
        result->h1_veto_height[veto] = Book<TH1F>(result->all,
            Form("h1_veto%d_height%s", veto + 1, name_suffix.c_str()),
            Form("Veto %d peak ADC height;ADC height;Counts", veto + 1),
            1000, 0, 5000);
    }
    return result;
}

static bool processRootFile(const std::string &input_file, const RunConfig &run_config,
                            const std::string &db_dir, long long max_events, EnergyMode mode,
                            bool use_gem_hit, HistResult *result)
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
    for (Long64_t entry = 0; entry < entries; ++entry) {
        tree->GetEntry(entry);
        if ((event.trigger_bits & prad2::TBIT_sum) == 0) continue;

        if (mode == EnergyMode::Ep) {
            if (event.n_clusters != 1) continue;
            if (event.cl_nblocks[0] < 3) continue;

            HCHit hc_hit;
            hc_hit.x = event.cl_x[0];
            hc_hit.y = event.cl_y[0];
            hc_hit.z = event.cl_z[0];
            hc_hit.energy = event.cl_energy[0];

            GEMHit gem_hit;
            if (use_gem_hit) {
                bool has_gem_hit = false;
                for (int did = 3; did >= 0; --did) {
                    if (event.first_match(0, did, gem_hit.x, gem_hit.y, gem_hit.z)
                        && std::isfinite(gem_hit.x) && std::isfinite(gem_hit.y)
                        && std::isfinite(gem_hit.z) && gem_hit.z > 0.f) {
                        has_gem_hit = true;
                        break;
                    }
                }
                if (!has_gem_hit || !std::isfinite(hc_hit.z) || hc_hit.z <= 0.f)
                    continue;
                GetProjection(gem_hit, hc_hit.z);
                if (event.matchNum != 1) continue;
            }

            VetoHits veto_results[4];
            if (run_config.Ebeam < 1000.f){
                FillVetoResult(event, event.cl_time[0], veto_results);
                for (int veto = 0; veto < 4; ++veto) {
                    const VetoHits &hit = veto_results[veto];
                    if (!hit.hit) continue;
                    result->h1_veto_delta_time[veto]->Fill(event.cl_time[0] - hit.time);
                    result->h1_veto_integral[veto]->Fill(hit.integral);
                    result->h1_veto_height[veto]->Fill(hit.height);
                }
            }

            // Move back to HyCal center coordinates
            // Get the raw reconstructed position before shower depth and beam center correction
            GetProjection(hc_hit, hc_hit.z + fdec::shower_depth(event.cl_center[0], event.cl_energy[0]));
            hc_hit.x -= event.hycal_center_x;
            hc_hit.y -= event.hycal_center_y;
            if (PhysicsTools::cut_dead_region(hc_hit.x, hc_hit.y, run_config, hycal)) continue;

            const auto *mod = hycal.module_by_id(event.cl_center[0]);
            if (!mod) continue;
            if (PhysicsTools::cut_dead_region(mod->x, mod->y, run_config, hycal)) continue;
            const int module_index = mod->id - 1001;
            if (module_index < 0 || module_index >= 1156) continue;
            const auto [xd_hycal, yd_hycal] = mod->cell_offset(hc_hit.x, hc_hit.y);

            const float angle_x = hc_hit.x;
            const float angle_y = hc_hit.y;
            const float angle_z = hc_hit.z;
            const float theta = std::atan2(
                std::sqrt(angle_x * angle_x + angle_y * angle_y), angle_z)
                * 180.0f / M_PI;
            const int theta_bin = result->h1_yield_theta->GetXaxis()->FindBin(theta);

            if (run_config.Ebeam < 1000.f && theta < 1.3f && Veto_Moller(hc_hit.x, hc_hit.y, veto_results)) continue;

            if (theta_bin >= 1 && theta_bin <= Nbins) {
                result->h1_yield_theta->Fill(
                    theta, 1.0 / result->h1_yield_theta->GetXaxis()->GetBinWidth(theta_bin));
                result->h1_Erecon_theta[theta_bin - 1]->Fill(event.cl_energy[0]);
                if (std::fabs(xd_hycal) < 0.3f && std::fabs(yd_hycal) < 0.3f) {
                    result->h1_Erecon_theta_center[theta_bin - 1]->Fill(event.cl_energy[0]);
                } else {
                    result->h1_Erecon_theta_edge[theta_bin - 1]->Fill(event.cl_energy[0]);
                }
            }

            result->h2_Erecon_theta->Fill(theta, event.cl_energy[0]);
            result->h1_E_modules[module_index]->Fill(event.cl_energy[0]);
            if (std::fabs(xd_hycal) < 0.3f && std::fabs(yd_hycal) < 0.3f) {
                result->h2_Erecon_theta_center->Fill(theta, event.cl_energy[0]);
            } else {
                result->h2_Erecon_theta_edge->Fill(theta, event.cl_energy[0]);
            }

            result->h2_hit_hycal->Fill(hc_hit.x, hc_hit.y);
            result->h2_hit_module_hycal->Fill(xd_hycal, yd_hycal);
            ++result->events_processed;
        }

        if (mode == EnergyMode::Ee) {
            if (event.n_clusters > 2) continue;
            for( int j = 0; j < event.n_clusters; j++) {
                if (event.cl_nblocks[j] < 3) continue;
                if (event.matchFlag[j] == 0) continue;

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

                HCHit hc_hit;
                hc_hit.x = event.cl_x[j];
                hc_hit.y = event.cl_y[j];
                hc_hit.z = event.cl_z[j];
                hc_hit.energy = event.cl_energy[j];
                HCHit local_hit = hc_hit;
                GetProjection(local_hit, local_hit.z
                    + fdec::shower_depth(event.cl_center[j], event.cl_energy[j]));
                local_hit.x -= event.hycal_center_x;
                local_hit.y -= event.hycal_center_y;
                if (PhysicsTools::cut_dead_region(local_hit.x, local_hit.y, run_config, hycal)) continue;

                if ( run_config.Ebeam > 1000.0f && hc_hit.energy > run_config.Ebeam - 3.0f * 0.03 / std::sqrt(run_config.Ebeam / 1000.f) * run_config.Ebeam)
                    continue;

                GEMHit gem_hit;
                bool has_gem_hit = false;
                for (int did = 3; did >=0; did--){
                    if (event.first_match(j, did, gem_hit.x, gem_hit.y, gem_hit.z)) {
                        has_gem_hit = true;
                        break;
                    }
                }
                if (!has_gem_hit) continue;
                // Project to HyCal surface
                GetProjection(gem_hit, hc_hit.z);

                VetoHits veto_results[4];
                if (run_config.Ebeam < 1000.f){
                    FillVetoResult(event, event.cl_time[j], veto_results);
                    for (int veto = 0; veto < 4; ++veto) {
                        const VetoHits &hit = veto_results[veto];
                        if (!hit.hit) continue;
                        result->h1_veto_delta_time[veto]->Fill(event.cl_time[j] - hit.time);
                        result->h1_veto_integral[veto]->Fill(hit.integral);
                        result->h1_veto_height[veto]->Fill(hit.height);
                    }
                }

                const auto *mod = hycal.module_by_id(event.cl_center[j]);
                if (!mod) continue;
                const int module_index = mod->id - 1001;
                if (module_index < 0 || module_index >= 1156) continue;

                const float theta = std::atan2(
                    std::sqrt(gem_hit.x * gem_hit.x + gem_hit.y * gem_hit.y), gem_hit.z) * 180.0f / M_PI;
                const double expect_energy = analysis::PhysicsTools::ExpectedEnergy(
                    theta, run_config.Ebeam, "ee");

                if (run_config.Ebeam < 1000.f && theta < 1.3f && !Veto_Moller(hc_hit.x, hc_hit.y, veto_results)) continue;

                float theta_mod = std::atan2(std::sqrt(mod->x*mod->x + mod->y*mod->y), run_config.hycal_z) * 180.f / M_PI;
                double expect_energy_mod = analysis::PhysicsTools::ExpectedEnergy(
                        theta_mod, run_config.Ebeam, "ee");
                theta_mod = std::atan2(std::sqrt(mod->x*mod->x + mod->y*mod->y), 
                    run_config.hycal_z + fdec::shower_depth(mod->id, expect_energy_mod)) * 180.f / M_PI;
                expect_energy_mod = analysis::PhysicsTools::ExpectedEnergy(
                        theta_mod, run_config.Ebeam, "ee");

                result->h1_E_modules[module_index]->Fill(event.cl_energy[j] * expect_energy_mod / expect_energy);

                // Move back to HyCal center coordinates
                // Get the raw reconstructed position before shower depth and beam center correction
                GetProjection(hc_hit, hc_hit.z + fdec::shower_depth(event.cl_center[j], event.cl_energy[j]));
                GetProjection(gem_hit, gem_hit.z + fdec::shower_depth(event.cl_center[j], event.cl_energy[j]));

                hc_hit.x -= event.hycal_center_x;
                hc_hit.y -= event.hycal_center_y;

                gem_hit.x -= event.hycal_center_x;
                gem_hit.y -= event.hycal_center_y;

                const auto [xd_hc, yd_hc] = mod->cell_offset(hc_hit.x, hc_hit.y);

                const int theta_bin = result->h1_yield_theta->GetXaxis()->FindBin(theta);
                const float theta_center = result->h1_yield_theta->GetXaxis()->GetBinCenter(theta_bin);
                double expect_energy_center = analysis::PhysicsTools::ExpectedEnergy(
                        theta_center, run_config.Ebeam, "ee");
                float energy_center = event.cl_energy[j] * expect_energy_center / expect_energy;

                if (theta_bin >= 1 && theta_bin <= Nbins) {
                    result->h1_yield_theta->Fill(
                        theta, 1.0 / result->h1_yield_theta->GetXaxis()->GetBinWidth(theta_bin));
                    result->h1_Erecon_theta[theta_bin - 1]->Fill(energy_center);
                    if (std::fabs(xd_hc) < 0.3f && std::fabs(yd_hc) < 0.3f) {
                        result->h1_Erecon_theta_center[theta_bin - 1]->Fill(energy_center);
                    } else {
                        result->h1_Erecon_theta_edge[theta_bin - 1]->Fill(energy_center);
                    }
                }
                result->h2_Erecon_theta->Fill(theta, event.cl_energy[j]);

                if (std::fabs(xd_hc) < 0.3f && std::fabs(yd_hc) < 0.3f) {
                    result->h2_Erecon_theta_center->Fill(theta, event.cl_energy[j]);
                } else {
                    result->h2_Erecon_theta_edge->Fill(theta, event.cl_energy[j]);
                }

                result->h2_hit_hycal->Fill(hc_hit.x, hc_hit.y);
                result->h2_hit_module_hycal->Fill(xd_hc, yd_hc);
            }
            ++result->events_processed;
        }
    }
    return true;
}
