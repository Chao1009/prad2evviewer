#include "ConfigSetup.h"
#include "InstallPaths.h"
#include "PhysicsTools.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph2DErrors.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TPaletteAxis.h>
#include <TStyle.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <glob.h>
#include <getopt.h>
#include <iostream>
#include <regex>
#include <string>
#include <vector>

namespace {

constexpr int kAngleBins = 33;
constexpr double kAngleEdges[kAngleBins + 1] = {
    0.500, 0.550, 0.600, 0.650, 0.700, 0.750, 0.775, 0.800, 0.825, 0.850,
    0.875, 0.900, 0.940, 0.975, 1.014, 1.057, 1.105, 1.157, 1.211, 1.270,
    1.338, 1.417, 1.514, 1.634, 1.787, 2.000, 2.213, 2.492, 2.792, 3.092,
    3.392, 3.692, 3.992, 4.292
};

struct RatioPoint {
    double run;
    double ratio;
    double error;
    double resolution;
};

bool isCheckRoot(const std::filesystem::path &path)
{
    const std::string name = path.filename().string();
    return name.size() > 10 && name.compare(0, 6, "check_") == 0
        && name.compare(name.size() - 5, 5, ".root") == 0;
}

void addInput(const std::string &path, std::vector<std::string> &files)
{
    namespace fs = std::filesystem;
    if (path.find_first_of("*?[") != std::string::npos) {
        glob_t matches{};
        const int status = glob(path.c_str(), 0, nullptr, &matches);
        if (status == 0) {
            for (size_t i = 0; i < matches.gl_pathc; ++i) {
                if (isCheckRoot(matches.gl_pathv[i]))
                    files.emplace_back(matches.gl_pathv[i]);
            }
        } else if (status != GLOB_NOMATCH) {
            std::cerr << "Cannot expand input pattern: " << path << "\n";
        }
        globfree(&matches);
        return;
    }

    std::error_code ec;
    if (fs::is_directory(path, ec)) {
        for (fs::directory_iterator it(path, ec), end; !ec && it != end; it.increment(ec)) {
            if (it->is_regular_file(ec) && !ec && isCheckRoot(it->path()))
                files.push_back(it->path().string());
        }
        if (ec)
            std::cerr << "Cannot read input directory " << path << ": "
                      << ec.message() << "\n";
        return;
    }

    if (isCheckRoot(path))
        files.push_back(path);
    else
        std::cerr << "Ignoring non-check ROOT input: " << path << "\n";
}

int runNumber(const std::string &path)
{
    static const std::regex pattern(R"(check_([0-9]+))");
    std::smatch match;
    const std::string name = std::filesystem::path(path).filename().string();
    if (!std::regex_search(name, match, pattern))
        return -1;
    try {
        return std::stoi(match[1].str());
    } catch (const std::out_of_range &) {
        return -1;
    }
}

} // namespace

int main(int argc, char *argv[])
{
    std::string output_name = "run_by_run_check.root";
    std::string energy_mode = "ep";
    int opt;
    while ((opt = getopt(argc, argv, "o:m:")) != -1) {
        switch (opt) {
            case 'o':
                output_name = optarg;
                break;
            case 'm':
                energy_mode = optarg;
                if (energy_mode != "ep" && energy_mode != "ee") {
                    std::cerr << "Invalid energy mode '" << energy_mode
                              << "'. Choose ep or ee.\n";
                    return 2;
                }
                break;
            default:
                std::cerr << "Usage: " << argv[0]
                          << " <check_*.root|directory> [more...]"
                             " [-o output.root] [-m ep|ee]\n";
                return 2;
        }
    }

    if (optind >= argc) {
        std::cerr << "Usage: " << argv[0]
                  << " <check_*.root|directory> [more...]"
                     " [-o output.root] [-m ep|ee]\n";
        return 2;
    }

    std::vector<std::string> files;
    for (int i = optind; i < argc; ++i)
        addInput(argv[i], files);
    std::sort(files.begin(), files.end());
    files.erase(std::unique(files.begin(), files.end()), files.end());
    if (files.empty()) {
        std::cerr << "No check_*.root input files found.\n";
        return 1;
    }

    const std::string db_dir = prad2::database_dir();
    const std::string runinfo_path = db_dir + "/runinfo/general.json";
    const char *mode = energy_mode.c_str();
    std::vector<std::vector<RatioPoint>> points(kAngleBins);
    size_t processed_files = 0;

    for (const auto &path : files) {
        const int run = runNumber(path);
        if (run < 0) {
            std::cerr << "Cannot extract run number from " << path << "; skipping.\n";
            continue;
        }
        const auto run_config = prad2::LoadRunConfig(runinfo_path, run);
        if (!std::isfinite(run_config.Ebeam) || run_config.Ebeam <= 0.f) {
            std::cerr << "No valid beam energy for run " << run
                      << " from " << runinfo_path << "; skipping " << path << ".\n";
            continue;
        }

        TFile input(path.c_str(), "READ");
        if (input.IsZombie() || !input.IsOpen()) {
            std::cerr << "Cannot open input file " << path << "; skipping.\n";
            continue;
        }
        ++processed_files;
        for (int bin = 0; bin < kAngleBins; ++bin) {
            const TString hist_path =
                Form("Erecon_theta/h1_Erecon_theta_%d", bin);
            auto *hist = dynamic_cast<TH1F *>(input.Get(hist_path));
            if (!hist) {
                std::cerr << "Missing histogram " << hist_path << " in "
                          << path << "; skipping this angle bin.\n";
                continue;
            }
            if (hist->GetEntries() < 200)
                continue;

            const double bin_center_angle =
                0.5 * (kAngleEdges[bin] + kAngleEdges[bin + 1]);
            const double expected = analysis::PhysicsTools::ExpectedEnergy(
                bin_center_angle, run_config.Ebeam, mode);
            if (!std::isfinite(expected) || expected <= 0.0)
                continue;

            auto fit = analysis::PhysicsTools::fitPeak(
                hist, static_cast<float>(expected), true, false);
            if (run_config.Ebeam < 1000.f && bin_center_angle < 0.8)
                fit = analysis::PhysicsTools::fitPeak(
                    hist, static_cast<float>(expected), true, true);
            if (!std::isfinite(fit[0]) || fit[0] <= 0.0
                    || !std::isfinite(fit[1]) || fit[1] <= 0.0
                    || !std::isfinite(fit[3]) || fit[3] < 0.0)
                continue;

            points[bin].push_back({static_cast<double>(run),
                                   fit[0] / expected, fit[3] / expected,
                                   fit[1] / fit[0]});
        }
        std::cout << "Processed run " << run << " from " << path << "\n";
    }

    if (processed_files == 0) {
        std::cerr << "No valid input files were processed.\n";
        return 1;
    }

    TFile output(output_name.c_str(), "RECREATE");
    if (output.IsZombie()) {
        std::cerr << "Cannot create output file " << output_name << "\n";
        return 1;
    }

    for (int bin = 0; bin < kAngleBins; ++bin) {
        std::sort(points[bin].begin(), points[bin].end(),
                  [](const RatioPoint &a, const RatioPoint &b) {
                      return a.run < b.run;
                  });
        const TString graph_name = Form("ratio_Erecon_theta_%d", bin);
        const char *ratio_axis = "E_{fit}/E_{expected}";
        const TString title = Form(
            "Fitted peak / expected energy, %.3f-%.3f deg;Run number;%s",
            kAngleEdges[bin], kAngleEdges[bin + 1], ratio_axis);
        TGraphErrors graph(static_cast<int>(points[bin].size()));
        graph.SetName(graph_name);
        graph.SetTitle(title);
        graph.SetMarkerStyle(20);
        graph.SetMarkerSize(1.1);
        for (size_t i = 0; i < points[bin].size(); ++i) {
            graph.SetPoint(static_cast<int>(i), points[bin][i].run,
                           points[bin][i].ratio);
            graph.SetPointError(static_cast<int>(i), 0.0, points[bin][i].error);
        }
        TCanvas canvas(Form("run_by_run_Erecon_theta_%d", bin),
                       Form("Fitted peak / expected energy, %.3f-%.3f deg",
                            kAngleEdges[bin], kAngleEdges[bin + 1]),
                       1000, 600);
        double x_min = points[bin].empty() ? 0.0 : points[bin].front().run - 1.0;
        double x_max = points[bin].empty() ? 1.0 : points[bin].back().run + 1.0;
        if (x_max <= x_min)
            x_max = x_min + 1.0;
        TH1F frame(Form("frame_Erecon_theta_%d", bin), title,
                   100, x_min, x_max);
        frame.SetDirectory(nullptr);
        frame.SetMinimum(0.978);
        frame.SetMaximum(1.022);
        frame.SetStats(false);
        frame.Draw();

        double mean_resolution = 0.0;
        double deviation_squared_sum = 0.0;
        double max_deviation = 0.0;
        for (const auto &point : points[bin]) {
            mean_resolution += point.resolution;
            const double deviation = 100.0 * (point.ratio - 1.0);
            deviation_squared_sum += deviation * deviation;
            max_deviation = std::max(max_deviation, std::abs(deviation));
        }
        double deviation_stddev = 0.0;
        if (!points[bin].empty()) {
            mean_resolution /= points[bin].size();
            deviation_stddev = std::sqrt(
                deviation_squared_sum / points[bin].size());
        }

        TLine unity_line(x_min, 1.0, x_max, 1.0);
        unity_line.SetLineColor(kRed + 1);
        unity_line.SetLineStyle(2);
        unity_line.SetLineWidth(2);
        unity_line.Draw();
        TLine resolution_upper(x_min, 1.0 + mean_resolution,
                               x_max, 1.0 + mean_resolution);
        TLine resolution_lower(x_min, 1.0 - mean_resolution,
                               x_max, 1.0 - mean_resolution);
        for (TLine *line : {&resolution_upper, &resolution_lower}) {
            line->SetLineColor(kBlack);
            line->SetLineStyle(2);
            line->SetLineWidth(2);
            if (!points[bin].empty())
                line->Draw();
        }
        graph.Draw("P SAME");

        TLegend legend(0.62, 0.68, 0.92, 0.92);
        legend.AddEntry(&unity_line, "Expected ratio = 1", "l");
        if (!points[bin].empty())
            legend.AddEntry(&resolution_upper, "#pm1#sigma resolution", "l");
        const TString deviation_label = points[bin].empty()
            ? "Deviation, std dev = n/a, max = n/a"
            : Form("Deviation, std dev = %.3f%%, max = %.3f%%",
                   deviation_stddev, max_deviation);
        legend.AddEntry(static_cast<TObject *>(nullptr), deviation_label, "");
        legend.SetBorderSize(0);
        legend.SetFillStyle(0);
        legend.Draw();

        output.cd();
        canvas.Write();
    }

    size_t total_points = 0;
    for (const auto &angle_points : points)
        total_points += angle_points.size();
    TGraph2DErrors graph3d(static_cast<int>(total_points));
    graph3d.SetName("ratio_Erecon_3d");
    const char *ratio_axis = "E_{fit}/E_{expected}";
    graph3d.SetTitle(Form("Fitted peak / expected energy vs angle and run;"
                          "Scattering angle [deg];Run number;%s",
                          ratio_axis));
    graph3d.SetMarkerStyle(20);
    graph3d.SetMarkerSize(0.7);
    graph3d.SetMinimum(0.978);
    graph3d.SetMaximum(1.022);
    int point_index = 0;
    for (int bin = 0; bin < kAngleBins; ++bin) {
        const double angle = 0.5 * (kAngleEdges[bin] + kAngleEdges[bin + 1]);
        const double angle_error = 0.5 * (kAngleEdges[bin + 1] - kAngleEdges[bin]);
        for (const auto &point : points[bin]) {
            graph3d.SetPoint(point_index, angle, point.run, point.ratio);
            graph3d.SetPointError(point_index, angle_error, 0.0, point.error);
            ++point_index;
        }
    }

    TCanvas canvas3d("run_by_run_ratio_3d",
                     "Fitted peak / expected energy vs angle and run",
                     1400, 1000);
    canvas3d.SetRightMargin(0.20);
    graph3d.Draw("SURF");
    for (TAxis *axis : {graph3d.GetXaxis(), graph3d.GetYaxis(),
                        graph3d.GetZaxis()}) {
        axis->CenterTitle();
        axis->SetTitleSize(0.12);
        axis->SetLabelSize(0.10);
    }
    graph3d.GetXaxis()->SetTitleOffset(1.0);
    graph3d.GetYaxis()->SetTitleOffset(1.25);
    graph3d.GetZaxis()->SetTitleOffset(1.0);
    graph3d.GetYaxis()->SetNdivisions(505);
    output.cd();
    canvas3d.Write();

    output.Close();
    std::cout << "Wrote " << output_name << " for " << processed_files
              << " input file(s), mode " << energy_mode << ".\n";
    return 0;
}