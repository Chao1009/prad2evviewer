#include "ConfigSetup.h"
#include "HyCalCluster.h"
#include "InstallPaths.h"
#include "PhysicsTools.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph2DErrors.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TH2D.h>
#include <TH2Poly.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TPaletteAxis.h>
#include <TStyle.h>
#include <TString.h>
#include <TText.h>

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
constexpr int kFirstModuleId = 1001;
constexpr int kModuleCount = 1156;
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
    fdec::HyCalSystem hycal;
    if (!hycal.Init(db_dir + "/hycal_map.json")) {
        std::cerr << "Cannot load HyCal map from " << db_dir << "/hycal_map.json\n";
        return 1;
    }

    const char *mode = energy_mode.c_str();
    std::vector<std::vector<RatioPoint>> points(kAngleBins);
    std::vector<std::vector<RatioPoint>> module_points(kModuleCount);
    size_t processed_files = 0;

    for (const auto &path : files) {
        const int run = runNumber(path);
        if (run < 0) {
            std::cerr << "Cannot extract run number from " << path << "; skipping.\n";
            continue;
        }
        const auto run_config = prad2::LoadRunConfig(runinfo_path, run);
        if (!std::isfinite(run_config.Ebeam) || run_config.Ebeam <= 0.f
                || !std::isfinite(run_config.hycal_z) || run_config.hycal_z <= 0.f) {
            std::cerr << "No valid beam energy or HyCal z position for run " << run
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

        for (int index = 0; index < kModuleCount; ++index) {
            const int module_id = kFirstModuleId + index;
            const auto *module = hycal.module_by_id(module_id);
            if (!module)
                continue;

            if (!analysis::InHyCalRing(module->x, module->y, 2.0, 16.)) continue;

            const TString hist_path =
                Form("E_modules/h1_E_mod_%d", module_id);
            auto *hist = dynamic_cast<TH1F *>(input.Get(hist_path));
            if (!hist) {
                std::cerr << "Missing histogram " << hist_path << " in "
                          << path << "; skipping module " << module_id << ".\n";
                continue;
            }
            if (hist->GetEntries() < 200)
                continue;

            const double radius = std::sqrt(
                module->x * module->x + module->y * module->y);
            double theta = std::atan2(radius, run_config.hycal_z)
                         * 180.0 / M_PI;
            double expected = analysis::PhysicsTools::ExpectedEnergy(
                theta, run_config.Ebeam, mode);
            if (!std::isfinite(expected) || expected <= 0.0)
                continue;
            theta = std::atan2(
                radius, run_config.hycal_z + fdec::shower_depth(module_id, expected))
                * 180.0 / M_PI;
            expected = analysis::PhysicsTools::ExpectedEnergy(
                theta, run_config.Ebeam, mode);
            if (!std::isfinite(expected) || expected <= 0.0)
                continue;

            auto fit = analysis::PhysicsTools::fitPeak(
                hist, static_cast<float>(expected), true, false);
            if (run_config.Ebeam < 1000.f
                    && analysis::InHyCalRing(module->x, module->y, 0.0, 4.0))
                fit = analysis::PhysicsTools::fitPeak(
                    hist, static_cast<float>(expected), true, true);
            if (!std::isfinite(fit[0]) || fit[0] <= 0.0
                    || !std::isfinite(fit[1]) || fit[1] <= 0.0
                    || !std::isfinite(fit[3]) || fit[3] < 0.0)
                continue;

            const double expected_sigma =
                0.03 * fit[0] / std::sqrt(fit[0] / 1000.0);
            if (!(expected_sigma > 0.0)
                    || fit[1] <= 0.5 * expected_sigma
                    || fit[1] >= 2.5 * expected_sigma)
                continue;

            module_points[index].push_back({
                static_cast<double>(run), fit[0] / expected,
                fit[3] / expected, fit[1] / fit[0]});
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
    if (!output.mkdir("Erecon_theta") || !output.cd("Erecon_theta")) {
        std::cerr << "Cannot create output directory Erecon_theta in "
                  << output_name << "\n";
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
    canvas3d.Write();

    if (!output.mkdir("E_modules") || !output.cd("E_modules")) {
        std::cerr << "Cannot create output directory E_modules in "
                  << output_name << "\n";
        return 1;
    }
    std::vector<double> module_max_deviations;
    std::vector<double> module_std_deviations;
    std::vector<double> module_max_deviation_by_index(kModuleCount, -1.0);
    std::vector<double> module_std_deviation_by_index(kModuleCount, -1.0);
    std::vector<int> module_map_bins;
    std::unique_ptr<TH2Poly> h2_module_max_deviation_map(
        analysis::PhysicsTools::MakeModuleMap(
            hycal, "h2_module_max_deviation_map",
            "Maximum module deviation;X [mm];Y [mm];Maximum deviation [%]",
            360.0, module_map_bins));
    std::unique_ptr<TH2Poly> h2_module_std_deviation_map(
        analysis::PhysicsTools::MakeModuleMap(
            hycal, "h2_module_std_deviation_map",
            "Module deviation RMS;X [mm];Y [mm];RMS deviation [%]",
            360.0, module_map_bins));

    for (int index = 0; index < kModuleCount; ++index) {
        auto &run_points = module_points[index];
        if (run_points.empty())
            continue;
        std::sort(run_points.begin(), run_points.end(),
                  [](const RatioPoint &a, const RatioPoint &b) {
                      return a.run < b.run;
                  });

        double deviation_squared_sum = 0.0;
        double max_deviation = 0.0;
        double y_min = 1.0;
        double y_max = 1.0;
        for (const auto &point : run_points) {
            const double deviation = 100.0 * (point.ratio - 1.0);
            deviation_squared_sum += deviation * deviation;
            max_deviation = std::max(max_deviation, std::abs(deviation));
            y_min = std::min(y_min, point.ratio - point.error);
            y_max = std::max(y_max, point.ratio + point.error);
        }
        const double std_deviation =
            std::sqrt(deviation_squared_sum / run_points.size());
        module_max_deviations.push_back(max_deviation);
        module_std_deviations.push_back(std_deviation);

        const int module_id = kFirstModuleId + index;
        const auto *module = hycal.module_by_id(module_id);
        module_max_deviation_by_index[index] = max_deviation;
        module_std_deviation_by_index[index] = std_deviation;
        if (!analysis::InHyCalRing(module->x, module->y, 2.0, 16.)) continue;
        if (module && module->is_pwo4()
                && module->index >= 0
                && static_cast<size_t>(module->index) < module_map_bins.size()) {
            const int polygon_bin = module_map_bins[module->index];
            if (polygon_bin > 0) {
                h2_module_max_deviation_map->SetBinContent(
                    polygon_bin, max_deviation);
                h2_module_std_deviation_map->SetBinContent(
                    polygon_bin, std_deviation);
            }
        }

        const TString module_name = module
            ? module->name.c_str() : Form("%d", module_id);
        const TString graph_name = Form("ratio_E_module_%d", module_id);
        const TString graph_title = Form(
            "Module %s;Run number;E_{fit}/E_{expected}",
            module_name.Data());
        TGraphErrors graph(static_cast<int>(run_points.size()));
        graph.SetName(graph_name);
        graph.SetTitle(graph_title);
        graph.SetMarkerStyle(20);
        graph.SetMarkerSize(1.0);
        for (size_t i = 0; i < run_points.size(); ++i) {
            graph.SetPoint(static_cast<int>(i), run_points[i].run,
                           run_points[i].ratio);
            graph.SetPointError(static_cast<int>(i), 0.0, run_points[i].error);
        }

        const double y_padding = std::max(0.08 * (y_max - y_min), 0.002);
        y_min -= y_padding;
        y_max += y_padding;
        double x_min = run_points.front().run - 1.0;
        double x_max = run_points.back().run + 1.0;
        if (x_max <= x_min)
            x_max = x_min + 1.0;

        TCanvas module_canvas(
            Form("run_by_run_module_%d", module_id),
            Form("Run-by-run fitted energy ratio: %s", module_name.Data()),
            1000, 600);
        TH1F frame(Form("frame_module_%d", module_id), graph_title,
                   100, x_min, x_max);
        frame.SetDirectory(nullptr);
        frame.SetMinimum(y_min);
        frame.SetMaximum(y_max);
        frame.SetStats(false);
        frame.Draw();
        TLine unity_line(x_min, 1.0, x_max, 1.0);
        unity_line.SetLineColor(kRed + 1);
        unity_line.SetLineStyle(2);
        unity_line.Draw();
        graph.Draw("P SAME");
        module_canvas.Write();
    }

    const auto set_map_range = [](TH2Poly &map) {
        map.SetMinimum(0.0);
        map.SetMaximum(1.0);
        map.SetOption("colz");
    };
    set_map_range(*h2_module_max_deviation_map);
    set_map_range(*h2_module_std_deviation_map);

    const auto write_module_map = [&](TH2Poly &map, const char *canvas_name,
                                      const char *canvas_title) {
        TCanvas canvas(canvas_name, canvas_title, 1500, 1200);
        map.Draw("COLZ");
        std::vector<TText> labels;
        labels.reserve(kModuleCount);
        for (int index = 0; index < kModuleCount; ++index) {
            if (module_max_deviation_by_index[index] < 0.0)
                continue;
            const auto *module = hycal.module_by_id(kFirstModuleId + index);
            if (!module || !module->is_pwo4()
                    || module->index < 0
                    || static_cast<size_t>(module->index) >= module_map_bins.size()
                    || module_map_bins[module->index] <= 0)
                continue;
            labels.emplace_back(module->x, module->y,
                                Form("%d", module->id - 1000));
            labels.back().SetTextAlign(22);
            labels.back().SetTextFont(42);
            labels.back().SetTextSize(0.010);
            labels.back().Draw("SAME");
        }
        output.cd();
        map.Write();
        canvas.Write();
    };
    write_module_map(*h2_module_max_deviation_map,
                     "module_max_deviation_map",
                     "Maximum deviation by HyCal module");
    write_module_map(*h2_module_std_deviation_map,
                     "module_std_deviation_map",
                     "RMS deviation by HyCal module");

    const auto histogram_max = [](const std::vector<double> &values) {
        const double max_value = values.empty()
            ? 0.0 : *std::max_element(values.begin(), values.end());
        return max_value > 0.0 ? max_value * 1.05 : 1.0;
    };
    TCanvas module_deviation_canvas(
        "module_deviation_statistics",
        "Module run-by-run deviation statistics", 1400, 650);
    module_deviation_canvas.Divide(2, 1);
    TH1F h_module_max_deviation(
        "h_module_max_deviation",
        "Maximum module deviation;Maximum |E_{fit}/E_{expected}-1| [%];Modules",
        100, 0.0, histogram_max(module_max_deviations));
    TH1F h_module_std_deviation(
        "h_module_std_deviation",
        "Module deviation standard deviation;RMS(E_{fit}/E_{expected}-1) [%];Modules",
        100, 0.0, histogram_max(module_std_deviations));
    h_module_max_deviation.SetDirectory(nullptr);
    h_module_std_deviation.SetDirectory(nullptr);
    for (double value : module_max_deviations)
        h_module_max_deviation.Fill(value);
    for (double value : module_std_deviations)
        h_module_std_deviation.Fill(value);
    output.cd();
    module_deviation_canvas.cd(1);
    h_module_max_deviation.Draw();
    module_deviation_canvas.cd(2);
    h_module_std_deviation.Draw();
    output.cd();
    module_deviation_canvas.Write();

    output.Close();
    std::cout << "Wrote " << output_name << " for " << processed_files
              << " input file(s), mode " << energy_mode << ".\n";
    return 0;
}