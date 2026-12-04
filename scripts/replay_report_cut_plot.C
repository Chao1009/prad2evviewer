// replay_report_cut_plot.C
//
// Standalone ROOT macro for replay_filter JSON reports.
// It does not use or link any prad2evviewer library.
//
// Usage:
//   root -l -b -q 'replay_report_cut_plot.C("report.json","cut_plot.root","timestamp")'
//   root -l -b -q 'replay_report_cut_plot.C("report.json","cut_plot.root","evn")'
//
// Output:
//   - one TCanvas per cut channel
//   - one summary TCanvas with all channels on a common X axis
//   - the TGraph objects used by the canvases

#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLine.h>
#include <TBox.h>
#include <TLatex.h>
#include <TPad.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TStyle.h>

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using json = nlohmann::json;

namespace ReplayCutPlot {

struct Point {
    double x = 0.0;
    double value = 0.0;
    bool value_valid = false;
    bool pass = false;
};

struct Stats {
    bool has_center = false;
    bool has_sigma = false;
    bool has_abs_min = false;
    bool has_abs_max = false;
    double center = 0.0;
    double sigma = 0.0;
    double rel_rms = 0.0;
    double abs_min = 0.0;
    double abs_max = 0.0;
};

std::string SafeName(const std::string &name)
{
    std::string out;
    for (char c : name) {
        if (std::isalnum(static_cast<unsigned char>(c)) || c == '_')
            out += c;
        else
            out += '_';
    }
    return out;
}

std::string DisplayName(const std::string &name)
{
    const std::string prefix = "epics:";
    return name.rfind(prefix, 0) == 0 ? name.substr(prefix.size()) : name;
}

bool ReadNumber(const json &j, const char *key, double &out)
{
    if (!j.contains(key) || j[key].is_null()) return false;
    if (j[key].is_number()) {
        out = j[key].get<double>();
        return std::isfinite(out);
    }
    return false;
}

Stats ReadStats(const json &stats, const std::string &channel)
{
    Stats s;
    if (!stats.contains(channel) || !stats[channel].is_object()) return s;
    const json &j = stats[channel];
    s.has_center = ReadNumber(j, "robust_center", s.center);
    s.has_sigma = ReadNumber(j, "robust_sigma", s.sigma);
    s.has_abs_min = ReadNumber(j, "abs_min", s.abs_min);
    s.has_abs_max = ReadNumber(j, "abs_max", s.abs_max);
    if (j.contains("rel_rms") && j["rel_rms"].is_number())
        s.rel_rms = j["rel_rms"].get<double>();
    return s;
}

void GetRange(const std::vector<Point> &pts, const Stats &s,
              double &ymin, double &ymax)
{
    if (s.has_center && s.has_sigma) {
        ymin = s.center - 10.0 * s.sigma;
        ymax = s.center + 10.0 * s.sigma;
    } else {
        ymin = 1e300;
        ymax = -1e300;
        for (const auto &p : pts)
            if (p.value_valid) {
                ymin = std::min(ymin, p.value);
                ymax = std::max(ymax, p.value);
            }
        if (ymin == 1e300) {
            ymin = 0.0;
            ymax = 1.0;
        } else if (ymin == ymax) {
            ymin -= 0.5;
            ymax += 0.5;
        } else {
            const double pad = 0.05 * (ymax - ymin);
            ymin -= pad;
            ymax += pad;
        }
    }
    if (s.has_abs_min) ymin = std::min(ymin, s.abs_min);
    if (s.has_abs_max) ymax = std::max(ymax, s.abs_max);
}

void ShadeRejected(TPad *pad, const std::vector<Point> &pts,
                   double ymin, double ymax)
{
    if (pts.size() < 2) return;
    pad->cd();
    bool in_fail = false;
    double fail_start = 0.0;
    for (size_t i = 0; i < pts.size(); ++i) {
        if (!pts[i].pass && !in_fail) {
            in_fail = true;
            fail_start = pts[i].x;
        } else if (pts[i].pass && in_fail) {
            const double fail_end = pts[i].x;
            TBox *box = new TBox(fail_start, ymin, fail_end, ymax);
            box->SetFillColor(kRed);
            box->SetFillStyle(3004);
            box->SetLineColor(kRed);
            box->Draw("same");
            in_fail = false;
        }
    }
    if (in_fail) {
        TBox *box = new TBox(fail_start, ymin, pts.back().x, ymax);
        box->SetFillColor(kRed);
        box->SetFillStyle(3004);
        box->SetLineColor(kRed);
        box->Draw("same");
    }
}

void AddCutLines(TPad *pad, const Stats &s, double ymin, double ymax)
{
    pad->cd();
    if (s.has_center && s.has_sigma && s.rel_rms > 0.0) {
        const double lo = s.center - s.rel_rms * s.sigma;
        const double hi = s.center + s.rel_rms * s.sigma;
        TLine *loLine = new TLine(pad->GetUxmin(), lo,
                                  pad->GetUxmax(), lo);
        TLine *hiLine = new TLine(pad->GetUxmin(), hi,
                                  pad->GetUxmax(), hi);
        loLine->SetLineColor(kBlue);
        hiLine->SetLineColor(kBlue);
        loLine->SetLineStyle(2);
        hiLine->SetLineStyle(2);
        loLine->Draw("same");
        hiLine->Draw("same");
    }
    if (s.has_abs_min) {
        TLine *line = new TLine(pad->GetUxmin(), s.abs_min,
                                pad->GetUxmax(), s.abs_min);
        line->SetLineColor(kGreen + 2);
        line->SetLineStyle(7);
        line->Draw("same");
    }
    if (s.has_abs_max) {
        TLine *line = new TLine(pad->GetUxmin(), s.abs_max,
                                pad->GetUxmax(), s.abs_max);
        line->SetLineColor(kGreen + 2);
        line->SetLineStyle(7);
        line->Draw("same");
    }
}

void ReplayReportCutPlot(const char *report_path,
                         const char *output_path = "",
                         const char *x_mode = "timestamp")
{
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    std::ifstream ifs(report_path);
    if (!ifs) {
        std::cerr << "Cannot open report: " << report_path << std::endl;
        return;
    }
    json j;
    try {
        ifs >> j;
    } catch (const std::exception &e) {
        std::cerr << "Cannot parse JSON: " << e.what() << std::endl;
        return;
    }

    const std::string mode =
        std::string(x_mode) == "evn" ? "evn" : "timestamp";
    std::string outName(output_path);
    if (outName.empty()) {
        std::string input(report_path);
        const std::string ext = ".json";
        if (input.size() >= ext.size() &&
            input.compare(input.size() - ext.size(), ext.size(), ext) == 0)
            input.resize(input.size() - ext.size());
        outName = input + "_cut_plot.root";
    }

    std::map<std::string, std::vector<Point>> channels;
    if (!j.contains("points") || !j["points"].is_array()) {
        std::cerr << "Report has no points array" << std::endl;
        return;
    }
    for (const auto &p : j["points"]) {
        if (!p.contains("channel") || !p["channel"].is_string()) continue;
        const std::string channel = p["channel"].get<std::string>();

        double x = 0.0;
        bool has_x = false;
        if (mode == "timestamp" &&
            p.contains("associated_timestamp") &&
            !p["associated_timestamp"].is_null() &&
            p["associated_timestamp"].is_number()) {
            x = p["associated_timestamp"].get<double>();
            has_x = std::isfinite(x);
        }
        if (!has_x &&
            p.contains("associated_evn") &&
            p["associated_evn"].is_number_integer()) {
            x = p["associated_evn"].get<double>();
            has_x = x >= 0.0;
        }
        if (!has_x) continue;

        Point q;
        q.x = x;
        q.pass = p.contains("status") &&
                 p["status"].is_string() &&
                 p["status"].get<std::string>() == "pass";
        if (p.contains("value") && !p["value"].is_null() &&
            p["value"].is_number()) {
            q.value = p["value"].get<double>();
            q.value_valid = std::isfinite(q.value);
        }
        channels[channel].push_back(q);
    }

    for (auto &kv : channels)
        std::sort(kv.second.begin(), kv.second.end(),
                  [](const Point &a, const Point &b) { return a.x < b.x; });

    std::vector<std::string> order;
    if (channels.count("livetime")) order.push_back("livetime");
    std::vector<std::string> epics;
    for (const auto &kv : channels)
        if (kv.first.rfind("epics:", 0) == 0)
            epics.push_back(kv.first);
    std::sort(epics.begin(), epics.end());
    order.insert(order.end(), epics.begin(), epics.end());

    const json statsJson =
        j.contains("stats") && j["stats"].is_object() ? j["stats"] : json::object();

    TFile *out = TFile::Open(outName.c_str(), "RECREATE");
    if (!out || out->IsZombie()) {
        std::cerr << "Cannot create output ROOT file: " << outName << std::endl;
        return;
    }
    out->cd();

    const std::string xTitle =
        mode == "evn" ? "associated event number" : "associated timestamp [s]";

    for (const auto &channel : order) {
        const std::vector<Point> &pts = channels[channel];
        Stats s = ReadStats(statsJson, channel);
        double ymin, ymax;
        GetRange(pts, s, ymin, ymax);
        if (ymin >= ymax) ymax = ymin + 1.0;

        TGraph *graph = new TGraph();
        graph->SetName(("gr_" + SafeName(channel)).c_str());
        graph->SetTitle((DisplayName(channel) + ";"+xTitle+";Value").c_str());
        int nvalid = 0;
        for (const auto &p : pts)
            if (p.value_valid)
                graph->SetPoint(nvalid++, p.x, p.value);
        graph->SetLineColor(kBlack);
        graph->SetLineWidth(2);
        graph->SetMarkerColor(kBlack);
        graph->SetMarkerStyle(7);

        TCanvas *canvas = new TCanvas(
            ("can_" + SafeName(channel)).c_str(),
            DisplayName(channel).c_str(),
            1200, 420);
        canvas->SetGridx();
        canvas->SetGridy();
        canvas->Draw();

        graph->GetXaxis()->SetTitle(xTitle.c_str());
        graph->GetYaxis()->SetTitle("Value");
        graph->GetYaxis()->SetRangeUser(ymin, ymax);
        graph->Draw("ALP");
        ShadeRejected(canvas, pts, ymin, ymax);
        graph->Draw("LP same");
        AddCutLines(canvas, s, ymin, ymax);

        if (s.has_center && s.has_sigma) {
            std::ostringstream ss;
            ss << "MAD center " << std::setprecision(6) << s.center
               << ", 1#sigma " << s.sigma;
            TLatex label;
            label.SetNDC();
            label.SetTextSize(0.030);
            label.DrawLatex(0.68, 0.94, ss.str().c_str());
        }

        canvas->Update();
        canvas->Write();
        graph->Write();
    }

    const int n = static_cast<int>(order.size());
    if (n == 0) {
        out->Close();
        std::cerr << "No channels found in report" << std::endl;
        return;
    }

    TCanvas *summary = new TCanvas(
        "can_summary_cut_channels",
        "Replay report cut channels",
        1400, std::max(700, 150 * n));
    summary->Divide(1, n, 0.001, 0.001);

    double summary_xmin = 1e300;
    double summary_xmax = -1e300;
    for (const auto &channel : order) {
        for (const auto &p : channels[channel]) {
            summary_xmin = std::min(summary_xmin, p.x);
            summary_xmax = std::max(summary_xmax, p.x);
        }
    }
    if (summary_xmin > summary_xmax) {
        summary_xmin = 0.0;
        summary_xmax = 1.0;
    }

    for (int i = 0; i < n; ++i) {
        TPad *pad = (TPad *)summary->cd(i + 1);
        pad->SetBottomMargin(i == n - 1 ? 0.14 : 0.02);
        pad->SetTopMargin(0.02);
        pad->SetLeftMargin(0.12);
        pad->SetRightMargin(0.03);
        pad->SetGridx();

        const std::string channel = order[i];
        const std::vector<Point> &pts = channels[channel];
        Stats s = ReadStats(statsJson, channel);
        double ymin, ymax;
        GetRange(pts, s, ymin, ymax);

        TGraph *g = new TGraph();
        g->SetName(("gr_summary_" + SafeName(channel)).c_str());
        g->SetTitle((DisplayName(channel) +
                     ";" + xTitle + ";Value").c_str());
        int nv = 0;
        for (const auto &p : pts)
            if (p.value_valid)
                g->SetPoint(nv++, p.x, p.value);
        g->SetLineColor(kBlack);
        g->SetLineWidth(1);
        g->SetMarkerColor(kBlack);
        g->SetMarkerStyle(7);
        g->GetXaxis()->SetLabelSize(i == n - 1 ? 0.04 : 0.0);
        g->GetXaxis()->SetTitleSize(i == n - 1 ? 0.045 : 0.0);
        g->GetXaxis()->SetTitle(i == n - 1 ? xTitle.c_str() : "");
        g->GetXaxis()->SetLimits(summary_xmin, summary_xmax);
        g->GetYaxis()->SetTitle(DisplayName(channel).c_str());
        g->GetYaxis()->SetTitleSize(0.04);
        g->GetYaxis()->SetTitleOffset(0.55);
        g->GetYaxis()->SetRangeUser(ymin, ymax);
        g->Draw("ALP");
        ShadeRejected(pad, pts, ymin, ymax);
        g->Draw("LP same");
        AddCutLines(pad, s, ymin, ymax);
        g->Write();
    }

    summary->Update();
    summary->Write();
    out->Close();
    std::cout << "Wrote " << n << " channel canvases and summary canvas to "
              << outName << std::endl;
}

} // namespace ReplayCutPlot

void replay_report_cut_plot(const char *report_path,
                            const char *output_path = "",
                            const char *x_mode = "timestamp")
{
    ReplayCutPlot::ReplayReportCutPlot(report_path, output_path, x_mode);
}
