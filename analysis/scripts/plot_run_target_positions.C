#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>

#include <nlohmann/json.hpp>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

void plot_run_target_positions(
    const char *json_path = "database/runinfo/general.json",
    const char *output_path = "build/run_target_positions.root")
{
    std::ifstream input(json_path);
    if (!input) {
        throw std::runtime_error(std::string("Cannot open input JSON: ") +
                                 json_path);
    }

    nlohmann::json config;
    input >> config;
    const auto &positions = config.at("beam_target_positions");

    std::vector<double> runs;
    std::vector<double> targets[3];
    for (const auto &entry : positions) {
        runs.push_back(entry.at("from_run").get<double>());
        const auto &target = entry.at("target");
        if (!target.is_array() || target.size() != 3) {
            throw std::runtime_error("Each target must contain exactly 3 values");
        }
        for (int axis = 0; axis < 3; ++axis) {
            targets[axis].push_back(target.at(axis).get<double>());
        }
    }
    if (runs.empty()) {
        throw std::runtime_error("No beam_target_positions entries found");
    }

    TFile output(output_path, "RECREATE");
    if (output.IsZombie()) {
        throw std::runtime_error(std::string("Cannot create ROOT file: ") +
                                 output_path);
    }

    const char *axis_names[] = {"x", "y", "z"};
    const int colors[] = {kBlue + 1, kRed + 1, kGreen + 2};
    const double separators[] = {
        (24662.0 + 24673.0) / 2.0,
        (24771.0 + 24818.0) / 2.0,
        (24955.0 + 25200.0) / 2.0
    };
    gStyle->SetOptStat(0);

    for (int axis = 0; axis < 3; ++axis) {
        const std::string graph_name = std::string("target_") + axis_names[axis];
        const std::string canvas_name = std::string("canvas_") + graph_name;
        const std::string title = std::string("Target ") + axis_names[axis] +
                                  " vs. Run Number;Run number;Target " +
                                  axis_names[axis];
        TGraph graph(static_cast<int>(runs.size()), runs.data(),
                     targets[axis].data());
        graph.SetName(graph_name.c_str());
        graph.SetTitle(title.c_str());
        graph.SetMarkerStyle(20);
        graph.SetMarkerSize(0.8);
        graph.SetMarkerColor(colors[axis]);
        graph.SetLineColor(colors[axis]);

        TCanvas canvas(canvas_name.c_str(), title.c_str(), 1100, 700);
        graph.Draw("ALP");
        canvas.Update();
        TLine lines[3];
        for (int i = 0; i < 3; ++i) {
            lines[i].SetX1(separators[i]);
            lines[i].SetX2(separators[i]);
            lines[i].SetY1(gPad->GetUymin());
            lines[i].SetY2(gPad->GetUymax());
            lines[i].SetLineColor(kRed);
            lines[i].SetLineStyle(kDashed);
            lines[i].SetLineWidth(2);
            lines[i].Draw();
        }
        canvas.Write(canvas_name.c_str());
        graph.Write(graph_name.c_str());
    }

    output.Close();
    std::cout << "Wrote 3 target graphs with " << runs.size()
              << " points each to " << output_path << '\n';
}
