// General reconstructed-energy analysis skeleton.
//
// Usage:
//   general_analysis <input_recon.root|dir> [more...] -o <output_prefix>
//       [-n max_events] [-f nfiles] [-j threads]
//   -o  output prefix; writes <output_prefix>.root (required)
//   -n  maximum number of events to process (default: all)
//   -f  maximum number of input files (default: all)
//   -j  number of worker threads (default: 4)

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
#include <TCanvas.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TTree.h>
#include <TH2F.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <getopt.h>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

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
    std::unique_ptr<TH2F> h2_Erecon_theta;
    std::unique_ptr<TH2F> h2_hit_hycal;
    std::unique_ptr<TH2F> h2_hit_gem;
    HistList all;
};

static std::unique_ptr<HistResult> makeHistResult(const std::string &suffix);
static bool processRootFile(const std::string &input_file, const RunConfig &run_config,
                            const std::string &db_dir, long long max_events, HistResult *result);

static void mergeHistResult(HistResult &destination, const HistResult &source)
{
    AddAll(destination.all, source.all);
}

int main(int argc, char *argv[])
{
    const std::string db_dir = prad2::database_dir();
    std::string output_name;
    int max_events = -1;
    int num_threads = 4;
    int num_files = -1;

    int opt;
    while ((opt = getopt(argc, argv, "o:n:f:j:m:g")) != -1) {
        switch (opt) {
            case 'o': output_name = optarg; break;
            case 'n': max_events = std::atoi(optarg); break;
            case 'f': num_files = std::atoi(optarg); break;
            case 'j': num_threads = std::atoi(optarg); break;
        }
    }

    const std::vector<std::string> root_files =
        CollectInputs(argc, argv, optind, IsReconRootName, num_files);
    if (root_files.empty()) {
        std::cerr << "No input files specified.\n"
                  << "Usage: general_analysis <input_recon.root|dir> [more...] "
                     "-o <output_prefix> [-n max_events] [-f nfiles] [-j threads] "
                     "\n";
        return 1;
    }
    if (output_name.empty()) {
        std::cerr << "No output prefix provided. Please pass -o <output_prefix>.\n";
        return 1;
    }

    InitRootThreading();
    const int run_num = get_run_int(root_files.front());
    gRunConfig = LoadRunConfig(db_dir + "/runinfo/general.json", run_num);

    const auto file_limits = DistributeEventBudget(root_files, "recon", max_events);
    auto merged = makeHistResult("");
    std::vector<std::unique_ptr<HistResult>> results(root_files.size());
    RunFilesInRounds(root_files, num_threads,
        [&](int idx, int slot) {
            auto result = makeHistResult(Form("worker%d", slot));
            const bool ok = processRootFile(root_files[idx], gRunConfig,
                                            db_dir, file_limits[idx], result.get());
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

    const std::string output_file_name = output_name + ".root";
    TFile output_file(output_file_name.c_str(), "RECREATE");
    if (output_file.IsZombie()) {
        std::cerr << "Cannot create output file " << output_file_name << "\n";
        return 1;
    }
    merged->h2_Erecon_theta->Write();
    if (std::isfinite(gRunConfig.Ebeam) && gRunConfig.Ebeam > 0.f) {
        fdec::HyCalSystem hycal;
        hycal.Init(db_dir + "/hycal_map.json");
        constexpr int n_points = 150;
        TGraph ep_lower(n_points), ep_upper(n_points);
        TGraph ee_lower(n_points), ee_upper(n_points);
        for (int i = 0; i < n_points; ++i) {
            const float theta = 0.5f + (4.3f - 0.5f) * i / (n_points - 1);
            const float ep = PhysicsTools::ExpectedEnergy(theta, gRunConfig.Ebeam, "ep");
            const float ee = PhysicsTools::ExpectedEnergy(theta, gRunConfig.Ebeam, "ee");
            const float ep_sigma = hycal.EnergyResolution(ep);
            const float ee_sigma = hycal.EnergyResolution(ee);
            ep_lower.SetPoint(i, theta, ep - 3.f * ep_sigma);
            ep_upper.SetPoint(i, theta, ep + 3.f * ep_sigma);
            ee_lower.SetPoint(i, theta, ee - 3.f * ee_sigma);
            ee_upper.SetPoint(i, theta, ee + 3.f * ee_sigma);
        }
        for (TGraph *line : {&ep_lower, &ep_upper}) {
            line->SetLineColor(kRed + 1);
            line->SetLineWidth(2);
        }
        for (TGraph *line : {&ee_lower, &ee_upper}) {
            line->SetLineColor(kBlack);
            line->SetLineWidth(2);
        }
        TCanvas canvas("energy_vs_theta_reference",
                       "Reconstructed energy with ep/ee reference bands", 1000, 750);
        merged->h2_Erecon_theta->Draw("COLZ");
        ep_lower.Draw("L SAME");
        ep_upper.Draw("L SAME");
        ee_lower.Draw("L SAME");
        ee_upper.Draw("L SAME");
        constexpr float label_theta = 4.45f;
        TLatex label;
        label.SetTextSize(0.035);
        label.SetTextAlign(12);
        label.SetTextColor(kRed + 1);
        label.DrawLatex(label_theta,
                        PhysicsTools::ExpectedEnergy(label_theta, gRunConfig.Ebeam, "ep"), "e-p");
        label.SetTextColor(kBlack);
        label.DrawLatex(label_theta,
                        PhysicsTools::ExpectedEnergy(label_theta, gRunConfig.Ebeam, "ee"), "e-e");
        canvas.Write();
    } else {
        std::cerr << "Invalid run-config Ebeam; energy reference bands were not written.\n";
    }
    merged->h2_hit_hycal->Write();
    merged->h2_hit_gem->Write();
    output_file.Close();
    return 0;
}

static std::unique_ptr<HistResult> makeHistResult(const std::string &suffix)
{
    auto result = std::make_unique<HistResult>();
    const std::string name_suffix = suffix.empty() ? "" : "_" + suffix;
    result->h2_Erecon_theta = Book<TH2F>(result->all,
        Form("h2_Erecon_theta%s", name_suffix.c_str()),
        "Reconstructed Energy vs Scattering Angle;#theta [deg];E_{recon} [MeV]",
        5*80, 0, 5, 5000*3, 0, 5000);
    result->h2_hit_hycal = Book<TH2F>(result->all,
        Form("h2_hit_hycal%s", name_suffix.c_str()),
        "HyCal Hit Distribution;X [mm];Y [mm]", 720, -360, 360, 720, -360, 360);
    result->h2_hit_gem = Book<TH2F>(result->all,
        Form("h2_hit_gem%s", name_suffix.c_str()),
        "GEM Hit Distribution;X [mm];Y [mm]", 720, -360, 360, 720, -360, 360);
    return result;
}

static bool processRootFile(const std::string &input_file, const RunConfig &run_config,
                            const std::string &db_dir, long long max_events, HistResult *result)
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
        for (int i = 0; i < event.matchNum; i++) {
            const int j = event.mHit_cl_index[i];
            if (event.cl_nblocks[j] < 3) continue;
            if (!hycal.module_by_id(event.cl_center[j])) continue;

            HCHit hc_hit;
            hc_hit.x = event.cl_x[j];
            hc_hit.y = event.cl_y[j];
            hc_hit.z = event.cl_z[j];
            hc_hit.energy = event.cl_energy[j];

            GEMHit gem_hit;
            gem_hit.x = event.mHit_gx[j][1]; // upstream GEM hit
            gem_hit.y = event.mHit_gy[j][1];
            gem_hit.z = event.mHit_gz[j][1];
            GetProjection(gem_hit, hc_hit.z);

            //transform HyCal hit to HyCal local coordinate
            HCHit local_hit = hc_hit;
            GetProjection(local_hit, local_hit.z
                + fdec::shower_depth(event.cl_center[j], event.cl_energy[j]));
            local_hit.x -= event.hycal_center_x;
            local_hit.y -= event.hycal_center_y;
            
            if (PhysicsTools::cut_dead_region(gem_hit.x, gem_hit.y, run_config, hycal))
                continue;
            if (!InHyCalRing(gem_hit.x, gem_hit.y, 2.5, 16.)) 
                continue;

            if (PhysicsTools::cut_dead_region(local_hit.x, local_hit.y, run_config, hycal))
                continue;
            if (!InHyCalRing(local_hit.x, local_hit.y, 2.5, 16.)) 
                continue;

            const float theta = std::atan2(std::hypot(gem_hit.x, gem_hit.y), gem_hit.z) * 180.f / M_PI;

            result->h2_Erecon_theta->Fill(theta, event.cl_energy[j]);
            result->h2_hit_hycal->Fill(hc_hit.x, hc_hit.y);
            result->h2_hit_gem->Fill(gem_hit.x, gem_hit.y);
        }
    }
    return true;
}
