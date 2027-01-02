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
#include <TLegend.h>
#include <TLatex.h>
#include <TTree.h>
#include <TH1F.h>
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
    std::unique_ptr<TH2F> h2_moller_theta;
    std::unique_ptr<TH2F> h2_moller_energy;
    std::unique_ptr<TH2F> h2_Erecon_theta_moller;
    std::unique_ptr<TH2F> h2_hit_gem_moller;
    std::unique_ptr<TH1F> h1_yield_ep;
    std::unique_ptr<TH1F> h1_yield_ee;
    HistList all;
};

static std::unique_ptr<HistResult> makeHistResult(const std::string &suffix);
static bool processRootFile(const std::string &input_file, const RunConfig &run_config,
                            const std::string &db_dir, long long max_events, HistResult *result);

static void mergeHistResult(HistResult &destination, const HistResult &source)
{
    AddAll(destination.all, source.all);
}

// Born d(sigma)/d(Omega_lab), in MeV^-2 with the common alpha^2 omitted.
// Hydrogen target, unpolarized particles; no radiation or detector acceptance.
static double epBornCrossSection(double theta, double beam_energy)
{
    // Rosenbluth formula (neglecting the electron mass), dipole form factors.
    // https://doi.org/10.1103/PhysRev.79.615
    const double mass = PhysicsTools::kProtonMass;
    const double sin_half = std::sin(theta / 2.);
    const double cos_half = std::cos(theta / 2.);
    const double scattered_energy = beam_energy / (1. + 2. * beam_energy / mass * sin_half * sin_half);
    const double q2 = 4. * beam_energy * scattered_energy * sin_half * sin_half;
    const double tau = q2 / (4. * mass * mass);
    const double ge = 1. / std::pow(1. + q2 / 710000., 2); // dipole scale: 0.71 GeV^2
    const double gm = 2.79284734463 * ge;
    const double mott = cos_half * cos_half * scattered_energy / beam_energy
        / (4. * beam_energy * beam_energy * std::pow(sin_half, 4));
    return mott * ((ge * ge + tau * gm * gm) / (1. + tau)
                   + 2. * tau * gm * gm * std::pow(std::tan(theta / 2.), 2));
}

static double eeBornCrossSection(double theta, double beam_energy)
{
    // Exact electron-mass dependence, Eq. (3) of SLAC-PUB-10345:
    // https://www.slac.stanford.edu/pubs/slacpubs/10250/slac-pub-10345.pdf
    const double mass = PhysicsTools::kElectronMass;
    const double mass2 = mass * mass;
    const double s = 2. * mass * (beam_energy + mass);
    const double gamma_cm2 = (beam_energy + mass) / (2. * mass);
    const double q = gamma_cm2 * std::pow(std::tan(theta), 2);
    // tan(theta_lab) = tan(theta_cm / 2) / gamma_cm.
    const double t = -(s - 4. * mass2) * q / (1. + q);
    const double u = -(s - 4. * mass2) / (1. + q);
    const double t2 = t * t, u2 = u * u, tu = t * u;
    // Twice the paper's event cross section: h1_yield_ee counts BOTH electrons.
    const double cm = (std::pow(t2 + tu + u2, 2)
        + 4. * mass2 * (mass2 - t - u) * (t2 - tu + u2)) / (s * t2 * u2);
    const double jacobian = 4. * gamma_cm2
        / (std::pow(std::cos(theta), 3) * std::pow(1. + q, 2));
    return cm * jacobian;
}

static std::unique_ptr<TGraph> makeYieldRatioTheory(const TH1F &hist, double beam_energy)
{
    auto graph = std::make_unique<TGraph>();
    graph->SetName("g_yield_ratio_ep_ee_born");
    graph->SetTitle("Hydrogen Born ep/ee ratio (dipole, no acceptance);#theta [deg];#sigma_{ep}/#sigma_{ee}");
    graph->SetLineColor(kRed + 1);
    graph->SetLineWidth(2);
    graph->SetLineStyle(2);
    if (!std::isfinite(beam_energy) || beam_energy <= PhysicsTools::kElectronMass)
        return graph;

    // Ratio of bin-integrated cross sections, not the ratio at the bin centre.
    // Simpson integration includes sin(theta) from dOmega; common 2*pi cancels.
    constexpr int steps = 128;
    for (int bin = 1; bin <= hist.GetNbinsX(); ++bin) {
        const double lo = hist.GetXaxis()->GetBinLowEdge(bin) * M_PI / 180.;
        const double hi = hist.GetXaxis()->GetBinUpEdge(bin) * M_PI / 180.;
        if (lo <= 0. || hi >= M_PI / 2.) continue;
        double ep = 0., ee = 0.;
        for (int i = 0; i <= steps; ++i) {
            const double theta = lo + (hi - lo) * i / steps;
            const double weight = (i == 0 || i == steps) ? 1. : (i % 2 ? 4. : 2.);
            ep += weight * std::sin(theta) * epBornCrossSection(theta, beam_energy);
            ee += weight * std::sin(theta) * eeBornCrossSection(theta, beam_energy);
        }
        if (std::isfinite(ep) && std::isfinite(ee) && ee > 0.)
            graph->SetPoint(graph->GetN(), hist.GetXaxis()->GetBinCenter(bin), ep / ee);
    }
    return graph;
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

    auto h1_yield_ratio_ep_ee = std::make_unique<TH1F>(
        "h1_yield_ratio_ep_ee",
        "e-p/e-e Yield Ratio;#theta [deg];Yield_{e-p}/Yield_{e-e}",
        Nbins, binEdge);
    h1_yield_ratio_ep_ee->SetDirectory(nullptr);
    if (!h1_yield_ratio_ep_ee->Divide(
            merged->h1_yield_ep.get(), merged->h1_yield_ee.get())) {
        std::cerr << "Cannot calculate e-p/e-e yield ratio.\n";
        return 1;
    }

    const std::string output_file_name = output_name + ".root";
    TFile output_file(output_file_name.c_str(), "RECREATE");
    if (output_file.IsZombie()) {
        std::cerr << "Cannot create output file " << output_file_name << "\n";
        return 1;
    }
    merged->h2_Erecon_theta->Write();
    merged->h2_moller_theta->Write();
    merged->h2_moller_energy->Write();
    merged->h2_Erecon_theta_moller->Write();
    merged->h2_hit_gem_moller->Write();
    merged->h1_yield_ep->Write();
    merged->h1_yield_ee->Write();
    h1_yield_ratio_ep_ee->Write();
    auto yield_ratio_theory = makeYieldRatioTheory(*h1_yield_ratio_ep_ee, gRunConfig.Ebeam);
    if (yield_ratio_theory->GetN() > 0) {
        yield_ratio_theory->Write();
        TCanvas ratio_canvas("yield_ratio_ep_ee_reference",
                             "e-p/e-e yield ratio with Born reference", 1000, 750);
        auto *display = static_cast<TH1F *>(h1_yield_ratio_ep_ee->DrawCopy("E1"));
        display->SetStats(false);
        double maximum = 0.;
        for (int bin = 1; bin <= display->GetNbinsX(); ++bin)
            maximum = std::max(maximum, display->GetBinContent(bin) + display->GetBinError(bin));
        for (int i = 0; i < yield_ratio_theory->GetN(); ++i)
            maximum = std::max(maximum, yield_ratio_theory->GetY()[i]);
        display->SetMinimum(0.);
        display->SetMaximum(1.25 * maximum);
        yield_ratio_theory->Draw("L SAME");
        TLegend legend(0.39, 0.72, 0.89, 0.89);
        legend.SetBorderSize(0);
        legend.AddEntry(display, "Selected e-p/e-e yields", "lep");
        legend.AddEntry(yield_ratio_theory.get(), "H Born (dipole), no acceptance/RC", "l");
        legend.Draw();
        ratio_canvas.Write();
    } else {
        std::cerr << "Cannot calculate Born yield-ratio reference for Ebeam = "
                  << gRunConfig.Ebeam << " MeV.\n";
    }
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
    result->h2_moller_theta = Book<TH2F>(result->all,
        Form("h2_moller_theta%s", name_suffix.c_str()),
        "Moller Scattering Angles;#theta_{1} [deg];#theta_{2} [deg]",
        400, 0, 5, 400, 0, 5);
    result->h2_moller_energy = Book<TH2F>(result->all,
        Form("h2_moller_energy%s", name_suffix.c_str()),
        "Moller Cluster Energies;E_{1} [MeV];E_{2} [MeV]",
        500, 0, 5000, 500, 0, 5000);
    result->h2_Erecon_theta_moller = Book<TH2F>(result->all,
        Form("h2_Erecon_theta_moller%s", name_suffix.c_str()),
        "Moller Reconstructed Energy vs Scattering Angle;#theta [deg];E_{recon} [MeV]",
        400, 0, 5, 15000, 0, 5000);
    result->h2_hit_gem_moller = Book<TH2F>(result->all,
        Form("h2_hit_gem_moller%s", name_suffix.c_str()),
        "Moller GEM Hit Distribution;X [mm];Y [mm]",
        720, -360, 360, 720, -360, 360);
    result->h1_yield_ep = Book<TH1F>(result->all,
        Form("h1_yield_ep%s", name_suffix.c_str()),
        "e-p Yield vs Scattering Angle;#theta [deg];Counts", Nbins, binEdge);
    result->h1_yield_ee = Book<TH1F>(result->all,
        Form("h1_yield_ee%s", name_suffix.c_str()),
        "e-e Yield vs Scattering Angle;#theta [deg];Counts", Nbins, binEdge);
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

        std::vector<GEMHit> Moller_gem_hits; // for storing candidate GEM hits associated with Moller events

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
            gem_hit.x = event.mHit_gx[i][1]; // upstream GEM hit
            gem_hit.y = event.mHit_gy[i][1];
            gem_hit.z = event.mHit_gz[i][1];
            gem_hit.energy = event.cl_energy[j];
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

            const float E_ep = PhysicsTools::ExpectedEnergy(theta, run_config.Ebeam, "ep");
            const float E_ee = PhysicsTools::ExpectedEnergy(theta, run_config.Ebeam, "ee");
            const float ep_sigma = hycal.EnergyResolution(E_ep);
            const float ee_sigma = hycal.EnergyResolution(E_ee);

            if (std::abs(event.cl_energy[j] - E_ep) < 3.f * ep_sigma) {
                // e-p candidate events
                result->h1_yield_ep->Fill(theta);
            }
            if (std::abs(event.cl_energy[j] - E_ee) < 3.f * ee_sigma) {
                // e-e candidate events
                Moller_gem_hits.push_back(gem_hit);
            }
        }

        // Keep only the first pair passing the cuts, in candidate order.
        bool found_moller = false;
        for (std::size_t i = 0; i < Moller_gem_hits.size() && !found_moller; ++i) {
            for (std::size_t j = i + 1; j < Moller_gem_hits.size(); ++j) {
                const GEMHit &hit1 = Moller_gem_hits[i];
                const GEMHit &hit2 = Moller_gem_hits[j];
                const MollerEvent moller(
                    {hit1.x, hit1.y, hit1.z, hit1.energy},
                    {hit2.x, hit2.y, hit2.z, hit2.energy});
                const float theta1 = PhysicsTools::GetThetaAngle(
                    moller.first.x, moller.first.y, moller.first.z);
                const float theta2 = PhysicsTools::GetThetaAngle(
                    moller.second.x, moller.second.y, moller.second.z);

                const float expE1 = PhysicsTools::ExpectedEnergy(theta1, run_config.Ebeam, "ee");
                const float expE2 = PhysicsTools::ExpectedEnergy(theta2, run_config.Ebeam, "ee");
                const float ee_sigma1 = hycal.EnergyResolution(expE1);
                const float ee_sigma2 = hycal.EnergyResolution(expE2);
                const float exp_sumE = run_config.Ebeam -
                    PhysicsTools::EnergyLoss(theta1, expE1) - PhysicsTools::EnergyLoss(theta2, expE2);
                const float exp_sum_sigma = std::sqrt(ee_sigma1 * ee_sigma1 + ee_sigma2 * ee_sigma2);
                const float sumE = moller.first.E + moller.second.E;

                const bool is_moller =
                    std::isfinite(theta1) && std::isfinite(theta2)
                    && std::fabs(sumE - exp_sumE) < 3.f * exp_sum_sigma
                    && PhysicsTools::isBackToBack(moller, 8.f);
                if (!is_moller) continue;

                result->h2_moller_theta->Fill(theta1, theta2);
                result->h2_moller_energy->Fill(moller.first.E, moller.second.E);
                result->h2_Erecon_theta_moller->Fill(theta1, moller.first.E);
                result->h2_Erecon_theta_moller->Fill(theta2, moller.second.E);
                result->h2_hit_gem_moller->Fill(hit1.x, hit1.y);
                result->h2_hit_gem_moller->Fill(hit2.x, hit2.y);
                found_moller = true;

                result->h1_yield_ee->Fill(theta1);
                result->h1_yield_ee->Fill(theta2);

                break;
            }
        }
    }
    return true;
}
