#include "PhysicsTools.h"

#include <TFile.h>
#include <TF1.h>
#include <TList.h>
#include <TNamed.h>
#include <TROOT.h>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <string>
#include <unistd.h>

namespace {
int failures = 0;
void check(bool condition, const char *message)
{
    if (!condition) { std::cerr << "FAIL: " << message << '\n'; ++failures; }
}

// Deterministic expected counts, independent of the fitting callback. A narrow
// 10 MeV binning reproduces the poorly constrained tail of the check spectra.
void fillPeak(TH1F &h, bool tail)
{
    double entries = 0.;
    for (int bin = 1; bin <= h.GetNbinsX(); ++bin) {
        const double t = (h.GetBinCenter(bin) - 727.) / 28.;
        double shape = std::exp(-0.5 * t * t);
        if (tail && t < -0.9) {
            const double n = 5., alpha = 0.9;
            shape = std::exp(-0.5 * alpha * alpha)
                * std::pow((n / alpha) / (n / alpha - alpha - t), n);
        }
        const double count = 50000. * shape;
        h.SetBinContent(bin, count);
        h.SetBinError(bin, std::sqrt(count));
        entries += count;
    }
    h.SetEntries(entries);
}
}

int main()
{
    gROOT->SetBatch(true);
    using analysis::PhysicsTools;
    check(PhysicsTools::fitCrystalBall(nullptr, 727.)[0] == 0., "null input fails");
    TH1F empty("empty", "", 500, 0., 5000.);
    check(PhysicsTools::fitCrystalBall(&empty, 727.)[0] == 0., "empty input fails");

    for (bool tail : {false, true}) {
        TH1F h(tail ? "tail" : "core", "", 500, 0., 5000.);
        h.SetDirectory(nullptr);
        fillPeak(h, tail);
        // The default fitPeak alpha starts on the allowed lower bound.
        const auto result = PhysicsTools::fitPeak(&h, 727.f, true, true);
        check(std::isfinite(result[0]) && std::abs(result[0] - 727.) < 0.5,
              "known peak recovered for a CB tail and its Gaussian limit");
        check(std::isfinite(result[1]) && std::abs(result[1] - 28.) < 0.5,
              "known core width recovered");
        check(result[3] > 0. && result[4] > 0., "finite core uncertainties reported");
        auto *fit = h.GetFunction("_fcb_");
        check(fit && fit->GetNDF() > 0, "chosen fit and NDF stored");
        if (!fit) continue;
        const int free = fit->GetNumberFreeParameters();
        check(free >= 3 && free <= 5, "model complexity is inspectable");
        if (free == 3)
            check(std::string(fit->GetTitle()).find("Gaussian limit") != std::string::npos,
                  "Gaussian-limit fallback explicitly labelled");
        if (free == 4)
            check(std::string(fit->GetTitle()).find("n fixed") != std::string::npos,
                  "fixed-n fallback explicitly labelled");

        const double saved_value = fit->Eval(727.);
        const auto path = std::filesystem::temp_directory_path()
            / ("prad_peak_fit_" + std::to_string(getpid()) + ".root");
        { TFile output(path.c_str(), "RECREATE"); h.Write(); }
        {
            TFile input(path.c_str(), "READ");
            auto *copy = input.Get<TH1F>(h.GetName());
            auto *stored = copy ? copy->GetFunction("_fcb_") : nullptr;
            check(stored && std::abs(stored->Eval(727.) / saved_value - 1.) < 1.e-3,
                  "callback fit can be evaluated after ROOT round trip");
            check(stored && stored->GetNumberFreeParameters() == free,
                  "fixed parameter state survives ROOT round trip");
        }
        std::filesystem::remove(path);

        h.GetListOfFunctions()->Add(new TNamed("annotation", "keep me"));
        const auto repeat = PhysicsTools::fitPeak(&h, 727.f, false, true);
        check(std::abs(repeat[0] - result[0]) < 1.e-5 && repeat[3] == 0. && repeat[4] == 0.,
              "repeat fit stable and withError=false respected");
        int functions = 0;
        for (auto *object : *h.GetListOfFunctions())
            if (object->InheritsFrom(TF1::Class())) ++functions;
        check(functions == 1, "trials do not accumulate stored fit functions");
        auto *annotation = h.GetListOfFunctions()->FindObject("annotation");
        check(annotation, "non-fit histogram annotations preserved");
        if (annotation) { h.GetListOfFunctions()->Remove(annotation); delete annotation; }

        check(PhysicsTools::fitCrystalBall(&h, 727.,
                  std::numeric_limits<float>::quiet_NaN())[0] == 0.,
              "invalid tail seed fails explicitly");
    }
    std::cout << failures << " peak-fit test failure(s)\n";
    return failures ? 1 : 0;
}
