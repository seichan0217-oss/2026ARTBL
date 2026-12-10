#include "../common/HistogramLegend.h"
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TString.h>

#include <iostream>
#include <stdexcept>
#include <vector>

void fit_pedestal_manual(const char* inputPath = "", const char* outputDirectory = "")
{
    // Edit these settings for each fit.
    const unsigned run = 1046;
    const unsigned ch = 6;
    const double fitMin = 500., fitMax = 508.;
    const double viewMin = 490., viewMax = 512.;
    const char* formula = "gaus";
    const std::vector<double> initial{1200., 504., 2.}; // Peak height, mean, sigma

    if (run > 999999 || ch > 31 || !(fitMin < fitMax) || !(viewMin < viewMax)) {
        throw std::runtime_error("Check the run, channel and ADC ranges.");
    }
    TString directory = *outputDirectory ? TString(outputDirectory) : TString::Format("output/%06u/diagnostics/rayraw0/pedestal_input/", run);
    if (!directory.EndsWith("/")) directory += "/";
    const auto key = TString::Format("pedestal_manual_ch%u", ch);
    TF1 fit(key, formula, fitMin, fitMax);
    if (!fit.IsValid() || fit.GetNpar() != static_cast<int>(initial.size())) {
        throw std::runtime_error("Enter one initial value for each parameter in the fit function.");
    }
    fit.SetParameters(initial.data());
    fit.SetParLimits(2, 0.1, 20.); // Sigma bounds for gaus. Edit when changing the function.

    const TString source = *inputPath ? TString(inputPath) : directory + "pulse_height_all.root";
    TFile input(source, "READ");
    if (input.IsZombie()) throw std::runtime_error("Cannot open pulse_height_all.root.");
    auto* histogram = input.Get<TH1D>(TString::Format("pulse_height_all_ch%u", ch));
    if (!histogram || histogram->GetEntries() == 0) throw std::runtime_error("No data in the selected channel.");

    histogram->GetXaxis()->SetRange(0, 0);
    // Use the selected range and initial parameters with Poisson likelihood.
    const auto result = histogram->Fit(&fit, "SLRBN");
    artbl::plot::markLikelihoodFit(fit);
    if (static_cast<int>(result) != 0 || !result->IsValid()) {
        throw std::runtime_error("Fit failed. Check the range and initial parameter values.");
    }

    const auto title = TString::Format("Pedestal run %06u ch%u", run, ch);
    TCanvas canvas("pedestal_manual", title, 1100, 750);
    canvas.SetGrid();
    histogram->SetTitle(title);
    histogram->SetStats(false);
    histogram->GetXaxis()->SetRangeUser(viewMin, viewMax);
    histogram->SetMarkerStyle(kFullCircle);
    histogram->SetMarkerSize(0.75);
    histogram->Draw("E");
    fit.SetLineColor(kRed + 1);
    fit.Draw("SAME");
    TLegend legend(0.58, 0.76, 0.88, 0.89);
    legend.SetBorderSize(0);
    legend.AddEntry(histogram, "Pedestal data", "pe");
    legend.AddEntry(&fit, TString::Format("Fit over %g to %g ADC", fitMin, fitMax), "l");
    legend.Draw();

    const auto outputPath = directory + "pedestal_manual.root";
    TFile output(outputPath, "UPDATE");
    if (output.IsZombie() || fit.Write(key, TObject::kOverwrite) <= 0) {
        throw std::runtime_error("Cannot save the fit to pedestal_manual.root.");
    }
    output.Close();
    if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("Cannot close pedestal_manual.root.");
    saveHistogramCanvas(canvas, (directory + key + ".png").Data());
    saveHistogramCanvas(canvas, (directory + key + ".pdf").Data());
    std::cout << "Saved " << key << " to " << outputPath << '\n';
}
