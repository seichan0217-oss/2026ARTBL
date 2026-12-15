#pragma once
#include "HistogramLegend.h"
#include "../../io/OutputDirectory.h"
#include <TCanvas.h>
#include <TFile.h>
#include <TH2D.h>
#include <TStyle.h>
#include <string>

// Preserve existing unsuffixed logarithmic plots; add explicit _linear files.
inline void saveEventQtcCorrelationPlots(TH2D& histogram, const std::string& pair,
                                        const OutputDirectory& output, TFile* root = nullptr)
{
    gStyle->SetPalette(kBird);
    histogram.SetStats(false);
    histogram.SetTitle((pair + "   N=" + std::to_string(static_cast<Long64_t>(histogram.GetEntries()))).c_str());
    for (bool log : {false, true}) {
        const std::string suffix = log ? "" : "_linear";
        TCanvas canvas(("event_qtc_qtc" + suffix).c_str(), "Event QTC-QTC", 1000, 850);
        canvas.SetMargin(.14, .17, .13, .10);
        canvas.SetLogz(log);
        histogram.SetMinimum(log ? .5 : 0);
        histogram.Draw("COLZ");
        const auto stem = pair + "__qtc_qtc" + suffix;
        saveHistogramCanvas(canvas, output.file(stem + ".png"));
        saveHistogramCanvas(canvas, output.file(stem + ".pdf"));
        if (root) {
            root->cd();
            if (canvas.Write() <= 0) throw std::runtime_error("cannot write QTC-QTC canvas");
        }
    }
}
