#pragma once

#include "DetailedPlot.h"

#include <TColor.h>
#include <TPad.h>

inline void drawBoardChannels(TH1& hr, TH1& lr, double maximum, const std::string& heading,
                              const std::string& reference, const OutputDirectory& output, const std::string& stem)
{
    TCanvas canvas((stem + "_canvas").c_str(), heading.c_str(), 1350, 950);
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.035);
    text.DrawLatex(0.09, 0.964, heading.c_str())->SetName(artbl::plot::plotTitleName);
    text.SetTextSize(0.025);
    text.DrawLatex(0.09, 0.918, reference.c_str());
    TPad panels("board_channel_panels", "Channel plots", 0, 0, 1, 0.87);
    panels.Draw();
    panels.Divide(1, 2, 0, 0.01);
    for (auto* plot : {&hr, &lr}) {
        const bool isHr = plot == &hr;
        auto* pad = panels.cd(isHr ? 1 : 2);
        pad->SetMargin(0.14, 0.04, 0.16, 0.09);
        pad->SetGridy();
        plot->SetStats(false);
        plot->SetMinimum(0);
        plot->SetMaximum(maximum);
        const auto color = TColor::GetColor(isHr ? "#2563a6" : "#b34d1c");
        plot->SetFillColor(color);
        plot->SetLineColor(color);
        plot->SetBarWidth(0.8);
        plot->SetBarOffset(0.1);
        detailAxes(*plot->GetXaxis(), *plot->GetYaxis());
        plot->GetXaxis()->SetNdivisions(508);
        plot->GetYaxis()->SetTitleOffset(1.1);
        plot->Draw("BAR");
    }
    saveDetail(canvas, output, stem);
}
