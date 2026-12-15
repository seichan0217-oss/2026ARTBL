#include "../common/HistogramLegend.h"
#include "../../io/OutputDirectory.h"
#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <array>
#include <fstream>
#include <memory>
#include <stdexcept>

// Display the nine unselected TOF/MCP QTC histograms already filled by plot_rate_qtc.
// No matching, event selection, refitting or gain scaling is performed here.
void PlotQtcPmts(const char* inputRoot, const char* outputDir,
                 double xMin = 0, double xMax = 800)
{
    if (!std::isfinite(xMin) || !std::isfinite(xMax) || xMax <= xMin)
        throw std::runtime_error("expected finite increasing QTC display limits");
    TFile input(inputRoot, "READ");
    if (input.IsZombie()) throw std::runtime_error("cannot open HR QTC ROOT");
    const std::array<unsigned, 9> channels{{9, 10, 11, 12, 13, 14, 16, 17, 18}};
    const std::array<const char*, 9> labels{{
        "TOF 1st 40 mm PMT1", "TOF 1st 40 mm PMT2",
        "TOF 1st 50 mm PMT1", "TOF 1st 50 mm PMT2",
        "TOF 2nd 50 mm PMT1", "TOF 2nd 50 mm PMT2",
        "TOF 1st 120 mm PMT1", "TOF 1st 120 mm PMT2", "MCP-PMT"
    }};
    OutputDirectory output(outputDir, true);
    TFile root(output.file("qtc_pmts.root").c_str(), "CREATE");
    if (root.IsZombie()) throw std::runtime_error("cannot create PMT QTC ROOT");
    TNamed("histogram_input", std::filesystem::absolute(inputRoot).c_str()).Write();
    TNamed("analysis_input_kind", "unselected_decoded_amaneq").Write();
    TNamed("selection_definition", "Copy all positive packed-TOT leading hits from each independent channel; no coincidence, MCP isolation, MIP cut, scaling or fit; display limits do not cut entries").Write();
    std::array<std::unique_ptr<TH1D>, 9> hist;
    std::ofstream table(output.file("summary.tsv"));
    table.exceptions(std::ios::failbit | std::ios::badbit);
    table << "hr_channel\tdetector\tpulses\tbin_width_ns\n";
    for (unsigned i = 0; i < channels.size(); ++i) {
        const auto name = "hr_qtc_ch" + std::to_string(channels[i]);
        auto* original = input.Get<TH1D>(name.c_str());
        if (!original) throw std::runtime_error("missing " + name);
        hist[i].reset(static_cast<TH1D*>(original->Clone()));
        auto& h = *hist[i];
        h.SetDirectory(nullptr);
        h.GetXaxis()->SetRange(0, 0);
        h.SetTitle((std::string(labels[i]) + " (HR ch" + std::to_string(channels[i]) + ");QTC [ns];Pulses / bin").c_str());
        root.cd();
        if (h.Write() <= 0) throw std::runtime_error("cannot write " + name);
        table << channels[i] << '\t' << labels[i] << '\t' << static_cast<Long64_t>(h.GetEntries()) << '\t' << h.GetBinWidth(1) << '\n';
        h.GetXaxis()->SetRangeUser(xMin, xMax);
    }
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    const auto draw = [&](TH1D& h, bool log) {
        gPad->SetMargin(.14, .04, .14, .09);
        gPad->SetLogy(log);
        double maximum = 0;
        for (int bin = h.GetXaxis()->GetFirst(); bin <= h.GetXaxis()->GetLast(); ++bin)
            maximum = std::max(maximum, h.GetBinContent(bin));
        h.SetMinimum(0);
        h.SetMaximum(std::max(1., maximum * 1.2));
        if (log) h.SetMinimum(.5);
        h.GetXaxis()->SetTitleSize(.045);
        h.GetYaxis()->SetTitleSize(.045);
        h.Draw("HIST");
    };
    for (bool log : {false, true}) {
        const std::string suffix = log ? "_log" : "";
        TCanvas canvas("qtc_pmts_all", "", 1800, 1500);
        canvas.Divide(3, 3);
        for (unsigned i = 0; i < channels.size(); ++i) { canvas.cd(i + 1); draw(*hist[i], log); }
        saveHistogramCanvas(canvas, output.file("qtc_pmts_all" + suffix + ".pdf"));
        saveHistogramCanvas(canvas, output.file("qtc_pmts_all" + suffix + ".png"));
        for (unsigned i = 0; i < channels.size(); ++i) {
            TCanvas detail("qtc_pmt_detail", "", 1200, 850);
            draw(*hist[i], log);
            const auto stem = "qtc_hr_ch" + std::to_string(channels[i]) + suffix;
            saveHistogramCanvas(detail, output.file(stem + ".pdf"));
            saveHistogramCanvas(detail, output.file(stem + ".png"));
        }
    }
    table.close();
    root.Close();
    if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("PMT ROOT write failed");
    output.publish();
}
