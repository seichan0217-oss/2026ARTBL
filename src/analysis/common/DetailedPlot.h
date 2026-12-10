#pragma once
#include "HistogramLegend.h"

#include "OutputDirectory.h"
#include "PlotRange.h"

#include <TAxis.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLatex.h>
#include <TLegend.h>

#include <algorithm>
#include <sstream>
#include <limits>
#include <string>
#include <vector>

inline std::vector<std::string> detailLines(const std::vector<std::string>& notes)
{
    std::vector<std::string> lines;
    for (const auto& note : notes) {
        std::istringstream words(note);
        std::string word, line;
        while (words >> word) {
            if (!line.empty() && line.size() + word.size() + 1 > 92) {
                lines.push_back(line);
                line.clear();
            }
            if (!line.empty()) line += ' ';
            line += word;
        }
        if (!line.empty()) lines.push_back(line);
    }
    return lines;
}

inline void detailAxes(TAxis& x, TAxis& y)
{
    for (auto* axis : {&x, &y}) {
        axis->SetLabelSize(0.037);
        axis->SetTitleSize(0.043);
        axis->SetNdivisions(505);
    }
    x.SetTitleOffset(1.15);
    y.SetTitleOffset(1.35);
}

inline void histogramHeadroom(TH1& histogram)
{
    double maximum = 0;
    for (int bin = std::max(1, histogram.GetXaxis()->GetFirst());
         bin <= std::min(histogram.GetNbinsX(), histogram.GetXaxis()->GetLast()); ++bin) {
        maximum = std::max(maximum, histogram.GetBinContent(bin));
    }
    histogram.SetMinimum(0);
    histogram.SetMaximum(maximum > 0 ? maximum * 1.2 : 1);
}

inline void graphHeadroom(TGraph& graph, const PlotRange& range = {})
{
    double minimum = std::numeric_limits<double>::infinity();
    double maximum = -std::numeric_limits<double>::infinity();
    for (int i = 0; i < graph.GetN(); ++i) {
        const double x = graph.GetX()[i], y = graph.GetY()[i];
        if (range.minimum && (x < *range.minimum || x > *range.maximum)) continue;
        minimum = std::min(minimum, y);
        maximum = std::max(maximum, y);
    }
    if (!std::isfinite(maximum)) { graph.SetMinimum(0); graph.SetMaximum(1); return; }
    const double padding = std::max(1.0, maximum - minimum) * 0.2;
    graph.SetMinimum(minimum < 0 ? minimum - padding : 0);
    // A negative upper limit needs additive padding to avoid clipping the data.
    graph.SetMaximum(maximum > 0 ? maximum * 1.2 : maximum + padding);
}

inline void detailCanvas(TCanvas& canvas, std::size_t noteCount)
{
    canvas.SetMargin(0.13, 0.05, 0.14, std::min(0.48, 0.20 + 0.037 * noteCount));
    canvas.SetGrid();
}

inline void detailNotes(const std::vector<std::string>& lines)
{
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.026);
    double y = 0.805;
    for (const auto& line : lines) {
        text.DrawLatex(0.14, y, line.c_str());
        y -= 0.037;
    }
}

inline void saveDetail(TCanvas& canvas, const OutputDirectory& output, const std::string& stem)
{
    canvas.Modified();
    canvas.Update();
    for (const auto* extension : {".pdf", ".png"}) {
        const auto path = output.file(stem + extension);
        saveHistogramCanvas(canvas, path.c_str());
        if (std::filesystem::file_size(path) == 0) throw std::runtime_error("empty detailed plot: " + stem);
    }
}

inline void detailedHistogram(TH1& histogram, const OutputDirectory& output, const std::string& stem,
                              const std::string& title, const std::string& label,
                              const std::vector<std::string>& notes, const char* draw = "HIST",
                              bool saveLogY = false)
{
    const auto lines = detailLines(notes);
    TCanvas canvas((stem + "_canvas").c_str(), title.c_str(), 1200, 850);
    detailCanvas(canvas, lines.size());
    const std::string original = histogram.GetTitle();
    const auto fullTitle = title + ";" + histogram.GetXaxis()->GetTitle() + ";" + histogram.GetYaxis()->GetTitle();
    histogram.SetTitle(fullTitle.c_str());
    histogramHeadroom(histogram);
    detailAxes(*histogram.GetXaxis(), *histogram.GetYaxis());
    histogram.Draw(draw);
    TLegend legend(0.14, 0.85, 0.95, 0.92);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.028);
    legend.AddEntry(&histogram, label.c_str(), "lf");
    legend.Draw();
    detailNotes(lines);
    saveDetail(canvas, output, stem);
    if (saveLogY) {
        const std::string yTitle = histogram.GetYaxis()->GetTitle();
        histogram.GetYaxis()->SetTitle((yTitle + " (log scale)").c_str());
        histogram.SetMinimum(0.5);
        canvas.SetLogy();
        saveDetail(canvas, output, stem + "_log");
        histogram.SetMinimum(0);
        histogram.GetYaxis()->SetTitle(yTitle.c_str());
    }
    histogram.SetTitle(original.c_str());
}

inline void detailedGraph(TGraph& graph, const OutputDirectory& output, const std::string& stem,
                          const std::string& title, const std::string& label,
                          const std::vector<std::string>& notes, const char* draw = "AL", const PlotRange& range = {})
{
    const auto lines = detailLines(notes);
    TCanvas canvas((stem + "_canvas").c_str(), title.c_str(), 1200, 850);
    detailCanvas(canvas, lines.size());
    const std::string original = graph.GetTitle();
    graph.SetTitle(title.c_str());
    if (graph.GetN()) {
        graphHeadroom(graph, range);
        graph.Draw(draw);
        range.graph(*graph.GetXaxis());
        detailAxes(*graph.GetXaxis(), *graph.GetYaxis());
    } else {
        auto* frame = canvas.DrawFrame(range.minimum.value_or(0), 0, range.maximum.value_or(1), 1, title.c_str());
        detailAxes(*frame->GetXaxis(), *frame->GetYaxis());
    }
    TLegend legend(0.14, 0.85, 0.95, 0.92);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.SetTextSize(0.028);
    legend.AddEntry(&graph, label.c_str(), std::string(draw).find('P') != std::string::npos ? "p" : "l");
    legend.Draw();
    detailNotes(lines);
    saveDetail(canvas, output, stem);
    graph.SetTitle(original.c_str());
}
