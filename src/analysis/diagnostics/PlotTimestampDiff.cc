#include "../common/HistogramLegend.h"
#include "MatchedAnalysisOptions.h"
#include "OutputDirectory.h"
#include "TimestampCommandPaths.h"
#include "DetailedPlot.h"

#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>

namespace {
void drawPlots(const std::vector<TimestampMatch>& matches, Time origin,
               const MatchedAnalysisOptions& options, const std::string& title, const OutputDirectory& output)
{
    gROOT->SetBatch(true);
    std::vector<std::unique_ptr<TH1D>> histograms;
    std::vector<std::unique_ptr<TGraph>> graphs;
    std::vector<std::unique_ptr<TLine>> lines;
    std::vector<std::string> detailStems, detailLabels;
    std::vector<std::vector<std::string>> detailInfo;
    const int rows = options.timing.channel[lr].has_value() + options.timing.channel[hr].has_value();
    TCanvas canvas("timestamp_diff", "RAYRAW minus AMANEQ", 1600, 600 * rows);
    TLatex text;
    text.SetNDC();
    text.SetTextSize(rows == 1 ? 0.033 : 0.021);
    text.DrawLatex(0.04, 0.97, (title + ": RAYRAW minus AMANEQ").c_str())->SetName(artbl::plot::plotTitleName);
    const auto subtitle = "Nearest hit within +/-" + std::to_string(options.timing.windowNs) + " ns (hits may be reused)";
    text.DrawLatex(0.04, 0.93, subtitle.c_str());
    TPad panels("plots", "Plots", 0, 0, 1, 0.90);
    panels.Draw();
    panels.Divide(2, rows, 0.005, 0.01);
    int row = 0;
    for (const auto source : {lr, hr}) {
        if (!options.timing.channel[source]) continue;
        const std::string name = source == lr ? "LR" : "HR";
        const auto label = name + " ch " + std::to_string(options.timing.channel[source]->number);
        const auto axisLabel = "RAYRAW - " + label + " (ns)";
        const auto extent = std::max(0.5, static_cast<double>(options.timing.windowNs));
        auto histogram = std::make_unique<TH1D>((name + "_diff").c_str(), "", options.bins,
                                               options.xRange.minimum.value_or(-extent),
                                               options.xRange.maximum.value_or(std::nextafter(extent, INFINITY)));
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        const auto color = TColor::GetColor(source == lr ? "#2563a6" : "#b34d1c");
        histogram->SetFillColor(color);
        histogram->SetLineColor(color);
        auto graph = std::make_unique<TGraph>();
        graph->SetMarkerColor(color);
        graph->SetMarkerStyle(20);
        graph->SetMarkerSize(0.45);
        long double mean = 0, m2 = 0;
        std::size_t count = 0;
        for (const auto& match : matches) {
            const auto* hit = match.hits[source];
            if (!hit) continue;
            const auto difference = static_cast<double>(match.ray->time - hit->time) / ticksPerNs;
            histogram->Fill(difference);
            graph->SetPoint(static_cast<int>(count), static_cast<double>(match.ray->time - origin) / ticksPerNs / 1e9,
                            difference);
            ++count;
            const auto delta = difference - mean;
            mean += delta / count;
            m2 += delta * (difference - mean);
        }
        if (count > 50000) graph->SetMarkerStyle(1);
        const auto heading = label + ": " + std::to_string(count) + "/" + std::to_string(matches.size()) + " events matched";
        auto* pad = panels.cd(2 * row + 1);
        pad->SetMargin(0.13, 0.04, 0.15, 0.12);
        pad->SetGrid();
        histogram->SetTitle((heading + ";" + axisLabel + ";Matched events").c_str());
        histogramHeadroom(*histogram);
        histogram->Draw("HIST");
        text.SetTextSize(0.04);
        if (count) {
            std::ostringstream stats;
            stats << std::fixed << std::setprecision(3) << "Mean: " << mean << " ns";
            text.DrawLatex(0.15, 0.80, stats.str().c_str());
        } else {
            text.DrawLatex(0.28, 0.52, "No matching timestamps");
        }
        pad = panels.cd(2 * row + 2);
        pad->SetMargin(0.14, 0.04, 0.15, 0.12);
        pad->SetGrid();
        if (count) {
            graph->SetTitle(("Time dependence;RAYRAW time from common HBF origin (s);" + axisLabel).c_str());
            graphHeadroom(*graph, options.timeRange);
            graph->Draw("AP");
            options.timeRange.graph(*graph->GetXaxis());
            pad->Update();
            auto line = std::make_unique<TLine>(graph->GetXaxis()->GetXmin(), 0, graph->GetXaxis()->GetXmax(), 0);
            line->SetLineStyle(2);
            line->Draw();
            lines.push_back(std::move(line));
        } else {
            pad->DrawFrame(options.timeRange.minimum.value_or(0), -extent, options.timeRange.maximum.value_or(1), extent,
                           ("Time dependence;RAYRAW time from common HBF origin (s);" + axisLabel).c_str());
            text.DrawLatex(0.28, 0.52, "No matching timestamps");
        }
        histograms.push_back(std::move(histogram));
        graphs.push_back(std::move(graph));
        detailStems.push_back(std::string(source == lr ? "lr_ch" : "hr_ch")
                              + std::to_string(options.timing.channel[source]->number));
        detailLabels.push_back("RAYRAW - " + label);
        std::ostringstream stats;
        stats << std::fixed << std::setprecision(6) << "Mean=" << mean << " ns; standard deviation="
              << (count ? std::sqrt(std::max(0.0L, m2 / count)) : 0) << " ns";
        detailInfo.push_back({subtitle, "Matched events=" + std::to_string(count) + "/" + std::to_string(matches.size()),
                              count ? stats.str() : "No matching timestamps"});
        std::cout << name << " ch " << options.timing.channel[source]->number << ": " << count << '/' << matches.size()
                  << " events matched\n";
        ++row;
    }
    saveHistogramCanvas(canvas, output.file("timestamp_diff.pdf").c_str());
    saveHistogramCanvas(canvas, output.file("timestamp_diff.png").c_str());
    for (const auto* name : {"timestamp_diff.pdf", "timestamp_diff.png"}) {
        if (std::filesystem::file_size(output.file(name)) == 0) throw std::runtime_error("empty timestamp plot");
    }
    for (std::size_t index = 0; index < detailStems.size(); ++index) {
        detailedHistogram(*histograms[index], output, "timestamp_diff_" + detailStems[index] + "_detail",
                          title + ": " + detailLabels[index], detailLabels[index], detailInfo[index]);
        detailedGraph(*graphs[index], output, "timestamp_trend_" + detailStems[index] + "_detail",
                      title + ": " + detailLabels[index] + " vs time;RAYRAW time from common HBF origin (s);"
                      + detailLabels[index] + " (ns)", detailLabels[index], detailInfo[index], "AP", options.timeRange);
    }
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: plot_timestamp_diff RUN [--output-dir DIR] OPTIONS\n"
                     "   or: plot_timestamp_diff AMANEQ.root RAYRAW.root OUTPUT_DIR OPTIONS\n"
                     "OPTIONS:"
                     " [--lr CH] [--hr CH] [--window-ns 10000] [--bins 100] [--x-min NS --x-max NS]"
                     " [--time-min-s X --time-max-s Y]\n"
                     "Default FEM IDs: LR 0x0a0b, HR 0x0a0d. Existing output files are overwritten.\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, true);
        const auto options = parseMatchedAnalysisOptions(paths.arguments, false);
        auto series = readAmaneqTimes(paths.amaneq, options.timing);
        readRayrawTimes(paths.rayraw, series);
        const auto origin = *series.firstFrame;
        const auto matches = matchTimes(series, options.timing.windowNs * ticksPerNs);
        const auto destination = paths.destination(options.timing, "timestamp_diff");
        OutputDirectory output(destination, true);
        writeTimes(output.file("timestamps.tsv"), series, origin);
        writeMatches(output.file("matches.tsv"), series, origin, options.timing.windowNs * ticksPerNs);
        std::ofstream table(output.file("timestamp_diff.tsv"));
        table.exceptions(std::ios::failbit | std::ios::badbit);
        writeMatchHeader(table, true);
        for (const auto& match : matches) writeMatchRow(table, match, origin, true);
        table.close();
        drawPlots(matches, origin, options, paths.amaneq.stem().string(), output);
        output.publish();
        std::cout << "Output: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_timestamp_diff: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
