#include "../common/HistogramLegend.h"
#include "Arguments.h"
#include "OutputDirectory.h"
#include "RootInput.h"
#include "TimestampCommandPaths.h"
#include "TdcChannelSelection.h"
#include "DetailedPlot.h"

#include <TAxis.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TPad.h>
#include <TROOT.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <array>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>

namespace {
struct Sample {
    unsigned coarse;
    unsigned adc;
};
using Waveforms = std::array<std::vector<Sample>, 32>;

void writeSamples(const std::filesystem::path& path, const Waveforms& waveforms, Long64_t entry, unsigned event,
                  const TdcChannelSelection& selection)
{
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "entry\tevent_number\tchannel\tsample_index\tadc_coarse\tadc\n";
    for (const auto ch : selection.channels()) {
        for (std::size_t i = 0; i < waveforms[ch].size(); ++i) {
            const auto& sample = waveforms[ch][i];
            out << entry << '\t' << event << '\t' << ch << '\t' << i << '\t' << sample.coarse
                << '\t' << sample.adc << '\n';
        }
    }
    out.close();
}

void writePlot(const std::filesystem::path& path, const Waveforms& waveforms, Long64_t entry, unsigned event,
                  const TdcChannelSelection& selection, const OutputDirectory& output, const PlotRange& range)
{
    gROOT->SetBatch(true);
    std::array<TGraph, 32> graphs;
    const auto selected = selection.channels();
    for (const auto ch : selected) {
        auto& graph = graphs[ch];
        const auto& samples = waveforms[ch];
        for (std::size_t i = 0; i < samples.size(); ++i) graph.SetPoint(i, i, samples[i].adc);
        graph.SetLineColor(kBlue + 1);
        graph.SetMarkerColor(kBlue + 1);
        graph.SetMarkerStyle(20);
        graph.SetMarkerSize(0.38);
    }
    const auto title = "RAYRAW ADC waveforms - entry " + std::to_string(entry) + ", event " + std::to_string(event);
    if (!selection.detailsOnly()) {
        TCanvas canvas("waveforms", "RAYRAW waveforms", 1350, 1800);
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.018);
        text.DrawLatex(0.035, 0.977, title.c_str())->SetName(artbl::plot::plotTitleName);
        TPad panels("channels", "Channels", 0, 0, 1, 0.965);
        panels.Draw();
        panels.Divide(tdcPlotColumns(selected.size()), tdcPlotRows(selected.size()), 0.002, 0.003);
        unsigned panel = 0;
        for (const auto ch : selected) {
            auto* pad = panels.cd(++panel);
            pad->SetMargin(0.18, 0.05, 0.24, 0.17);
            pad->SetGrid();
            const auto label = "ch " + std::to_string(ch);
            const auto& samples = waveforms[ch];
            if (samples.empty()) {
                text.SetTextSize(0.075);
                text.DrawLatex(0.18, 0.54, (label + " (no samples)").c_str());
                continue;
            }
            auto& graph = graphs[ch];
            graph.SetTitle((label + ";Sample index;ADC count").c_str());
            graphHeadroom(graph, range);
            graph.Draw("ALP");
            range.graph(*graph.GetXaxis());
            for (auto* axis : {graph.GetXaxis(), graph.GetYaxis()}) {
                axis->SetLabelSize(0.062);
                axis->SetTitleSize(0.065);
                axis->SetNdivisions(505);
            }
        }
        canvas.cd();
        saveHistogramCanvas(canvas, path.c_str());
        if (std::filesystem::file_size(path) == 0) throw std::runtime_error("empty waveform PDF");
    }
    for (const auto ch : selected) {
        const auto label = "RAYRAW ADC ch " + std::to_string(ch);
        graphs[ch].SetLineColor(kBlue + 1);
        graphs[ch].SetLineWidth(2);
        detailedGraph(graphs[ch], output, "waveforms_ch" + std::to_string(ch) + "_detail",
                      title + ", ch " + std::to_string(ch) + ";Sample index;ADC count", label,
                      {"Samples=" + std::to_string(waveforms[ch].size()) + "; raw ADC values in channel sample order",
                       waveforms[ch].empty() ? "No samples" : ""}, "AL", range);
    }
}
}

int main(int argc, char** argv)
{
    if (argc < 3 || (argc == 2 && std::string_view(argv[1]) == "--help")) {
        std::cerr << "Usage: export_rayraw_waveforms RUN ENTRY [--output-dir DIR] [--ch CH[,CH...]] [--x-min X --x-max Y]\n"
                     "   or: export_rayraw_waveforms RAYRAW.root ENTRY OUTPUT_DIR OPTIONS\n"
                     "X range is in sample indices; ADC samples are not rebinned.\n"
                     "--ch updates only the selected ADC channel detail plots.\n"
                     "Default output: output/<6-digit-run>/rayraw_entry<ENTRY>/waveforms/\n";
        return argc == 2 && std::string_view(argv[1]) == "--help" ? 0 : 1;
    }
    try {
        const auto entry = static_cast<Long64_t>(parseUnsigned(argv[2], std::numeric_limits<Long64_t>::max(), "tree entry"));
        std::filesystem::path source, destination;
        TimestampCommandPaths paths;
        TdcChannelSelection selection;
        PlotRange range;
        std::vector<char*> options;
        const std::string_view first = argv[1];
        if (!first.empty() && first.find_first_not_of("0123456789") == std::string_view::npos) {
            // Reuse the same six-digit run paths and output override as the other commands.
            std::vector<char*> arguments{argv[0], argv[1]};
            for (int i = 3; i < argc; ++i) arguments.push_back(argv[i]);
            paths = parseTimestampCommandPaths(arguments.size(), arguments.data(), true);
            options = paths.arguments;
            source = paths.rayraw;
            destination = paths.destination("rayraw_entry" + std::to_string(entry) + "/waveforms");
        } else {
            if (argc < 4) throw std::runtime_error("specify RAYRAW.root ENTRY OUTPUT_DIR or RUN ENTRY");
            source = argv[1];
            destination = argv[3];
            for (int i = 4; i < argc; ++i) options.push_back(argv[i]);
        }
        for (std::size_t i = 0; i < options.size(); ++i) {
            const std::string_view name = options[i];
            if (++i == options.size()) throw std::runtime_error("missing value for waveform option");
            if (name == "--ch") selection.add(options[i]);
            else if (name == "--x-min") range.minimum = plotNumber(options[i], "x minimum");
            else if (name == "--x-max") range.maximum = plotNumber(options[i], "x maximum");
            else throw std::runtime_error("unexpected waveform option");
        }
        range.validate("x range");
        RootInput input(source, {"event_number", "adc_ch", "adc_coarse", "adc"});
        if (entry >= input.tree()->GetEntries()) input.fail("entry out of range");
        TTreeReader tree(input.tree());
        TTreeReaderValue<UInt_t> event(tree, "event_number");
        TTreeReaderArray<UInt_t> channel(tree, "adc_ch"), coarse(tree, "adc_coarse"), adc(tree, "adc");
        if (tree.SetEntry(entry) != TTreeReader::kEntryValid) input.fail("unable to read waveform entry");
        const auto count = channel.GetSize();
        if (coarse.GetSize() != count || adc.GetSize() != count) input.fail("inconsistent ADC sample vectors");
        Waveforms waveforms;
        std::size_t selectedSamples = 0;
        for (std::size_t i = 0; i < count; ++i) {
            if (channel[i] >= waveforms.size()) input.fail("invalid ADC channel");
            if (!selection.contains(channel[i])) continue;
            ++selectedSamples;
            waveforms[channel[i]].push_back({coarse[i], adc[i]});
        }
        OutputDirectory output(destination, true);
        if (!selection.detailsOnly()) writeSamples(output.file("waveforms.tsv"), waveforms, entry, *event, selection);
        writePlot(output.file("waveforms.pdf"), waveforms, entry, *event, selection, output, range);
        output.publish();
        std::cout << "Entry " << entry << ", event " << *event << ", " << selectedSamples << " ADC samples\nOutput: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "export_rayraw_waveforms: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
