#include "../common/HistogramLegend.h"
#include "MatchedAnalysisOptions.h"
#include "OutputDirectory.h"
#include "RootInput.h"
#include "TimestampCommandPaths.h"
#include "DetailedPlot.h"

#include <TAxis.h>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TPad.h>
#include <TROOT.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
struct Selection {
    std::vector<TimestampMatch> events;
    std::size_t matched = 0, eligible = 0;
};

Selection selectEvents(const std::vector<TimestampMatch>& matches, const MatchedAnalysisOptions& options,
                       const std::filesystem::path& path, Time origin)
{
    std::ofstream table;
    if (!options.waveformChannels.detailsOnly()) {
        table.exceptions(std::ios::failbit | std::ios::badbit);
        table.open(path);
        table << "extracted_entry\tmatched_sources\t";
        writeMatchHeader(table, true);
    }
    Selection selection;
    for (const auto& match : matches) {
        if (!match.hits[lr] && !match.hits[hr]) continue;
        ++selection.matched;
        if (!options.eventNumbers.empty() && !options.eventNumbers.count(match.ray->event)) continue;
        ++selection.eligible;
        if (options.maxEvents && selection.events.size() >= *options.maxEvents) continue;
        if (table.is_open()) {
            table << selection.events.size() << '\t';
            if (match.hits[lr]) table << "LR";
            if (match.hits[lr] && match.hits[hr]) table << ',';
            if (match.hits[hr]) table << "HR";
            table << '\t';
            writeMatchRow(table, match, origin, true);
        }
        selection.events.push_back(match);
    }
    if (table.is_open()) table.close();
    return selection;
}

struct ExtractedEvent {
    UInt_t event_number = 0, stamp = 0;
    Bool_t has_stamp = false;
    std::vector<UInt_t> adc_ch, adc_coarse, adc;
    Long64_t rayraw_entry = 0;
    std::array<Long64_t, 2> entry{}, hit{};
    Double_t rayraw_ns = 0;
    std::array<Double_t, 2> ns{}, difference{};

    void branches(TTree& tree)
    {
        tree.Branch("event_number", &event_number);
        tree.Branch("has_stamp", &has_stamp);
        tree.Branch("stamp", &stamp);
        tree.Branch("adc_ch", &adc_ch);
        tree.Branch("adc_coarse", &adc_coarse);
        tree.Branch("adc", &adc);
        tree.Branch("rayraw_entry", &rayraw_entry);
        tree.Branch("rayraw_ns", &rayraw_ns);
        for (const auto source : {lr, hr}) {
            const std::string name = source == lr ? "lr" : "hr";
            tree.Branch((name + "_entry").c_str(), &entry[source]);
            tree.Branch((name + "_hit_index").c_str(), &hit[source]);
            tree.Branch((name + "_ns").c_str(), &ns[source]);
            tree.Branch(("rayraw_minus_" + name + "_ns").c_str(), &difference[source]);
        }
    }

    void setTiming(const TimestampMatch& match, Time origin)
    {
        rayraw_entry = match.ray->entry;
        rayraw_ns = static_cast<double>(match.ray->time - origin) / ticksPerNs;
        for (const auto source : {lr, hr}) {
            const auto* candidate = match.hits[source];
            entry[source] = candidate ? candidate->entry : -1;
            hit[source] = candidate ? static_cast<Long64_t>(candidate->hit) : -1;
            ns[source] = candidate ? static_cast<double>(candidate->time - origin) / ticksPerNs
                                   : std::numeric_limits<double>::quiet_NaN();
            difference[source] = candidate ? static_cast<double>(match.ray->time - candidate->time) / ticksPerNs
                                           : std::numeric_limits<double>::quiet_NaN();
        }
    }
};

class PdfDocument {
public:
    PdfDocument(TCanvas& canvas, std::filesystem::path path) : canvas_(canvas), path_(std::move(path))
    {
        saveHistogramCanvas(canvas_, (path_.string() + "[").c_str());
    }
    ~PdfDocument() { saveHistogramCanvas(canvas_, (path_.string() + "]").c_str()); }
    void page() { saveHistogramCanvas(canvas_, path_.c_str()); }
private:
    TCanvas& canvas_;
    std::filesystem::path path_;
};

struct Sample { unsigned coarse, adc; };
using Waveforms = std::array<std::vector<Sample>, 32>;

void drawWaveforms(TCanvas* canvas, PdfDocument* pdf, const Waveforms& waveforms,
                   const TimestampMatch& match, const MatchedAnalysisOptions& options, const OutputDirectory& output)
{
    std::array<TGraph, 32> graphs;
    const auto selected = options.waveformChannels.channels();
    for (const auto ch : selected) {
        auto& graph = graphs[ch];
        const auto& samples = waveforms[ch];
        for (std::size_t i = 0; i < samples.size(); ++i) graph.SetPoint(static_cast<int>(i), i, samples[i].adc);
        graph.SetLineColor(kBlue + 1);
    }
    const auto title = "RAYRAW entry " + std::to_string(match.ray->entry) + ", event " + std::to_string(match.ray->event);
    std::ostringstream detail;
    detail << std::fixed << std::setprecision(3);
    for (const auto source : {lr, hr}) {
        if (!options.timing.channel[source]) continue;
        const auto name = source == lr ? "LR" : "HR";
        if (detail.tellp() > 0) detail << " | ";
        detail << name << " ch " << options.timing.channel[source]->number << ": ";
        if (match.hits[source]) {
            detail << "RAYRAW - " << name << " = "
                   << static_cast<double>(match.ray->time - match.hits[source]->time) / ticksPerNs << " ns";
        } else detail << "no match";
    }
    const auto window = "Nearest hit within +/-" + std::to_string(options.timing.windowNs) + " ns";
    if (pdf) {
        canvas->Clear();
        canvas->cd();
        TLatex text;
        text.SetNDC();
        text.SetTextSize(0.018);
        text.DrawLatex(0.035, 0.980, title.c_str())->SetName(artbl::plot::plotTitleName);
        text.DrawLatex(0.035, 0.958, detail.str().c_str());
        text.DrawLatex(0.035, 0.936, window.c_str());
        TPad panels("waveform_channels", "Channels", 0, 0, 1, 0.925);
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
            graphHeadroom(graph, options.xRange);
            graph.Draw("AL");
            options.xRange.graph(*graph.GetXaxis());
            for (auto* axis : {graph.GetXaxis(), graph.GetYaxis()}) {
                axis->SetLabelSize(0.062);
                axis->SetTitleSize(0.065);
                axis->SetNdivisions(505);
            }
        }
        pdf->page();
    }
    for (const auto ch : selected) {
        const auto label = "RAYRAW ADC ch " + std::to_string(ch);
        graphs[ch].SetLineColor(kBlue + 1);
        graphs[ch].SetLineWidth(2);
        const auto stem = "waveforms_entry" + std::to_string(match.ray->entry) + "_ch" + std::to_string(ch) + "_detail";
        detailedGraph(graphs[ch], output, stem, title + ", ch " + std::to_string(ch) + ";Sample index;ADC count", label,
                      {detail.str(), window, "Samples=" + std::to_string(waveforms[ch].size()) + "; raw ADC values"}, "AL", options.xRange);
    }
}

void extractWaveforms(const std::vector<TimestampMatch>& selected, const std::filesystem::path& inputPath,
                      const OutputDirectory& output, const MatchedAnalysisOptions& options, Time origin)
{
    gROOT->SetBatch(true);
    RootInput input(inputPath, {"event_number", "has_stamp", "stamp", "adc_ch", "adc_coarse", "adc"});
    TTreeReader reader(input.tree());
    TTreeReaderValue<UInt_t> event(reader, "event_number"), stamp(reader, "stamp");
    TTreeReaderValue<Bool_t> hasStamp(reader, "has_stamp");
    TTreeReaderArray<UInt_t> channel(reader, "adc_ch"), coarse(reader, "adc_coarse"), adc(reader, "adc");
    const bool full = !options.waveformChannels.detailsOnly();
    std::optional<TFile> file;
    ExtractedEvent values;
    std::optional<TTree> tree;
    std::ofstream samples;
    std::optional<TCanvas> canvas;
    std::optional<PdfDocument> pdf;
    if (full) {
        file.emplace(output.file("matched_events.root").c_str(), "CREATE");
        if (file->IsZombie()) throw std::runtime_error("cannot create matched_events.root");
        tree.emplace("tree", "RAYRAW ADC events matched to AMANEQ timestamps");
        values.branches(*tree);
        samples.exceptions(std::ios::failbit | std::ios::badbit);
        samples.open(output.file("adc_waveforms.tsv"));
        samples << "extracted_entry\trayraw_entry\tevent_number\tchannel\tsample_index\tadc_coarse\tadc\n";
        canvas.emplace("matched_waveforms", "Matched RAYRAW waveforms", 1350, 1800);
        pdf.emplace(*canvas, output.file("waveforms.pdf"));
        if (selected.empty()) {
            TLatex text;
            text.SetNDC();
            text.SetTextSize(0.025);
            text.DrawLatex(0.10, 0.53, "No events satisfy the timestamp match and event-number selection.");
            const auto message = "Nearest-hit window: +/-" + std::to_string(options.timing.windowNs) + " ns";
            text.DrawLatex(0.10, 0.48, message.c_str());
            pdf->page();
        }
    }
    for (std::size_t index = 0; index < selected.size(); ++index) {
        const auto& match = selected[index];
        const auto entry = match.ray->entry;
        if (reader.SetEntry(entry) != TTreeReader::kEntryValid) input.fail("cannot read RAYRAW entry " + std::to_string(entry));
        if (*event != match.ray->event || !*hasStamp || *stamp != match.ray->stamp) {
            input.fail("RAYRAW event metadata changed at entry " + std::to_string(entry));
        }
        const auto count = channel.GetSize();
        if (coarse.GetSize() != count || adc.GetSize() != count) {
            input.fail("inconsistent ADC vectors at RAYRAW entry " + std::to_string(entry));
        }
        if (full) {
            values.event_number = *event;
            values.has_stamp = *hasStamp;
            values.stamp = *stamp;
            values.setTiming(match, origin);
            values.adc_ch.clear();
            values.adc_coarse.clear();
            values.adc.clear();
        }
        Waveforms waveforms;
        for (std::size_t i = 0; i < count; ++i) {
            if (channel[i] >= waveforms.size()) input.fail("invalid ADC channel at RAYRAW entry " + std::to_string(entry));
            if (!options.waveformChannels.contains(channel[i])) continue;
            auto& waveform = waveforms[channel[i]];
            if (full) {
                values.adc_ch.push_back(channel[i]);
                values.adc_coarse.push_back(coarse[i]);
                values.adc.push_back(adc[i]);
                samples << index << '\t' << entry << '\t' << *event << '\t' << channel[i] << '\t'
                        << waveform.size() << '\t' << coarse[i] << '\t' << adc[i] << '\n';
            }
            waveform.push_back({coarse[i], adc[i]});
        }
        if (tree && tree->Fill() < 0) throw std::runtime_error("failed to write extracted ROOT entry");
        drawWaveforms(canvas ? &*canvas : nullptr, pdf ? &*pdf : nullptr, waveforms, match, options, output);
        if ((index + 1) % 10 == 0 || index + 1 == selected.size()) {
            std::cout << "Extracted " << index + 1 << '/' << selected.size() << " events\n";
        }
    }
    if (full) {
        pdf.reset();
        samples.close();
        file->cd();
        if (tree->Write() <= 0 || file->TestBit(TFile::kWriteError)) throw std::runtime_error("failed to write matched_events.root");
        if (std::filesystem::file_size(output.file("waveforms.pdf")) == 0) throw std::runtime_error("empty waveform PDF");
    }
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: extract_matched_waveforms RUN [--output-dir DIR] OPTIONS\n"
                     "   or: extract_matched_waveforms AMANEQ.root RAYRAW.root OUTPUT_DIR OPTIONS\n"
                     "OPTIONS:"
                     " [--lr CH] [--hr CH] [--window-ns 10000] [--max-events N] [--event-number N]... [--ch CH[,CH...]]"
                     " [--x-min SAMPLE --x-max SAMPLE]\n"
                     "--ch updates only the selected RAYRAW ADC channel detail plots (0-31, repeatable).\n"
                     "Default FEM IDs: LR 0x0a0b, HR 0x0a0d. Either match is sufficient.\n"
                     "All matched events are extracted unless --max-events is given. Existing output files are overwritten.\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, true);
        const auto options = parseMatchedAnalysisOptions(paths.arguments, true);
        auto series = readAmaneqTimes(paths.amaneq, options.timing);
        readRayrawTimes(paths.rayraw, series);
        const auto origin = *series.firstFrame;
        const auto matches = matchTimes(series, options.timing.windowNs * ticksPerNs);
        const auto destination = paths.destination(options.timing, "matched_waveforms");
        OutputDirectory output(destination, true);
        if (!options.waveformChannels.detailsOnly()) {
            writeTimes(output.file("timestamps.tsv"), series, origin);
            writeMatches(output.file("matches.tsv"), series, origin, options.timing.windowNs * ticksPerNs);
        }
        const auto selection = selectEvents(matches, options, output.file("selected_events.tsv"), origin);
        std::cout << "RAYRAW timestamps: " << matches.size() << "; matched: " << selection.matched
                  << "; after event-number filter: " << selection.eligible << "; extracting: " << selection.events.size() << '\n';
        extractWaveforms(selection.events, paths.rayraw, output, options, origin);
        output.publish();
        std::cout << "Output: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "extract_matched_waveforms: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
