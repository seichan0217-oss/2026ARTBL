#include "DetailedPlot.h"
#include "TdcBoard.h"
#include "TdcChannelSelection.h"
#include "TimestampCommandPaths.h"

#include <TColor.h>
#include <TFile.h>
#include <TH1D.h>
#include <TROOT.h>

#include <fstream>
#include <iomanip>
#include <iostream>

namespace {
double inNanoseconds(Time ticks)
{
    return static_cast<double>(ticks) / ticksPerNs;
}

struct Options {
    std::vector<Source> boards{hr, lr};
    TdcChannelSelection selection;
    unsigned edge = 0x0b;
    int bins = 200;
    PlotRange range;
};

Options parseOptions(const std::vector<char*>& args)
{
    Options options;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view name = args[i];
        if (++i == args.size()) throw std::runtime_error("missing value for " + std::string(name));
        const std::string_view value = args[i];
        if (name == "--tdc") {
            if (value == "hr") options.boards = {hr};
            else if (value == "lr") options.boards = {lr};
            else if (value == "both") options.boards = {hr, lr};
            else throw std::runtime_error("--tdc must be hr, lr, or both");
        } else if (name == "--ch") options.selection.add(value);
        else if (name == "--edge") {
            if (value == "leading") options.edge = 0x0b;
            else if (value == "trailing") options.edge = 0x0d;
            else throw std::runtime_error("--edge must be leading or trailing");
        } else if (name == "--bins") options.bins = parseUnsigned(value, 1000000, "bins");
        else if (name == "--x-min") options.range.minimum = plotNumber(args[i], "x minimum in nanoseconds");
        else if (name == "--x-max") options.range.maximum = plotNumber(args[i], "x maximum in nanoseconds");
        else throw std::runtime_error("unknown option " + std::string(name));
    }
    if (!options.bins) throw std::runtime_error("--bins must be positive");
    options.range.validate("timestamp interval range");
    return options;
}

std::vector<Time> consecutiveIntervals(const std::vector<Timestamp>& hits, unsigned edge)
{
    std::vector<Time> intervals;
    std::optional<Time> previous;
    for (const auto& hit : hits) {
        if (hit.wordType != edge) continue;
        if (previous) intervals.push_back(hit.time - *previous);
        previous = hit.time;
    }
    return intervals;
}

void plotChannel(const std::vector<Timestamp>& hits, const TdcBoard& board, unsigned channel, const Options& options,
                 const OutputDirectory& output, const std::string& run, TFile* root, std::ostream& summary)
{
    const auto intervals = consecutiveIntervals(hits, options.edge);
    const auto extremes = std::minmax_element(intervals.begin(), intervals.end());
    const auto maximum = intervals.empty() ? 1000.0 : std::max(1.0, inNanoseconds(*extremes.second) * 1.05);
    const auto stem = board.name + "_interhit_ch" + std::to_string(channel);
    const auto label = board.label + " ch " + std::to_string(channel);
    TH1D histogram(stem.c_str(), (label + ";Consecutive timestamp interval [ns];Intervals / bin").c_str(), options.bins,
                   options.range.minimum.value_or(0), options.range.maximum.value_or(maximum));
    histogram.SetDirectory(nullptr);
    histogram.SetStats(false);
    histogram.StatOverflows(true);
    histogram.SetLineColor(TColor::GetColor(board.name == "hr" ? "#2563a6" : "#b34d1c"));
    histogram.SetFillColor(TColor::GetColor(board.name == "hr" ? "#bfdbfe" : "#fed7aa"));
    for (const auto interval : intervals) histogram.Fill(inNanoseconds(interval));

    const auto edge = options.edge == 0x0b ? "leading" : "trailing";
    const auto hitCount = options.edge == 0x0b ? hits.size()
        : static_cast<std::size_t>(std::count_if(hits.begin(), hits.end(), [&](const auto& hit) { return hit.wordType == options.edge; }));
    detailedHistogram(histogram, output, stem, run + "  " + label, label + " " + edge,
                      {"Timestamp hits " + std::to_string(hitCount), "Consecutive intervals " + std::to_string(intervals.size())},
                      "HIST", true);
    if (root) {
        summary << board.label << '\t' << channel << '\t' << edge << '\t' << hitCount << '\t' << intervals.size() << '\t';
        if (intervals.empty()) summary << "\t\t\t";
        else summary << inNanoseconds(*extremes.first) << '\t' << inNanoseconds(*extremes.second) << '\t'
                     << histogram.GetMean() << '\t' << histogram.GetStdDev();
        summary << '\t' << histogram.GetBinContent(0) << '\t' << histogram.GetBinContent(histogram.GetNbinsX() + 1) << '\n';
        root->cd();
        if (histogram.Write() <= 0) throw std::runtime_error("cannot write " + stem);
    }
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: plot_interhit_time RUN [--output-dir DIR] [OPTIONS]\n"
                     "   or: plot_interhit_time AMANEQ.root OUTPUT_DIR [OPTIONS]\n"
                     "OPTIONS: [--tdc hr|lr|both] [--ch CH[,CH...]] [--edge leading|trailing] [--bins 200]\n"
                     "         [--x-min NS --x-max NS]\n"
                     "Plots successive timestamp intervals in nanoseconds for each selected HR/LR channel.\n"
                     "Default: both boards, all channels, leading hits. --ch updates only the selected detail plots.\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, false);
        const auto options = parseOptions(paths.arguments);
        const std::array<TdcBoard, 2> boards{TdcBoard::parse("lr"), TdcBoard::parse("hr")};
        AmaneqChannelSelection selection;
        std::string condition;
        for (const auto source : options.boards) {
            selection[source] = AmaneqBoardChannels{boards[source].fem, options.selection.channels()};
            if (!condition.empty()) condition += '_';
            condition += boards[source].name + "_all";
        }
        const auto data = readAmaneqChannels(paths.amaneq, selection, options.edge == 0x0b, HbfEpoch::unwrap);
        const auto destination = paths.destination(condition + "/interhit_time");
        OutputDirectory output(destination, true);
        gROOT->SetBatch(true);

        std::optional<TFile> root;
        std::ofstream summary;
        if (!options.selection.detailsOnly()) {
            root.emplace(output.file("interhit_time.root").c_str(), "CREATE");
            if (root->IsZombie()) throw std::runtime_error("cannot create interval ROOT file");
            summary.exceptions(std::ios::failbit | std::ios::badbit);
            summary.open(output.file("interhit_time.tsv"));
            summary << "board\tchannel\tedge\thits\tintervals\tmin_ns\tmax_ns\tmean_ns\tstd_dev_ns\tunderflow\toverflow\n"
                    << std::setprecision(17);
        }
        for (const auto source : options.boards) {
            for (const auto& [channel, hits] : data.samples[source]) {
                plotChannel(hits, boards[source], channel, options, output, paths.amaneq.stem().string(),
                            root ? &*root : nullptr, summary);
            }
        }
        if (root) {
            summary.close();
            root->Close();
            if (root->TestBit(TFile::kWriteError)) throw std::runtime_error("failed to close interval ROOT file");
        }
        output.publish();
        std::cout << "Output: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_interhit_time: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
