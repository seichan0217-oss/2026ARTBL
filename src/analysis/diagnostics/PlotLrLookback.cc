#include "BoardChannelPlot.h"
#include "RayrawInputPaths.h"
#include "TdcBoard.h"
#include "TimestampCommandPaths.h"

#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>

namespace {
constexpr unsigned referenceChannel = 2;
constexpr double nsPerMicrosecond = 1000;

struct Options {
    Time windowNs = 10000;
    std::optional<Time> rayrawWindowNs;
    int bins = 100;
    std::vector<std::filesystem::path> rayrawRoots;
};

Options parseLookback(const std::vector<char*>& args)
{
    Options options;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view option = args[i];
        if (++i == args.size()) throw std::runtime_error("missing value for " + std::string(option));
        if (option == "--window-ns") {
            options.windowNs = parseUnsigned(args[i], std::numeric_limits<Time>::max() / ticksPerNs, "lookback in ns");
        } else if (option == "--rayraw-window-ns") {
            options.rayrawWindowNs = parseUnsigned(args[i], std::numeric_limits<Time>::max() / ticksPerNs, "RAYRAW lookback in ns");
        } else if (option == "--bins") {
            options.bins = parseUnsigned(args[i], std::numeric_limits<int>::max() - 2, "bins");
        } else if (option == "--rayraw-root") {
            options.rayrawRoots.emplace_back(args[i]);
        } else {
            throw std::runtime_error("unknown option " + std::string(option));
        }
    }
    if (options.bins == 0) throw std::runtime_error("--bins must be positive");
    return options;
}

void fillDelays(TH1D& histogram, const std::vector<Timestamp>& references, const std::vector<Timestamp>& hits,
                Time window)
{
    if (hits.empty()) return;
    // The right endpoint belongs in the last visible bin, including an exact window match.
    const auto lastVisible = std::nextafter(histogram.GetXaxis()->GetXmax(), 0.0);
    auto after = hits.begin();
    for (const auto& reference : references) {
        while (after != hits.end() && after->time <= reference.time) ++after;
        if (after == hits.begin()) continue;
        auto hit = std::prev(after);
        // When the target is LR ch2, look for another hit besides the reference itself.
        if (&*hit == &reference) {
            if (hit == hits.begin()) continue;
            --hit;
        }
        const auto delay = reference.time - hit->time;
        if (delay <= window) {
            histogram.Fill(std::min(static_cast<double>(delay) / (ticksPerNs * nsPerMicrosecond), lastVisible));
        }
    }
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: plot_lr_lookback RUN [--output-dir DIR] [OPTIONS]\n"
                     "   or: plot_lr_lookback AMANEQ.root OUTPUT_DIR [OPTIONS]\n"
                     "OPTIONS: [--window-ns 10000] [--rayraw-window-ns NS] [--bins 100] [--rayraw-root FILE]\n"
                     "Plots delays from the nearest leading hit or RAYRAW timestamp in [t - window, t] to LR ch2 at t.\n"
                     "RAYRAW uses --window-ns unless --rayraw-window-ns is specified.\n"
                     "Each channel or RAYRAW stream counts at most once per reference hit. LR ch2 requires a separate hit.\n"
                     "The standard RAYRAW tree beside AMANEQ is scanned when present. Repeat --rayraw-root to specify streams.\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, false);
        const auto options = parseLookback(paths.arguments);
        const auto rayrawInputs = resolveRayrawInputs(paths.amaneq, options.rayrawRoots);
        const std::array<TdcBoard, 2> boards{TdcBoard::parse("lr"), TdcBoard::parse("hr")};
        AmaneqChannelSelection selection;
        for (const auto source : {hr, lr}) {
            std::vector<unsigned> channels(boards[source].channels);
            std::iota(channels.begin(), channels.end(), 0);
            selection[source] = AmaneqBoardChannels{boards[source].fem, std::move(channels)};
        }
        const auto data = readAmaneqChannels(paths.amaneq, selection, true);
        const auto& references = data.samples[lr].at(referenceChannel);
        const auto destination = paths.destination("lr_ch2/lookback");
        OutputDirectory output(destination, true);
        gROOT->SetBatch(true);

        const auto describeWindow = [&](Time width) {
            return "LR ch2 leading  |  0 to " + std::to_string(width) + " ns earlier  |  "
                + std::to_string(references.size()) + " reference hits";
        };
        const auto rayrawWindowNs = options.rayrawWindowNs.value_or(options.windowNs);
        const auto reference = describeWindow(options.windowNs);
        const auto rayrawReference = describeWindow(rayrawWindowNs);
        const auto run = paths.amaneq.stem().string();
        std::ofstream table(output.file("lookback_matches.tsv"));
        table.exceptions(std::ios::failbit | std::ios::badbit);
        table << "board\tchannel\tmatched_events\treference_events\n";
        TH1D hrCounts("hr_matched_events", "HR;Physical channel;Matched events", boards[hr].channels,
                      -0.5, boards[hr].channels - 0.5);
        TH1D lrCounts("lr_matched_events", "LR;Physical channel;Matched events", boards[lr].channels,
                      -0.5, boards[lr].channels - 0.5);
        hrCounts.SetDirectory(nullptr);
        lrCounts.SetDirectory(nullptr);
        TFile root(output.file("lookback_matches.root").c_str(), "CREATE");
        if (root.IsZombie()) throw std::runtime_error("cannot create lookback ROOT file");
        const std::array<const char*, 3> lineColors{"#b34d1c", "#2563a6", "#6d28d9"};
        const std::array<const char*, 3> fillColors{"#fed7aa", "#bfdbfe", "#ddd6fe"};
        const auto plotDelays = [&](Source source, const std::string& stem, const std::string& label,
                                    const std::vector<Timestamp>& hits) {
            const auto width = source == rayraw ? rayrawWindowNs : options.windowNs;
            const auto delayMax = std::max<Time>(1, width) / nsPerMicrosecond;
            const auto bins = width == 0 ? 1 : options.bins;
            TH1D delays(stem.c_str(), (label + ";Lookback time [#mu s];Matched events / bin").c_str(), bins, 0, delayMax);
            delays.SetDirectory(nullptr);
            fillDelays(delays, references, hits, width * ticksPerNs);
            const auto count = static_cast<std::size_t>(delays.GetEntries());
            delays.SetStats(false);
            delays.SetLineColor(TColor::GetColor(lineColors[source]));
            delays.SetFillColor(TColor::GetColor(fillColors[source]));
            detailedHistogram(delays, output, stem, run + "  " + label,
                              source == rayraw ? "Nearest RAYRAW timestamp" : "Nearest leading hit", {
                source == rayraw ? rayrawReference : reference,
                count ? "Matched events " + std::to_string(count) : "No matched events"
            });
            root.cd();
            if (delays.Write() <= 0) throw std::runtime_error("cannot write " + stem);
            return count;
        };
        for (const auto source : {hr, lr}) {
            auto& counts = source == hr ? hrCounts : lrCounts;
            const auto& board = boards[source];
            for (const auto& [channel, hits] : data.samples[source]) {
                const auto stem = "lookback_" + board.name + "_ch" + std::to_string(channel);
                const auto label = "LR ch2 - " + board.label + " ch " + std::to_string(channel);
                const auto count = plotDelays(source, stem, label, hits);
                counts.SetBinContent(channel + 1, count);
                table << board.label << '\t' << channel << '\t' << count << '\t' << references.size() << '\n';
            }
        }
        for (const auto& [path, name] : rayrawInputs) {
            TimeSeries times;
            times.firstFrame = data.firstFrame;
            readRayrawTimes(path, times);
            const auto stem = "lookback_" + name;
            const auto count = plotDelays(rayraw, stem, "LR ch2 - " + name, times.samples[rayraw]);
            TNamed input((stem + "_input").c_str(), std::filesystem::absolute(path).c_str());
            if (input.Write() <= 0) throw std::runtime_error("cannot write RAYRAW input metadata");
            table << name << "\t-\t" << count << '\t' << references.size() << '\n';
            std::cout << name << ": " << count << " / " << references.size()
                      << " matched LR ch2 hits (0 to " << rayrawWindowNs << " ns earlier)\n";
        }
        table.close();

        const auto peak = std::max(hrCounts.GetMaximum(), lrCounts.GetMaximum());
        drawBoardChannels(hrCounts, lrCounts, peak > 0 ? peak * 1.2 : 1,
                          run + "  LR ch2 lookback matches", reference, output, "lookback_matches");

        root.cd();
        TParameter<Long64_t> nReference("reference_events", references.size());
        TParameter<Long64_t> lookback("window_ns", options.windowNs);
        if (hrCounts.Write() <= 0 || lrCounts.Write() <= 0 || nReference.Write() <= 0 || lookback.Write() <= 0) {
            throw std::runtime_error("cannot write lookback histograms");
        }
        if (!rayrawInputs.empty()) {
            TParameter<Long64_t> rayrawLookback("rayraw_window_ns", rayrawWindowNs);
            if (rayrawLookback.Write() <= 0) throw std::runtime_error("cannot write RAYRAW window metadata");
        }
        root.Close();
        if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("failed to close lookback ROOT file");
        output.publish();
        std::cout << reference << '\n' << "Output: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_lr_lookback: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
