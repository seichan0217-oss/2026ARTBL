#include "BoardChannelPlot.h"
#include "RayrawAdcExtrema.h"
#include "RayrawInputPaths.h"
#include "TdcBoard.h"
#include "TimestampCommandPaths.h"

#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TTreeReaderValue.h>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numeric>

namespace {
constexpr unsigned referenceHr = 8;
constexpr unsigned referenceLrFirst = 0;
constexpr unsigned referenceLrSecond = 1;
constexpr unsigned triggerLr = 2;
constexpr std::array<std::pair<unsigned, unsigned>, 4> adcPedestals{{{1, 500}, {2, 495}, {5, 500}, {6, 495}}};

using Boards = std::array<TdcBoard, 2>;

struct Options {
    Time window = 1000 * ticksPerNs;
    Time lookback = 1500 * ticksPerNs;
    std::optional<Time> rayrawWindow;
    std::vector<std::filesystem::path> rayrawRoots;
    bool rayrawAdc = false;

    Time rayrawWidth() const { return rayrawWindow.value_or(window); }
    std::string rayrawCoincidence() const
    {
        std::ostringstream text;
        text << "RAYRAW timestamp ";
        if (rayrawAdc) text << "0 to ";
        else text << "within +/-";
        writeNs(text, rayrawWidth());
        text << (rayrawAdc ? " ns before" : " ns of") << " the selected HR ch8 hit";
        return text.str();
    }
};

Time parseWidth(const char* value)
{
    const auto ns = plotNumber(value, "window in ns");
    const long double ticks = static_cast<long double>(ns) * ticksPerNs;
    if (ticks < 0 || ticks >= static_cast<long double>(std::numeric_limits<Time>::max())) {
        throw std::runtime_error("window must be nonnegative and within the supported time range");
    }
    return static_cast<Time>(ticks);
}

Options parseOptions(const std::vector<char*>& args)
{
    Options options;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view name = args[i];
        if (name == "--rayraw-adc") {
            options.rayrawAdc = true;
            continue;
        }
        if (++i == args.size()) throw std::runtime_error("missing value for " + std::string(name));
        if (name == "--window-ns") options.window = parseWidth(args[i]);
        else if (name == "--lookback-ns") options.lookback = parseWidth(args[i]);
        else if (name == "--rayraw-window-ns") options.rayrawWindow = parseWidth(args[i]);
        else if (name == "--rayraw-root") options.rayrawRoots.emplace_back(args[i]);
        else throw std::runtime_error("unknown option " + std::string(name));
    }
    return options;
}

struct RayrawAdcCount {
    unsigned channel, pedestal;
    std::unique_ptr<TH1D> amplitude;
    std::size_t belowPedestal = 0, matched = 0;
};

struct RayrawCount {
    NamedRayrawInput input;
    std::size_t matched = 0;
    std::vector<RayrawAdcCount> adc;
};

struct Counts {
    std::size_t referenceEvents = 0;
    std::size_t triggerHits = 0;
    std::array<std::vector<std::size_t>, 2> matched;
    std::vector<RayrawCount> rayraw;
};

std::vector<bool> selectReferences(const AmaneqChannelTimes& times, const Options& options)
{
    const auto& references = times.samples[hr].at(referenceHr);
    const auto& first = times.samples[lr].at(referenceLrFirst);
    const auto& second = times.samples[lr].at(referenceLrSecond);
    std::vector<bool> selected(references.size());
    auto end = references.begin();
    for (const auto& trigger : times.samples[lr].at(triggerLr)) {
        while (end != references.end() && end->time <= trigger.time) ++end;
        const auto gateStart = trigger.time - options.lookback;
        for (auto candidate = end; candidate != references.begin();) {
            --candidate;
            if (candidate->time < gateStart) break;
            const auto earliest = std::max(gateStart, candidate->time - options.window);
            const auto inCoincidence = [&](const std::vector<Timestamp>& hits) {
                const auto hit = std::lower_bound(hits.begin(), hits.end(), earliest, [](const auto& entry, Time time) {
                    return entry.time < time;
                });
                return hit != hits.end() && hit->time <= trigger.time && hit->time - candidate->time <= options.window;
            };
            if (inCoincidence(first) && inCoincidence(second)) {
                // Overlapping LR ch2 windows can point to the same HR ch8 event.
                selected[candidate - references.begin()] = true;
                break;
            }
        }
    }
    return selected;
}

std::size_t countRayrawLookback(const std::vector<Timestamp>& hits, const std::vector<Time>& references, Time window)
{
    std::size_t matched = 0;
    auto after = hits.begin();
    for (const auto time : references) {
        while (after != hits.end() && after->time <= time) ++after;
        if (after != hits.begin() && time - std::prev(after)->time <= window) ++matched;
    }
    return matched;
}

void countRayrawAdc(RayrawCount& result, const std::vector<Timestamp>& hits,
                   const std::vector<Time>& references, Time window)
{
    RootInput input(result.input.path, {"adc_ch", "adc"});
    for (const auto& [ch, pedestal] : adcPedestals) {
        const auto name = result.input.name + "_adc_abs_ch" + std::to_string(ch);
        auto histogram = std::make_unique<TH1D>(name.c_str(), "RAYRAW;|Minimum ADC - pedestal| (counts);Events",
                                                1024, -0.5, 1023.5);
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        histogram->SetLineColor(kBlue + 1);
        histogram->SetFillColor(kAzure - 9);
        result.adc.push_back({ch, pedestal, std::move(histogram)});
    }
    std::vector<unsigned char> below(static_cast<std::size_t>(input.tree()->GetEntries()));
    TTreeReader reader(input.tree());
    TTreeReaderValue<std::vector<UInt_t>> channels(reader, "adc_ch"), adc(reader, "adc");
    while (reader.Next()) {
        const RayrawAdcExtrema extrema(input, *channels, *adc);
        auto& mask = below[reader.GetCurrentEntry()];
        for (std::size_t i = 0; i < result.adc.size(); ++i) {
            auto& channel = result.adc[i];
            const auto minimum = extrema.minima[channel.channel];
            if (minimum == RayrawAdcExtrema::missing) continue;
            channel.amplitude->Fill(std::abs(static_cast<double>(minimum) - channel.pedestal));
            if (minimum < channel.pedestal) {
                mask |= 1u << i;
                ++channel.belowPedestal;
            }
        }
    }
    input.checkEnd(reader);
    for (std::size_t i = 0; i < result.adc.size(); ++i) {
        std::vector<Timestamp> eligible;
        for (const auto& hit : hits) {
            if (below.at(hit.entry) & (1u << i)) eligible.push_back(hit);
        }
        result.adc[i].matched = countRayrawLookback(eligible, references, window);
    }
}

Counts countEvents(const AmaneqChannelTimes& times, const Boards& boards, const Options& options,
                   const std::vector<NamedRayrawInput>& rayrawInputs)
{
    Counts counts;
    counts.triggerHits = times.samples[lr].at(triggerLr).size();
    for (const auto source : {hr, lr}) counts.matched[source].resize(boards[source].channels);
    const auto selected = selectReferences(times, options);
    const auto& references = times.samples[hr].at(referenceHr);
    std::vector<Time> referenceTimes;
    for (std::size_t i = 0; i < references.size(); ++i) {
        if (!selected[i]) continue;
        const auto time = references[i].time;
        referenceTimes.push_back(time);
        for (const auto source : {hr, lr}) {
            for (const auto& [channel, hits] : times.samples[source]) {
                if (closestTimestamp(hits, time, options.window)) ++counts.matched[source][channel];
            }
        }
    }
    counts.referenceEvents = referenceTimes.size();
    for (const auto& input : rayrawInputs) {
        TimeSeries rayrawTimes;
        rayrawTimes.firstFrame = times.firstFrame;
        readRayrawTimes(input.path, rayrawTimes);
        const auto& hits = rayrawTimes.samples[rayraw];
        RayrawCount result{input, 0, {}};
        if (options.rayrawAdc) {
            result.matched = countRayrawLookback(hits, referenceTimes, options.rayrawWidth());
            countRayrawAdc(result, hits, referenceTimes, options.rayrawWidth());
        } else {
            for (const auto time : referenceTimes) {
                if (closestTimestamp(hits, time, options.rayrawWidth())) ++result.matched;
            }
        }
        counts.rayraw.push_back(std::move(result));
    }
    return counts;
}

using Histograms = std::array<std::unique_ptr<TH1D>, 3>;

Histograms writeResults(const Counts& counts, const Boards& boards, const Options& options, const OutputDirectory& output)
{
    std::ofstream table(output.file("efficiency.tsv"));
    table.exceptions(std::ios::failbit | std::ios::badbit);
    table << "board\tchannel\tmatched_events\treference_events\tefficiency_percent\n" << std::setprecision(10);
    const auto writeRow = [&](const std::string& name, const auto& channel, std::size_t matched) {
        table << name << '\t' << channel << '\t' << matched << '\t' << counts.referenceEvents << '\t';
        if (!counts.referenceEvents) {
            table << "NA\n";
            return 0.0;
        }
        const auto percent = 100.0 * matched / counts.referenceEvents;
        table << percent << '\n';
        return percent;
    };

    TFile root(output.file("efficiency.root").c_str(), "CREATE");
    if (root.IsZombie()) throw std::runtime_error("cannot create efficiency ROOT file");
    TParameter<Long64_t> nReference("reference_events", counts.referenceEvents);
    TParameter<Long64_t> nTrigger("lr_ch2_hits", counts.triggerHits);
    TParameter<double> windowNs("window_ns", static_cast<double>(options.window) / ticksPerNs);
    TParameter<double> lookbackNs("lookback_ns", static_cast<double>(options.lookback) / ticksPerNs);
    if (nReference.Write() <= 0 || nTrigger.Write() <= 0 || windowNs.Write() <= 0 || lookbackNs.Write() <= 0) {
        throw std::runtime_error("cannot write efficiency metadata");
    }

    Histograms efficiencies;
    for (const auto source : {hr, lr}) {
        const auto& board = boards[source];
        efficiencies[source] = std::make_unique<TH1D>((board.name + "_efficiency").c_str(),
            (board.label + ";Physical channel;Efficiency [%]").c_str(), board.channels, -0.5, board.channels - 0.5);
        auto& efficiency = *efficiencies[source];
        efficiency.SetDirectory(nullptr);
        TH1D matched((board.name + "_matched_events").c_str(),
            (board.label + ";Physical channel;Matched events").c_str(), board.channels, -0.5, board.channels - 0.5);
        matched.SetDirectory(nullptr);
        for (unsigned ch = 0; ch < board.channels; ++ch) {
            const auto count = counts.matched[source][ch];
            matched.SetBinContent(ch + 1, count);
            const auto percent = writeRow(board.label, ch, count);
            if (counts.referenceEvents) efficiency.SetBinContent(ch + 1, percent);
        }
        if (efficiency.Write() <= 0 || matched.Write() <= 0) throw std::runtime_error("cannot write channel efficiency");
    }
    if (!counts.rayraw.empty()) {
        const auto streams = static_cast<int>(counts.rayraw.size());
        efficiencies[rayraw] = std::make_unique<TH1D>("rayraw_efficiency", "RAYRAW;Input;Efficiency [%]", streams, 0, streams);
        auto& efficiency = *efficiencies[rayraw];
        efficiency.SetDirectory(nullptr);
        TH1D matched("rayraw_matched_events", "RAYRAW;Input;Matched events", streams, 0, streams);
        matched.SetDirectory(nullptr);
        for (int i = 0; i < streams; ++i) {
            const auto& result = counts.rayraw[i];
            const auto& name = result.input.name;
            efficiency.GetXaxis()->SetBinLabel(i + 1, name.c_str());
            matched.GetXaxis()->SetBinLabel(i + 1, name.c_str());
            matched.SetBinContent(i + 1, result.matched);
            const auto percent = writeRow(name, '-', result.matched);
            if (counts.referenceEvents) efficiency.SetBinContent(i + 1, percent);
            TNamed input((name + "_input").c_str(), std::filesystem::absolute(result.input.path).c_str());
            if (input.Write() <= 0) throw std::runtime_error("cannot write RAYRAW input metadata");
            for (const auto& adc : result.adc) {
                writeRow(name, adc.channel, adc.matched);
                const std::string stem = adc.amplitude->GetName();
                TParameter<int> pedestal((stem + "_pedestal").c_str(), adc.pedestal);
                TParameter<Long64_t> below((stem + "_below_pedestal").c_str(), adc.belowPedestal);
                TParameter<Long64_t> matchedAdc((stem + "_matched_events").c_str(), adc.matched);
                if (adc.amplitude->Write() <= 0 || pedestal.Write() <= 0 || below.Write() <= 0 || matchedAdc.Write() <= 0) {
                    throw std::runtime_error("cannot write RAYRAW ADC results");
                }
            }
        }
        TParameter<double> rayrawWindowNs("rayraw_window_ns", static_cast<double>(options.rayrawWidth()) / ticksPerNs);
        TParameter<int> rayrawPastOnly("rayraw_past_only", options.rayrawAdc);
        if (efficiency.Write() <= 0 || matched.Write() <= 0 || rayrawWindowNs.Write() <= 0 || rayrawPastOnly.Write() <= 0) {
            throw std::runtime_error("cannot write RAYRAW efficiency");
        }
    }
    table.close();
    root.Close();
    if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("failed to close efficiency ROOT file");
    return efficiencies;
}

} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: plot_channel_efficiency RUN [--output-dir DIR] [OPTIONS]\n"
                     "   or: plot_channel_efficiency AMANEQ.root OUTPUT_DIR [OPTIONS]\n"
                     "OPTIONS: [--lookback-ns 1500] [--window-ns 1000] [--rayraw-window-ns NS] [--rayraw-root FILE] [--rayraw-adc]\n"
                     "For each LR ch2 hit, select the nearest HR ch8 coincidence with LR ch0 and ch1 in its lookback window.\n"
                     "Count each selected HR ch8 hit once. Use +/- --window-ns around HR ch8 for channel matches.\n"
                     "RAYRAW matches use +/- --rayraw-window-ns around HR ch8, or a past-only window with --rayraw-adc.\n"
                     "The window width defaults to --window-ns.\n"
                     "The standard RAYRAW tree is used when present. Repeat --rayraw-root to specify streams.\n"
                     "--rayraw-adc adds ch1,2,5,6 spectra and coincidences after requiring min ADC below the pedestal.\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, false);
        const auto options = parseOptions(paths.arguments);
        const auto rayrawInputs = resolveRayrawInputs(paths.amaneq, options.rayrawRoots);
        if (options.rayrawAdc && rayrawInputs.empty()) throw std::runtime_error("--rayraw-adc requires a RAYRAW tree");
        const Boards boards{TdcBoard::parse("lr"), TdcBoard::parse("hr")};
        AmaneqChannelSelection selection;
        for (const auto source : {hr, lr}) {
            std::vector<unsigned> channels(boards[source].channels);
            std::iota(channels.begin(), channels.end(), 0);
            selection[source] = AmaneqBoardChannels{boards[source].fem, std::move(channels)};
        }
        const auto times = readAmaneqChannels(paths.amaneq, selection, true);
        const auto counts = countEvents(times, boards, options, rayrawInputs);
        const auto destination = paths.destination(options.rayrawAdc
            ? "hr_ch8_lr_ch0_ch1_ch2/channel_efficiency_rayraw_adc" : "hr_ch8_lr_ch0_ch1_ch2/channel_efficiency");
        OutputDirectory output(destination, true);
        std::ostringstream reference;
        reference << "LR ch2 lookback 0-";
        writeNs(reference, options.lookback);
        reference << " ns  |  HR ch8 + LR ch0 + ch1 +/-";
        writeNs(reference, options.window);
        reference << " ns  |  " << counts.referenceEvents << " reference events";
        if (!counts.referenceEvents) reference << "  |  Efficiency undefined";
        gROOT->SetBatch(true);
        auto efficiencies = writeResults(counts, boards, options, output);
        const auto run = paths.amaneq.stem().string();
        drawBoardChannels(*efficiencies[hr], *efficiencies[lr], 105, run + "  Channel efficiency",
                          reference.str(), output, "efficiency");
        const auto rayrawReference = options.rayrawCoincidence();
        if (efficiencies[rayraw]) {
            auto& efficiency = *efficiencies[rayraw];
            efficiency.SetStats(false);
            efficiency.SetLineColor(TColor::GetColor("#6d28d9"));
            efficiency.SetFillColor(TColor::GetColor("#ddd6fe"));
            detailedHistogram(efficiency, output, "efficiency_rayraw", run + "  RAYRAW efficiency", "RAYRAW", {
                reference.str(), rayrawReference
            });
        }
        for (const auto& result : counts.rayraw) {
            for (const auto& adc : result.adc) {
                auto& histogram = *adc.amplitude;
                const int last = histogram.FindLastBinAbove();
                if (last > 0) histogram.GetXaxis()->SetRange(1, std::min(histogram.GetNbinsX(), last + 3));
                const auto label = result.input.name + " ch" + std::to_string(adc.channel);
                const auto cut = "Minimum ADC < " + std::to_string(adc.pedestal);
                const auto selected = std::to_string(adc.belowPedestal) + " / "
                    + std::to_string(static_cast<std::size_t>(histogram.GetEntries())) + " ADC events below pedestal";
                const auto matches = std::to_string(adc.matched) + " / "
                    + std::to_string(counts.referenceEvents) + " reference events matched";
                detailedHistogram(histogram, output, histogram.GetName(), run + "  " + label, label,
                                  {cut + " ADC", selected, matches, rayrawReference}, "HIST", true);
            }
        }
        output.publish();
        std::cout << reference.str() << " from " << counts.triggerHits << " LR ch2 hits\n";
        for (const auto& result : counts.rayraw) {
            std::cout << result.input.name << ": " << result.matched << " / " << counts.referenceEvents
                      << " reference events matched  |  " << rayrawReference << '\n';
        }
        std::cout << "Output: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_channel_efficiency: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
