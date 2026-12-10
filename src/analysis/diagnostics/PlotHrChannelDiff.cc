#include "../common/HistogramLegend.h"
#include "Arguments.h"
#include "OutputDirectory.h"
#include "RootInput.h"
#include "TimestampCommandPaths.h"
#include "Timing.h"
#include "TdcBoard.h"
#include "TdcChannelSelection.h"
#include "DetailedPlot.h"

#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TPad.h>
#include <TROOT.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <tuple>
#include <vector>

namespace {
using Channels = std::vector<std::vector<Timestamp>>;

struct Options {
    TdcBoard board;
    TdcChannelSelection selection;
    std::string inputName;
    unsigned reference = 15;
    std::optional<Time> windowOverride, crossWindowOverride;
    unsigned edge = 0x0b;
    int bins = 200;
    std::optional<double> minimum, maximum;
    bool writePairs = false;
    bool crossDiff = true;
    bool nearestTimestamps = false;
    bool lrOffsetCorrection = false;
    Time lrCalibrationWindow = 1000 * ticksPerNs;
    std::filesystem::path rayrawRoot;

    Time window() const
    {
        return windowOverride.value_or(nearestTimestamps ? std::numeric_limits<Time>::max() : 1000 * ticksPerNs);
    }

    Time crossWindow() const
    {
        return crossWindowOverride.value_or(nearestTimestamps ? std::numeric_limits<Time>::max() : 10000 * ticksPerNs);
    }
};

double number(const char* value, const char* label)
{
    const std::string text(value);
    std::size_t used = 0;
    double result;
    try { result = std::stod(text, &used); }
    catch (const std::exception&) { throw std::runtime_error(std::string("invalid ") + label); }
    if (used != text.size() || !std::isfinite(result)) throw std::runtime_error(std::string("invalid ") + label);
    return result;
}

Options parse(const TimestampCommandPaths& paths)
{
    Options options;
    options.inputName = paths.amaneq.stem().string();
    const auto& args = paths.arguments;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view name = args[i];
        if (name == "--lr-offset-correction") { options.lrOffsetCorrection = true; continue; }
        if (name == "--write-pairs") {
            options.writePairs = true;
            continue;
        }
        if (name == "--nearest-timestamps") {
            options.nearestTimestamps = true;
            continue;
        }
        if (name == "--no-cross-diff") {
            options.crossDiff = false;
            continue;
        }
        if (++i == args.size()) throw std::runtime_error("missing value for " + std::string(name));
        const auto* value = args[i];
        if (name == "--tdc") options.board = TdcBoard::parse(value);
        else if (name == "--rayraw-root") options.rayrawRoot = value;
        else if (name == "--ch") options.selection.add(value);
        else if (name == "--ref-ch") options.reference = parseUnsigned(value, 31, "reference channel");
        else if (name == "--bins") {
            options.bins = parseUnsigned(value, std::numeric_limits<int>::max(), "bins");
            if (!options.bins) throw std::runtime_error("--bins must be positive");
        } else if (name == "--window-ns" || name == "--cross-window-ns" || name == "--lr-calibration-window-ns") {
            const auto ns = number(value, "window in ns");
            const long double ticks = static_cast<long double>(ns) * ticksPerNs;
            if (ticks < 0 || ticks > std::numeric_limits<Time>::max() / 2) {
                throw std::runtime_error("window must be nonnegative and within the supported time range");
            }
            // The comparison is inclusive; round down to the internal 1/1024 ns tick.
            const auto width = static_cast<Time>(std::floor(ticks));
            if (name == "--window-ns") options.windowOverride = width;
            else if (name == "--cross-window-ns") options.crossWindowOverride = width;
            else options.lrCalibrationWindow = width;
        } else if (name == "--hist-min-ns" || name == "--x-min") options.minimum = number(value, "histogram minimum");
        else if (name == "--hist-max-ns" || name == "--x-max") options.maximum = number(value, "histogram maximum");
        else if (name == "--edge") {
            const std::string_view edge = value;
            if (edge == "leading") options.edge = 0x0b;
            else if (edge == "trailing") options.edge = 0x0d;
            else throw std::runtime_error("--edge must be leading or trailing");
        } else throw std::runtime_error("unknown option " + std::string(name));
    }
    if (options.lrOffsetCorrection && (options.board.name != "hr" || !options.crossDiff || options.nearestTimestamps))
        throw std::runtime_error("--lr-offset-correction requires HR-reference cross-difference plots (not nearest-timestamps TXT mode)");
    if (options.nearestTimestamps && options.board.name != "hr") {
        throw std::runtime_error("--nearest-timestamps requires an HR reference");
    }
    if (options.reference >= options.board.channels) throw std::runtime_error("reference channel out of range for " + options.board.label);
    if (options.minimum.has_value() != options.maximum.has_value()) {
        throw std::runtime_error("--hist-min-ns and --hist-max-ns must be given together");
    }
    if (options.minimum && *options.minimum >= *options.maximum) {
        throw std::runtime_error("histogram maximum must exceed minimum");
    }
    if (options.minimum && !std::isfinite(*options.maximum - *options.minimum)) {
        throw std::runtime_error("histogram range is too wide");
    }
    return options;
}

Channels readChannels(const std::filesystem::path& path, const Options& options, std::optional<Time>& firstFrame,
                      bool requireBoard = true)
{
    RootInput input(path, {"fem_id", "fem_type", "has_hbd1", "hbf", "channel", "tdc", "tot", "word_type"});
    TTreeReader tree(input.tree());
    TTreeReaderValue<UInt_t> fem(tree, "fem_id"), type(tree, "fem_type"), hbf(tree, "hbf");
    TTreeReaderValue<Bool_t> hasHbd(tree, "has_hbd1");
    TTreeReaderArray<UInt_t> channel(tree, "channel"), tdc(tree, "tdc"), tot(tree, "tot"), wordType(tree, "word_type");
    Channels channels(options.board.channels);
    std::optional<UInt_t> board;
    while (tree.Next()) {
        if (*type != options.board.type || (*fem & 0xffff) != options.board.fem) continue;
        if (board && *board != *fem) input.fail("ambiguous " + options.board.description());
        board = *fem;
        if (!*hasHbd || *hbf >= (1u << 24)) input.fail("missing HBD1 at entry " + std::to_string(tree.GetCurrentEntry()));
        const auto frameStart = static_cast<Time>(*hbf) * hbfNs * ticksPerNs;
        firstFrame = std::min(firstFrame.value_or(frameStart), frameStart);
        const auto count = channel.GetSize();
        if (tdc.GetSize() != count || tot.GetSize() != count || wordType.GetSize() != count) {
            input.fail("inconsistent hit vectors at entry " + std::to_string(tree.GetCurrentEntry()));
        }
        for (std::size_t i = 0; i < count; ++i) {
            if (wordType[i] != options.edge) continue;
            if (channel[i] >= options.board.hardwareChannels() || tdc[i] >= (1u << options.board.tdcBits)) input.fail("invalid " + options.board.label + " hit");
            if (channel[i] >= options.board.channels) continue;
            if (channel[i] != options.reference && !options.selection.contains(channel[i])) continue;
            const Time time = static_cast<Time>(*hbf) * hbfNs * ticksPerNs + static_cast<Time>(tdc[i]) * options.board.fieldTicks;
            channels[channel[i]].push_back({time, tree.GetCurrentEntry(), *fem, channel[i],
                                           static_cast<std::uint32_t>(i), *hbf, tdc[i], tot[i], wordType[i]});
        }
    }
    input.checkEnd(tree);
    if (!board) {
        if (requireBoard) input.fail(options.board.description() + " not found");
        return {};
    }
    for (auto& hits : channels) {
        std::sort(hits.begin(), hits.end(), [](const auto& a, const auto& b) {
            return std::tie(a.time, a.entry, a.hit) < std::tie(b.time, b.entry, b.hit);
        });
    }
    return channels;
}

void writeNearestTimestamps(const Channels& hrChannels, const Channels& lrChannels,
                            const Options& options, const std::filesystem::path& path)
{
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "ref_entry\tref_hit_index\tref_timestamp_ns\trole\tsource\tchannel\tentry\thit_index\thbf\ttimestamp_ns\tref_minus_hit_ns\n";

    const auto& references = hrChannels[options.reference];
    const auto channels = options.selection.channels();
    const auto hrWindow = options.window();
    const auto lrWindow = options.crossWindow();
    struct Row {
        const Timestamp* hit;
        Source source;
        bool isReference = false;
    };
    std::vector<Row> rows;
    rows.reserve(channels.size() * 2 + 1);
    for (auto ref = references.rbegin(); ref != references.rend(); ++ref) {
        rows.clear();
        rows.push_back({&*ref, hr, true});
        for (const auto ch : channels) {
            if (ch != options.reference) {
                if (const auto* hit = closestTimestamp(hrChannels[ch], ref->time, hrWindow)) {
                    rows.push_back({hit, hr});
                }
            }
            if (const auto* hit = closestTimestamp(lrChannels[ch], ref->time, lrWindow)) {
                rows.push_back({hit, lr});
            }
        }
        std::stable_sort(rows.begin(), rows.end(), [](const auto& left, const auto& right) {
            return left.hit->time > right.hit->time;
        });
        for (const auto& row : rows) {
            const auto& hit = *row.hit;
            out << ref->entry << '\t' << ref->hit << '\t';
            writeNs(out, ref->time);
            out << '\t' << (row.isReference ? "reference" : "nearest") << '\t' << (row.source == hr ? "HR" : "LR")
                << '\t' << hit.channel << '\t' << hit.entry << '\t' << hit.hit << '\t' << hit.hbf << '\t';
            writeNs(out, hit.time);
            out << '\t';
            writeNs(out, ref->time - hit.time);
            out << '\n';
        }
    }
    out.close();
}

struct Differences {
    std::vector<Time> ticks;
    long double mean = 0, m2 = 0;
    void add(Time value)
    {
        ticks.push_back(value);
        const long double ns = static_cast<long double>(value) / ticksPerNs;
        const auto delta = ns - mean;
        mean += delta / ticks.size();
        m2 += delta * (ns - mean);
    }
    double deviation() const { return ticks.empty() ? 0 : std::sqrt(std::max(0.0L, m2 / ticks.size())); }
    long double centeringOffsetNs() const { return mean == 0 ? 0 : -mean; }
};
using AllDifferences = std::vector<Differences>;

struct Comparison {
    const std::vector<Timestamp>& references;
    const Channels& channels;
    std::string stem, referenceName, targetName, histogramPrefix;
    std::optional<unsigned> selfChannel;
    bool rayraw = false;
    const std::vector<HrOffset>* lrOffsets = nullptr;
    double lrShift(unsigned ch) const { return lrOffsets ? static_cast<double>((*lrOffsets)[ch].meanNs) : 0; }

    bool isSelf(unsigned ch) const { return selfChannel && ch == *selfChannel; }
    std::string pairsFile() const { return selfChannel ? "pairs.tsv" : stem + "_pairs.tsv"; }
    std::string summaryFile() const { return selfChannel ? "summary.tsv" : stem + "_summary.tsv"; }
};

Time frameNumber(Time time)
{
    constexpr Time frameTicks = hbfNs * ticksPerNs;
    return time / frameTicks - (time % frameTicks < 0);
}

AllDifferences pairChannels(const Comparison& comparison, const Options& options, const OutputDirectory& output)
{
    const auto& channels = comparison.channels;
    AllDifferences differences(options.board.channels);
    // Always replace this file so a rerun without --write-pairs cannot leave stale pairs.
    std::ofstream pairs;
    if (!options.selection.detailsOnly()) {
        pairs.exceptions(std::ios::failbit | std::ios::badbit);
        pairs.open(output.file(comparison.pairsFile()));
        pairs << "ref_channel\tchannel\tref_entry\tref_hit_index\tentry\thit_index\tref_hbf\thbf\tref_tdc\ttdc\tref_minus_ch_ticks\tref_minus_ch_ns\tref_source\tchannel_source\tref_event_number\tref_stamp\ttarget_timestamp_shift_ns\tref_minus_corrected_ch_ns\n";
    }
    for (const auto ch : options.selection.channels()) {
        if (comparison.isSelf(ch) || channels[ch].empty()) continue;
        const auto& hits = channels[ch];
        std::size_t next = 0;
        for (const auto& reference : comparison.references) {
            while (next < hits.size() && hits[next].time < reference.time) ++next;
            const Timestamp* candidate = next < hits.size() ? &hits[next] : nullptr;
            if (next > 0 && (!candidate || reference.time - hits[next - 1].time <= candidate->time - reference.time)) {
                candidate = &hits[next - 1];
            }
            if (comparison.lrOffsets) {
                if (!(*comparison.lrOffsets)[ch].pairs) continue;
                candidate = closestCorrectedHit(hits, reference.time, comparison.lrShift(ch) * ticksPerNs, options.window());
            } else if (candidate && std::abs(reference.time - candidate->time) > options.window()) candidate = nullptr;
            if (!candidate) continue;
            const Time difference = reference.time - candidate->time;
            differences[ch].add(difference);
            if (pairs.is_open() && options.writePairs) {
                if (!comparison.rayraw) pairs << options.reference;
                pairs << '\t' << ch << '\t' << reference.entry << '\t';
                if (!comparison.rayraw) pairs << reference.hit;
                pairs << '\t' << candidate->entry << '\t' << candidate->hit << '\t'
                      << (comparison.rayraw ? frameNumber(reference.time) : reference.hbf)
                      << '\t' << candidate->hbf << '\t';
                if (!comparison.rayraw) pairs << reference.tdc;
                pairs << '\t' << candidate->tdc << '\t' << difference << '\t';
                writeNs(pairs, difference);
                pairs << '\t' << (comparison.rayraw ? "RAYRAW" : options.board.label)
                      << '\t' << comparison.targetName << '\t';
                if (comparison.rayraw) pairs << reference.event;
                pairs << '\t';
                if (comparison.rayraw) pairs << reference.stamp;
                pairs << '\t' << std::setprecision(17) << comparison.lrShift(ch) << '\t'
                      << static_cast<long double>(difference) / ticksPerNs - comparison.lrShift(ch) << '\n';
            }
        }
    }
    if (pairs.is_open()) pairs.close();
    return differences;
}

using Histograms = std::vector<std::unique_ptr<TH1D>>;

Histograms makeHistograms(const AllDifferences& differences, const Comparison& comparison, const Options& options)
{
    Histograms histograms(options.board.channels);
    for (const auto ch : options.selection.channels()) {
        const auto& distribution = differences[ch];
        const auto& values = distribution.ticks;
        const auto offset = comparison.selfChannel ? distribution.centeringOffsetNs() : -comparison.lrShift(ch);
        const auto shiftedNs = [offset](Time ticks) {
            return static_cast<double>(static_cast<long double>(ticks) / ticksPerNs + offset);
        };
        double low = -1, high = 1;
        if (options.minimum) {
            low = *options.minimum;
            high = *options.maximum;
        } else if (!values.empty()) {
            const auto extremes = std::minmax_element(values.begin(), values.end());
            low = shiftedNs(*extremes.first);
            high = shiftedNs(*extremes.second);
            const auto pad = std::max(0.1, (high - low) * 0.1);
            low -= pad;
            high += pad;
        }
        const auto name = comparison.histogramPrefix + std::to_string(ch);
        const auto label = comparison.referenceName + " - " + comparison.targetName + " ch " + std::to_string(ch);
        const auto axis = (comparison.selfChannel || comparison.lrOffsets) ? " + offset (ns)" : " (ns)";
        const auto title = label + ";" + label + axis + ";Pairs";
        auto histogram = std::make_unique<TH1D>(name.c_str(), title.c_str(), options.bins, low, high);
        histogram->SetDirectory(nullptr);
        histogram->SetStats(false);
        histogram->SetLineColor(TColor::GetColor("#2563a6"));
        histogram->SetFillColor(TColor::GetColor("#b6d1eb"));
        // Keep statistics inclusive of points outside a manually selected display range.
        histogram->StatOverflows(true);
        for (const auto value : values) histogram->Fill(shiftedNs(value));
        histogramHeadroom(*histogram);
        histograms[ch] = std::move(histogram);
    }
    return histograms;
}

void writeOffsets(const Comparison& comparison, const AllDifferences& differences, const Options& options,
                  const OutputDirectory& output)
{
    std::ofstream offsets(output.file(comparison.stem + "_offsets.txt"));
    offsets.exceptions(std::ios::failbit | std::ios::badbit);
    offsets << "ref_channel\tchannel\tpairs\tmean_ns\toffset_ns\ttarget_timestamp_shift_ns\tcalibration_pairs\n"
            << std::setprecision(std::numeric_limits<long double>::max_digits10);
    for (const auto ch : options.selection.channels()) {
        const auto& values = differences[ch];
        offsets << options.reference << '\t' << ch << '\t' << values.ticks.size() << '\t';
        if (comparison.isSelf(ch)) offsets << "NA\t0";
        else if (values.ticks.empty()) offsets << "NA\tNA";
        else offsets << values.mean << '\t' << (comparison.selfChannel ? values.centeringOffsetNs() : -comparison.lrShift(ch));
        offsets << '\t' << comparison.lrShift(ch) << '\t' << (comparison.lrOffsets ? (*comparison.lrOffsets)[ch].pairs : values.ticks.size()) << '\n';
    }
    offsets.close();
}

void writeSummary(const Comparison& comparison, const AllDifferences& differences, const Histograms& histograms,
                  const Options& options, const OutputDirectory& output)
{
    const auto& channels = comparison.channels;
    std::ofstream summary(output.file(comparison.summaryFile()));
    summary.exceptions(std::ios::failbit | std::ios::badbit);
    summary << "ref_channel\tchannel\tis_reference\thits\tpairs\tunmatched_ref\tmean_ns\tstd_dev_ns\tmin_ns\tmax_ns\tunderflow\toverflow\ttarget_timestamp_shift_ns\tcorrected_mean_ns\n";
    summary << std::setprecision(17);
    for (const auto ch : options.selection.channels()) {
        const auto& values = differences[ch];
        if (!comparison.rayraw) summary << options.reference;
        summary << '\t' << ch << '\t' << comparison.isSelf(ch) << '\t'
                << channels[ch].size() << '\t' << values.ticks.size() << '\t';
        if (comparison.isSelf(ch)) {
            summary << "\t\t\t\t\t0\t0\t0\t\n";
            continue;
        }
        summary << comparison.references.size() - values.ticks.size() << '\t';
        if (values.ticks.empty()) summary << "\t\t\t";
        else {
            const auto extremes = std::minmax_element(values.ticks.begin(), values.ticks.end());
            summary << values.mean << '\t' << values.deviation() << '\t';
            writeNs(summary, *extremes.first);
            summary << '\t';
            writeNs(summary, *extremes.second);
        }
        summary << '\t' << histograms[ch]->GetBinContent(0) << '\t'
                << histograms[ch]->GetBinContent(options.bins + 1) << '\t' << comparison.lrShift(ch) << '\t';
        if (!values.ticks.empty()) summary << values.mean - comparison.lrShift(ch);
        summary << '\n';
    }
    summary.close();
}

void drawPage(TCanvas& canvas, Histograms& histograms, const Comparison& comparison,
              const AllDifferences& differences, const Options& options, const std::vector<unsigned>& selected, unsigned first, unsigned count,
              unsigned columns, unsigned rows, bool logY, std::initializer_list<std::filesystem::path> destinations)
{
    const auto& channels = comparison.channels;
    canvas.Clear();
    canvas.cd();
    TLatex text;
    text.SetNDC();
    text.SetTextFont(42);
    text.SetTextSize(0.014);
    const auto title = options.inputName + ": " + comparison.referenceName + " - " + comparison.targetName
                       + " channels, " + (options.edge == 0x0b ? "leading" : "trailing") + " TDC edges";
    text.DrawLatex(0.025, 0.981, title.c_str())->SetName(artbl::plot::plotTitleName);
    std::ostringstream detail;
    detail << "Reference hits: " << comparison.references.size() << "; nearest hit within +/-"
           << static_cast<double>(options.window()) / ticksPerNs << " ns" << (comparison.lrOffsets ? " after LR offset correction" : "") << "; hits may be reused";
    text.DrawLatex(0.025, 0.963, detail.str().c_str());
    TPad panels("tdc_channels", "TDC channels", 0, 0, 1, 0.945);
    panels.Draw();
    panels.Divide(columns, rows, 0.001, 0.002);
    for (unsigned index = 0; index < count; ++index) {
        const unsigned ch = selected[first + index];
        auto* pad = panels.cd(index + 1);
        pad->SetMargin(0.17, 0.04, 0.23, 0.17);
        pad->SetGrid();
        auto& histogram = *histograms[ch];
        histogramHeadroom(histogram);
        if (logY) {
            pad->SetLogy();
            histogram.SetMinimum(0.5);
            histogram.GetYaxis()->SetTitle("Pairs (log scale)");
        }
        for (auto* axis : {histogram.GetXaxis(), histogram.GetYaxis()}) {
            axis->SetLabelSize(0.06);
            axis->SetTitleSize(0.065);
            axis->SetNdivisions(505);
        }
        histogram.Draw("HIST");
        text.SetTextSize(0.07);
        if (comparison.isSelf(ch)) text.DrawLatex(0.25, 0.55, "Reference channel");
        else if (comparison.references.empty()) text.DrawLatex(0.23, 0.55, "No reference hits");
        else if (channels[ch].empty()) text.DrawLatex(0.27, 0.55, "No channel hits");
        else if (differences[ch].ticks.empty()) text.DrawLatex(0.30, 0.55, "No pairs in window");
        else {
            std::ostringstream stats;
            stats << ((comparison.selfChannel || comparison.lrOffsets) ? "offset=" : "mean=")
                  << std::fixed << std::setprecision(3)
                  << (comparison.selfChannel ? differences[ch].centeringOffsetNs() : comparison.lrOffsets ? -comparison.lrShift(ch) : differences[ch].mean) << " ns";
            text.DrawLatex(0.22, 0.73, stats.str().c_str());
        }
    }
    canvas.Modified();
    canvas.Update();
    for (const auto& destination : destinations) saveHistogramCanvas(canvas, destination.c_str());
    if (logY) {
        for (unsigned index = 0; index < count; ++index) {
            auto& histogram = *histograms[selected[first + index]];
            histogram.SetMinimum(0);
            histogram.GetYaxis()->SetTitle("Pairs");
        }
    }
}

void drawPlots(Histograms& histograms, const Comparison& comparison, const AllDifferences& differences,
               const Options& options, const OutputDirectory& output)
{
    gROOT->SetBatch(true);
    const auto& stem = comparison.stem;
    const auto selected = options.selection.channels();
    if (!options.selection.detailsOnly()) {
        const auto columns = tdcPlotColumns(selected.size()), rows = tdcPlotRows(selected.size());
        const auto width = selected.size() <= 4 ? 1200 : 1500;
        const auto height = selected.size() <= 4 ? 800 : selected.size() <= 9 ? 1200 : 2100;
        TCanvas canvas(stem.c_str(), "TDC channel differences", width, height);
        for (const bool logY : {false, true}) {
            const std::string suffix = logY ? "_log" : "";
            const auto overview = stem + "_all" + suffix;
            drawPage(canvas, histograms, comparison, differences, options, selected, 0, selected.size(), columns, rows,
                     logY, {output.file(overview + ".pdf"), output.file(overview + ".png")});
            const auto pages = output.file(stem + "_pages" + suffix + ".pdf");
            canvas.SetCanvasSize(width, height);
            saveHistogramCanvas(canvas, (pages.string() + "[").c_str());
            for (unsigned first = 0; first < selected.size(); first += 32) {
                const auto count = std::min<std::size_t>(32, selected.size() - first);
                drawPage(canvas, histograms, comparison, differences, options, selected, first, count, columns, rows,
                         logY, {pages});
            }
            saveHistogramCanvas(canvas, (pages.string() + "]").c_str());
            for (const auto& plot : {output.file(overview + ".pdf"), output.file(overview + ".png"), pages}) {
                if (std::filesystem::file_size(plot) == 0) throw std::runtime_error("empty TDC difference plot");
            }
        }
    }
    for (const auto ch : selected) {
        const auto label = comparison.referenceName + " - " + comparison.targetName + " ch " + std::to_string(ch);
        std::ostringstream matching, counts, stats;
        matching << (options.edge == 0x0b ? "Leading" : "Trailing")
                 << " TDC edges; nearest hit within +/-" << static_cast<double>(options.window()) / ticksPerNs
                 << " ns" << (comparison.lrOffsets ? " after LR offset correction" : "") << "; target hits may be reused";
        counts << "Reference hits=" << comparison.references.size() << "; target hits=" << comparison.channels[ch].size()
               << "; pairs=" << differences[ch].ticks.size();
        if (comparison.isSelf(ch)) stats << "Reference channel; self-difference is not accumulated";
        else if (differences[ch].ticks.empty()) stats << "No matched pairs";
        else {
            stats << std::fixed << std::setprecision(6) << "Mean=" << differences[ch].mean << " ns";
            if (comparison.selfChannel) stats << " before centering, applied offset=" << differences[ch].centeringOffsetNs() << " ns";
            if (comparison.lrOffsets) stats << " before correction, applied offset=" << -comparison.lrShift(ch) << " ns";
            stats << ", standard deviation=" << differences[ch].deviation() << " ns";
        }
        detailedHistogram(*histograms[ch], output, stem + "_ch" + std::to_string(ch) + "_detail",
                          options.inputName + ": " + label, label,
                          {matching.str(), counts.str(), stats.str()}, "HIST", true);
    }
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: plot_ch_diff RUN [--output-dir DIR] OPTIONS\n"
                     "   or: plot_ch_diff AMANEQ.root OUTPUT_DIR OPTIONS\n"
                     "OPTIONS: [--tdc hr|lr] [--ref-ch 15] [--ch CH[,CH...]] [--window-ns 1000]"
                     " [--cross-window-ns 10000] [--rayraw-root FILE] [--no-cross-diff]"
                     " [--lr-offset-correction] [--lr-calibration-window-ns 1000] [--bins 200] [--edge leading|trailing] [--x-min X --x-max Y] [--write-pairs]\n"
                     "--nearest-timestamps writes an HR-reference TXT ordered by descending timestamps (AMANEQ only).\n"
                     "In TXT mode, searches are unrestricted unless a time window is specified.\n"
                     "Default output: output/<6-digit-run>/<hr|lr>_ch<reference>/channel_diff/\n"
                     "HR mode also plots HR reference - LR channels and RAYRAW - LR channels by default.\n"
                     "LR mode also plots LR reference - HR channels when the HR board is present.\n"
                     "RAYRAW input defaults to rayraw_runXXXXXX.tree.root beside runXXXXXX.root.\n"
                     "Plots are saved with linear and logarithmic y axes.\n"
                     "Same-board histograms are centered by their channel means. Full runs save offsets in TXT.\n"
                     "--lr-offset-correction calibrates LR timestamps against the HR reference and uses corrected times for HR-LR and RAYRAW-LR matching/plots.\n"
                     "--ch updates only the selected comparison channel detail plots (HR and LR, 0-31, repeatable).\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, false);
        const auto options = parse(paths);
        std::optional<Time> firstFrame;
        const auto channels = readChannels(paths.amaneq, options, firstFrame);
        const auto condition = options.board.name + "_ch" + std::to_string(options.reference);
        const auto destination = paths.destination(condition + "/channel_diff");
        if (options.nearestTimestamps) {
            auto lrOptions = options;
            lrOptions.board = TdcBoard::parse("lr");
            const auto lrChannels = readChannels(paths.amaneq, lrOptions, firstFrame);
            const auto suffix = options.selection.detailsOnly() ? options.selection.suffix() : "";
            const auto name = "nearest_timestamps" + suffix + ".txt";
            OutputDirectory output(destination, true);
            writeNearestTimestamps(channels, lrChannels, options, output.file(name));
            output.publish();
            std::cout << "Output: " << (destination / name).string() << '\n';
            return 0;
        }
        Channels crossChannels;
        TimeSeries rayTimes;
        std::filesystem::path rayrawRoot;
        const auto referenceName = options.board.label + " ch " + std::to_string(options.reference);
        std::vector<Comparison> comparisons;
        comparisons.push_back({channels[options.reference], channels, options.board.name + "_ch_diff",
                               referenceName, options.board.label,
                               options.board.name + "_ref" + std::to_string(options.reference) + "_minus_ch",
                               options.reference});
        const bool hrReference = options.board.name == "hr";
        if (options.crossDiff) {
            auto target = options;
            target.board = TdcBoard::parse(hrReference ? "lr" : "hr");
            crossChannels = readChannels(paths.amaneq, target, firstFrame, hrReference);
            if (!crossChannels.empty()) {
                comparisons.push_back({channels[options.reference], crossChannels,
                                       options.board.name + "_" + target.board.name + "_ch_diff",
                                       referenceName, target.board.label,
                                       options.board.name + "_ref" + std::to_string(options.reference)
                                           + "_minus_" + target.board.name + "_ch",
                                       std::nullopt});
            } else {
                std::cerr << "plot_ch_diff: " << target.board.description() << " not found; skipped LR - HR comparison\n";
            }
        }
        if (hrReference && options.crossDiff) {
            rayrawRoot = options.rayrawRoot;
            if (rayrawRoot.empty()) {
                const auto stem = paths.amaneq.stem().string();
                if (stem.size() != 9 || stem.substr(0, 3) != "run" || stem.substr(3).find_first_not_of("0123456789") != std::string::npos) {
                    throw std::runtime_error("specify --rayraw-root for nonstandard AMANEQ ROOT filenames, or --no-cross-diff");
                }
                rayrawRoot = paths.amaneq.parent_path() / ("rayraw_" + stem + ".tree.root");
            }
            rayTimes.firstFrame = firstFrame;
            readRayrawTimes(rayrawRoot, rayTimes);
            comparisons.push_back({rayTimes.samples[rayraw], crossChannels, "rayraw_lr_ch_diff", "RAYRAW", "LR",
                                   "rayraw_minus_lr_ch", std::nullopt, true});
        }
        std::vector<HrOffset> lrOffsets(options.board.channels);
        if (options.lrOffsetCorrection) {
            for (const auto ch : options.selection.channels())
                lrOffsets[ch] = measureHrOffset(crossChannels[ch], channels[options.reference], options.lrCalibrationWindow);
            for (auto& comparison : comparisons) if (comparison.targetName == "LR" && !comparison.selfChannel) comparison.lrOffsets = &lrOffsets;
        }
        OutputDirectory output(destination, true);
        for (const auto& comparison : comparisons) {
            auto settings = options;
            if (!comparison.selfChannel) settings.windowOverride = options.crossWindow();
            const auto differences = pairChannels(comparison, settings, output);
            auto histograms = makeHistograms(differences, comparison, settings);
            if (!options.selection.detailsOnly()) {
                writeSummary(comparison, differences, histograms, settings, output);
                if (comparison.selfChannel || comparison.lrOffsets) writeOffsets(comparison, differences, settings, output);
                TFile file(output.file(comparison.stem + ".root").c_str(), "CREATE");
                if (file.IsZombie()) throw std::runtime_error("cannot create histogram ROOT file");
                for (const auto& histogram : histograms) {
                    if (!histogram) continue;
                    if (histogram->Write() <= 0) throw std::runtime_error("failed to write TDC histogram");
                }
                TParameter<int>("lr_offset_correction", comparison.lrOffsets != nullptr).Write();
                if (comparison.lrOffsets) {
                    TNamed("lr_offset_definition", "Add mean(HR reference - nearest raw LR within calibration window) to LR timestamp; apply the same HR-calibrated shift to RAYRAW-LR; match corrected timestamps; raw pair columns retained").Write();
                    for (const auto ch : settings.selection.channels()) {
                        TParameter<double>(("lr_ch"+std::to_string(ch)+"_timestamp_shift_ns").c_str(),comparison.lrShift(ch)).Write();
                        TParameter<Long64_t>(("lr_ch"+std::to_string(ch)+"_calibration_pairs").c_str(),lrOffsets[ch].pairs).Write();
                    }
                }
                if (file.TestBit(TFile::kWriteError)) throw std::runtime_error("failed to write histogram ROOT file");
                file.Close();
            }
            drawPlots(histograms, comparison, differences, settings, output);
            unsigned active = 0;
            for (const auto ch : settings.selection.channels()) active += !differences[ch].ticks.empty();
            const auto targetCount = settings.selection.channels().size()
                - (comparison.selfChannel && settings.selection.contains(*comparison.selfChannel));
            std::cout << comparison.referenceName << " - " << comparison.targetName << ": "
                      << comparison.references.size() << " reference hits; " << active << '/' << targetCount
                      << " comparison channels have matched pairs\n";
        }
        if (!options.selection.detailsOnly()) {
            std::ofstream info(output.file("analysis_info.tsv"));
            info.exceptions(std::ios::failbit | std::ios::badbit);
            info << "key\tvalue\ninput\t" << std::filesystem::absolute(paths.amaneq).string()
                 << "\nreference\t" << referenceName << "\nselection\t" << options.selection.suffix()
                 << "\nedge\t" << (options.edge == 0x0b ? "leading" : "trailing") << "\nwindow_ns\t";
            writeNs(info, options.window());
            info << "\ncross_window_ns\t";
            writeNs(info, options.crossWindow());
            info << "\nlr_offset_correction\t" << options.lrOffsetCorrection << "\nlr_calibration_window_ns\t";
            writeNs(info, options.lrCalibrationWindow);
            info << "\ncross_diff\t" << (comparisons.size() > 1) << "\nsame_board_histogram_centered\t1";
            info << std::setprecision(17) << "\nbins\t" << options.bins << "\nhist_min_ns\t";
            if (options.minimum) info << *options.minimum; else info << "auto";
            info << "\nhist_max_ns\t";
            if (options.maximum) info << *options.maximum; else info << "auto";
            if (!rayrawRoot.empty()) {
                info << "\nrayraw_input\t" << std::filesystem::absolute(rayrawRoot).string()
                     << "\nrayraw_epoch_reference_ns\t";
                writeNs(info, *firstFrame);
            }
            info << '\n';
            info.close();
        }
        output.publish();
        std::cout << "Output: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_ch_diff: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
