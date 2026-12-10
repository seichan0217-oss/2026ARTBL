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
#include <TH1D.h>
#include <TLatex.h>
#include <TNamed.h>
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
#include <set>
#include <sstream>
#include <tuple>
#include <vector>

namespace {
constexpr Time frameTicks = hbfNs * ticksPerNs;
constexpr long double ticksPerSecond = 1e9L * ticksPerNs;
using Histograms = std::vector<std::unique_ptr<TH1D>>;

struct Options {
    TdcBoard board;
    TdcChannelSelection selection;
    std::string mode = "both", qtcSource = "tot";
    Time binWidth = static_cast<Time>(ticksPerSecond);
    Time maxWidth = 4000 * ticksPerNs;
    int bins = 200;
    std::optional<double> histMax;
    double rateMin = 0, qtcMin = 0;
    std::optional<double> rateMax;
    PlotRange xRange, timeRange;
};

double finiteNumber(const char* value, const char* label)
{
    const std::string text(value);
    std::size_t used = 0;
    double number;
    try { number = std::stod(text, &used); }
    catch (const std::exception&) { throw std::runtime_error(std::string("invalid ") + label); }
    if (used != text.size() || !std::isfinite(number)) throw std::runtime_error(std::string("invalid ") + label);
    return number;
}

Options parse(const std::vector<char*>& args)
{
    Options options;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view name = args[i];
        if (++i == args.size()) throw std::runtime_error("missing value for " + std::string(name));
        const auto* value = args[i];
        if (name == "--tdc") options.board = TdcBoard::parse(value);
        else if (name == "--ch") options.selection.add(value);
        else if (name == "--mode") {
            options.mode = value;
            if (options.mode != "rate" && options.mode != "qtc" && options.mode != "both") {
                throw std::runtime_error("--mode must be rate, qtc, or both");
            }
        } else if (name == "--qtc-source") {
            options.qtcSource = value;
            if (options.qtcSource != "tot" && options.qtcSource != "edges") {
                throw std::runtime_error("--qtc-source must be tot or edges");
            }
        } else if (name == "--bins") {
            options.bins = parseUnsigned(value, std::numeric_limits<int>::max(), "bins");
            if (options.bins == 0) throw std::runtime_error("--bins must be positive");
        } else if (name == "--bin-width-s" || name == "--max-width-ns") {
            const auto number = finiteNumber(value, "time width");
            const long double ticks = number * (name == "--bin-width-s" ? ticksPerSecond : ticksPerNs);
            if (ticks < 1 || ticks > std::numeric_limits<Time>::max() / 2) {
                throw std::runtime_error("time width must be at least one internal tick (1/1024 ns) and within the supported range");
            }
            const auto width = static_cast<Time>(std::floor(ticks));
            if (name == "--bin-width-s") options.binWidth = width;
            else options.maxWidth = width;
        } else if (name == "--qtc-hist-max-ns") {
            options.histMax = finiteNumber(value, "QTC histogram maximum");
            if (*options.histMax <= 0) throw std::runtime_error("--qtc-hist-max-ns must be positive");
        } else if (name == "--qtc-hist-min-ns") options.qtcMin = finiteNumber(value, "QTC histogram minimum");
        else if (name == "--rate-hist-min-hz") options.rateMin = finiteNumber(value, "rate histogram minimum");
        else if (name == "--rate-hist-max-hz") options.rateMax = finiteNumber(value, "rate histogram maximum");
        else if (name == "--x-min") options.xRange.minimum = finiteNumber(value, "x minimum");
        else if (name == "--x-max") options.xRange.maximum = finiteNumber(value, "x maximum");
        else if (name == "--time-min-s") options.timeRange.minimum = finiteNumber(value, "time minimum");
        else if (name == "--time-max-s") options.timeRange.maximum = finiteNumber(value, "time maximum");
        else throw std::runtime_error("unknown option " + std::string(name));
    }
    options.xRange.validate("x range");
    options.timeRange.validate("time range");
    if (options.xRange.minimum) {
        if (options.mode == "both") throw std::runtime_error("--x-min/--x-max requires --mode rate or qtc; for both, use --rate-hist-*-hz and --qtc-hist-*-ns");
        if (options.mode == "rate") { options.rateMin = *options.xRange.minimum; options.rateMax = options.xRange.maximum; }
        else { options.qtcMin = *options.xRange.minimum; options.histMax = options.xRange.maximum; }
    }
    if (options.rateMax && (*options.rateMax <= options.rateMin || !std::isfinite(*options.rateMax - options.rateMin))) {
        throw std::runtime_error("rate histogram maximum must exceed minimum");
    }
    if (options.histMax && (*options.histMax <= options.qtcMin || !std::isfinite(*options.histMax - options.qtcMin))) {
        throw std::runtime_error("QTC histogram maximum must exceed minimum");
    }
    return options;
}

struct TdcData {
    std::vector<std::vector<Timestamp>> hits;
    std::set<UInt_t> frames;
    UInt_t fem = 0;
    Time start = 0, end = 0;
};

TdcData readTdc(const std::filesystem::path& path, const TdcBoard& board, const TdcChannelSelection& selection)
{
    RootInput input(path, {"fem_id", "fem_type", "has_hbd1", "hbf", "channel", "tdc", "tot", "word_type"});
    TTreeReader tree(input.tree());
    TTreeReaderValue<UInt_t> fem(tree, "fem_id"), type(tree, "fem_type"), hbf(tree, "hbf");
    TTreeReaderValue<Bool_t> hasHbd(tree, "has_hbd1");
    TTreeReaderArray<UInt_t> ch(tree, "channel"), tdc(tree, "tdc"), tot(tree, "tot"), word(tree, "word_type");
    TdcData data;
    data.hits.resize(board.channels);
    while (tree.Next()) {
        if (*type != board.type || (*fem & 0xffff) != board.fem) continue;
        if (data.fem && data.fem != *fem) input.fail("ambiguous " + board.description());
        data.fem = *fem;
        if (!*hasHbd || *hbf >= (1u << 24)) input.fail("missing or invalid HBD1");
        // Duplicate frames would double count both rates and widths.
        if (!data.frames.insert(*hbf).second) input.fail("duplicate HBF on the selected TDC board");
        if (ch.GetSize() != tdc.GetSize() || ch.GetSize() != tot.GetSize() || ch.GetSize() != word.GetSize()) {
            input.fail("inconsistent TDC hit vectors");
        }
        for (std::size_t i = 0; i < ch.GetSize(); ++i) {
            if (word[i] != 0x0b && word[i] != 0x0d) continue;
            if (ch[i] >= board.hardwareChannels() || tdc[i] >= (1u << board.tdcBits) || tot[i] >= (1u << board.totBits)) input.fail("invalid " + board.label + " hit");
            if (ch[i] >= board.channels || !selection.contains(ch[i])) continue;
            const Time time = static_cast<Time>(*hbf) * frameTicks + static_cast<Time>(tdc[i]) * board.fieldTicks;
            data.hits[ch[i]].push_back({time, tree.GetCurrentEntry(), *fem, ch[i], static_cast<UInt_t>(i),
                                       *hbf, tdc[i], tot[i], word[i]});
        }
    }
    input.checkEnd(tree);
    if (data.frames.empty()) input.fail(board.description() + " not found");
    if (static_cast<Time>(*data.frames.rbegin()) - *data.frames.begin() >= (1 << 23)) {
        input.fail("HBF span is too wide or crosses a 24-bit wrap; split the input before rate analysis");
    }
    data.start = static_cast<Time>(*data.frames.begin()) * frameTicks;
    data.end = (static_cast<Time>(*data.frames.rbegin()) + 1) * frameTicks;
    for (auto& hits : data.hits) {
        std::sort(hits.begin(), hits.end(), [](const auto& a, const auto& b) {
            return std::tie(a.time, a.entry, a.hit) < std::tie(b.time, b.entry, b.hit);
        });
    }
    return data;
}

std::ofstream table(const std::filesystem::path& path)
{
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(17);
    return out;
}

void style(TH1D& histogram)
{
    histogram.SetDirectory(nullptr);
    histogram.SetStats(false);
    histogram.SetLineColor(TColor::GetColor("#2563a6"));
    histogram.SetFillColor(TColor::GetColor("#b6d1eb"));
    histogram.SetMinimum(0);
}

void drawGrid(Histograms& histograms, const std::vector<std::string>& notes,
              const std::string& title, const std::string& subtitle, const std::string& stem,
              const OutputDirectory& output, const TdcChannelSelection& selection, bool saveLogY = false)
{
    const auto selected = selection.channels();
    if (!selection.detailsOnly()) {
        const auto columns = tdcPlotColumns(selected.size()), rows = tdcPlotRows(selected.size());
        const auto width = selected.size() <= 4 ? 1200 : 1500;
        const auto height = selected.size() <= 4 ? 800 : selected.size() <= 9 ? 1200 : 2100;
        TCanvas canvas((stem + "_canvas").c_str(), title.c_str(), width, height);
        auto page = [&](unsigned first, unsigned count, bool logY,
                        std::initializer_list<std::filesystem::path> destinations) {
            canvas.Clear();
            canvas.cd();
            TLatex text;
            text.SetNDC();
            text.SetTextFont(42);
            text.SetTextSize(0.014);
            text.DrawLatex(0.025, 0.981, title.c_str())->SetName(artbl::plot::plotTitleName);
            const auto caption = logY ? subtitle + " / Logarithmic y axis" : subtitle;
            text.DrawLatex(0.025, 0.963, caption.c_str());
            TPad panels((stem + "_panels").c_str(), "TDC channels", 0, 0, 1, 0.945);
            panels.Draw();
            panels.Divide(columns, rows, 0.001, 0.002);
            for (unsigned index = 0; index < count; ++index) {
                const auto ch = selected[first + index];
                auto* pad = panels.cd(index + 1);
                pad->SetMargin(0.17, 0.04, 0.23, 0.17);
                pad->SetGrid();
                auto& histogram = *histograms[ch];
                histogramHeadroom(histogram);
                if (logY) {
                    pad->SetLogy();
                    histogram.SetMinimum(0.5);
                }
                for (auto* axis : {histogram.GetXaxis(), histogram.GetYaxis()}) {
                    axis->SetLabelSize(0.06);
                    axis->SetTitleSize(0.065);
                    axis->SetNdivisions(505);
                }
                histogram.Draw("HIST");
                text.SetTextSize(0.07);
                text.DrawLatex(0.22, 0.73, notes[ch].c_str());
            }
            canvas.Modified();
            canvas.Update();
            for (const auto& path : destinations) saveHistogramCanvas(canvas, path.c_str());
        };
        for (const bool logY : {false, true}) {
            if (logY && !saveLogY) break;
            const std::string suffix = logY ? "_log" : "";
            const auto pdf = output.file(stem + "_all" + suffix + ".pdf");
            const auto png = output.file(stem + "_all" + suffix + ".png");
            page(0, selected.size(), logY, {pdf, png});
            canvas.SetCanvasSize(width, height);
            const auto pages = output.file(stem + "_pages" + suffix + ".pdf");
            saveHistogramCanvas(canvas, (pages.string() + "[").c_str());
            for (unsigned first = 0; first < selected.size(); first += 32) {
                page(first, std::min<std::size_t>(32, selected.size() - first), logY, {pages});
            }
            saveHistogramCanvas(canvas, (pages.string() + "]").c_str());
            for (const auto& path : {pdf, png, pages}) {
                if (std::filesystem::file_size(path) == 0) throw std::runtime_error("empty TDC plot");
            }
        }
    }
    for (const auto ch : selected) {
        const auto label = "ch " + std::to_string(ch);
        std::vector<std::string> detailInfo{subtitle, notes[ch]};
        detailedHistogram(*histograms[ch], output, stem + "_ch" + std::to_string(ch) + "_detail",
                          title + ", " + label, title.substr(title.find(": ") + 2) + ", " + label,
                          detailInfo, "HIST", saveLogY);
    }
}

void writeRoot(const std::filesystem::path& path, Histograms& histograms, const std::string& description,
               Histograms* second = nullptr, TH1D* extra = nullptr)
{
    TFile file(path.c_str(), "CREATE");
    if (file.IsZombie()) throw std::runtime_error("cannot create histogram ROOT file");
    for (auto* set : {&histograms, second}) {
        if (set) for (const auto& histogram : *set) {
            if (histogram && histogram->Write() <= 0) throw std::runtime_error("failed to write TDC histogram");
        }
    }
    if (extra && extra->Write() <= 0) throw std::runtime_error("failed to write average-rate histogram");
    TNamed metadata("analysis_description", description.c_str());
    if (metadata.Write() <= 0 || file.TestBit(TFile::kWriteError)) throw std::runtime_error("failed to write histogram ROOT file");
}

void makeRate(const TdcData& data, const Options& options, const std::string& title, const OutputDirectory& output)
{
    const Time duration = data.end - data.start;
    const auto nBins = duration / options.binWidth + (duration % options.binWidth != 0);
    if (nBins > 100000) throw std::runtime_error("more than 100000 time bins; increase --bin-width-s");
    const double seconds = static_cast<double>(duration / ticksPerSecond);
    std::vector<double> edges(static_cast<std::size_t>(nBins) + 1);
    for (Time bin = 0; bin <= nBins; ++bin) {
        const Time boundary = bin == nBins ? duration : bin * options.binWidth;
        edges[bin] = static_cast<double>(boundary / ticksPerSecond);
    }
    const bool full = !options.selection.detailsOnly();
    std::ofstream values, summary;
    if (full) {
        values = table(output.file("rate_bins.tsv"));
        values << "channel\tbin\tstart_s\tend_s\texposure_s\tleading_hits\trate_hz\n";
        summary = table(output.file("rate_summary.tsv"));
        summary << "channel\tleading_hits\tduration_s\tmean_rate_hz\tmin_bin_rate_hz\tmax_bin_rate_hz\n";
    }
    Histograms profiles(options.board.channels), distributions(options.board.channels);
    std::vector<std::string> notes(options.board.channels);
    const auto selected = options.selection.channels();
    TH1D average((options.board.name + "_rate_mean").c_str(),
                 (options.board.label + " average rate by channel;Physical channel;Leading rate (Hz)").c_str(),
                 selected.size(), -0.5, selected.size() - 0.5);
    style(average);
    int averageBin = 0;
    for (const auto ch : selected) {
        std::vector<std::uint64_t> counts(static_cast<std::size_t>(nBins));
        std::uint64_t count = 0;
        for (const auto& hit : data.hits[ch]) if (hit.wordType == 0x0b) {
            const auto bin = (hit.time - data.start) / options.binWidth;
            if (bin < 0 || bin >= nBins) throw std::runtime_error("TDC hit outside rate interval");
            ++counts[bin];
            ++count;
        }
        std::vector<double> rates(static_cast<std::size_t>(nBins));
        for (Time bin = 0; bin < nBins; ++bin) {
            const Time start = bin * options.binWidth;
            const Time end = bin == nBins - 1 ? duration : (bin + 1) * options.binWidth;
            const double exposure = static_cast<double>((end - start) / ticksPerSecond);
            rates[bin] = counts[bin] / exposure;
            if (full) values << ch << '\t' << bin << '\t' << edges[bin] << '\t' << edges[bin + 1] << '\t'
                   << exposure << '\t' << counts[bin] << '\t' << rates[bin] << '\n';
        }
        const auto label = "ch " + std::to_string(ch);
        profiles[ch] = std::make_unique<TH1D>((options.board.name + "_rate_time_ch" + std::to_string(ch)).c_str(),
                                             (label + ";Time from first HBF (s);Leading rate (Hz)").c_str(),
                                             static_cast<int>(nBins), edges.data());
        if (full) {
            const auto range = std::minmax_element(rates.begin(), rates.end());
            distributions[ch] = std::make_unique<TH1D>((options.board.name + "_rate_dist_ch" + std::to_string(ch)).c_str(),
                                                      (label + ";Leading rate (Hz);Time bins").c_str(), options.bins,
                                                      options.rateMin, options.rateMax.value_or(std::max(options.rateMin + 1.0, *range.second * 1.05)));
            style(*distributions[ch]);
            distributions[ch]->StatOverflows(true);
            for (const auto rate : rates) distributions[ch]->Fill(rate);
            histogramHeadroom(*distributions[ch]);
            ++averageBin;
            average.SetBinContent(averageBin, count / seconds);
            average.SetBinError(averageBin, std::sqrt(static_cast<double>(count)) / seconds);
            average.GetXaxis()->SetBinLabel(averageBin, std::to_string(ch).c_str());
            summary << ch << '\t' << count << '\t' << seconds << '\t' << count / seconds << '\t'
                    << *range.first << '\t' << *range.second << '\n';
        }
        style(*profiles[ch]);
        options.timeRange.histogram(*profiles[ch]->GetXaxis());
        for (Time bin = 0; bin < nBins; ++bin) {
            profiles[ch]->SetBinContent(static_cast<int>(bin + 1), rates[bin]);
        }
        histogramHeadroom(*profiles[ch]);
        std::ostringstream annotation;
        annotation << "N=" << count << ", avg=" << std::fixed << std::setprecision(2) << count / seconds << " Hz";
        notes[ch] = annotation.str();
    }
    if (full) {
        values.close();
        summary.close();
        std::ostringstream description;
        description << "Leading only; rate=count/bin duration; last bin uses its actual duration; zero-hit bins included; "
                    << std::setprecision(17) << "HBF span=" << seconds << " s; bin width="
                    << static_cast<double>(options.binWidth / ticksPerSecond) << " s; no dead-time correction";
        histogramHeadroom(average);
        writeRoot(output.file(options.board.name + "_rate.root"), profiles, description.str(), &distributions, &average);
    }
    std::ostringstream caption;
    caption << "Leading only; bin=" << static_cast<double>(options.binWidth / ticksPerSecond)
            << " s, elapsed HBF span=" << seconds << " s; final bin normalized by its actual duration";
    drawGrid(profiles, notes, title + ": rate vs time", caption.str(), options.board.name + "_rate_time", output, options.selection);
    if (!full) return;
    TCanvas canvas("rate_channels", "TDC mean rates", 1500, 650);
    canvas.SetGrid();
    histogramHeadroom(average);
    average.Draw("HIST E");
    saveHistogramCanvas(canvas, output.file(options.board.name + "_rate_channels.pdf").c_str());
    saveHistogramCanvas(canvas, output.file(options.board.name + "_rate_channels.png").c_str());
    detailedHistogram(average, output, options.board.name + "_rate_channels_detail",
                      title + ": mean rates by channel", options.board.label + " mean leading rate",
                      {caption.str(), "Mean rate = leading hits / elapsed HBF duration; errors = sqrt(hits) / duration"}, "HIST E");
}

struct Widths {
    std::vector<Time> values;
    std::uint64_t leading = 0, trailing = 0, zeroTot = 0, orphanLead = 0, orphanTrail = 0, tooWide = 0;
};

void makeQtc(const TdcData& data, const Options& options, const std::string& title, const OutputDirectory& output)
{
    Histograms histograms(options.board.channels);
    std::vector<std::string> notes(options.board.channels);
    const bool full = !options.selection.detailsOnly();
    std::ofstream details, summary;
    if (full) {
        details = table(output.file("qtc_values.tsv"));
        details << "channel\tsource\tleading_entry\tleading_hit_index\ttrailing_entry\ttrailing_hit_index\twidth_ticks\twidth_ns\n";
        summary = table(output.file("qtc_summary.tsv"));
        summary << "channel\tsource\tleading_hits\ttrailing_hits\twidths\tzero_tot\torphan_leading\torphan_trailing\ttoo_wide\tmean_ns\tstd_dev_ns\tunderflow\toverflow\n";
    }
    std::uint64_t total = 0;
    for (const auto ch : options.selection.channels()) {
        Widths widths;
        const Timestamp* pending = nullptr;
        auto add = [&](const Timestamp& leading, const Timestamp* trailing, Time width) {
            if (width > options.maxWidth) { ++widths.tooWide; return; }
            widths.values.push_back(width);
            if (!full) return;
            details << ch << '\t' << options.qtcSource << '\t' << leading.entry << '\t' << leading.hit << '\t';
            if (trailing) details << trailing->entry << '\t' << trailing->hit;
            else details << "-1\t-1";
            details << '\t' << width << '\t';
            writeNs(details, width);
            details << '\n';
        };
        for (const auto& hit : data.hits[ch]) {
            if (hit.wordType == 0x0b) ++widths.leading;
            else ++widths.trailing;
            if (options.qtcSource == "tot") {
                if (hit.wordType != 0x0b) continue;
                if (hit.tot == 0) ++widths.zeroTot;
                else add(hit, nullptr, static_cast<Time>(hit.tot) * options.board.fieldTicks);
            } else if (hit.wordType == 0x0b) {
                if (pending) ++widths.orphanLead;
                pending = &hit;
            } else if (pending) {
                add(*pending, &hit, hit.time - pending->time);
                pending = nullptr;
            } else ++widths.orphanTrail;
        }
        if (pending) ++widths.orphanLead;
        const double high = options.histMax.value_or(widths.values.empty() ? options.qtcMin + 1.0
            : std::max(options.qtcMin + 1.0, static_cast<double>(*std::max_element(widths.values.begin(), widths.values.end())) / ticksPerNs * 1.05));
        histograms[ch] = std::make_unique<TH1D>((options.board.name + "_qtc_ch" + std::to_string(ch)).c_str(),
                                               ("ch " + std::to_string(ch) + ";QTC pulse width (ns);Pulses").c_str(), options.bins, options.qtcMin, high);
        style(*histograms[ch]);
        long double mean = 0, m2 = 0;
        std::size_t n = 0;
        for (const auto ticks : widths.values) {
            const double width = static_cast<double>(ticks) / ticksPerNs;
            histograms[ch]->Fill(width);
            const auto delta = width - mean;
            mean += delta / ++n;
            m2 += delta * (width - mean);
        }
        histogramHeadroom(*histograms[ch]);
        if (full) {
            summary << ch << '\t' << options.qtcSource << '\t' << widths.leading << '\t' << widths.trailing << '\t'
                    << n << '\t' << widths.zeroTot << '\t' << widths.orphanLead << '\t' << widths.orphanTrail << '\t'
                    << widths.tooWide << '\t';
            if (n) summary << mean << '\t' << std::sqrt(std::max(0.0L, m2 / n));
            else summary << '\t';
            summary << '\t' << histograms[ch]->GetBinContent(0) << '\t' << histograms[ch]->GetBinContent(options.bins + 1) << '\n';
        }
        total += n;
        std::ostringstream annotation;
        if (n) annotation << "N=" << n << ", mean=" << std::fixed << std::setprecision(2) << mean << " ns";
        else if (!widths.leading && !widths.trailing) annotation << "No hits";
        else annotation << "No valid pulse widths";
        notes[ch] = annotation.str();
    }
    if (full) {
        details.close();
        summary.close();
        const auto description = "QTC pulse width in ns, source=" + options.qtcSource
            + (options.qtcSource == "tot" ? "; leading packed TOT converted to ns; zero TOT excluded; no charge calibration"
                                          : "; same-channel trailing minus latest preceding leading; one-to-one; no charge calibration");
        writeRoot(output.file(options.board.name + "_qtc.root"), histograms, description);
    }
    std::ostringstream caption;
    caption << (options.qtcSource == "tot" ? (options.board.name == "hr" ? "HR packed TOT / 1024; zero TOT excluded" : "LR packed TOT in ns; zero TOT excluded") : "Same-channel trailing - leading; one-to-one pairing")
            << "; maximum width=" << static_cast<double>(options.maxWidth) / ticksPerNs << " ns";
    drawGrid(histograms, notes, title + ": QTC pulse-width distributions", caption.str(), options.board.name + "_qtc", output, options.selection, true);
    std::cout << "QTC: " << total << " valid pulse widths (source=" << options.qtcSource << ")\n";
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: plot_rate_qtc RUN [--output-dir DIR] OPTIONS\n"
                     "   or: plot_rate_qtc AMANEQ.root OUTPUT_DIR OPTIONS\n"
                     "OPTIONS: [--tdc hr|lr] [--ch CH[,CH...]] [--mode both|rate|qtc]"
                     " [--bin-width-s 1] [--bins 200] [--qtc-source tot|edges]"
                     " [--max-width-ns 4000] [--x-min X --x-max Y] [--time-min-s X --time-max-s Y]\n"
                     "For both: [--rate-hist-min-hz X --rate-hist-max-hz Y] [--qtc-hist-min-ns X --qtc-hist-max-ns Y]\n"
                     "--bins controls distribution bins; --bin-width-s controls time bins. --x-* units: rate=Hz, qtc=ns.\n"
                     "Default output: output/<6-digit-run>/<hr|lr>_all/<rate_qtc|rate|qtc>/.\n"
                     "--ch updates only the selected channel detail plots (0-31, repeatable).\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, false);
        const auto options = parse(paths.arguments);
        const auto data = readTdc(paths.amaneq, options.board, options.selection);
        const auto destination = paths.destination(options.board.name + "_all/" + (options.mode == "both" ? "rate_qtc" : options.mode));
        OutputDirectory output(destination, true);
        if (!options.selection.detailsOnly()) {
            auto info = table(output.file("analysis_info.tsv"));
            info << "key\tvalue\ninput\t" << std::filesystem::absolute(paths.amaneq).string() << "\ntdc\t" << options.board.name << "\nchannel_count\t" << options.selection.channels().size()
                 << "\nselection\t" << options.selection.suffix()
                 << "\nfield_tick_ns\t" << static_cast<double>(options.board.fieldTicks) / ticksPerNs
                 << "\nmode\t" << options.mode
                 << "\nfem_id\t0x" << std::hex << data.fem << std::dec << "\nfirst_hbf\t" << *data.frames.begin()
                 << "\nlast_hbf\t" << *data.frames.rbegin() << "\nrecorded_hbf_count\t" << data.frames.size()
                 << "\nhbf_span_count\t" << static_cast<Time>(*data.frames.rbegin()) - *data.frames.begin() + 1
                 << "\nduration_s\t" << static_cast<double>((data.end - data.start) / ticksPerSecond)
                 << "\nbin_width_s\t" << static_cast<double>(options.binWidth / ticksPerSecond)
                 << "\nqtc_source\t" << options.qtcSource << "\nmax_width_ns\t" << static_cast<double>(options.maxWidth) / ticksPerNs << '\n';
            info << "bins\t" << options.bins << "\nrate_hist_min_hz\t" << options.rateMin << "\nrate_hist_max_hz\t";
            if (options.rateMax) info << *options.rateMax; else info << "auto";
            info << "\nqtc_hist_min_ns\t" << options.qtcMin << "\nqtc_hist_max_ns\t";
            if (options.histMax) info << *options.histMax; else info << "auto";
            info << "\ntime_min_s\t";
            if (options.timeRange.minimum) info << *options.timeRange.minimum; else info << "auto";
            info << "\ntime_max_s\t";
            if (options.timeRange.maximum) info << *options.timeRange.maximum; else info << "auto";
            info << '\n';
            info.close();
        }
        gROOT->SetBatch(true);
        TH1::StatOverflows(true);
        const auto title = paths.amaneq.stem().string() + ": " + options.board.description();
        if (options.mode != "qtc") makeRate(data, options, title, output);
        if (options.mode != "rate") makeQtc(data, options, title, output);
        output.publish();
        std::cout << "HBF observation span: " << static_cast<double>((data.end - data.start) / ticksPerSecond)
                  << " s; recorded HBFs: " << data.frames.size() << "\nOutput: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_rate_qtc: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
