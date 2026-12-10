#include "DetailedPlot.h"
#include "RayrawAdcExtrema.h"
#include "TdcBoard.h"
#include "TdcChannelSelection.h"
#include "TimestampCommandPaths.h"

#include <TH1D.h>
#include <TPad.h>
#include <TROOT.h>
#include <TTreeReaderValue.h>

#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <optional>

namespace {
constexpr auto channelCount = RayrawAdcExtrema::channelCount;
enum class Mode { all, matched, both, mcppmt };
enum class AdcQuantity { minimum, maximum, peakSum };
constexpr Time defaultCoincidenceWindowNs = 100;

// TH1D::GetMean() from the run 1046 all-event minimum ADC histograms.
constexpr std::array<std::optional<double>, channelCount> defaultPedestals{
    std::nullopt, 503.81755081804658, 500.43810940340438, std::nullopt,
    std::nullopt, 503.88696083292018, 498.7256651793092
};

struct Options {
    Mode mode = Mode::all;
    int bins = 1024;
    PlotRange range;
    TimestampOptions timing;
    Time coincidenceWindowNs = defaultCoincidenceWindowNs;
    std::filesystem::path rayrawRoot;
    TdcChannelSelection adcChannels;
    bool subtractPedestal = false;
    std::optional<unsigned> peakSumPoints;
    AdcPeakWindowOptions adcWindow;
};

Options parse(const std::vector<char*>& arguments)
{
    Options options;
    std::vector<char*> timing;
    std::optional<Time> windowNs, coincidenceWindowNs;
    for (std::size_t i = 0; i < arguments.size(); ++i) {
        const std::string_view name = arguments[i];
        if(AdcPeakWindowOptions::recognizes(name)){if(++i==arguments.size())throw std::runtime_error("missing ADC window option value");options.adcWindow.consume(name,arguments[i]);continue;}
        if (name == "--subtract-pedestal") {
            options.subtractPedestal = true;
            continue;
        }
        if (name == "--peak-sum") {
            if (!options.peakSumPoints) options.peakSumPoints = RayrawPeakSums::defaultPoints;
            continue;
        }
        if (name == "--peak-sum-points") {
            if (++i == arguments.size()) throw std::runtime_error("missing value for --peak-sum-points");
            options.peakSumPoints = RayrawPeakSums::parsePoints(arguments[i]);
            continue;
        }
        if (name != "--mode" && name != "--bins" && name != "--x-min" && name != "--x-max" && name != "--ch"
            && name != "--window-ns" && name != "--coincidence-window-ns"
            && name != "--lr-coincidence-window-ns" && name != "--rayraw-root") {
            timing.push_back(arguments[i]);
            continue;
        }
        if (++i == arguments.size()) throw std::runtime_error("missing value for " + std::string(name));
        const auto* value = arguments[i];
        if (name == "--mode") {
            const std::string_view mode = value;
            if (mode == "all") options.mode = Mode::all;
            else if (mode == "matched") options.mode = Mode::matched;
            else if (mode == "both") options.mode = Mode::both;
            else if (mode == "mcppmt") options.mode = Mode::mcppmt;
            else throw std::runtime_error("--mode must be all, matched, both, or mcppmt");
        } else if (name == "--ch") options.adcChannels.add(value);
        else if (name == "--window-ns") windowNs = parseUnsigned(value, std::numeric_limits<Time>::max() / ticksPerNs, "RAYRAW window in ns");
        else if (name == "--coincidence-window-ns" || name == "--lr-coincidence-window-ns") {
            coincidenceWindowNs = parseUnsigned(value, std::numeric_limits<Time>::max() / ticksPerNs, "coincidence window in ns");
        } else if (name == "--rayraw-root") options.rayrawRoot = value;
        else if (name == "--bins") {
            options.bins = parseUnsigned(value, 1000000, "bins");
            if (!options.bins) throw std::runtime_error("--bins must be positive");
        } else if (name == "--x-min") options.range.minimum = plotNumber(value, "x minimum");
        else options.range.maximum = plotNumber(value, "x maximum");
    }
    options.range.validate("ADC range");
    if (options.subtractPedestal) {
        for (const auto ch : options.adcChannels.requested) {
            if (!defaultPedestals[ch]) throw std::runtime_error("default pedestals are available for ch1, ch2, ch5, and ch6");
        }
    }
    if (options.mode == Mode::both || options.mode == Mode::matched) {
        options.timing = parseTimestampOptions(static_cast<int>(timing.size()), timing.data(), 0, false);
    } else if (!timing.empty()) {
        throw std::runtime_error("--hr and --lr require --mode matched or both");
    }
    if (options.mode == Mode::all && windowNs) throw std::runtime_error("--window-ns requires a matching mode");
    if (options.mode != Mode::mcppmt && coincidenceWindowNs) {
        throw std::runtime_error("--coincidence-window-ns requires --mode mcppmt");
    }
    options.timing.windowNs = windowNs.value_or(defaultWindowNs);
    options.coincidenceWindowNs = coincidenceWindowNs.value_or(defaultCoincidenceWindowNs);
    options.adcWindow.validate();
    return options;
}

void matchMcppmt(const TimestampCommandPaths& paths, const Options& options, std::vector<bool>& selected)
{
    AmaneqChannelSelection selection;
    selection[lr] = AmaneqBoardChannels{TdcBoard::parse("lr").fem, {0, 1}};
    selection[hr] = AmaneqBoardChannels{TdcBoard::parse("hr").fem, {8}};
    const auto amaneq = readAmaneqChannels(paths.amaneq, selection, true);
    const auto window = options.coincidenceWindowNs * ticksPerNs;
    auto coincidences = findMcppmtCoincidences(amaneq, window);
    const auto midpoint = [](const McppmtCoincidence& coincidence) { return coincidence.lrMidpoint; };
    std::sort(coincidences.begin(), coincidences.end(), [&](const auto& a, const auto& b) {
        return midpoint(a) < midpoint(b);
    });
    TimeSeries times;
    times.firstFrame = amaneq.firstFrame;
    readRayrawTimes(paths.rayraw, times);
    const auto rayrawWindow = options.timing.windowNs * ticksPerNs;
    for (const auto& event : times.samples[rayraw]) {
        if (closestByTime(coincidences, event.time, rayrawWindow, midpoint)) {
            selected.at(event.entry) = true;
        }
    }
    std::cout << "MCP-PMT LR ch0/ch1 + HR ch8: " << coincidences.size() << " leading coincidences spanning at most "
              << options.coincidenceWindowNs << " ns | RAYRAW window +/-" << options.timing.windowNs << " ns\n";
}

class Distribution {
public:
    Distribution(std::string stem, std::string description, AdcQuantity quantity, std::string countCaption, const Options& options)
        : adcWindow_(options.adcWindow), stem_(std::move(stem)), description_(std::move(description)), countCaption_(std::move(countCaption)),
          quantity_(quantity), subtractPedestal_(options.subtractPedestal),
          zoomToData_((subtractPedestal_ || quantity_ == AdcQuantity::peakSum) && !options.range.minimum),
          points_(quantity_ == AdcQuantity::peakSum ? *options.peakSumPoints : 1)
    {
        if (subtractPedestal_) stem_ += "_pedestal_subtracted";
        std::string axis = quantity_ == AdcQuantity::peakSum ? std::to_string(points_) + "-sample sum at the minimum" :
            (quantity_ == AdcQuantity::maximum ? "Maximum" : "Minimum");
        if (subtractPedestal_) axis += points_ == 1 ? " ADC - pedestal (counts)" : " ADC - " + std::to_string(points_) + " x pedestal (counts)";
        else axis += " raw ADC (counts)";
        for (const auto ch : options.adcChannels.channels()) {
            if (subtractPedestal_ && !defaultPedestals[ch]) continue;
            channels_.push_back(ch);
            const auto label = "ch " + std::to_string(ch);
            auto histogram = std::make_unique<TH1D>((stem_ + "_ch" + std::to_string(ch)).c_str(),
                (label + ";" + axis + ";Events").c_str(), options.bins,
                options.range.minimum.value_or(-0.5 - offset(ch)), options.range.maximum.value_or(points_ * 1023 + 0.5 - offset(ch)));
            histogram->SetDirectory(nullptr);
            histogram->SetStats(false);
            histogram->SetLineColor(kBlue + 1);
            histogram->SetFillColor(kAzure - 9);
            histogram->StatOverflows(true);
            histograms_[ch] = std::move(histogram);
        }
    }

    void fill(const RayrawAdcExtrema::Values& values, const RayrawAdcExtrema::Values& available)
    {
        ++events_;
        for (const auto ch : channels_) {
            if (available[ch] != RayrawAdcExtrema::missing) histograms_[ch]->Fill(values[ch] - offset(ch));
        }
    }

    void writeOverview(const OutputDirectory& output) const
    {
        TFile root(output.file(stem_ + ".root").c_str(), "CREATE");
        if (root.IsZombie()) throw std::runtime_error("cannot create pulse height ROOT output");
        adcWindow_.writeMetadata();
        std::ofstream summary(output.file(stem_ + "_summary.tsv"));
        summary.exceptions(std::ios::failbit | std::ios::badbit);
        summary << "channel\tselected_events\tevents_with_samples\tmean_adc\tstd_dev_adc\tunderflow\toverflow";
        if (subtractPedestal_) summary << "\tpedestal_adc";
        if (quantity_ == AdcQuantity::peakSum) summary << "\tpeak_sum_points";
        summary << '\n' << std::setprecision(17);
        const auto count = channels_.size();
        const auto rows = tdcPlotRows(count);
        TCanvas canvas((stem_ + "_grid").c_str(), description_.c_str(), 1500, std::max(650u, rows * 260));
        TLegend legend(0.06, 0.95, 0.55, 0.99);
        TPad grid((stem_ + "_panels").c_str(), "Channel panels", 0, 0, 1, 0.95);
        TPad* panels = &canvas;
        if (!countCaption_.empty()) {
            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            legend.SetMargin(0.02);
            legend.SetTextSize(0.017);
            legend.AddEntry(static_cast<TObject*>(nullptr), eventsLabel().c_str(), "");
            legend.Draw();
            grid.Draw();
            panels = &grid;
        }
        panels->Divide(tdcPlotColumns(count), rows);
        int pad = 0;
        for (const auto ch : channels_) {
            auto& histogram = *histograms_[ch];
            histogramHeadroom(histogram);
            if (histogram.Write() <= 0) throw std::runtime_error("cannot write pulse height histogram");
            summary << ch << '\t' << events_ << '\t' << histogram.GetEntries() << '\t';
            if (histogram.GetEntries()) summary << histogram.GetMean() << '\t' << histogram.GetStdDev();
            else summary << '\t';
            summary << '\t' << histogram.GetBinContent(0) << '\t'
                    << histogram.GetBinContent(histogram.GetNbinsX() + 1);
            if (subtractPedestal_) summary << '\t' << pedestal(ch);
            if (quantity_ == AdcQuantity::peakSum) summary << '\t' << points_;
            summary << '\n';
            panels->cd(++pad)->SetGrid();
            applyDisplayRange(histogram);
            if (zoomToData_) histogramHeadroom(histogram);
            histogram.GetXaxis()->SetLabelSize(0.055);
            histogram.GetYaxis()->SetLabelSize(0.055);
            histogram.Draw("HIST");
        }
        if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("failed to write pulse height ROOT file");
        root.Close();
        summary.close();
        saveDetail(canvas, output, stem_);
        pad = 0;
        for (const auto ch : channels_) {
            auto& histogram = *histograms_[ch];
            // Nonempty bins have integer counts of at least one.
            histogram.SetMinimum(0.5);
            histogram.GetYaxis()->SetTitle("Events (log scale)");
            auto* channelPad = panels->cd(++pad);
            channelPad->SetLogy();
            channelPad->Modified();
        }
        saveDetail(canvas, output, stem_ + "_log");
        for (const auto ch : channels_) {
            histograms_[ch]->SetMinimum(0);
            histograms_[ch]->GetYaxis()->SetTitle("Events");
            if (zoomToData_) histograms_[ch]->GetXaxis()->SetRange(0, 0);
        }
    }

    void writeDetails(const OutputDirectory& output, const std::string& inputName) const
    {
        const std::string quantity = quantity_ == AdcQuantity::peakSum ? std::to_string(points_) + "-sample sum at the minimum" :
            (quantity_ == AdcQuantity::maximum ? "maximum" : "minimum");
        for (const auto ch : channels_) {
            auto& histogram = *histograms_[ch];
            const auto channel = "RAYRAW ch " + std::to_string(ch);
            const auto label = channel + " / " + description_ + " / ADC " + quantity;
            const auto legend = countCaption_.empty() ? label : channel + " / ADC " + quantity + " / " + eventsLabel();
            std::ostringstream stats;
            stats << "Input events: " << events_;
            if (histogram.GetEntries()) {
                stats << "  Mean: " << std::setprecision(6) << histogram.GetMean() << " ADC";
            }
            const std::string sample = subtractPedestal_ ? "pedestal-subtracted ADC " : "raw ADC ";
            std::vector<std::string> notes{"One " + sample + quantity + " per event and channel"};
            if (subtractPedestal_) {
                std::ostringstream calibration;
                calibration << "Pedestal (run 1046, all-event minimum ADC mean): " << std::setprecision(9) << pedestal(ch) << " ADC";
                if (quantity_ == AdcQuantity::peakSum) calibration << " per sample";
                notes.push_back(calibration.str());
            }
            notes.push_back(stats.str());
            applyDisplayRange(histogram);
            detailedHistogram(histogram, output, stem_ + "_ch" + std::to_string(ch) + "_detail",
                              inputName + ": " + label, legend, notes, "HIST", true);
            if (zoomToData_) histogram.GetXaxis()->SetRange(0, 0);
        }
        if (quantity_ == AdcQuantity::minimum) std::cout << description_ << ": " << events_ << " events\n";
    }

private:
    double pedestal(unsigned ch) const { return subtractPedestal_ ? *defaultPedestals[ch] : 0.0; }
    double offset(unsigned ch) const { return points_ * pedestal(ch); }

    void applyDisplayRange(TH1D& histogram) const
    {
        if (!zoomToData_) return;
        const int first = histogram.FindFirstBinAbove();
        if (first < 1) return;
        const int last = histogram.FindLastBinAbove();
        auto& axis = *histogram.GetXaxis();
        const int padding = std::max(2, (last - first) / 20);
        const int low = subtractPedestal_ ? std::min(first, axis.FindFixBin(0.0)) : first;
        const int high = subtractPedestal_ ? std::max(last, axis.FindFixBin(0.0)) : last;
        axis.SetRange(std::max(1, low - padding), std::min(histogram.GetNbinsX(), high + padding));
    }

    std::string eventsLabel() const { return countCaption_ + " = " + std::to_string(events_); }

    AdcPeakWindowOptions adcWindow_;
    std::string stem_, description_, countCaption_;
    AdcQuantity quantity_;
    bool subtractPedestal_, zoomToData_;
    unsigned points_;
    std::vector<unsigned> channels_;
    std::uint64_t events_ = 0;
    std::array<std::unique_ptr<TH1D>, channelCount> histograms_;
};

struct EventDistributions {
    Distribution minimum, maximum;
    std::optional<Distribution> peakSum;

    EventDistributions(const std::string& sampleName, const std::string& description, const Options& options,
                       const std::string& countCaption = "")
        : minimum("pulse_height_" + sampleName, description, AdcQuantity::minimum, countCaption, options),
          maximum("pulse_height_max_" + sampleName, description, AdcQuantity::maximum, countCaption, options)
    {
        if (options.peakSumPoints) peakSum.emplace("pulse_height_peak_sum_" + sampleName, description,
                                                   AdcQuantity::peakSum, countCaption, options);
    }

    void fill(const RayrawAdcExtrema& extrema, const std::optional<RayrawAdcExtrema::Values>& sums)
    {
        minimum.fill(extrema.minima, extrema.minima);
        maximum.fill(extrema.maxima, extrema.minima);
        if (peakSum) peakSum->fill(*sums, *sums);
    }
};
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: plot_rayraw_pulse_height RUN [--mode all|matched|both|mcppmt] [--hr CH] [--lr CH]\n"
                     "       [--ch CH[,CH...]] [--window-ns 10000] [--bins 1024] [--x-min ADC --x-max ADC] [--output-dir DIR]\n"
                     "   or: plot_rayraw_pulse_height AMANEQ.root RAYRAW.root OUTPUT_DIR [OPTIONS]\n"
                     "       [--coincidence-window-ns 100] [--rayraw-root FILE] [--subtract-pedestal]\n"
                     "       [--peak-sum] [--peak-sum-points N] [--adc-window-start-ns 250 --adc-window-end-ns 410]\n"
                     "Default: all events. Matched/both requires --hr or --lr.\n"
                     "mcppmt requires LR ch0, LR ch1 and HR ch8 leading hits within one coincidence window.\n"
                     "It uses the mean of the selected LR ch0/ch1 times for RAYRAW matching.\n"
                     "Each distribution uses raw ADC minima and maxima per event and channel.\n"
                     "--peak-sum saves the ADC sum around the minimum under peak_sum/. Default 7 samples.\n"
                     "--peak-sum-points N enables the sum with an odd total sample count, including the minimum.\n"
                     "--subtract-pedestal subtracts the run 1046 reference means for ch1, ch2, ch5, and ch6.\n"
                     "In this mode --x-min/--x-max are in pedestal-subtracted ADC counts.\n"
                     "--ch updates only the selected RAYRAW ADC channel detail plots (0-31, repeatable).\n"
                     "Plots are saved with linear and logarithmic y axes.\n"
                     "Output: output/<run>/rayraw_pulse_height/\n";
        return help ? 0 : 1;
    }
    try {
        auto paths = parseTimestampCommandPaths(argc, argv, true);
        const auto options = parse(paths.arguments);
        if (!options.rayrawRoot.empty()) paths.rayraw = options.rayrawRoot;
        RootInput input(paths.rayraw, {"adc_ch", "adc"});
        const auto entries = input.tree()->GetEntries();
        std::vector<bool> matchedEntries;
        if (options.mode != Mode::all) {
            matchedEntries.resize(entries);
            if (options.mode == Mode::mcppmt) {
                matchMcppmt(paths, options, matchedEntries);
            } else {
                auto series = readAmaneqTimes(paths.amaneq, options.timing);
                readRayrawTimes(paths.rayraw, series);
                for (const auto& match : matchTimes(series, options.timing.windowNs * ticksPerNs)) {
                    if (match.hits[hr] || match.hits[lr]) matchedEntries.at(match.ray->entry) = true;
                }
            }
        }
        std::optional<EventDistributions> all, matched;
        if (options.mode == Mode::all || options.mode == Mode::both) all.emplace("all", "All events", options, "Total events");
        if (options.mode == Mode::mcppmt) matched.emplace("mcppmt", "MCP-PMT LR ch0/ch1 + HR ch8 + RAYRAW", options, "Selected events");
        else if (options.mode != Mode::all) matched.emplace("matched", "Timestamp-matched events", options);
        TTreeReader reader(input.tree());
        TTreeReaderValue<std::vector<UInt_t>> channels(reader, "adc_ch"), adc(reader, "adc");
        RayrawPeakSums peakSums(options.peakSumPoints.value_or(RayrawPeakSums::defaultPoints),options.adcWindow.selection());
        while (reader.Next()) {
            const bool isMatched = matched && matchedEntries.at(reader.GetCurrentEntry());
            if (!all && !isMatched) continue;
            const RayrawAdcExtrema extrema(input, *channels, *adc,options.adcWindow.selection());
            std::optional<RayrawAdcExtrema::Values> sums;
            if (options.peakSumPoints) sums = peakSums.read(input, *channels, *adc);
            if (all) all->fill(extrema, sums);
            if (isMatched) matched->fill(extrema, sums);
        }
        input.checkEnd(reader);

        const auto destination = paths.destination("rayraw_pulse_height");
        OutputDirectory output(destination, true);
        const auto peakDestination = destination / "peak_sum";
        std::optional<OutputDirectory> peakOutput;
        if (options.peakSumPoints) peakOutput.emplace(peakDestination, true);
        gROOT->SetBatch(true);
        const auto title = "RAYRAW " + paths.amaneq.stem().string();
        const auto write = [&](const Distribution& distribution, const OutputDirectory& directory) {
            if (!options.adcChannels.detailsOnly()) distribution.writeOverview(directory);
            distribution.writeDetails(directory, title);
        };
        for (const auto* sample : {&all, &matched}) {
            if (!*sample) continue;
            write((*sample)->minimum, output);
            write((*sample)->maximum, output);
            if ((*sample)->peakSum) write(*(*sample)->peakSum, *peakOutput);
        }
        output.publish();
        if (peakOutput) {
            peakOutput->publish();
            std::cout << "Peak sum output: " << peakDestination.string() << '\n';
        }
        std::cout << "Output: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_rayraw_pulse_height: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
