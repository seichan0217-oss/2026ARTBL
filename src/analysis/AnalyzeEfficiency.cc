#include "common/HistogramLegend.h"
#include "Arguments.h"
#include "OutputDirectory.h"
#include "RootInput.h"

#include <TH1D.h>
#include <TCanvas.h>
#include <TROOT.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <string_view>
#include <vector>

namespace {
using Count = ULong64_t;
constexpr std::array<unsigned, 4> adcChannels{1, 2, 5, 6};
using Cuts = std::array<unsigned, adcChannels.size()>;
struct Channel {
    std::string source;
    unsigned channel;
    Count matched = 0;
};

void analyze(const std::filesystem::path& input, const OutputDirectory& destination, Long64_t adcLookbackNs, const Cuts& cuts)
{
    RootInput source(input, {"hr_has_hit", "lr_entry", "rayraw_has_match", "rayraw_dt_ns", "adc_ch", "adc"}, "events");
    if (!source.tree()->GetBranch("adc_time_l0_ns") || !source.tree()->GetBranch("l0_has_hit")) {
        source.fail("missing LR ch2 L0 or ADC time branches; rebuild physical events with the current build_events");
    }
    auto& file = *source.tree()->GetCurrentFile();
    auto* config = file.Get<TTree>("build_config");
    auto* map = file.Get<TTree>("channel_map");
    if (!config || config->GetEntries() != 1 || !map) source.fail("missing physical event metadata");
    std::string rayrawInput;
    Long64_t lookback = 0;
    Double_t sampleRateMHz = 0, timestampOffsetNs = 0;
    {
        TTreeReader reader(config);
        TTreeReaderValue<std::string> path(reader, "rayraw_input");
        TTreeReaderValue<Long64_t> window(reader, "rayraw_lookback_ns");
        TTreeReaderValue<Double_t> rate(reader, "adc_sample_rate_mhz"), offset(reader, "adc_timestamp_offset_ns");
        TTreeReaderValue<std::string> reference(reader, "adc_time_reference");
        if (!reader.Next()) source.fail("cannot read build_config");
        rayrawInput = *path;
        lookback = *window;
        sampleRateMHz = *rate;
        timestampOffsetNs = *offset;
        if (*reference != "LR ch2") source.fail("ADC time reference must be LR ch2; rebuild physical events");
        if (!std::isfinite(sampleRateMHz) || sampleRateMHz <= 0
            || !std::isfinite(timestampOffsetNs)) source.fail("invalid ADC time metadata");
        if (lookback < 0) source.fail("invalid RAYRAW lookback");
        if (reader.Next()) source.fail("multiple build configurations");
        source.checkEnd(reader);
    }
    std::vector<Channel> channels;
    std::set<std::pair<std::string, unsigned>> seen;
    {
        TTreeReader reader(map);
        TTreeReaderValue<std::string> board(reader, "source");
        TTreeReaderValue<UInt_t> ch(reader, "channel");
        while (reader.Next()) {
            if (*board != "hr" && *board != "lr") continue;
            if (!seen.emplace(*board, *ch).second) source.fail("duplicate channel_map entry");
            channels.push_back({*board, *ch});
        }
        source.checkEnd(reader);
    }
    if (!seen.count({"hr", 8}) || !seen.count({"lr", 0}) || !seen.count({"lr", 1})) {
        source.fail("physical trigger channels missing in channel_map");
    }

    Count references = 0, rayrawMatched = 0, l0Matched = 0;
    std::array<Count, adcChannels.size()> adcMatched{}, adcWindowEvents{}, adcSelectedSamples{};
    TTreeReader reader(source.tree());
    TTreeReaderArray<Bool_t> hr(reader, "hr_has_hit");
    TTreeReaderArray<Long64_t> lrEntry(reader, "lr_entry");
    TTreeReaderValue<Bool_t> rayraw(reader, "rayraw_has_match"), l0(reader, "l0_has_hit");
    TTreeReaderValue<Double_t> dt(reader, "rayraw_dt_ns");
    TTreeReaderArray<UInt_t> adcCh(reader, "adc_ch"), adc(reader, "adc");
    TTreeReaderArray<Double_t> adcTime(reader, "adc_time_l0_ns");
    while (reader.Next()) {
        if (hr.GetSize() != 19 || lrEntry.GetSize() != 3
            || adc.GetSize() != adcCh.GetSize() || adc.GetSize() != adcTime.GetSize()) {
            source.fail("inconsistent physical event arrays");
        }
        if (!hr[8] || lrEntry[0] < 0 || lrEntry[1] < 0) source.fail("missing physical trigger hit");
        if (*l0 != (lrEntry[2] >= 0)) source.fail("inconsistent L0 match flag");
        ++references;
        l0Matched += *l0;
        for (auto& ch : channels) {
            if (ch.source == "hr") {
                if (ch.channel >= hr.GetSize()) source.fail("invalid HR channel_map index");
                ch.matched += hr[ch.channel];
            } else {
                if (ch.channel >= lrEntry.GetSize()) source.fail("invalid LR channel_map index");
                ch.matched += lrEntry[ch.channel] >= 0;
            }
        }
        if (!*rayraw) continue;
        if (!std::isfinite(*dt) || *dt > 0 || *dt < -static_cast<double>(lookback)) {
            source.fail("RAYRAW match outside the saved past-only window");
        }
        ++rayrawMatched;
        if (!*l0) continue;
        std::array<int, adcChannels.size()> minima;
        minima.fill(-1);
        for (std::size_t sample = 0; sample < adc.GetSize(); ++sample) {
            if (adcCh[sample] >= 32 || adc[sample] > 1023 || !std::isfinite(adcTime[sample])) {
                source.fail("invalid ADC sample");
            }
            if (adcTime[sample] < -static_cast<double>(adcLookbackNs) || adcTime[sample] > 0) continue;
            for (std::size_t i = 0; i < adcChannels.size(); ++i) {
                if (adcCh[sample] != adcChannels[i]) continue;
                ++adcSelectedSamples[i];
                const auto value = static_cast<int>(adc[sample]);
                if (minima[i] < 0 || value < minima[i]) minima[i] = value;
            }
        }
        for (std::size_t i = 0; i < cuts.size(); ++i) {
            adcWindowEvents[i] += minima[i] >= 0;
            adcMatched[i] += minima[i] >= 0 && static_cast<unsigned>(minima[i]) < cuts[i];
        }
    }
    source.checkEnd(reader);

    std::ofstream table(destination.file("efficiency.tsv"));
    table.exceptions(std::ios::failbit | std::ios::badbit);
    table << "board\tchannel\tmatched_events\treference_events\tefficiency_percent\n" << std::setprecision(10);
    const auto row = [&](const std::string& board, const std::string& ch, Count matched) {
        const auto percent = references ? 100.0 * matched / references : 0.0;
        table << board << '\t' << ch << '\t' << matched << '\t' << references << '\t';
        if (references) table << percent << '\n';
        else table << "NA\n";
        return percent;
    };
    TFile output(destination.file("efficiency.root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("cannot create efficiency.root");
    const auto write = [](const TObject& object) {
        if (object.Write() <= 0) throw std::runtime_error(std::string("cannot write ") + object.GetName());
    };
    write(TNamed("event_definition", "physics"));
    write(TNamed("events_input", std::filesystem::absolute(input).c_str()));
    write(TNamed("rayraw_input", rayrawInput.c_str()));
    write(TParameter<Long64_t>("reference_events", references));
    write(TParameter<Long64_t>("rayraw_lookback_ns", lookback));
    write(TParameter<Long64_t>("adc_lookback_ns", adcLookbackNs));
    write(TNamed("adc_time_reference", "LR ch2"));
    write(TParameter<Long64_t>("l0_matched_events", l0Matched));
    write(TParameter<Double_t>("adc_sample_rate_mhz", sampleRateMHz));
    write(TParameter<Double_t>("adc_timestamp_offset_ns", timestampOffsetNs));
    for (std::size_t i = 0; i < cuts.size(); ++i) {
        write(TParameter<int>(("adc_cut_ch" + std::to_string(adcChannels[i])).c_str(), cuts[i]));
    }
    const auto draw = [&](TH1D& histogram) {
        histogram.SetStats(false);
        histogram.SetMinimum(0);
        histogram.SetMaximum(105);
        histogram.SetMarkerStyle(20);
        for (int bin = 1; bin <= histogram.GetNbinsX(); ++bin) {
            const double fraction = histogram.GetBinContent(bin) / 100.0;
            histogram.SetBinError(bin, references ? 100 * std::sqrt(fraction * (1 - fraction) / references) : 0);
        }
        TCanvas canvas("physics_efficiency", "Physics event efficiency", 1100, 650);
        histogram.Draw("E1");
        for (const auto* extension : {".png", ".pdf"}) {
            const auto path = destination.file(std::string(histogram.GetName()) + extension);
            saveHistogramCanvas(canvas, path.c_str());
            if (!std::filesystem::is_regular_file(path) || !std::filesystem::file_size(path)) {
                throw std::runtime_error("cannot save efficiency plot " + path.string());
            }
        }
    };
    for (const auto& board : {std::string("hr"), std::string("lr")}) {
        std::vector<const Channel*> selected;
        for (const auto& ch : channels) if (ch.source == board) selected.push_back(&ch);
        if (selected.empty()) continue;
        TH1D plot((board + "_efficiency").c_str(), ";Physical channel;Efficiency [%]",
                  selected.size(), 0, selected.size());
        plot.SetDirectory(nullptr);
        for (std::size_t i = 0; i < selected.size(); ++i) {
            const auto ch = std::to_string(selected[i]->channel);
            plot.GetXaxis()->SetBinLabel(i + 1, ch.c_str());
            plot.SetBinContent(i + 1, row(board == "hr" ? "HR" : "LR", ch, selected[i]->matched));
        }
        draw(plot);
        write(plot);
    }
    TH1D plot("rayraw_efficiency", ";RAYRAW signal;Efficiency [%]", cuts.size() + 1, 0, cuts.size() + 1);
    plot.SetDirectory(nullptr);
    plot.GetXaxis()->SetBinLabel(1, "timestamp");
    plot.SetBinContent(1, row("rayraw", "-", rayrawMatched));
    for (std::size_t i = 0; i < cuts.size(); ++i) {
        const auto ch = std::to_string(adcChannels[i]);
        plot.GetXaxis()->SetBinLabel(i + 2, ("ch" + ch).c_str());
        plot.SetBinContent(i + 2, row("rayraw", ch, adcMatched[i]));
    }
    draw(plot);
    write(plot);
    std::ofstream selection(destination.file("adc_selection.tsv"));
    selection.exceptions(std::ios::failbit | std::ios::badbit);
    selection << "channel\tselected_samples\twindow_events\tpassed_events\treference_events\n";
    for (std::size_t i = 0; i < adcChannels.size(); ++i) {
        selection << adcChannels[i] << '\t' << adcSelectedSamples[i] << '\t' << adcWindowEvents[i]
                  << '\t' << adcMatched[i] << '\t' << references << '\n';
    }
    selection.close();
    table.close();
    output.Close();
    if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot save efficiency.root");
    std::cout << "Efficiency reference events (physics): " << references << '\n';
}
}

int main(int argc, char** argv)
{
    if (argc != 8) {
        std::cout << "Usage: analyze_efficiency EVENTS.root OUT_DIR ADC_LOOKBACK_NS CUT_CH1 CUT_CH2 CUT_CH5 CUT_CH6\n";
        return argc == 2 && std::string_view(argv[1]) == "--help" ? 0 : 1;
    }
    try {
        const auto lookback = parseUnsigned(argv[3], 1000000000, "ADC lookback in ns");
        Cuts cuts{};
        for (std::size_t i = 0; i < cuts.size(); ++i) cuts[i] = parseUnsigned(argv[4 + i], 32768, "ADC threshold");
        OutputDirectory output(argv[2], true);
        gROOT->SetBatch(true);
        analyze(argv[1], output, lookback, cuts);
        output.publish();
    } catch (const std::exception& error) {
        std::cerr << "analyze_efficiency: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
