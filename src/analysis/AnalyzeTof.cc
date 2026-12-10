#include "common/HistogramLegend.h"
#include "RayrawAdcExtrema.h"
#include "OutputDirectory.h"
#include <TROOT.h>

#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TString.h>
#include <TTreeReaderArray.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
void plotEvents(const char* input, std::array<std::string, 4> requested, bool legacy,
                const std::filesystem::path& directory,const AdcPeakWindowOptions& adcWindow)
{
    struct Axis {
        int bins;
        double min, max;
    };
    struct CutRange {
        std::optional<double> min, max;

        bool enabled() const { return min.has_value() || max.has_value(); }
        bool accepts(double value) const { return (!min || *min <= value) && (!max || value < *max); }
        TString label() const
        {
            if (min && max) return TString::Format("[%g, %g)", *min, *max);
            if (min) return TString::Format(">= %g", *min);
            if (max) return TString::Format("< %g", *max);
            return "off";
        }
    };
    struct AdcPreset {
        int adc;
        CutRange adcCut, qtcCut;
        Axis axis;
    };
    struct Pmt {
        std::optional<int> adc{}, tdc{}, qtc{};
        CutRange adcCut, qtcCut;
        Axis axis;
        bool useQtc = false;
        std::string tag;
    };
    // Edit these settings. ADC axes and cuts use the sum of adcPoints raw samples.
    // Cuts use {min, max}, with inclusive min and exclusive max. {} leaves a bound unset.
    const unsigned adcPoints = 7; // Positive odd number. 1 uses the minimum ADC sample.
    const std::vector<AdcPreset> presets{
        // ADC, ADC cut,    QTC cut, ADC axis {bins, min, max}
        {   13, {3350, 3450}, {},      {100, 2000, 3600}}, // ToF 1st 50 mm, side 1
        {   14, {3350, 3450}, {},      {100, 1800, 3600}},  // ToF 1st 50 mm, side 2
        {   22, {3350, 3450}, {},      {100, 1800, 3600}},
        {   25, {3350, 3450}, {},      {100, 1800, 3600}}
    };
    const std::map<int, CutRange> qtcCuts{
        // {18, {200, 240}}
    };
    const std::array legacyTiming{0, 1, 8}; // HR channels for the numeric ADC form
    const Axis tofAxis{100, -5, 5};   // ns
    const Axis tdcAxis{100, -5, 5};   // ns from HR ch8, with channel offset correction
    const double tdcFitHalfWidth = 0.8; // ns on each side of the most populated bin
    const Axis qtcAxis{120, 0, 240};   // ns, includes zero QTC

    if (adcPoints % 2 == 0 || adcPoints > RayrawPeakSums::maxPoints) {
        throw std::runtime_error("adcPoints must be a positive odd number within the ADC sum range");
    }
    const auto checkAxis = [](const Axis& axis) {
        if (axis.bins <= 0 || !(axis.min < axis.max)) throw std::runtime_error("invalid histogram axis");
    };
    const auto checkHr = [](int ch) {
        if (ch < 0 || ch >= 19) throw std::runtime_error("HR channels must be in 0-18");
    };
    if (legacy) for (const auto ch : legacyTiming) checkHr(ch);
    for (const auto& axis : {tofAxis, tdcAxis, qtcAxis}) checkAxis(axis);
    if (!std::isfinite(tdcFitHalfWidth) || tdcFitHalfWidth <= 0) {
        throw std::runtime_error("tdcFitHalfWidth must be positive");
    }

    const std::array<const char*, 4> roles{"start1", "start2", "stop1", "stop2"};
    for (std::size_t i = 0; i < 2; ++i) {
        if (!requested[i].empty()) continue;
        if (i >= presets.size()) throw std::runtime_error(std::string("specify ") + roles[i] + " with adc:CH or qtc:CH");
        requested[i] = "adc:" + std::to_string(presets[i].adc);
    }
    const std::size_t pmtCount = legacy ? 2 : requested[3].empty() ? 3 : 4;

    RootInput source(input, {"adc_ch", "adc", "hr_has_hit", "hr_dt_ns", "hr_qtc_ns"}, "events");
    auto* channelMap = source.tree()->GetCurrentFile()->Get<TTree>("channel_map");
    if (!channelMap) source.fail("missing channel_map for ADC-to-HR mapping");
    TTreeReader wiring(channelMap);
    TTreeReaderValue<std::string> board(wiring, "source"), detector(wiring, "detector");
    TTreeReaderValue<UInt_t> channel(wiring, "channel");
    std::map<int, std::string> adcNames;
    std::map<std::string, int> hrChannels;
    while (wiring.Next()) {
        if (*board == "rayraw" && !adcNames.emplace(*channel, *detector).second) {
            source.fail("duplicate RAYRAW channel in channel_map");
        }
        if (*board == "hr" && !hrChannels.emplace(*detector, *channel).second) {
            source.fail("duplicate HR detector name in channel_map");
        }
    }
    source.checkEnd(wiring);

    const auto lookupHr = [&](const std::string& name) -> std::optional<int> {
        const auto it = hrChannels.find(name);
        if (it == hrChannels.end()) return {};
        checkHr(it->second);
        return it->second;
    };
    const auto hrLabel = [](const std::optional<int>& hr) {
        return hr ? "HR ch" + std::to_string(*hr) : std::string("unassigned");
    };
    std::array<Pmt, 4> pmts{};
    for (std::size_t i = 0; i < pmtCount; ++i) {
        auto& pmt = pmts[i];
        const std::string_view spec = requested[i];
        std::string name;
        pmt.useQtc = spec.substr(0, 4) == "qtc:";
        if (pmt.useQtc) {
            pmt.qtc = parseUnsigned(spec.substr(4), 18, "HR QTC channel");
            const auto wiringEntry = std::find_if(hrChannels.begin(), hrChannels.end(), [&](const auto& entry) {
                return entry.second == *pmt.qtc && entry.first.compare(0, 3, "qt_") == 0;
            });
            if (wiringEntry == hrChannels.end()) source.fail(requested[i] + " is absent from channel_map");
            name = wiringEntry->first.substr(3);
            const auto adcEntry = std::find_if(adcNames.begin(), adcNames.end(),
                                               [&](const auto& entry) { return entry.second == name; });
            if (adcEntry != adcNames.end()) pmt.adc = adcEntry->first;
            pmt.tag = "qtc" + std::to_string(*pmt.qtc);
        } else if (spec.substr(0, 4) == "adc:") {
            pmt.adc = parseUnsigned(spec.substr(4), 31, "RAYRAW ADC channel");
            const auto adcEntry = adcNames.find(*pmt.adc);
            if (adcEntry == adcNames.end()) source.fail(requested[i] + " is absent from channel_map");
            name = adcEntry->second;
            pmt.qtc = lookupHr("qt_" + name);
            pmt.tag = "adc" + std::to_string(*pmt.adc);
        } else {
            throw std::runtime_error(std::string(roles[i]) + " requires adc:CH or qtc:CH");
        }
        pmt.tdc = lookupHr(name);
        if (!legacy && !pmt.tdc) source.fail(requested[i] + " has no HR TDC channel for TOF");
        for (std::size_t previous = 0; previous < i; ++previous) {
            if ((pmt.adc && pmt.adc == pmts[previous].adc) || (pmt.tdc && pmt.tdc == pmts[previous].tdc)) {
                throw std::runtime_error("select a different PMT for " + std::string(roles[i]));
            }
        }
        pmt.axis = {256, 0, 1023.0 * adcPoints + 1};
        const auto preset = std::find_if(presets.begin(), presets.end(),
                                         [&](const auto& entry) { return pmt.adc && entry.adc == *pmt.adc; });
        if (preset != presets.end()) {
            pmt.axis = preset->axis;
            pmt.adcCut = preset->adcCut;
            pmt.qtcCut = preset->qtcCut;
        }
        if (pmt.qtc) {
            const auto cut = qtcCuts.find(*pmt.qtc);
            if (cut != qtcCuts.end()) pmt.qtcCut = cut->second;
        } else if (pmt.qtcCut.enabled()) {
            source.fail(requested[i] + " has a QTC cut but no HR QTC channel");
        }
        checkAxis(pmt.axis);
        for (const auto& cut : {pmt.adcCut, pmt.qtcCut}) {
            if (cut.min && cut.max && !(*cut.min < *cut.max)) {
                throw std::runtime_error("cut min must be smaller than cut max");
            }
        }
        std::cout << (legacy ? "ADC selection" : roles[i]) << " " << requested[i] << " (" << name
                  << ") -> ADC " << (pmt.adc ? std::to_string(*pmt.adc) : "unassigned")
                  << ", TDC " << hrLabel(pmt.tdc) << ", QTC " << hrLabel(pmt.qtc) << '\n';
    }
    TTreeReader reader(source.tree());
    TTreeReaderValue<std::vector<UInt_t>> adcChannels(reader, "adc_ch"), adcSamples(reader, "adc");
    TTreeReaderArray<Bool_t> hasHit(reader, "hr_has_hit");
    TTreeReaderArray<Double_t> time(reader, "hr_dt_ns"), qtc(reader, "hr_qtc_ns");
    RayrawPeakSums peakSums(adcPoints,adcWindow.selection());

    OutputDirectory destination(directory, true);
    const auto selectionName = legacy
        ? "hr" + std::to_string(legacyTiming[0]) + "_hr" + std::to_string(legacyTiming[1]) +
              "_to_hr" + std::to_string(legacyTiming[2]) + "_" + pmts[0].tag + "_" + pmts[1].tag
        : "start_" + pmts[0].tag + "_" + pmts[1].tag + "_stop_" + pmts[2].tag +
              (pmtCount == 4 ? "_" + pmts[3].tag : "");
    const auto stem = destination.file(selectionName + "_sum" + std::to_string(adcPoints));
    const auto cutSuffix = legacy ? "both_cuts" : "all_cuts";
    TFile output((stem.string() + ".root").c_str(), "RECREATE");
    if (output.IsZombie()) throw std::runtime_error("cannot create histogram ROOT file");
    adcWindow.writeMetadata();

    struct Correlation {
        const char* key;
        const char* fileSuffix;
        const char* quantity;
        Axis axis;
        std::array<std::array<TH2D*, 2>, 4> plots{}; // PMT, then before/after all cuts.
    };
    Correlation tofAdc{"tof", "_correlation.png", "Corrected TOF", tofAxis};
    Correlation tdcAdc{"tdc", "_tdc_adc.png", "Corrected TDC relative to HR ch8", tdcAxis};
    Correlation qtcAdc{"qtc", "_qtc_adc.png", "QTC", qtcAxis};
    const std::array correlations{&tofAdc, &tdcAdc, &qtcAdc};
    for (auto* correlation : correlations) {
        const auto& y = correlation->axis;
        for (std::size_t i = 0; i < pmtCount; ++i) {
            const auto& side = pmts[i];
            if (!side.adc) continue;
            const auto& x = side.axis;
            TString quantity = correlation->quantity;
            if (correlation == &tdcAdc) {
                if (!side.tdc) continue;
                quantity += TString::Format(" (HR ch%d)", *side.tdc);
            }
            if (correlation == &qtcAdc) {
                if (!side.qtc) continue;
                quantity += TString::Format(" (HR ch%d)", *side.qtc);
            }
            for (int after = 0; after < 2; ++after) {
                const auto name = TString::Format("%s_adc_ch%d_%s", correlation->key, *side.adc,
                                                   after ? cutSuffix : "no_cut");
                const auto title = TString::Format("ADC ch%d vs %s, %s;ADC ch%d sum of %u samples [counts];%s [ns]",
                    *side.adc, quantity.Data(), after ? "all cuts" : "no cuts", *side.adc, adcPoints, quantity.Data());
                auto* hist = new TH2D(name, title, x.bins, x.min, x.max, y.bins, y.min, y.max);
                hist->SetStats(false);
                correlation->plots[i][after] = hist;
            }
        }
    }

    struct SignalHistograms {
        TString name;
        std::array<TH1D*, 2> hist{};
    };
    const auto bookSignal = [&](TString name, TString caption, const char* unit, const Axis& axis) {
        SignalHistograms signal{name};
        for (int after = 0; after < 2; ++after) {
            const auto key = name + "_" + (after ? cutSuffix : "no_cut");
            const auto title = TString::Format("%s, %s;%s;Events", caption.Data(), after ? "all cuts" : "no cuts", unit);
            signal.hist[after] = new TH1D(key, title, axis.bins, axis.min, axis.max);
            signal.hist[after]->SetStats(false);
            signal.hist[after]->SetLineWidth(2);
        }
        return signal;
    };
    std::array<SignalHistograms, 4> tdcSignals{};
    std::array<std::array<TH2D*, 2>, 4> stopQtcTof{};
    for (std::size_t i = 0; i < pmtCount; ++i) {
        const auto& pmt = pmts[i];
        if (pmt.tdc) {
            const auto name = legacy ? TString::Format("tdc_hr_ch%d_adc%d", *pmt.tdc, *pmt.adc)
                                    : TString::Format("%s_tdc_hr_ch%d", roles[i], *pmt.tdc);
            const auto title = legacy ? TString::Format("HR ch%d (ADC ch%d)", *pmt.tdc, *pmt.adc)
                                     : TString::Format("%s TDC HR ch%d", roles[i], *pmt.tdc);
            tdcSignals[i] = bookSignal(name, title, "Corrected TDC relative to HR ch8 [ns]", tdcAxis);
        }
        if (!legacy && i >= 2 && pmt.qtc) {
            for (int after = 0; after < 2; ++after) {
                const auto key = TString::Format("%s_qtc_tof_hr_ch%d_%s", roles[i], *pmt.qtc,
                                                  after ? cutSuffix : "no_cut");
                const auto title = TString::Format("%s QTC HR ch%d vs TOF, %s;QTC [ns];Corrected TOF [ns];Events",
                                                    roles[i], *pmt.qtc, after ? "all cuts" : "no cuts");
                auto* hist = new TH2D(key, title, qtcAxis.bins, qtcAxis.min, qtcAxis.max,
                                      tofAxis.bins, tofAxis.min, tofAxis.max);
                hist->SetStats(false);
                stopQtcTof[i][after] = hist;
            }
        }
    }

    struct TofPlot {
        TH1D* hist;
        TString label;
        int cutSlot; // -1 for no cuts, pmtCount for all configured cuts.
    };
    const std::array<int, 6> colors{kBlack, kBlue + 1, kRed + 1, kGreen + 2, kOrange + 7, kMagenta + 2};
    std::vector<TofPlot> distributions;
    const auto addTof = [&](const TString& name, const TString& label, int cutSlot, int color) {
        auto* hist = new TH1D(name, "TOF with ADC and QTC cuts;Corrected TOF [ns];Events",
                             tofAxis.bins, tofAxis.min, tofAxis.max);
        hist->SetStats(false);
        hist->SetLineColor(color);
        hist->SetLineWidth(2);
        distributions.push_back({hist, label, cutSlot});
    };
    addTof("tof_no_cut", "No cuts", -1, colors[0]);
    for (std::size_t i = 0; i < pmtCount; ++i) {
        const auto& pmt = pmts[i];
        if (!legacy && !pmt.adcCut.enabled() && !pmt.qtcCut.enabled()) continue;
        TString label = legacy ? "" : TString::Format("%s ", roles[i]);
        if (pmt.adc) label += TString::Format("ADC ch%d %s", *pmt.adc, pmt.adcCut.label().Data());
        if (pmt.qtcCut.enabled()) {
            if (pmt.adc) label += ", ";
            label += TString::Format("QTC ch%d %s", *pmt.qtc, pmt.qtcCut.label().Data());
        }
        const auto key = legacy ? TString::Format("tof_side%zu_cut", i + 1) : TString::Format("tof_%s_cut", roles[i]);
        addTof(key, label, static_cast<int>(i), colors[i + 1]);
    }
    addTof(legacy ? "tof_both_cuts" : "tof_all_cuts", legacy ? "Both sides cut" : "All cuts",
           static_cast<int>(pmtCount), colors.back());

    while (reader.Next()) {
        const auto sums = peakSums.read(source, *adcChannels, *adcSamples);
        std::array<UInt_t, 4> adc{};
        std::array<bool, 4> hasAdc{}, hasQtc{}, pass{};
        bool validInputs = true, passAll = true;
        for (std::size_t i = 0; i < pmtCount; ++i) {
            const auto& pmt = pmts[i];
            if (pmt.adc) adc[i] = sums[*pmt.adc];
            hasAdc[i] = pmt.adc && adc[i] != RayrawAdcExtrema::missing;
            hasQtc[i] = pmt.qtc && hasHit[*pmt.qtc];
            validInputs &= pmt.useQtc ? hasQtc[i] : hasAdc[i];
            pass[i] = (!pmt.adcCut.enabled() || (hasAdc[i] && pmt.adcCut.accepts(adc[i]))) &&
                      (!pmt.qtcCut.enabled() || (hasQtc[i] && pmt.qtcCut.accepts(qtc[*pmt.qtc])));
            passAll &= pass[i];
        }
        if (!validInputs) continue;

        bool hasTof;
        double tof = 0;
        if (legacy) {
            const auto [first, second, stop] = legacyTiming;
            hasTof = hasHit[first] && hasHit[second] && hasHit[stop];
            if (hasTof) tof = time[stop] - (time[first] + time[second]) / 2;
        } else {
            hasTof = std::all_of(pmts.begin(), pmts.begin() + pmtCount,
                                [&](const Pmt& pmt) { return hasHit[*pmt.tdc]; });
            if (hasTof) {
                const double start = (time[*pmts[0].tdc] + time[*pmts[1].tdc]) / 2;
                const double stop = pmtCount == 4 ? (time[*pmts[2].tdc] + time[*pmts[3].tdc]) / 2 : time[*pmts[2].tdc];
                tof = stop - start;
            }
        }
        if (hasTof) {
            for (const auto& plot : distributions) {
                const auto slot = plot.cutSlot;
                if (slot < 0 || (slot == static_cast<int>(pmtCount) ? passAll : pass[slot])) plot.hist->Fill(tof);
            }
        }
        for (std::size_t i = 0; i < pmtCount; ++i) {
            const auto& pmt = pmts[i];
            const auto fill = [&](const Correlation& correlation, double value) {
                if (!hasAdc[i]) return;
                correlation.plots[i][0]->Fill(adc[i], value);
                if (passAll) correlation.plots[i][1]->Fill(adc[i], value);
            };
            const auto fillSignal = [&](const SignalHistograms& signal, double value) {
                signal.hist[0]->Fill(value);
                if (passAll) signal.hist[1]->Fill(value);
            };
            if (hasTof) fill(tofAdc, tof);
            if (pmt.tdc && hasHit[*pmt.tdc]) {
                fill(tdcAdc, time[*pmt.tdc]);
                fillSignal(tdcSignals[i], time[*pmt.tdc]);
            }
            if (hasQtc[i]) {
                fill(qtcAdc, qtc[*pmt.qtc]);
                const auto& stopPlot = stopQtcTof[i];
                if (hasTof && stopPlot[0]) {
                    stopPlot[0]->Fill(qtc[*pmt.qtc], tof);
                    if (passAll) stopPlot[1]->Fill(qtc[*pmt.qtc], tof);
                }
            }
        }
    }
    source.checkEnd(reader);

    for (const auto* correlation : correlations) {
        const auto panels = std::count_if(correlation->plots.begin(), correlation->plots.end(),
                                          [](const auto& pair) { return pair[0] != nullptr; });
        if (panels == 0) continue;
        TCanvas canvas(TString::Format("event_%s_adc", correlation->key), "ADC correlations", 600 * panels, 850);
        canvas.Divide(panels, 2);
        int column = 0;
        for (std::size_t i = 0; i < pmtCount; ++i) {
            if (!correlation->plots[i][0]) continue;
            ++column;
            for (int after = 0; after < 2; ++after) {
                canvas.cd(column + panels * after);
                gPad->SetRightMargin(0.15);
                auto* hist = correlation->plots[i][after];
                const auto colorMax = correlation->plots[i][0]->GetMaximum();
                if (colorMax > 0) hist->SetMaximum(colorMax);
                hist->Draw("COLZ");
            }
        }
        saveHistogramCanvas(canvas, (stem.string() + correlation->fileSuffix).c_str());
    }

    for (std::size_t i = 2; i < pmtCount; ++i) {
        const auto& plots = stopQtcTof[i];
        if (!plots[0]) continue;
        const auto name = TString::Format("%s_qtc_hr_ch%d", roles[i], *pmts[i].qtc);
        TCanvas canvas(name, "Stop QTC vs TOF", 1200, 520);
        canvas.Divide(2, 1);
        const auto colorMax = std::max(1.0, plots[0]->GetMaximum());
        for (int after = 0; after < 2; ++after) {
            canvas.cd(after + 1);
            gPad->SetRightMargin(0.17);
            auto* hist = plots[after];
            hist->SetMinimum(0);
            hist->SetMaximum(colorMax);
            hist->GetZaxis()->SetTitleOffset(1.4);
            hist->Draw("COLZ");
        }
        saveHistogramCanvas(canvas, (stem.string() + "_" + name.Data() + ".png").c_str());
    }

    const auto fitTdc = [&](TH1D& hist) -> std::unique_ptr<TF1> {
        const double peak = hist.GetBinCenter(hist.GetMaximumBin());
        const double low = std::max(tdcAxis.min, peak - tdcFitHalfWidth);
        const double high = std::min(tdcAxis.max, peak + tdcFitHalfWidth);
        double entries = 0;
        int occupiedBins = 0;
        for (int bin = 1; bin <= hist.GetNbinsX(); ++bin) {
            const double center = hist.GetBinCenter(bin);
            if (center < low || center > high) continue;
            const double count = hist.GetBinContent(bin);
            entries += count;
            occupiedBins += count > 0;
        }
        if (entries < 10 || occupiedBins < 4) return {};

        auto fit = std::make_unique<TF1>(TString::Format("%s_gaus", hist.GetName()), "gaus", low, high);
        fit->SetParameters(hist.GetMaximum(), peak, (high - low) / 4);
        fit->SetParLimits(0, 0, 10 * entries);
        fit->SetParLimits(1, low, high);
        fit->SetParLimits(2, hist.GetBinWidth(1) / 2, high - low);
        const auto status = hist.Fit(fit.get(), "LQRSNB");
        artbl::plot::markLikelihoodFit(*fit);
        if (static_cast<int>(status) || !status.Get() || !status->IsValid() ||
            fit->GetNDF() <= 0 || !std::isfinite(fit->GetParameter(2))) return {};
        return fit;
    };
    const auto drawTdc = [&](const SignalHistograms& signal) {
        if (!signal.hist[0]) return;
        TCanvas canvas(signal.name, "TDC Gaussian fits", 1150, 520);
        canvas.Divide(2, 1);
        for (int after = 0; after < 2; ++after) {
            auto* hist = signal.hist[after];
            hist->SetMinimum(0);
            hist->SetMaximum(hist->GetMaximum() > 0 ? 1.2 * hist->GetMaximum() : 1);
            auto fit = fitTdc(*hist);

            canvas.cd(after + 1);
            hist->Draw("HIST");
            const auto* axis = hist->GetXaxis();
            const bool peakOnRight = hist->GetBinCenter(hist->GetMaximumBin()) >= (axis->GetXmin() + axis->GetXmax()) / 2;
            const double legendLeft = peakOnRight ? 0.13 : 0.51;
            TLegend legend(legendLeft, 0.68, legendLeft + 0.37, 0.88);
            legend.AddEntry(hist, TString::Format("TDC (%.0f events)", hist->GetEntries()), "l");
            if (fit) {
                fit->SetLineColor(kRed + 1);
                fit->SetLineWidth(2);
                auto* curve = fit->DrawCopy("SAME");
                legend.AddEntry(curve, TString::Format("Gaussian #mu = %.3f #pm %.3f ns",
                                                      fit->GetParameter(1), fit->GetParError(1)), "l");
                legend.AddEntry(static_cast<TObject*>(nullptr), TString::Format("#sigma = %.3f #pm %.3f ns",
                                                      fit->GetParameter(2), fit->GetParError(2)), "");
                output.cd();
                if (fit->Write() <= 0) throw std::runtime_error("cannot write TDC fit");
                std::cout << hist->GetName() << " mean=" << fit->GetParameter(1)
                          << " ns, sigma=" << fit->GetParameter(2) << " ns\n";
            } else {
                legend.AddEntry(static_cast<TObject*>(nullptr), "Gaussian fit unavailable", "");
                std::cout << hist->GetName() << " Gaussian fit unavailable\n";
            }
            legend.DrawClone();
        }
        saveHistogramCanvas(canvas, (stem.string() + "_" + signal.name.Data() + ".png").c_str());
    };
    for (std::size_t i = 0; i < pmtCount; ++i) drawTdc(tdcSignals[i]);

    const double maximum = distributions.front().hist->GetMaximum();
    TCanvas comparison("event_adc_tdc_tof", "TOF with ADC and QTC cuts", 950, 650);
    TLegend legend(0.48, 0.69, 0.88, 0.88);
    for (std::size_t i = 0; i < distributions.size(); ++i) {
        auto* hist = distributions[i].hist;
        if (i == 0) {
            hist->SetMinimum(0);
            hist->SetMaximum(maximum > 0 ? 1.2 * maximum : 1);
        }
        hist->Draw(i == 0 ? "HIST" : "HIST SAME");
        const auto label = TString::Format("%s (%.0f)", distributions[i].label.Data(), hist->GetEntries());
        legend.AddEntry(hist, label, "l");
        std::cout << label << '\n';
    }
    legend.Draw();

    saveHistogramCanvas(comparison, (stem.string() + "_tof.png").c_str());
    if (output.Write() <= 0 || output.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot write histograms");
    output.Close();
    if (output.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot close histograms");
    destination.publish();
    std::cout << "Output directory: " << directory << '\n';
}
} // namespace

int main(int argc, char** argv)
{
    AdcPeakWindowOptions adcWindow;std::vector<char*> positional{argv[0]};
    try{for(int i=1;i<argc;++i){if(AdcPeakWindowOptions::recognizes(argv[i])){const std::string name(argv[i]);if(++i==argc)throw std::runtime_error("missing ADC window value");adcWindow.consume(name,argv[i]);}else positional.push_back(argv[i]);}adcWindow.validate();}
    catch(const std::exception& error){std::cerr<<error.what()<<'\n';return 1;}
    argc=positional.size();argv=positional.data();
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << "Usage: analyze_tof EVENTS.root OUTPUT_DIR START1 START2 STOP1 [STOP2]\n";
        return 0;
    }
    if (argc != 6 && argc != 7) {
        std::cerr << "Expected input, output directory, two start signals and one or two stop signals\n";
        return 1;
    }
    try {
        gROOT->SetBatch(true);
        plotEvents(argv[1], {argv[3], argv[4], argv[5], argc == 7 ? argv[6] : ""}, false, argv[2],adcWindow);
    } catch (const std::exception& error) {
        std::cerr << "analyze_tof: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
