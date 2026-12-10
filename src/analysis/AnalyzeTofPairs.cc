#include "Arguments.h"
#include "DetailedPlot.h"
#include "RootInput.h"
#include "QtcTofFit.h"

#include <TH1D.h>
#include <TBox.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TLine.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <array>
#include <algorithm>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <set>

namespace {
namespace fs = std::filesystem;
constexpr unsigned channels = 19;
struct Axis { int bins; double min, max; };
struct Options {
    Axis tof{200, -10, 10}, qtc{400, 0, 400}, qtcQtc{400, 0, 800};
    bool plots = true;
    fs::path fitConfig, regionsConfig;
};

double number(const std::string& value)
{
    std::size_t end = 0;
    const auto result = std::stod(value, &end);
    if (end != value.size() || !std::isfinite(result)) throw std::runtime_error("invalid finite number: " + value);
    return result;
}

Options options(int argc, char** argv)
{
    Options result;
    for (int i = 4; i < argc; ++i) {
        const std::string flag = argv[i];
        if (flag == "--no-plots") { result.plots = false; continue; }
        if (++i == argc) throw std::runtime_error("missing value for " + flag);
        if (flag == "--fit-config") { result.fitConfig = argv[i]; continue; }
        if (flag == "--regions-config") { result.regionsConfig = argv[i]; continue; }
        const bool qtcQtc = flag.rfind("--qtc-qtc-", 0) == 0;
        Axis* axis = qtcQtc ? &result.qtcQtc : flag.rfind("--tof-", 0) == 0 ? &result.tof : flag.rfind("--qtc-", 0) == 0 ? &result.qtc : nullptr;
        if (!axis) throw std::runtime_error("unknown option " + flag);
        const auto key = flag.substr(qtcQtc ? 10 : 6);
        if (key == "bins") axis->bins = parseUnsigned(argv[i], 10000, "bin count");
        else if (key == "min") axis->min = number(argv[i]);
        else if (key == "max") axis->max = number(argv[i]);
        else throw std::runtime_error("unknown option " + flag);
    }
    for (const auto axis : {result.tof, result.qtc, result.qtcQtc}) {
        if (!axis.bins || !(axis.min < axis.max) || !std::isfinite(axis.max - axis.min)) {
            throw std::runtime_error("invalid histogram axis");
        }
    }
    if (static_cast<long long>(result.tof.bins) * result.qtc.bins > 1000000) {
        throw std::runtime_error("too many correlation cells (maximum 1000000)");
    }
    if (static_cast<long long>(result.qtcQtc.bins) * result.qtcQtc.bins > 1000000) {
        throw std::runtime_error("QTC-QTC axes support up to 1000000 cells (maximum 1000 QTC-QTC bins per axis)");
    }
    return result;
}

struct Cut {
    std::optional<double> min, max;
    bool enabled() const { return min || max; }
    bool accepts(bool present, double value) const {
        return !enabled() || (present && (!min || value >= *min) && (!max || value < *max));
    }
    std::string lower() const { return min ? format(*min) : "-"; }
    std::string upper() const { return max ? format(*max) : "-"; }
    static std::string format(double value) { std::ostringstream out; out << std::setprecision(17) << value; return out.str(); }
};
struct Side { std::string name; unsigned tdc = 0, qtc = 0; Cut cut; };
struct Detector { std::string name; std::vector<Side> sides; };
struct Selection {
    std::vector<Detector> detectors;
    std::map<std::pair<std::string, std::string>, Cut> overrides;
};

bool identifier(const std::string& name)
{
    return !name.empty() && name.front() >= 'a' && name.front() <= 'z'
        && name.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789_") == std::string::npos;
}

Selection readSelection(const fs::path& path)
{
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot read selection " + path.string());
    std::string line;
    if (!std::getline(file, line) || line != "pair\tdetector\tside\tqtc_min_ns\tqtc_max_ns") {
        throw std::runtime_error("unexpected selection TSV header");
    }
    Selection result;
    std::map<std::string, std::string> owners;
    std::vector<std::array<std::string, 5>> rows;
    while (std::getline(file, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::array<std::string, 5> fields;
        std::istringstream input(line);
        for (auto& field : fields) if (!std::getline(input, field, '\t') || field.empty()) throw std::runtime_error("expected five selection TSV columns");
        std::string extra;
        if (std::getline(input, extra, '\t')) throw std::runtime_error("extra selection TSV column");
        rows.push_back(fields);
    }
    if (file.bad()) throw std::runtime_error("cannot finish reading selection TSV");
    for (const auto& row : rows) {
        const auto& [pair, name, side, lower, upper] = row;
        if (pair != "*") continue;
        if (!identifier(name) || name.find("__") != std::string::npos || !identifier(side) || !owners.emplace(side, name).second) {
            throw std::runtime_error("invalid or duplicate detector/readout name");
        }
        auto found = std::find_if(result.detectors.begin(), result.detectors.end(), [&](const auto& detector) { return detector.name == name; });
        if (found == result.detectors.end()) {
            result.detectors.push_back({name, {}});
            found = std::prev(result.detectors.end());
        }
        found->sides.push_back({side, 0, 0, {}});
    }
    unsigned doubles = 0, singles = 0;
    for (const auto& detector : result.detectors) {
        doubles += detector.sides.size() == 2;
        singles += detector.sides.size() == 1;
    }
    if (result.detectors.size() != 5 || doubles != 4 || singles != 1) {
        throw std::runtime_error("selection must contain four double-ended detectors and one single-ended detector");
    }
    std::map<std::string, std::set<std::string>> pairs;
    for (std::size_t i = 0; i < result.detectors.size(); ++i) {
        for (std::size_t j = i + 1; j < result.detectors.size(); ++j) {
            auto& sides = pairs[result.detectors[i].name + "__" + result.detectors[j].name];
            for (auto index : {i, j}) for (const auto& side : result.detectors[index].sides) sides.insert(side.name);
        }
    }
    for (const auto& [pair, detector, side, lower, upper] : rows) {
        const auto owner = owners.find(side);
        if (owner == owners.end() || owner->second != detector) throw std::runtime_error("unknown selection readout " + side);
        Cut cut;
        if (lower != "-") cut.min = number(lower);
        if (upper != "-") cut.max = number(upper);
        if (cut.min && cut.max && !(*cut.min < *cut.max)) throw std::runtime_error("QTC minimum must be below maximum");
        if (pair == "*") {
            for (auto& d : result.detectors) for (auto& s : d.sides) if (s.name == side) s.cut = cut;
        } else {
            const auto allowed = pairs.find(pair);
            if (allowed == pairs.end() || !allowed->second.count(side)) throw std::runtime_error("QTC override outside pair " + pair);
            if (!result.overrides.emplace(std::make_pair(pair, side), cut).second) throw std::runtime_error("duplicate pair QTC override");
        }
    }
    return result;
}

void resolveMap(RootInput& input, Selection& selection)
{
    auto* map = input.tree()->GetCurrentFile()->Get<TTree>("channel_map");
    if (!map) input.fail("missing channel_map");
    TTreeReader reader(map);
    TTreeReaderValue<std::string> source(reader, "source"), detector(reader, "detector");
    TTreeReaderValue<UInt_t> channel(reader, "channel");
    std::map<std::string, unsigned> wiring;
    std::set<unsigned> used;
    while (reader.Next()) {
        if (*source != "hr") continue;
        if (*channel >= channels || !used.insert(*channel).second || !wiring.emplace(*detector, *channel).second) {
            input.fail("invalid/duplicate HR channel_map entry");
        }
    }
    input.checkEnd(reader);
    std::set<unsigned> selected;
    for (auto& detector : selection.detectors) for (auto& side : detector.sides) {
        const auto tdc = wiring.find(side.name), qtc = wiring.find("qt_" + side.name);
        if (tdc == wiring.end() || qtc == wiring.end()) input.fail("missing TDC or qt_ mapping for " + side.name);
        side.tdc = tdc->second;
        side.qtc = qtc->second;
        if (!selected.insert(side.tdc).second || !selected.insert(side.qtc).second) input.fail("reused TDC/QTC channel in detector definitions");
        std::cout << detector.name << " / " << side.name << ": TDC HR ch" << side.tdc << ", QTC HR ch" << side.qtc << '\n';
    }
}

struct Pair {
    std::size_t start, stop;
    std::string name;
    std::vector<Side> sides;
    Long64_t tdcEvents = 0, completeQtc = 0, passed = 0;
    std::array<std::unique_ptr<TH1D>, 2> tof;
    std::vector<std::array<std::unique_ptr<TH2D>, 2>> correlations;
    std::vector<std::array<std::unique_ptr<TProfile>, 2>> profiles;
    std::vector<QtcFitSettings> fitSettings;
    std::vector<std::array<QtcFit, 2>> fits;
};

std::vector<Pair> makePairs(const Selection& selection, Options options)
{
    std::vector<Pair> pairs;
    for (std::size_t i = 0; i < selection.detectors.size(); ++i) {
        for (std::size_t j = i + 1; j < selection.detectors.size(); ++j) {
            Pair pair;
            pair.start = i;
            pair.stop = j;
            pair.name = selection.detectors[i].name + "__" + selection.detectors[j].name;
            for (auto index : {i, j}) for (auto side : selection.detectors[index].sides) {
                const auto found = selection.overrides.find({pair.name, side.name});
                if (found != selection.overrides.end()) side.cut = found->second;
                pair.sides.push_back(side);
            }
            pair.correlations.resize(pair.sides.size());
            pair.profiles.resize(pair.sides.size());
            pair.fitSettings.resize(pair.sides.size());
            pair.fits.resize(pair.sides.size());
            for (unsigned after = 0; after < 2; ++after) {
                const std::string suffix = after ? "after" : "before";
                pair.tof[after] = std::make_unique<TH1D>((pair.name + "__tof_" + suffix).c_str(),
                    ";Offset-corrected TOF (stop - start) [ns];Events / bin", options.tof.bins, options.tof.min, options.tof.max);
                pair.tof[after]->SetDirectory(nullptr);
                for (std::size_t side = 0; side < pair.sides.size(); ++side) {
                    const auto key = pair.name + "__" + pair.sides[side].name + "__" + suffix;
                    auto hist = std::make_unique<TH2D>(key.c_str(), ";QTC [ns];Offset-corrected TOF [ns];Events / bin",
                        options.qtc.bins, options.qtc.min, options.qtc.max, options.tof.bins, options.tof.min, options.tof.max);
                    hist->SetDirectory(nullptr);
                    auto profile = std::make_unique<TProfile>((key + "__profile").c_str(),
                        ";QTC [ns];Mean offset-corrected TOF [ns]", options.qtc.bins, options.qtc.min, options.qtc.max);
                    profile->SetDirectory(nullptr);
                    pair.profiles[side][after] = std::move(profile);
                    pair.correlations[side][after] = std::move(hist);
                }
            }
            pairs.push_back(std::move(pair));
        }
    }
    return pairs;
}

#include "TofRegions.h"

void readFitConfig(const fs::path& path, std::vector<Pair>& pairs)
{
    if (path.empty()) return;
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot read fit configuration " + path.string());
    std::string line;
    if (!std::getline(input, line) || line != "pair\tside\tenabled\tqtc_min_ns\tqtc_max_ns\tmin_bin_entries\tmin_points\tpedestal_ns\tfix_pedestal\tpedestal_min_ns\tpedestal_max_ns") {
        throw std::runtime_error("unexpected fit configuration header");
    }
    std::set<std::pair<std::string, std::string>> seen;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        std::array<std::string, 11> fields;
        std::istringstream row(line);
        for (auto& field : fields) if (!std::getline(row, field, '\t') || field.empty()) throw std::runtime_error("expected 11 fit columns");
        std::string extra;
        if (std::getline(row, extra, '\t')) throw std::runtime_error("extra fit configuration column");
        auto pair = std::find_if(pairs.begin(), pairs.end(), [&](const auto& p) { return p.name == fields[0]; });
        if (pair == pairs.end()) throw std::runtime_error("unknown fit pair " + fields[0]);
        auto side = std::find_if(pair->sides.begin(), pair->sides.end(), [&](const auto& s) { return s.name == fields[1]; });
        if (side == pair->sides.end() || !seen.emplace(fields[0], fields[1]).second) throw std::runtime_error("invalid/duplicate fit readout");
        auto& config = pair->fitSettings[side - pair->sides.begin()];
        const auto bound = [](const std::string& text) -> std::optional<double> { return text == "-" ? std::optional<double>{} : number(text); };
        if ((fields[2] != "0" && fields[2] != "1") || (fields[8] != "0" && fields[8] != "1")) throw std::runtime_error("fit flags must be 0 or 1");
        config.enabled = fields[2] == "1";
        config.min = bound(fields[3]); config.max = bound(fields[4]);
        config.minEntries = parseUnsigned(fields[5], 1000000, "minimum fit bin entries");
        config.minPoints = parseUnsigned(fields[6], 1000000, "minimum fit points");
        config.pedestal = number(fields[7]); config.fixedPedestal = fields[8] == "1";
        config.pedestalMin = bound(fields[9]); config.pedestalMax = bound(fields[10]);
        if (config.minEntries < 2 || config.minPoints < 4 || (config.min && config.max && *config.min >= *config.max)
            || (config.pedestalMin && config.pedestalMax && *config.pedestalMin >= *config.pedestalMax)) {
            throw std::runtime_error("invalid fit range/statistics");
        }
    }
    if (input.bad()) throw std::runtime_error("cannot finish reading fit configuration");
}

void writeFitSettings(const OutputDirectory& directory, const std::vector<Pair>& pairs)
{
    std::ofstream file(directory.file("fit_settings.tsv"));
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << "pair\tside\tenabled\tqtc_min_ns\tqtc_max_ns\tmin_bin_entries\tmin_points\tpedestal_ns\tfix_pedestal\tpedestal_min_ns\tpedestal_max_ns\n";
    const auto text = [](std::optional<double> value) { return value ? Cut::format(*value) : "-"; };
    for (const auto& pair : pairs) for (std::size_t side = 0; side < pair.sides.size(); ++side) {
        const auto& c = pair.fitSettings[side];
        file << pair.name << '\t' << pair.sides[side].name << '\t' << c.enabled << '\t' << text(c.min) << '\t' << text(c.max)
             << '\t' << c.minEntries << '\t' << c.minPoints << '\t' << Cut::format(c.pedestal) << '\t' << c.fixedPedestal
             << '\t' << text(c.pedestalMin) << '\t' << text(c.pedestalMax) << '\n';
    }
    file.close();
}

std::string label(std::string name)
{
    std::replace(name.begin(), name.end(), '_', ' ');
    return name;
}

void drawPair(Pair& pair, const Selection& selection, const OutputDirectory& destination, const std::string& regionName = {})
{
    const auto description = label(selection.detectors[pair.start].name) + " -> " + label(selection.detectors[pair.stop].name);
    const auto drawCorrelations = [&](bool withFit) {
        TCanvas canvas("tof_pair_correlations", "QTC vs detector-pair TOF", 1500, 380 * pair.sides.size() + 100);
        TLatex title;
        title.SetNDC(); title.SetTextFont(42); title.SetTextSize(0.020);
        const auto heading = description + (regionName.empty() ? "" : " [region: " + regionName + "]") + (withFit ? "   [After fit]" : "   [Before fit]");
        title.DrawLatex(0.02, 0.974, heading.c_str())->SetName(artbl::plot::plotTitleName);
        const auto note = "TDC events: " + std::to_string(pair.tdcEvents) + "   Pair QTC cuts passed: " + std::to_string(pair.passed)
            + "   TOF = stop mean TDC - start mean TDC"
            + (withFit ? "   Fit: a+b/sqrt(QTC-pedestal)" : "");
        title.SetTextSize(0.015);
        title.DrawLatex(0.02, 0.948, note.c_str());
        TPad panels("pair_panels", "", 0, 0, 1, 0.935);
        panels.Draw(); panels.Divide(2, pair.sides.size());
        for (std::size_t side = 0; side < pair.sides.size(); ++side) {
            for (unsigned after = 0; after < 2; ++after) {
                auto* pad = panels.cd(side * 2 + after + 1);
                pad->SetMargin(0.13, 0.15, 0.16, 0.13);
                auto& histogram = *pair.correlations[side][after];
                const auto& end = pair.sides[side];
                std::ostringstream caption;
                caption << label(end.name) << " QTC HR ch" << end.qtc << ": " << (after ? "pair cuts" : "no cuts")
                        << " (N=" << static_cast<Long64_t>(histogram.GetEntries()) << ")";
                histogram.SetTitle(caption.str().c_str());
                histogram.SetStats(false);
                histogram.SetMinimum(0);
                histogram.SetMaximum(std::max(1.0, pair.correlations[side][0]->GetMaximum()));
                histogram.Draw("COLZ");
                detailAxes(*histogram.GetXaxis(), *histogram.GetYaxis());
                if (withFit) {
                    auto& fit = pair.fits[side][after];
                    if (fit.points && fit.points->GetN()) {
                        fit.points->SetMarkerStyle(20); fit.points->SetMarkerSize(0.35); fit.points->SetLineColor(kBlack);
                        fit.points->Draw("P SAME");
                    }
                    if (fit.usable()) {
                        fit.curve->SetLineColor(fit.status == "ok" ? kMagenta + 1 : kOrange + 7);
                        fit.curve->SetLineWidth(2); fit.curve->Draw("SAME");
                    }
                    TLatex annotation;
                    annotation.SetNDC(); annotation.SetTextFont(42); annotation.SetTextSize(0.034);
                    std::ostringstream info;
                    info << "fit: " << fit.status;

                    annotation.DrawLatex(0.15, 0.80, info.str().c_str());

                }
                TLine boundary;
                boundary.SetLineColor(kRed + 1);
                boundary.SetLineStyle(2);
                boundary.SetLineWidth(2);
                for (const auto& bound : {end.cut.min, end.cut.max}) {
                    if (bound && *bound >= histogram.GetXaxis()->GetXmin() && *bound <= histogram.GetXaxis()->GetXmax()) {
                        boundary.DrawLine(*bound, histogram.GetYaxis()->GetXmin(), *bound, histogram.GetYaxis()->GetXmax());
                    }
                }
            }
        }
        saveDetail(canvas, destination, pair.name + (withFit ? "__qtc_tof_after_fit" : "__qtc_tof_before_fit"));
        if (withFit) saveDetail(canvas, destination, pair.name + "__qtc_tof");
    };
    drawCorrelations(false);
    drawCorrelations(true);
    TCanvas overlay("tof_pair_overlay", "TOF before/after QTC cuts", 1100, 720);
    pair.tof[0]->SetTitle((description + (regionName.empty() ? "" : " [region: " + regionName + "]")).c_str());
    pair.tof[0]->SetStats(false);
    pair.tof[0]->SetLineColor(kBlue + 1);
    pair.tof[1]->SetLineColor(kRed + 1);
    pair.tof[0]->SetMinimum(0);
    pair.tof[0]->SetMaximum(std::max(1.0, pair.tof[0]->GetMaximum() * 1.2));
    pair.tof[0]->Draw("HIST");
    pair.tof[1]->Draw("HIST SAME");
    TLegend legend(0.57, 0.74, 0.89, 0.88);
    legend.SetBorderSize(0);
    const auto before = "No QTC cuts: " + std::to_string(pair.tdcEvents);
    const auto after = "Pair QTC cuts: " + std::to_string(pair.passed);
    legend.AddEntry(pair.tof[0].get(), before.c_str(), "l");
    legend.AddEntry(pair.tof[1].get(), after.c_str(), "l");
    legend.Draw();
    saveDetail(overlay, destination, pair.name + "__tof");
}

void writeObject(const TObject& object)
{
    if (object.Write() <= 0) throw std::runtime_error(std::string("cannot write ") + object.GetName());
}

#include "TofRegionComparison.h"
#include "QtcQtcCorrelations.h"

void analyze(const fs::path& input, const fs::path& directory, const fs::path& config, Options options,
             const std::optional<Region>& region = std::nullopt)
{
    auto selection = readSelection(config);
    RootInput source(input, {"event_number", "hr_has_hit", "hr_dt_ns", "hr_qtc_ns", "hr_timestamp_ticks"}, "events");
    resolveMap(source, selection);
    std::optional<ResolvedRegion> gate;
    if (region) gate = resolveRegion(*region, selection);
    auto pairs = makePairs(selection, options);
    auto qtcCorrelations = makeQtcCorrelations(selection, options);
    readFitConfig(options.fitConfig, pairs);
    OutputDirectory destination(directory, true);
    fs::copy_file(config, destination.file("selection.tsv"));
    writeFitSettings(destination, pairs);
    std::ofstream wiring(destination.file("detector_map.tsv")), cuts(destination.file("pair_cuts.tsv")), events(destination.file("events.tsv"));
    for (auto* stream : {&wiring, &cuts, &events}) { stream->exceptions(std::ios::failbit | std::ios::badbit); *stream << std::setprecision(17); }
    wiring << "detector\tside\ttdc_hr_ch\tqtc_hr_ch\n";
    for (const auto& detector : selection.detectors) for (const auto& side : detector.sides) {
        wiring << detector.name << '\t' << side.name << '\t' << side.tdc << '\t' << side.qtc << '\n';
    }
    cuts << "pair\tside\ttdc_hr_ch\tqtc_hr_ch\tqtc_min_ns\tqtc_max_ns\n";
    for (const auto& pair : pairs) for (const auto& side : pair.sides) {
        cuts << pair.name << '\t' << side.name << '\t' << side.tdc << '\t' << side.qtc << '\t' << side.cut.lower() << '\t' << side.cut.upper() << '\n';
    }
    events << "event_number\tpair\tstart_ns\tstop_ns\ttof_ns\ttof_raw_ns\tpass_cuts\tstart_qtc1_ns\tstart_qtc2_ns\tstop_qtc1_ns\tstop_qtc2_ns\n";
    TTreeReader reader(source.tree());
    TTreeReaderValue<Long64_t> eventNumber(reader, "event_number");
    TTreeReaderArray<Bool_t> present(reader, "hr_has_hit");
    TTreeReaderArray<Double_t> time(reader, "hr_dt_ns"), qtc(reader, "hr_qtc_ns");
    TTreeReaderArray<Long64_t> rawTime(reader, "hr_timestamp_ticks");
    std::ofstream regionEvents;
    if (region) {
        regionEvents.open(destination.file("selected_events.tsv"));
        regionEvents.exceptions(std::ios::failbit | std::ios::badbit);
        regionEvents << std::setprecision(17) << "event_number\tqtc_ns\ttof_ns\n";
    }
    Long64_t references = 0, inputEvents = 0;
    while (reader.Next()) {
        if (present.GetSize() != channels || time.GetSize() != channels || qtc.GetSize() != channels || rawTime.GetSize() != channels) {
            source.fail("physical event must have 19 HR channels");
        }
        ++inputEvents;
        std::optional<Long64_t> rawOrigin;
        for (const auto& detector : selection.detectors) for (const auto& side : detector.sides) {
            if (!rawOrigin && present[side.tdc]) rawOrigin = rawTime[side.tdc];
        }
        std::array<bool, 5> hasTime{};
        std::array<double, 5> mean{}, raw{};
        for (std::size_t d = 0; d < selection.detectors.size(); ++d) {
            hasTime[d] = true;
            const auto& detector = selection.detectors[d];
            for (const auto& side : detector.sides) {
                hasTime[d] = hasTime[d] && present[side.tdc];
                if (present[side.tdc]) {
                    if (!std::isfinite(time[side.tdc]) || rawTime[side.tdc] < 0) source.fail("invalid TDC data");
                    mean[d] += time[side.tdc] / detector.sides.size();
                    // Subtract a common integer origin before conversion to preserve precision.
                    raw[d] += static_cast<double>(rawTime[side.tdc] - rawOrigin.value_or(0)) / 1024 / detector.sides.size();
                }
                if (present[side.qtc] && (!std::isfinite(qtc[side.qtc]) || qtc[side.qtc] < 0)) source.fail("invalid QTC data");
            }
        }
        if (gate) {
            if (!hasTime[gate->start] || !hasTime[gate->stop] || !present[gate->qtc]) continue;
            const auto gateTof = mean[gate->stop] - mean[gate->start];
            const auto gateQtc = qtc[gate->qtc];
            if (!region->qtc.accepts(true, gateQtc) || !region->tof.accepts(true, gateTof)) continue;
            regionEvents << *eventNumber << '\t' << gateQtc << '\t' << gateTof << '\n';
        }
        ++references;
        fillQtcCorrelations(qtcCorrelations, present, qtc);
        for (auto& pair : pairs) {
            if (!hasTime[pair.start] || !hasTime[pair.stop]) continue;
            ++pair.tdcEvents;
            const double tof = mean[pair.stop] - mean[pair.start];
            const double rawTof = raw[pair.stop] - raw[pair.start];
            bool pass = true, complete = true;
            for (const auto& side : pair.sides) {
                pass = pass && side.cut.accepts(present[side.qtc], qtc[side.qtc]);
                complete = complete && present[side.qtc];
            }
            pair.completeQtc += complete;
            pair.passed += pass;
            pair.tof[0]->Fill(tof);
            if (pass) pair.tof[1]->Fill(tof);
            for (std::size_t side = 0; side < pair.sides.size(); ++side) {
                const auto channel = pair.sides[side].qtc;
                if (!present[channel]) continue;
                pair.correlations[side][0]->Fill(qtc[channel], tof);
                pair.profiles[side][0]->Fill(qtc[channel], tof);
                if (pass) {
                    pair.correlations[side][1]->Fill(qtc[channel], tof);
                    pair.profiles[side][1]->Fill(qtc[channel], tof);
                }
            }
            events << *eventNumber << '\t' << pair.name << '\t' << mean[pair.start] << '\t' << mean[pair.stop]
                   << '\t' << tof << '\t' << rawTof << '\t' << pass;
            for (auto detector : {pair.start, pair.stop}) {
                const auto& sides = selection.detectors[detector].sides;
                for (unsigned i = 0; i < 2; ++i) {
                    events << '\t';
                    if (i < sides.size() && present[sides[i].qtc]) events << qtc[sides[i].qtc];
                    else events << "NA";
                }
            }
            events << '\n';
        }
    }
    source.checkEnd(reader);
    wiring.close(); cuts.close(); events.close();
    if (region) regionEvents.close();
    TFile root(destination.file("tof_pairs.root").c_str(), "CREATE");
    if (root.IsZombie()) throw std::runtime_error("cannot create tof_pairs.root");
    writeObject(TNamed("events_input", fs::absolute(input).c_str()));
    writeObject(TNamed("event_definition", "saved physics events; no additional coincidence or hit reuse"));
    writeObject(TNamed("tof_definition", "stop mean hr_dt_ns minus start mean hr_dt_ns; double-ended TOFs require both TDCs"));
    writeObject(TNamed("qtc_cut_definition", "minimum inclusive, maximum exclusive; participating ends only; missing QTC fails an enabled cut"));
    writeObject(TParameter<Long64_t>("reference_events", references));
    writeObject(TParameter<Long64_t>("input_events", inputEvents));
    if (region) {
        writeObject(TNamed("region_selection", regionDescription(*region).c_str()));
        writeObject(TNamed("region_bounds", "minimum inclusive, maximum exclusive; require reference pair TDCs and selected QTC hit; applied to whole event before all ten pairs"));
        std::ofstream gateFile(destination.file("region.tsv"));
        gateFile.exceptions(std::ios::failbit | std::ios::badbit);
        gateFile << "name\treference_pair\tqtc_side\tqtc_min_ns\tqtc_max_ns\ttof_min_ns\ttof_max_ns\n"
                 << region->name << '\t' << region->referencePair << '\t' << region->qtcSide << '\t'
                 << region->qtc.lower() << '\t' << region->qtc.upper() << '\t' << region->tof.lower() << '\t' << region->tof.upper() << '\n';
        gateFile.close();
    }
    writeObject(TNamed("fit_function", "a + b / sqrt(QTC - pedestal)"));
    writeObject(TNamed("fit_method", "QTC-bin TOF means; SEM errors; full TOF range; selected regular QTC bins; weighted least squares"));
    std::ofstream fits(destination.file("fit_results.tsv"));
    fits.exceptions(std::ios::failbit | std::ios::badbit); fits << std::setprecision(17);
    fits << "pair\tside\tqtc_hr_ch\tstage\tstatus\tpoints\tpedestal_fixed\ta_ns\ta_error_ns\tb_ns_sqrt_ns\tb_error_ns_sqrt_ns"
            "\tpedestal_ns\tpedestal_error_ns\tchi2\tndf\tprobability\troot_status\tcovariance_status\tfit_min_qtc_ns\tfit_max_qtc_ns\tpedestal_min_limit_ns\tpedestal_max_limit_ns\n";
    std::ofstream summary(destination.file("summary.tsv"));
    summary.exceptions(std::ios::failbit | std::ios::badbit);
    summary << "pair\tstart\tstop\tstart_sides\tstop_sides\treference_events\ttdc_events\tcomplete_qtc_events\tcut_pass_events\n";
    for (auto& pair : pairs) {
        const auto& start = selection.detectors[pair.start]; const auto& stop = selection.detectors[pair.stop];
        summary << pair.name << '\t' << start.name << '\t' << stop.name << '\t' << start.sides.size() << '\t' << stop.sides.size()
                << '\t' << references << '\t' << pair.tdcEvents << '\t' << pair.completeQtc << '\t' << pair.passed << '\n';
        for (std::size_t side = 0; side < pair.sides.size(); ++side) for (unsigned after = 0; after < 2; ++after) {
            const auto& histogram = *pair.correlations[side][after];
            auto& fit = pair.fits[side][after];
            fit = fitQtcTof(*pair.profiles[side][after], pair.fitSettings[side], histogram.GetName());
            fits << pair.name << '\t' << pair.sides[side].name << '\t' << pair.sides[side].qtc << '\t' << (after ? "after" : "before")
                 << '\t' << fit.status << '\t' << fit.points->GetN() << '\t' << pair.fitSettings[side].fixedPedestal;
            if (fit.result) {
                for (unsigned parameter = 0; parameter < 3; ++parameter) fits << '\t' << fit.result->Parameter(parameter) << '\t' << fit.result->ParError(parameter);
                fits << '\t' << fit.result->Chi2() << '\t' << fit.result->Ndf() << '\t' << fit.result->Prob()
                     << '\t' << fit.result->Status() << '\t' << fit.result->CovMatrixStatus();
            } else for (unsigned column = 0; column < 11; ++column) fits << "\tNA";
            fits << '\t' << fit.min << '\t' << fit.max << '\t' << fit.pedestalMin << '\t' << fit.pedestalMax << '\n';
        }
        if (options.plots) drawPair(pair, selection, destination, region ? region->name : "");
        root.cd();
        for (const auto& histogram : pair.tof) writeObject(*histogram);
        for (const auto& end : pair.correlations) for (const auto& histogram : end) writeObject(*histogram);
        for (const auto& end : pair.profiles) for (const auto& profile : end) writeObject(*profile);
        for (std::size_t side = 0; side < pair.sides.size(); ++side) for (unsigned after = 0; after < 2; ++after) {
            const auto& fit = pair.fits[side][after];
            writeObject(*fit.points);
            if (fit.usable()) writeObject(*fit.curve);
            if (fit.result) {
                fit.result->SetName((std::string(pair.correlations[side][after]->GetName()) + "__fit_result").c_str());
                writeObject(*fit.result);
            }
        }
    }
    summary.close(); fits.close(); root.Close();
    if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot save tof_pairs.root");
    writeQtcCorrelations(qtcCorrelations, destination, input, references, region, options);
    destination.publish();
    std::cout << "Physics events: " << references << "; detector pairs: " << pairs.size() << "\nOutput: " << fs::absolute(directory) << '\n';
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 4 || (argc == 2 && std::string_view(argv[1]) == "--help")) {
        std::cout << "Usage: analyze_tof_pairs EVENTS.root OUT_DIR SELECTION.tsv [--tof-bins 200 --tof-min -10 --tof-max 10]\n"
                     "       [--qtc-bins 400 --qtc-min 0 --qtc-max 400] [--no-plots] [--fit-config FITS.tsv] [--regions-config REGIONS.tsv]\n"
                     "       [--qtc-qtc-bins 400 --qtc-qtc-min 0 --qtc-qtc-max 800]\n"
                     "Selection columns: pair, detector, side, qtc_min_ns, qtc_max_ns (tab-separated).\n"
                     "Use pair=* for detector definitions/default cuts and '-' for an open QTC bound.\n";
        return argc == 2 && std::string_view(argv[1]) == "--help" ? 0 : 1;
    }
    try {
        gROOT->SetBatch(true);
        gStyle->SetOptStat(0);
        const auto settings = options(argc, argv);
        const auto selection = readSelection(argv[3]);
        const auto regions = readRegions(settings.regionsConfig, selection);
        analyze(argv[1], argv[2], argv[3], settings);
        for (const auto& region : regions) {
            std::cout << "Region " << regionDescription(region) << '\n';
            analyze(argv[1], fs::path(argv[2]) / "regions" / region.name, argv[3], settings, region);
        }
        compareRegions(argv[2], settings.regionsConfig, regions, selection, settings);
        compareQtcRegions(argv[2], regions, selection, settings);
    } catch (const std::exception& error) {
        std::cerr << "analyze_tof_pairs: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
