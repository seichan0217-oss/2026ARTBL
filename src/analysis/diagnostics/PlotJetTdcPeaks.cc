#include "../common/HistogramLegend.h"
#include "OutputDirectory.h"
#include "RootInput.h"
#include <TNamed.h>
#include <TParameter.h>
#include <TH1D.h>
#include <TROOT.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <nlohmann/json.hpp>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <limits>
#include <sstream>
#include <memory>
#include <regex>
#include <set>

namespace {
namespace fs = std::filesystem;
using Json = nlohmann::ordered_json;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
void write(const TObject& object) { require(object.Write() > 0, "cannot save " + std::string(object.GetName())); }
struct Match { Long64_t event, timestamp; double residual; };
struct Plane {
    std::string name, stream, coordinate;
    unsigned channel = 0;
    Long64_t records = 0, hits = 0;
    std::unique_ptr<TH1D> counts, ns;
};
void draw(TH1D& hist, bool log) {
    gPad->SetMargin(.13, .04, .13, .08);
    gPad->SetLogy(log);
    hist.SetMinimum(log ? .5 : 0);
    hist.SetMaximum(std::max(1., hist.GetBinContent(hist.GetMaximumBin())) * (log ? 4 : 1.25));
    hist.SetLineColor(kBlue + 1); hist.SetLineWidth(2);
    hist.Draw("HIST");
}
void exportPlot(TH1D& hist, const std::string& stem, const OutputDirectory& out) {
    for (bool log : {false, true}) {
        TCanvas canvas((stem + (log ? "_logy" : "")).c_str(), "Jet internal TDC", 1200, 800);
        draw(hist, log);
        for (const auto* ext : {".png", ".pdf"})
            saveHistogramCanvas(canvas, out.file(stem + (log ? "_logy" : "") + ext));
    }
}
void analyze(const fs::path& configuration, const fs::path& eventPath, const fs::path& destination,
             const std::array<fs::path, 2>& rawSources = {}) {
    const bool allRecords = !rawSources[0].empty();
    Json config; std::ifstream input(configuration); require(bool(input), "cannot open DC configuration"); input >> config;
    const double tick = config.at("tdc").at("nominal_tick_ns");
    const unsigned modulus = config.at("tdc").at("count_modulus");
    const auto settings = config.at("internal_tdc_plot");
    const unsigned width = settings.at("bin_width_counts");
    const double low = settings.at("display_range_ns").at(0), high = settings.at("display_range_ns").at(1);
    require(std::isfinite(tick) && tick > 0 && modulus == 32768 && width > 0 && width <= modulus && modulus % width == 0,
            "invalid TDC tick/modulus or bin width (must divide modulus)");
    require(std::isfinite(low) && std::isfinite(high) && low >= 0 && high > low && high <= modulus * tick,
            "invalid internal TDC display range");
    std::array<fs::path, 2> sources = rawSources;
    std::array<std::map<Long64_t, Match>, 2> selected;
    Json saved;
    Long64_t physicsEvents = -1; // No physical-event denominator in all-record mode.
    if (!allRecords) {
        RootInput events(eventPath, {"event_number", "jet_has_match", "jet_entry", "jet_timestamp_ticks", "jet_corrected_dt_ns"}, "events");
        auto* eventFile = events.tree()->GetCurrentFile();
        auto* metadata = eventFile->Get<TNamed>("jet_matching_configuration_json");
        require(metadata, "event ROOT lacks Jet matching configuration; build with framework_jet.json first");
        saved = Json::parse(metadata->GetTitle());
        require(config.at("timestamp_match") == saved.at("timestamp_match"), "current Jet matching settings differ from saved events");
        const double window = saved.at("timestamp_match").at("half_width_ns");
        for (unsigned s = 0; s < 2; ++s) {
            auto* source = eventFile->Get<TNamed>(("jet" + std::to_string(s + 1) + "_input").c_str());
            require(source, "missing saved Jet input path"); sources[s] = source->GetTitle();
        }
        TTreeReader reader(events.tree());
        TTreeReaderValue<Long64_t> number(reader, "event_number");
        TTreeReaderArray<Bool_t> has(reader, "jet_has_match");
        TTreeReaderArray<Long64_t> entry(reader, "jet_entry"), times(reader, "jet_timestamp_ticks");
        TTreeReaderArray<Double_t> residual(reader, "jet_corrected_dt_ns");
        physicsEvents = 0;
        while (reader.Next()) {
            require(has.GetSize() == 2 && entry.GetSize() == 2 && times.GetSize() == 2 && residual.GetSize() == 2, "invalid Jet array lengths");
            for (unsigned s = 0; s < 2; ++s) if (has[s]) {
                require(entry[s] >= 0 && std::isfinite(residual[s]) && std::abs(residual[s]) <= window, "invalid saved Jet match");
                require(selected[s].emplace(entry[s], Match{*number, times[s], residual[s]}).second, "Jet record reused by physical events");
            }
            ++physicsEvents;
        }
        events.checkEnd(reader);
    }
    std::string runTitle;
    std::smatch found; const std::string sourceName = sources[0].filename().string();
    if (std::regex_search(sourceName, found, std::regex("run([0-9]{6})"))) runTitle = "Run " + found[1].str();
    std::vector<Plane> planes; std::set<std::string> names; std::set<std::pair<std::string, unsigned>> channels;
    for (const auto& p : config.at("planes")) {
        Plane plane; plane.name = p.at("name"); plane.stream = p.at("stream");
        plane.coordinate = p.at("coordinate"); plane.channel = p.at("channel");
        require((plane.stream == "rayraw1" || plane.stream == "rayraw2") && (plane.coordinate == "x" || plane.coordinate == "y") && plane.channel < 128,
                "invalid DC plane mapping");
        require(names.insert(plane.name).second && channels.emplace(plane.stream, plane.channel).second, "duplicate DC plane");
        const auto stem = plane.name + "_tdc";
        plane.counts = std::make_unique<TH1D>((stem + "_counts").c_str(), (runTitle + ";Elapsed record timestamp [count];hits").c_str(), modulus / width, 0, modulus);
        plane.ns = std::make_unique<TH1D>((stem + "_ns").c_str(), (runTitle + ";Elapsed record timestamp [ns];hits").c_str(), modulus / width, 0, modulus * tick);
        for (auto* hist : {plane.counts.get(), plane.ns.get()}) { hist->SetDirectory(nullptr); hist->SetStats(false); hist->Sumw2(); }
        planes.push_back(std::move(plane));
    }
    require(planes.size() == 4, "need four DC planes");
    OutputDirectory out(destination, true);
    TFile root(out.file("jet_tdc_peaks.root").c_str(), "CREATE"); require(!root.IsZombie(), "cannot create peak ROOT");
    write(TNamed("configuration_json", config.dump(2).c_str()));
    write(TNamed("selection_mode", allRecords ? "all_records" : "matched_physics_events"));
    if (!allRecords) {
        write(TNamed("saved_matching_configuration_json", saved.dump(2).c_str()));
        write(TNamed("events_input", fs::canonical(eventPath).c_str()));
    }
    write(TNamed("definition", allRecords
        ? "Read every record independently from both decoded Jet ROOT trees without MCP/finger event selection, stamp matching or timestamp/overflow/XY-presence cuts. Fill all mapped leading X/Y hits; preserve hitless records in audit with event_number=-1. Internal encoded common-stop TDC only, not global record timestamps."
        : "Use only unique Jet records attached to saved physical events by offset-corrected stamp coincidence. Fill every leading hit of each mapped X/Y plane once; keep multiple hits and overflow. Local counts times nominal tick are encoded common-stop values, not global timestamps, calibrated drift time, or finger-minus-Jet hit time. Peak is maximum-bin center in full encoded range; no fitting, T0 subtraction, absolute-time reconstruction or position calibration."));
    write(TParameter<Long64_t>("physics_events", physicsEvents));
    std::array<Long64_t, 2> overflowRecords{}, processedRecords{};
    for (unsigned s = 0; s < 2; ++s) {
        const auto stream = "rayraw" + std::to_string(s + 1);
        RootInput source(sources[s], {"tdc_lead_ch", "tdc_lead", "overflow", "has_stamp", "stamp"});
        TTreeReader raw(source.tree());
        TTreeReaderValue<std::vector<UInt_t>> ch(raw, "tdc_lead_ch"), tdc(raw, "tdc_lead");
        TTreeReaderValue<Bool_t> overflow(raw, "overflow"), hasStamp(raw, "has_stamp");
        TTreeReaderValue<UInt_t> stamp(raw, "stamp");
        root.cd(); TTree audit((stream + "_selected_records").c_str(), allRecords
            ? "Every input record; event_number=-1 means no physical-event association"
            : "One row per matched record, including records with no mapped X/Y hit");
        Long64_t sourceEntry = 0, event = 0; Bool_t over = false; std::vector<UInt_t> leadChannels, leadCounts;
        audit.Branch("jet_entry", &sourceEntry); audit.Branch("event_number", &event); audit.Branch("overflow", &over);
        audit.Branch("tdc_lead_ch", &leadChannels); audit.Branch("tdc_lead", &leadCounts);
        const auto process = [&](Long64_t index, const Match* match) {
            require(raw.SetEntry(index) == TTreeReader::kEntryValid, "cannot read Jet record");
            if (match) require(*hasStamp && UInt_t((match->timestamp / (1024LL * 1024)) % (1u << 24)) == *stamp, "raw stamp differs from saved matched record");
            require(ch->size() == tdc->size(), "TDC vector length mismatch");
            sourceEntry = index; event = match ? match->event : -1; over = *overflow; overflowRecords[s] += over; ++processedRecords[s];
            leadChannels = *ch; leadCounts = *tdc;
            for (auto count : leadCounts) require(count < modulus, "invalid raw TDC count");
            for (auto& plane : planes) if (plane.stream == stream) {
                bool any = false;
                for (std::size_t i = 0; i < ch->size(); ++i) if ((*ch)[i] == plane.channel) {
                    plane.counts->Fill((*tdc)[i]); plane.ns->Fill((*tdc)[i] * tick); ++plane.hits; any = true;
                }
                plane.records += any;
            }
            require(audit.Fill() > 0, "cannot save selected Jet record");
        };
        if (allRecords) {
            for (Long64_t index = 0; index < source.tree()->GetEntries(); ++index) process(index, nullptr);
        } else {
            for (const auto& [index, match] : selected[s]) process(index, &match);
        }
        root.cd(); write(TParameter<Long64_t>((stream + "_records_processed").c_str(), processedRecords[s]));
        write(audit); audit.SetDirectory(nullptr);
        write(TNamed((stream + "_input").c_str(), fs::canonical(sources[s]).c_str()));
    }
    std::ofstream table(out.file("peaks.tsv")); table.exceptions(std::ios::failbit | std::ios::badbit);
    table << "plane\tstream\tchannel\tphysics_events\t" << (allRecords ? "total_records" : "matched_records")
          << "\trecords_with_hits\tleading_hits\t" << (allRecords ? "overflow_records" : "overflow_matched_records")
          << "\tpeak_bin_low_count\tpeak_bin_high_count\tpeak_bin_center_count\tpeak_bin_center_ns\tbin_width_ns\tpeak_bin_hits\n" << std::setprecision(17);
    for (auto& plane : planes) {
        const unsigned s = plane.stream == "rayraw1" ? 0 : 1;
        require(plane.counts->GetEntries() == plane.hits && plane.ns->Integral() == plane.hits, "lost local TDC hits");
        const int bin = plane.counts->GetMaximumBin();
        const double peak = plane.hits ? plane.counts->GetBinCenter(bin) : std::numeric_limits<double>::quiet_NaN();
        for (auto* hist : {plane.counts.get(), plane.ns.get()}) {
            artbl::plot::setHistogramEventCount(*hist, plane.records);
            std::ostringstream rows;
            rows << (s ? "Downstream " : "Upstream ") << (plane.coordinate == "x" ? "X" : "Y")
                 << " (" << plane.stream << " ch" << plane.channel << ")"
                 << "\nEvents = " << plane.records
                 << (allRecords ? "\nTotal records = " : "\nMatched records = ") << processedRecords[s]
                 << "\nEntries = " << plane.hits
                 << "\nStd Dev = " << artbl::plot::number(artbl::plot::fullStdDev(*hist).at(0))
                 << "\nOverflow records = " << overflowRecords[s];
            artbl::plot::setHistogramSummaryRows(*hist, rows.str()); root.cd(); write(*hist);
        }
        table << plane.name << '\t' << plane.stream << '\t' << plane.channel << '\t' << physicsEvents << '\t' << processedRecords[s] << '\t' << plane.records << '\t' << plane.hits << '\t' << overflowRecords[s] << '\t'
              << (plane.hits ? plane.counts->GetBinLowEdge(bin) : peak) << '\t' << (plane.hits ? plane.counts->GetBinLowEdge(bin + 1) : peak) << '\t'
              << peak << '\t' << peak * tick << '\t' << width * tick << '\t' << (plane.hits ? plane.counts->GetBinContent(bin) : 0) << '\n';
        plane.counts->GetXaxis()->SetRangeUser(low / tick, high / tick);
        plane.ns->GetXaxis()->SetRangeUser(low, high);
        exportPlot(*plane.counts, plane.name + "_tdc_counts", out); exportPlot(*plane.ns, plane.name + "_tdc_ns", out);
        std::cout << plane.name << ": records with hits=" << plane.records << ", leading hits=" << plane.hits << ", maximum bin=" << peak << " counts (" << peak * tick << " ns)\n";
    }
    for (bool ns : {false, true}) for (bool log : {false, true}) {
        const auto stem = std::string("jet_tdc_peaks_") + (ns ? "ns" : "counts") + (log ? "_logy" : "");
        TCanvas canvas(stem.c_str(), "Jet internal TDC peaks", 1800, 1200); canvas.Divide(2, 2);
        for (std::size_t i = 0; i < planes.size(); ++i) { canvas.cd(i + 1); draw(ns ? *planes[i].ns : *planes[i].counts, log); }
        for (const auto* ext : {".png", ".pdf"}) saveHistogramCanvas(canvas, out.file(stem + ext));
    }
    table.close(); root.Close(); require(!root.TestBit(TFile::kWriteError), "cannot close peak ROOT"); out.publish();
}
}
int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {
        std::cout << "Usage: plot_jet_tdc_peaks DRIFT_CONFIG.json JET_MATCHED_EVENTS.root OUT_DIR\n"
                     "   or: plot_jet_tdc_peaks DRIFT_CONFIG.json --all-records RAYRAW1.root RAYRAW2.root OUT_DIR\n"
                     "Default: all leading X/Y hits in stamp-matched physical-event records.\n"
                     "--all-records: every raw ROOT record, with no physics selection or stamp coincidence.\n"
                     "Both modes retain overflow and multiple hits; no T0 or absolute timing calibration.\n"; return 0;
    }
    try {
        gROOT->SetBatch(true);
        if (argc == 6 && std::string_view(argv[2]) == "--all-records")
            analyze(argv[1], {}, argv[5], {argv[3], argv[4]});
        else {
            require(argc == 4, "need CONFIG EVENTS.root OUT_DIR or CONFIG --all-records RAYRAW1.root RAYRAW2.root OUT_DIR; see --help");
            analyze(argv[1], argv[2], argv[3]);
        }
    }
    catch (const std::exception& e) { std::cerr << "plot_jet_tdc_peaks: " << e.what() << '\n'; return 1; }
    return 0;
}
