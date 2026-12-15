#include "../common/HistogramLegend.h"
#include "OutputDirectory.h"
#include "RootInput.h"
#include <TH1D.h>
#include <TH2D.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReaderValue.h>
#include <nlohmann/json.hpp>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>

namespace {
namespace fs = std::filesystem;
using Json = nlohmann::ordered_json;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
void write(const TObject& object) { require(object.Write() > 0, "cannot save " + std::string(object.GetName())); }
struct Axis { unsigned channel = 0; double peak = 0, velocity = 0; std::string plane; };
struct Chamber {
    std::string name, stream;
    Axis x, y;
    bool hasX = false, hasY = false;
    Long64_t records = 0, both = 0, single = 0, pairs = 0, overflow = 0;
    std::unique_ptr<TH2D> ns, mm;
};
void draw(TH2D& hist, const std::array<double, 2>& range, bool log) {
    gPad->SetMargin(.13, .21, .13, .08); gPad->SetLogz(log);
    hist.GetXaxis()->SetRangeUser(range[0], range[1]); hist.GetYaxis()->SetRangeUser(range[0], range[1]);
    for (auto* axis : {hist.GetXaxis(), hist.GetYaxis(), hist.GetZaxis()}) { axis->SetTitleSize(.032); axis->SetLabelSize(.027); }
    hist.GetXaxis()->SetTitleOffset(1.2); hist.GetYaxis()->SetTitleOffset(1.5);
    hist.GetZaxis()->SetTitleOffset(1.8); hist.SetMinimum(log ? .5 : 0);
    hist.Draw("COLZ");
    TLine vertical(0, range[0], 0, range[1]), horizontal(range[0], 0, range[1], 0);
    for (auto* line : {&vertical, &horizontal}) { line->SetLineStyle(2); line->SetLineColor(kRed + 1); line->DrawClone(); }
}
std::array<double, 2> range(const Json& value) {
    require(value.is_array() && value.size() == 2, "display range must have two values");
    std::array<double, 2> result{value.at(0), value.at(1)};
    require(std::isfinite(result[0]) && std::isfinite(result[1]) && result[0] < 0 && result[1] > 0, "invalid display range"); return result;
}
void analyze(const fs::path& cfgPath, const fs::path& peakPath, const fs::path& destination) {
    Json cfg; std::ifstream file(cfgPath); require(bool(file), "cannot open drift configuration"); file >> cfg;
    const double tick = cfg.at("tdc").at("nominal_tick_ns"); const unsigned modulus = cfg.at("tdc").at("count_modulus");
    const auto settings = cfg.at("peak_centered_xy_plot"); const unsigned width = settings.at("bin_width_counts");
    const int sign = settings.value("coordinate_sign", 1);
    require(sign == 1 || sign == -1, "peak_centered_xy_plot.coordinate_sign must be +1 or -1");
    const std::string deltaLabel = sign < 0 ? "peak - TDC" : "TDC - peak";
    require(std::isfinite(tick) && tick > 0 && modulus == 32768 && width >= 16 && width <= modulus && modulus % width == 0, "invalid local TDC/bin width");
    const auto nsRange = range(settings.at("display_range_ns")), mmRange = range(settings.at("display_range_mm"));
    // Odd bin count and half-bin extension place zero exactly at a bin center.
    const int bins = 2 * modulus / width + 1; const double extent = modulus + .5 * width;
    TFile source(peakPath.c_str(), "READ"); require(!source.IsZombie(), "cannot open internal TDC peak ROOT");
    const auto* selection = source.Get<TNamed>("selection_mode");
    const std::string selectionMode = selection ? selection->GetTitle() : "matched_physics_events";
    require(selectionMode == "all_records" || selectionMode == "matched_physics_events", "unknown source selection mode");
    const bool allRecords = selectionMode == "all_records";
    auto* original = source.Get<TNamed>("configuration_json"); require(original, "missing peak configuration"); const auto saved = Json::parse(original->GetTitle());
    require(saved.at("tdc") == cfg.at("tdc") && saved.at("planes") == cfg.at("planes"), "TDC unit or plane mapping differs from peak input");
    std::map<std::string, Chamber> chambers; Json origins = Json::object(); std::string runTitle;
    for (const auto& plane : cfg.at("planes")) {
        const std::string name = plane.at("name"), chamber = plane.at("chamber"), coordinate = plane.at("coordinate"), stream = plane.at("stream");
        auto& c = chambers[chamber]; require(c.stream.empty() || c.stream == stream, "X/Y must use same record stream"); c.name = chamber; c.stream = stream;
        auto* hist = source.Get<TH1D>((name + "_tdc_counts").c_str()); require(hist && hist->GetEntries() > 0, "missing/nonpopulated peak histogram for " + name);
        runTitle = hist->GetTitle(); Axis axis; axis.plane = name; axis.channel = plane.at("channel"); axis.peak = hist->GetBinCenter(hist->GetMaximumBin()); axis.velocity = plane.at("drift_velocity_mm_per_ns");
        require(axis.channel < 128 && axis.peak >= 0 && axis.peak < modulus && std::isfinite(axis.velocity) && axis.velocity > 0, "invalid plane/peak/velocity");
        if (coordinate == "x") { require(!c.hasX, "duplicate X plane"); c.x = axis; c.hasX = true; }
        else if (coordinate == "y") { require(!c.hasY, "duplicate Y plane"); c.y = axis; c.hasY = true; }
        else throw std::runtime_error("invalid coordinate");
        origins[name] = {{"channel", axis.channel}, {"peak_count", axis.peak}, {"peak_ns", axis.peak * tick}, {"velocity_mm_per_ns", axis.velocity}, {"provisional_sign", sign}};
    }
    require(chambers.size() == 2, "need two chambers");
    OutputDirectory out(destination, true); TFile output(out.file("jet_xy_centered.root").c_str(), "CREATE"); require(!output.IsZombie(), "cannot create XY ROOT");
    write(TNamed("configuration_json", cfg.dump(2).c_str())); write(TNamed("peak_source_root", fs::canonical(peakPath).c_str())); write(TNamed("peak_origins_json", origins.dump(2).c_str()));
    write(TNamed("selection_mode", selectionMode.c_str()));
    if (auto* events = source.Get<TNamed>("events_input")) write(TNamed("events_input", events->GetTitle()));
    for (const auto* key : {"rayraw1_input", "rayraw2_input"})
        if (auto* input = source.Get<TNamed>(key)) write(TNamed(key, input->GetTitle()));
    const std::string definition = std::string(allRecords
        ? "All input Jet records without physical-event selection, MCP/finger requirements or stamp coincidence. "
        : "Stamp-matched physical-event Jet records retained in jet_tdc_peaks.root. ") +
        "All Cartesian X/Y leading-hit pairs within the same record: Nx * Ny entries per record. delta_t=coordinate_sign*(raw_TDC - full-range maximum-bin center)*nominal_tick; provisional_mm=velocity*delta_t. All leading hits and overflow kept; no cross-record pairing, particle hit disambiguation, additional TDC gate, modulo unwrap or position/T0 calibration. Coordinate orientation follows configured coordinate_sign; physical X/Y signs uncalibrated. Full histograms preserve all pairs; plot axes only zoom.";
    write(TNamed("definition", definition.c_str()));
    std::ofstream table(out.file("summary.tsv")); table.exceptions(std::ios::badbit | std::ios::failbit);
    table << std::setprecision(17) << "chamber\tstream\t" << (allRecords ? "total_records" : "matched_records") << "\trecords_with_xy\tsingle_xy_records\txy_hit_pairs\toverflow_records\tx_peak_count\ty_peak_count\tx_peak_ns\ty_peak_ns\tx_velocity_mm_per_ns\ty_velocity_mm_per_ns\n";
    for (auto& [name, c] : chambers) {
        require(c.hasX && c.hasY && c.x.channel != c.y.channel && (c.stream == "rayraw1" || c.stream == "rayraw2"), "invalid chamber definition");
        c.ns = std::make_unique<TH2D>((name + "_xy_centered_ns").c_str(), (runTitle + ";X: (" + deltaLabel + ") [ns];Y: (" + deltaLabel + ") [ns];Leading-hit pairs / bin").c_str(), bins, -extent * tick, extent * tick, bins, -extent * tick, extent * tick);
        c.mm = std::make_unique<TH2D>((name + "_xy_centered_mm").c_str(), (runTitle + ";X: v_{x}(" + deltaLabel + ") [mm];Y: v_{y}(" + deltaLabel + ") [mm];Leading-hit pairs / bin").c_str(), bins, -extent * tick * c.x.velocity, extent * tick * c.x.velocity, bins, -extent * tick * c.y.velocity, extent * tick * c.y.velocity);
        for (auto* h : {c.ns.get(), c.mm.get()}) { h->SetDirectory(nullptr); h->SetStats(false); h->Sumw2(); }
        auto* records = source.Get<TTree>((c.stream + "_selected_records").c_str()); require(records, "missing selected record audit"); TTreeReader reader(records);
        TTreeReaderValue<Long64_t> entry(reader, "jet_entry"), event(reader, "event_number"); TTreeReaderValue<Bool_t> over(reader, "overflow");
        TTreeReaderValue<std::vector<UInt_t>> channels(reader, "tdc_lead_ch"), values(reader, "tdc_lead");
        output.cd(); TTree audit((c.stream + "_pair_counts").c_str(), allRecords ? "Every input record, including missing X/Y; all same-record Cartesian pairs" : "Every selected record, including missing X/Y; all same-record Cartesian pairs");
        Long64_t index = -1, number = -1, pairs = 0; UInt_t nx = 0, ny = 0; Bool_t overflow = false;
        audit.Branch("jet_entry", &index); audit.Branch("event_number", &number); audit.Branch("x_hits", &nx); audit.Branch("y_hits", &ny); audit.Branch("hit_pairs", &pairs); audit.Branch("overflow", &overflow);
        std::set<Long64_t> seen;
        while (reader.Next()) {
            require(channels->size() == values->size() && seen.insert(*entry).second, "invalid/reused source record"); std::vector<unsigned> xs, ys;
            for (std::size_t i = 0; i < channels->size(); ++i) { require((*values)[i] < modulus, "invalid local TDC count"); if ((*channels)[i] == c.x.channel) xs.push_back((*values)[i]); if ((*channels)[i] == c.y.channel) ys.push_back((*values)[i]); }
            require(!allRecords || *event == -1, "all-record source unexpectedly associates physical events");
            index = *entry; number = *event; overflow = *over; nx = xs.size(); ny = ys.size(); pairs = Long64_t(nx) * ny;
            ++c.records; c.overflow += overflow; c.both += pairs > 0; c.single += nx == 1 && ny == 1; c.pairs += pairs;
            for (auto x : xs) for (auto y : ys) { const double dx = sign * (x - c.x.peak) * tick, dy = sign * (y - c.y.peak) * tick; c.ns->Fill(dx, dy); c.mm->Fill(dx * c.x.velocity, dy * c.y.velocity); }
            require(audit.Fill() > 0, "cannot save pair audit");
        }
        require(reader.GetEntryStatus() == TTreeReader::kEntryBeyondEnd && c.records == records->GetEntries(), "incomplete selected records");
        output.cd(); write(audit); audit.SetDirectory(nullptr);
        for (auto* h : {c.ns.get(), c.mm.get()}) {
            require(h->GetEntries() == c.pairs && h->Integral() == c.pairs, "XY pairs lost outside full histogram");
            artbl::plot::setHistogramEventCount(*h, c.both);
            std::ostringstream note; note << name << " (" << c.stream << ")" << (allRecords ? "\nTotal records = " : "\nMatched records = ") << c.records << "\nOverflow kept = " << c.overflow << "\nZero X = " << c.x.peak << " counts\nZero Y = " << c.y.peak << " counts\nPositive: TDC " << (sign < 0 ? "decreases" : "increases");
            artbl::plot::setHistogramFitSummary(*h, note.str()); write(*h);
        }
        table << name << '\t' << c.stream << '\t' << c.records << '\t' << c.both << '\t' << c.single << '\t' << c.pairs << '\t' << c.overflow << '\t' << c.x.peak << '\t' << c.y.peak << '\t' << c.x.peak * tick << '\t' << c.y.peak * tick << '\t' << c.x.velocity << '\t' << c.y.velocity << '\n';
        for (bool mm : {false, true}) for (bool log : {false, true}) {
            const auto stem = name + "_xy_centered_" + (mm ? "mm" : "ns") + (log ? "_logz" : ""); TCanvas canvas(stem.c_str(), "Peak centered Jet XY", 1200, 1000);
            draw(mm ? *c.mm : *c.ns, mm ? mmRange : nsRange, log);
            for (const auto* ext : {".png", ".pdf"}) saveHistogramCanvas(canvas, out.file(stem + ext));
        }
        std::cout << name << ": records with X/Y=" << c.both << ", all same-record hit pairs=" << c.pairs << ", peak origins=" << c.x.peak << ", " << c.y.peak << " counts\n";
    }
    for (bool mm : {false, true}) for (bool log : {false, true}) {
        const auto stem = std::string("jet_xy_centered_") + (mm ? "mm" : "ns") + (log ? "_logz" : ""); TCanvas canvas(stem.c_str(), "Peak centered Jet XY", 2200, 1050); canvas.Divide(2, 1); int i = 0;
        for (const auto* name : {"upstream", "downstream"}) { auto& c = chambers.at(name); canvas.cd(++i); draw(mm ? *c.mm : *c.ns, mm ? mmRange : nsRange, log); }
        for (const auto* ext : {".png", ".pdf"}) saveHistogramCanvas(canvas, out.file(stem + ext));
    }
    table.close(); output.Close(); require(!output.TestBit(TFile::kWriteError), "cannot close centered XY ROOT"); out.publish();
}
}
int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") { std::cout << "Usage: plot_jet_xy_centered DRIFT_CONFIG.json JET_TDC_PEAKS.root OUT_DIR\nAll same-record X/Y hit combinations; input may contain all_records or matched_physics_events; mode propagated.\nSubtract all-hit maximum-bin centers; ns and provisional mm; physical signs uncalibrated.\n"; return 0; }
    try { require(argc == 4, "need DRIFT_CONFIG.json JET_TDC_PEAKS.root OUT_DIR; see --help"); gROOT->SetBatch(true); gStyle->SetPalette(kViridis); analyze(argv[1], argv[2], argv[3]); }
    catch (const std::exception& e) { std::cerr << "plot_jet_xy_centered: " << e.what() << '\n'; return 1; } return 0;
}
