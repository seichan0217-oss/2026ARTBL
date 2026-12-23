#include <TFile.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs = std::filesystem;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
void makeAmaneq(const fs::path& path, bool wrap = false) {
    TFile file(path.c_str(), "RECREATE"); TTree tree("tree", "");
    UInt_t fem = 0xa0d, type = 5, hbf = 0; Bool_t hbd = true;
    std::vector<UInt_t> channel, tdc, tot, word;
    tree.Branch("fem_id", &fem); tree.Branch("fem_type", &type); tree.Branch("has_hbd1", &hbd); tree.Branch("hbf", &hbf);
    tree.Branch("channel", &channel); tree.Branch("tdc", &tdc); tree.Branch("tot", &tot); tree.Branch("word_type", &word);
    const auto add = [&](unsigned ch, unsigned ns) { channel.push_back(ch); tdc.push_back(type == 5 ? ns * 1024 : ns); tot.push_back(100); word.push_back(0x0b); };
    const auto clear = [&] { channel.clear(); tdc.clear(); tot.clear(); word.clear(); };
    for (unsigned group = 0; group < (wrap ? 2u : 1u); ++group) {
        hbf = wrap && group == 0 ? 16777215 : 0;
        for (unsigned i = wrap ? group * 2 + 1 : 1; i <= (wrap ? group * 2 + 2 : 4); ++i) {
            add(8, i * 102400);
            const int delta = i <= 2 ? 50 : 51;
            add(9, i * 102400 + (i % 2 ? -delta : delta));
        }
        tree.Fill(); clear();
    }
    fem = 0xa0b; type = 6;
    for (unsigned group = 0; group < (wrap ? 2u : 1u); ++group) {
        hbf = wrap && group == 0 ? 16777215 : 0;
        for (unsigned i = wrap ? group * 2 + 1 : 1; i <= (wrap ? group * 2 + 2 : 4); ++i) {
            add(0, i * 102400 - 70); add(1, i * 102400 - 64); add(2, i * 102400);
            if (i != 3) add(47, i * 102400 - 35);
            const int delta = i <= 2 ? 50 : 51;
            add(4, i * 102400 + (i % 2 ? -delta : delta));
            add(48, i * 102400); // outside the requested payload
            if (i == 1) { add(3, 102400 - 25); add(3, 102400 - 15); }
        }
        tree.Fill(); clear();
    }
    tree.Write();
}
void makeRayraw(const fs::path& path, unsigned stream, bool malformed = false, bool wrap = false) {
    TFile file(path.c_str(), "RECREATE"); TTree tree("tree", "");
    UInt_t event = 0, stamp = 0; Bool_t has = true, overflow = false;
    std::vector<UInt_t> adc, leadCh, lead, trailCh, trail;
    tree.Branch("event_number", &event); tree.Branch("stamp", &stamp); tree.Branch("has_stamp", &has); tree.Branch("overflow", &overflow);
    tree.Branch("adc_ch", &adc); tree.Branch("adc_coarse", &adc); tree.Branch("adc", &adc);
    tree.Branch("tdc_lead_ch", &leadCh); tree.Branch("tdc_lead", &lead); tree.Branch("tdc_trail_ch", &trailCh); tree.Branch("tdc_trail", &trail);
    if (stream == 0) { stamp = 100 + (wrap ? 16776704 : 0); tree.Fill(); }
    else {
        event = 10 + stream; stamp = (stream == 1 ? 100 : 200) + 1 + (wrap ? 16776704 : 0); overflow = true;
        leadCh = {25, 25, 13, 127}; lead = {0, 8000, 9000, 32767}; trailCh = {13, 25}; trail = {9100, 8100};
        if (malformed) lead.pop_back();
        tree.Fill();
        event = 20 + stream; stamp = 301; overflow = false;
        leadCh.clear(); lead.clear(); trailCh.clear(); trail.clear(); tree.Fill();
        event = 30 + stream; stamp = 401; has = false; leadCh = {25}; lead = {123}; tree.Fill();
    }
    tree.Write();
}
int run(const char* binary, const fs::path& dir, const std::string& tag, bool jets, bool bad = false, Long64_t lrWindow = -1) {
    const auto child = fork(); require(child >= 0, "fork failed");
    if (!child) {
        std::vector<std::string> args{binary, (dir / "amaneq.root").string(), (dir / "rayraw0.root").string(), (dir / tag).string()};
        if (lrWindow >= 0) { args.push_back("--lr-sync-window-ns"); args.push_back(std::to_string(lrWindow)); }
        if (jets) {
            const std::vector<std::string> extra{"--jet-config", (dir / "jet.json").string(), "--jet1-root", (dir / (bad ? "bad.root" : "rayraw1.root")).string(), "--jet2-root", (dir / "rayraw2.root").string()};
            args.insert(args.end(), extra.begin(), extra.end());
        }
        std::vector<char*> argv; for (auto& arg : args) argv.push_back(arg.data()); argv.push_back(nullptr);
        execv(binary, argv.data()); _exit(127);
    }
    int status = 0; waitpid(child, &status, 0); return WIFEXITED(status) ? WEXITSTATUS(status) : 128;
}
void check(const fs::path& path, bool jets, bool wrap = false, bool wide = false) {
    TFile file(path.c_str()); auto* tree = file.Get<TTree>("events"); require(tree && tree->GetEntries() == 4, "payload changed event acceptance");
    require(!tree->GetBranch("jet_x") && !tree->GetBranch("jet_y"), "unexpected XY payload");
    TTreeReader r(tree); TTreeReaderValue<Long64_t> time(r, "timestamp_ticks");
    TTreeReaderArray<Long64_t> lr(r, "lr_timestamp_ticks"), entry(r, "lr_entry");
    TTreeReaderArray<Bool_t> has(r, "lr_has_hit"), jetMatch(r, "jet_has_match"), hrHas(r, "hr_has_hit");
    TTreeReaderArray<double> dt(r, "lr_dt_ns"), rawDt(r, "lr_raw_dt_ns");
    // hr_raw_dt_ns must be hr_dt_ns without the per-channel hr_sync_offsets shift.
    std::vector<double> hrShift(19, std::nan(""));
    { auto* table = file.Get<TTree>("hr_sync_offsets"); require(table && table->GetEntries() == 19, "missing HR offset table");
      TTreeReader o(table); TTreeReaderValue<UInt_t> c(o, "channel"); TTreeReaderValue<double> s(o, "timestamp_shift_ns");
      while (o.Next()) hrShift.at(*c) = *s; }
    TTreeReaderArray<Long64_t> hrTime(r, "hr_timestamp_ticks");
    TTreeReaderArray<double> hrDt(r, "hr_dt_ns"), hrRawDt(r, "hr_raw_dt_ns");
    unsigned hrHits = 0;
    TTreeReaderValue<Long64_t> event1(r, "jet1_event_number"), event2(r, "jet2_event_number");
    TTreeReaderValue<Bool_t> overflow(r, "jet1_overflow");
    TTreeReaderValue<std::vector<UInt_t>> ch1(r, "jet1_tdc_lead_ch"), lead1(r, "jet1_tdc_lead"), trailCh1(r, "jet1_tdc_trail_ch"), trail1(r, "jet1_tdc_trail"), lead2(r, "jet2_tdc_lead");
    TTreeReaderValue<std::vector<double>> ns1(r, "jet1_tdc_lead_ns"), trailNs1(r, "jet1_tdc_trail_ns");
    unsigned i = 0;
    while (r.Next()) {
        ++i; const Long64_t epoch = wrap ? (i <= 2 ? 16777215LL : 16777216LL) * 524288 * 1024 : 0;
        require(lr.GetSize() == 48 && has.GetSize() == 48 && *time == epoch + i * 102400LL * 1024, "bad LR length or event identity");
        require(hrRawDt.GetSize() == 19, "bad HR raw length");
        for (unsigned c = 0; c < 19; ++c) {
            if (!hrHas[c]) { require(std::isnan(hrRawDt[c]), "HR raw time of a missing hit is not NaN"); continue; }
            ++hrHits;
            require(hrRawDt[c] == static_cast<double>(hrTime[c] - hrTime[8]) / 1024., "HR raw time differs from raw timestamps");
            require(std::abs(hrDt[c] - hrRawDt[c] - hrShift[c]) < 1e-9, "HR corrected - raw differs from hr_sync_offsets");
        }
        require(has[0] && has[1] && has[2] && std::abs(dt[0]) < 1e-9 && std::abs(dt[1]) < 1e-9 && dt[2] == 0, "existing LR semantics changed");
        require(has[4] == (wide && i <= 2) && !hrHas[9], "LR-only window or inclusive endpoint selection wrong");
        if (has[4]) require(dt[4] == (i % 2 ? -50 : 50), "LR endpoint time wrong");
        require(!has[46] && entry[46] == -1 && lr[46] == -1 && std::isnan(dt[46]), "empty channel is not missing");
        require(has[47] == (i != 3), "LR47 missing flag wrong");
        if (i != 3) require(lr[47] == *time - 35 * 1024 && rawDt[47] == -35 && dt[47] == 0, "LR47 raw/corrected time wrong");
        else require(lr[47] == -1 && entry[47] == -1 && std::isnan(dt[47]), "LR47 payload not reset");
        if (i == 1) require(has[3] && lr[3] == *time - 15 * 1024 && dt[3] == 0, "supplementary LR nearest selection wrong");
        else require(!has[3], "LR3 payload leaked across events");
        require(jetMatch[0] == (jets && (i == 1 || i == 3)) && jetMatch[1] == (jets && (i == 2 || i == 3)), "DC matching changed");
        if (jets && i == 1) {
            require(*event1 == 11 && *overflow && *ch1 == std::vector<UInt_t>({25,25,13,127}) && *lead1 == std::vector<UInt_t>({0,8000,9000,32767}), "DC leading payload not preserved");
            require(*ns1 == std::vector<double>({0,5000,5625,20479.375}), "DC count-to-ns wrong");
            require(*trailCh1 == std::vector<UInt_t>({13,25}) && *trail1 == std::vector<UInt_t>({9100,8100}) && *trailNs1 == std::vector<double>({5687.5,5062.5}), "DC trailing payload wrong");
        } else require(lead1->empty() && ns1->empty() && trail1->empty() && trailNs1->empty() && !*overflow && *event1 == (jets && i == 3 ? 21 : -1), "empty/unmatched DC payload not reset");
        require(*event2 == (jets && i == 2 ? 12 : jets && i == 3 ? 22 : -1), "stream2 event identity wrong");
        require(lead2->size() == (jets && i == 2 ? 4u : 0u), "stream2 payload wrong");
    }
    require(r.GetEntryStatus() == TTreeReader::kEntryBeyondEnd && i == 4, "event read failed");
    require(hrHits >= 4, "fixture lost the HR hits that test hr_raw_dt_ns");
    auto* offsets = file.Get<TTree>("lr_sync_offsets"); require(offsets && offsets->GetEntries() == 48, "missing LR offset table");
    TTreeReader o(offsets); TTreeReaderValue<UInt_t> ch(o,"channel"); TTreeReaderValue<double> shift(o,"timestamp_shift_ns");
    while(o.Next()) { if(*ch == 47) require(*shift == 35,"wrong LR47 offset"); if(*ch == 46) require(std::isnan(*shift),"uncalibrated offset should be NaN"); if(*ch == 2) require(*shift == 0,"L0 must stay unshifted"); }
    TTreeReader config(file.Get<TTree>("build_config"));
    TTreeReaderValue<Long64_t> lrWindow(config,"lr_sync_window_ns"), hrWindow(config,"hr_sync_window_ns"), fingerWindow(config,"coincidence_window_ns");
    require(config.Next() && *lrWindow == (wide ? 50 : 10) && *hrWindow == 10 && *fingerWindow == 10,"independent matching window metadata wrong");
    if(jets) require(file.Get<TParameter<double>>("jet_internal_tdc_tick_ns")->GetVal() == .625, "missing TDC conversion provenance");
}
int main(int argc, char** argv) {
    if (argc != 2) return 1;
    std::string pattern = "/tmp/artbl-event-payload.XXXXXX"; if (!mkdtemp(pattern.data())) return 1; const fs::path dir(pattern);
    try {
        makeAmaneq(dir / "amaneq.root"); for (unsigned i = 0; i < 3; ++i) makeRayraw(dir / ("rayraw" + std::to_string(i) + ".root"), i);
        makeRayraw(dir / "bad.root", 1, true);
        { std::ofstream c(dir / "jet.json"); c << R"({"tdc":{"nominal_tick_ns":0.625},"timestamp_match":{"half_width_ns":10,"offset_subtracted_ns":{"rayraw1":1024,"rayraw2":1024}}})"; }
        require(run(argv[1],dir,"plain",false) == 0,"plain build failed"); check(dir/"plain/events.root",false);
        require(run(argv[1],dir,"jets",true) == 0,"DC payload build failed"); check(dir/"jets/events.root",true);
        require(run(argv[1],dir,"lr50",true,false,50) == 0,"LR50 build failed"); check(dir/"lr50/events.root",true,false,true);
        const auto wrapped = dir / "wrapped"; fs::create_directory(wrapped);
        makeAmaneq(wrapped / "amaneq.root", true);
        for (unsigned i = 0; i < 3; ++i) makeRayraw(wrapped / ("rayraw" + std::to_string(i) + ".root"), i, false, true);
        fs::copy_file(dir / "jet.json", wrapped / "jet.json");
        require(run(argv[1],wrapped,"jets",true) == 0,"HBF rollover build failed"); check(wrapped/"jets/events.root",true,true);
        require(run(argv[1],dir,"bad",true,true) != 0 && !fs::exists(dir/"bad/events.root"),"malformed DC was published");
        fs::remove_all(dir); std::cout << "Event payload: LR47 alignment/missing channels, all DC hits/count/ns/overflow, empty/unmatched reset, unchanged acceptance 24-bit HBF rollover and malformed-input rollback verified\n"; return 0;
    } catch(const std::exception& e) { std::cerr << e.what() << "; fixture " << dir << '\n'; return 1; }
}
