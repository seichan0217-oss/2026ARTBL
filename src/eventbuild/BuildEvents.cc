#include "OutputDirectory.h"
#include "BuildEventRun.h"
#include "JetRecordMatcher.h"
#include "JetTdcRecordReader.h"
#include <TParameter.h>
#include <TNamed.h>
#include "DetectorMapping.h"
#include "RayrawAdcExtrema.h"
#include "TdcBoard.h"
#include "UniqueTimestampSelector.h"
#include "TimestampCommandPaths.h"

#include <TTreeReaderValue.h>

#include <cmath>
#include <iostream>
#include <fstream>
#include <set>

namespace {
constexpr unsigned referenceChannel = 8;
constexpr unsigned lrChannelCount = 48;
using artbl::hrNames;
using artbl::adcNames;
constexpr auto missing = std::numeric_limits<Double_t>::quiet_NaN();

struct Options {
    Long64_t coincidence = 10, hrSync = 10, hrCalibration = 1000, rayrawLookback = 4000, l0Window = 4000, mcppmtVeto = 100;
    Long64_t lrSync = -1; // Unspecified: preserve the previous shared HR/LR window.
    Double_t adcSampleRateMHz = 75.0, adcTimestampOffsetNs = 0.0;
    std::string eventSelection = "mcppmt_unique";
    std::string mcppmtVetoPolicy = "reject_all", fingerHitPolicy = "single";
    std::string jetConfig;
    std::array<std::filesystem::path, 2> jetPaths;
    bool unique() const { return eventSelection == "mcppmt_unique"; }
};

Options parseOptions(const std::vector<char*>& args)
{
    Options options;
    const std::map<std::string_view, Long64_t*> windows{
        {"--coincidence-window-ns", &options.coincidence}, {"--hr-sync-window-ns", &options.hrSync},
        {"--lr-sync-window-ns", &options.lrSync},
        {"--hr-calibration-window-ns", &options.hrCalibration}, {"--rayraw-window-ns", &options.rayrawLookback},
        {"--l0-window-ns", &options.l0Window}, {"--mcppmt-veto-ns", &options.mcppmtVeto}
    };
    const std::map<std::string_view, Double_t*> numbers{
        {"--adc-sample-rate-mhz", &options.adcSampleRateMHz},
        {"--adc-timestamp-offset-ns", &options.adcTimestampOffsetNs}
    };
    std::set<std::string_view> seen;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view name = args[i];
        if (name == "--jet-config" || name == "--jet1-root" || name == "--jet2-root") {
            if (!seen.insert(name).second || ++i == args.size()) throw std::runtime_error("missing/duplicate Jet option");
            if (name == "--jet-config") options.jetConfig = args[i];
            else options.jetPaths[name == "--jet1-root" ? 0 : 1] = args[i];
            continue;
        }
        if (name == "--mcppmt-veto-policy" || name == "--finger-hit-policy") {
            if (!seen.insert(name).second || ++i == args.size()) throw std::runtime_error("missing/duplicate hit-policy option");
            auto& value = name == "--mcppmt-veto-policy" ? options.mcppmtVetoPolicy : options.fingerHitPolicy;
            value = args[i];
            if (name == "--mcppmt-veto-policy" ? (value != "reject_all" && value != "keep_first") : (value != "single" && value != "nearest"))
                throw std::runtime_error("--mcppmt-veto-policy requires reject_all|keep_first; --finger-hit-policy requires single|nearest");
            continue;
        }
        if (name == "--event-selection") {
            if (!seen.insert(name).second) throw std::runtime_error("duplicate option " + std::string(name));
            if (++i == args.size()) throw std::runtime_error("--event-selection requires a mode");
            options.eventSelection = args[i];
            if (options.eventSelection != "coincidence_span" && options.eventSelection != "mcppmt_unique") {
                throw std::runtime_error("event selection must be coincidence_span or mcppmt_unique");
            }
            continue;
        }
        const auto option = windows.find(name);
        const auto number = numbers.find(name);
        if (option == windows.end() && number == numbers.end()) throw std::runtime_error("unknown option " + std::string(name));
        if (!seen.insert(name).second) throw std::runtime_error("duplicate option " + std::string(name));
        if (++i == args.size()) throw std::runtime_error(std::string(name) + " requires a value");
        if (option != windows.end()) {
            *option->second = parseUnsigned(args[i], std::numeric_limits<Time>::max() / ticksPerNs, "window in ns");
        } else {
            std::size_t end = 0;
            const std::string value = args[i];
            const auto parsed = std::stod(value, &end);
            if (end != value.size() || !std::isfinite(parsed)
                || (name == "--adc-sample-rate-mhz" ? parsed <= 0 || parsed > 10000 : std::abs(parsed) > 1e9)) {
                throw std::runtime_error("invalid " + std::string(name));
            }
            *number->second = parsed;
        }
    }
    if (!options.unique() && (seen.count("--mcppmt-veto-policy") || seen.count("--finger-hit-policy")))
        throw std::runtime_error("hit-policy options require --event-selection mcppmt_unique");
    if (!options.jetConfig.empty()) {
        if (!options.unique() || options.jetPaths[0].empty() || options.jetPaths[1].empty())
            throw std::runtime_error("Jet matching requires mcppmt_unique and both --jet1-root/--jet2-root");
    } else if (!options.jetPaths[0].empty() || !options.jetPaths[1].empty()) {
        throw std::runtime_error("Jet ROOT paths require --jet-config");
    }
    if (options.lrSync < 0) options.lrSync = options.hrSync;
    return options;
}

struct EventRow {
    Long64_t eventNumber = 0, timestampTicks = 0;
    Double_t coincidenceSpanNs = 0, coincidenceCorrectedSpanNs = 0;
    std::array<Double_t, lrChannelCount> lrDt{}, lrRawDt{};
    std::array<Bool_t, lrChannelCount> lrHasHit{};
    std::array<Long64_t, lrChannelCount> lrTime{}, lrEntry{};
    std::array<UInt_t, lrChannelCount> lrHit{};
    Bool_t l0HasHit = false;
    Double_t l0Dt = missing;
    std::array<Bool_t, hrNames.size()> hrHasHit{};
    std::array<Long64_t, hrNames.size()> hrTime{}, hrEntry{};
    std::array<UInt_t, hrNames.size()> hrHit{}, hrTot{};
    std::array<Double_t, hrNames.size()> hrDt{}, hrRawDt{}, hrQtc{};
    std::array<Bool_t, 2> jetHasMatch{};
    std::array<Long64_t, 2> jetEntry{}, jetTime{};
    std::array<Double_t, 2> jetRawDt{}, jetCorrectedDt{};
    std::array<JetTdcRecord, 2> jetTdc{};
    Bool_t rayrawHasMatch = false;
    Long64_t rayrawEntry = -1, rayrawTime = -1, rayrawEvent = -1;
    Double_t rayrawDt = missing;
    std::array<Int_t, RayrawAdcExtrema::channelCount> adcMin{}, adcMax{};
    std::vector<UInt_t> adcCh, adcCoarse, adc;
    std::vector<Double_t> adcSampleTimeNs, adcTimeL0Ns;

    void branch(TTree& tree)
    {
        tree.Branch("event_number", &eventNumber, "event_number/L");
        tree.Branch("timestamp_ticks", &timestampTicks, "timestamp_ticks/L");
        tree.Branch("coincidence_span_ns", &coincidenceSpanNs, "coincidence_span_ns/D");
        tree.Branch("coincidence_corrected_span_ns", &coincidenceCorrectedSpanNs, "coincidence_corrected_span_ns/D");
        tree.Branch("lr_has_hit", lrHasHit.data(), "lr_has_hit[48]/O");
        tree.Branch("lr_dt_ns", lrDt.data(), "lr_dt_ns[48]/D");
        tree.Branch("lr_raw_dt_ns", lrRawDt.data(), "lr_raw_dt_ns[48]/D");
        tree.Branch("lr_timestamp_ticks", lrTime.data(), "lr_timestamp_ticks[48]/L");
        tree.Branch("lr_entry", lrEntry.data(), "lr_entry[48]/L");
        tree.Branch("lr_hit_index", lrHit.data(), "lr_hit_index[48]/i");
        tree.Branch("l0_has_hit", &l0HasHit, "l0_has_hit/O");
        tree.Branch("l0_timestamp_ticks", &lrTime[2], "l0_timestamp_ticks/L");
        tree.Branch("l0_dt_ns", &l0Dt, "l0_dt_ns/D");
        tree.Branch("hr_has_hit", hrHasHit.data(), "hr_has_hit[19]/O");
        tree.Branch("hr_timestamp_ticks", hrTime.data(), "hr_timestamp_ticks[19]/L");
        tree.Branch("hr_entry", hrEntry.data(), "hr_entry[19]/L");
        tree.Branch("hr_hit_index", hrHit.data(), "hr_hit_index[19]/i");
        tree.Branch("hr_tot", hrTot.data(), "hr_tot[19]/i");
        tree.Branch("hr_dt_ns", hrDt.data(), "hr_dt_ns[19]/D");
        // Same hit as hr_dt_ns without hr_sync_offsets: raw HR timestamp - raw MCP HR8 timestamp.
        tree.Branch("hr_raw_dt_ns", hrRawDt.data(), "hr_raw_dt_ns[19]/D");
        tree.Branch("hr_qtc_ns", hrQtc.data(), "hr_qtc_ns[19]/D");
        tree.Branch("jet_has_match", jetHasMatch.data(), "jet_has_match[2]/O");
        tree.Branch("jet_entry", jetEntry.data(), "jet_entry[2]/L");
        tree.Branch("jet_timestamp_ticks", jetTime.data(), "jet_timestamp_ticks[2]/L");
        tree.Branch("jet_raw_dt_ns", jetRawDt.data(), "jet_raw_dt_ns[2]/D");
        tree.Branch("jet_corrected_dt_ns", jetCorrectedDt.data(), "jet_corrected_dt_ns[2]/D");
        for (unsigned i = 0; i < jetTdc.size(); ++i) jetTdc[i].branch(tree, "jet" + std::to_string(i + 1));
        tree.Branch("rayraw_has_match", &rayrawHasMatch, "rayraw_has_match/O");
        tree.Branch("rayraw_entry", &rayrawEntry, "rayraw_entry/L");
        tree.Branch("rayraw_timestamp_ticks", &rayrawTime, "rayraw_timestamp_ticks/L");
        tree.Branch("rayraw_event_number", &rayrawEvent, "rayraw_event_number/L");
        tree.Branch("rayraw_dt_ns", &rayrawDt, "rayraw_dt_ns/D");
        tree.Branch("adc_min", adcMin.data(), "adc_min[32]/I");
        tree.Branch("adc_max", adcMax.data(), "adc_max[32]/I");
        tree.Branch("adc_ch", &adcCh);
        tree.Branch("adc_coarse", &adcCoarse);
        tree.Branch("adc", &adc);
        tree.Branch("adc_sample_time_ns", &adcSampleTimeNs);
        tree.Branch("adc_time_l0_ns", &adcTimeL0Ns);
    }

    void setTrigger(const McppmtCoincidence& trigger, bool mcppmtCentered, const std::array<HrOffset, lrChannelCount>& shifts)
    {
        timestampTicks = mcppmtCentered ? trigger.hr8->time : trigger.lrMidpoint;
        const auto first = std::min({trigger.lr0->time, trigger.lr1->time, trigger.hr8->time});
        const auto last = std::max({trigger.lr0->time, trigger.lr1->time, trigger.hr8->time});
        coincidenceSpanNs = static_cast<double>(last - first) / ticksPerNs;
        lrTime.fill(-1); lrEntry.fill(-1); lrHit.fill(0);
        lrHasHit.fill(false); lrRawDt.fill(missing); lrDt.fill(missing);
        lrTime[0] = trigger.lr0->time; lrTime[1] = trigger.lr1->time;
        lrEntry[0] = trigger.lr0->entry; lrEntry[1] = trigger.lr1->entry;
        lrHit[0] = trigger.lr0->hit; lrHit[1] = trigger.lr1->hit;
        lrHasHit[0] = lrHasHit[1] = true;
        for (unsigned ch = 0; ch < 2; ++ch) {
            lrRawDt[ch] = static_cast<double>(lrTime[ch] - trigger.hr8->time) / ticksPerNs;
            lrDt[ch] = lrRawDt[ch] + (mcppmtCentered ? shifts[ch].meanNs : 0);
        }
        lrRawDt[2] = lrDt[2] = missing;
        coincidenceCorrectedSpanNs = std::max({0., lrDt[0], lrDt[1]}) - std::min({0., lrDt[0], lrDt[1]});
    }

    void setL0(const Timestamp* hit)
    {
        l0HasHit = lrHasHit[2] = hit != nullptr;
        lrTime[2] = hit ? hit->time : -1;
        lrEntry[2] = hit ? hit->entry : -1;
        lrHit[2] = hit ? hit->hit : 0;
        l0Dt = hit ? static_cast<double>(hit->time - timestampTicks) / ticksPerNs : missing;
        lrRawDt[2] = lrDt[2] = l0Dt;
    }

    void setLr(unsigned ch, const Timestamp* hit, Time reference, long double shiftNs)
    {
        lrHasHit[ch] = hit != nullptr;
        lrTime[ch] = hit ? hit->time : -1;
        lrEntry[ch] = hit ? hit->entry : -1;
        lrHit[ch] = hit ? hit->hit : 0;
        lrRawDt[ch] = hit ? static_cast<double>(hit->time - reference) / ticksPerNs : missing;
        lrDt[ch] = hit ? (static_cast<long double>(hit->time - reference) + shiftNs * ticksPerNs) / ticksPerNs : missing;
    }

    void setHr(unsigned ch, const Timestamp* hit, Time reference, long double shiftNs)
    {
        hrHasHit[ch] = hit != nullptr;
        hrTime[ch] = hit ? hit->time : -1;
        hrEntry[ch] = hit ? hit->entry : -1;
        hrHit[ch] = hit ? hit->hit : 0;
        hrTot[ch] = hit ? hit->tot : 0;
        hrDt[ch] = hit ? (static_cast<long double>(hit->time - reference) + shiftNs * ticksPerNs) / ticksPerNs : missing;
        hrRawDt[ch] = hit ? static_cast<double>(hit->time - reference) / ticksPerNs : missing;
        hrQtc[ch] = hit ? static_cast<double>(hit->tot) / ticksPerNs : missing;
    }

    void setRayraw(const Timestamp* hit)
    {
        rayrawHasMatch = hit != nullptr;
        rayrawEntry = hit ? hit->entry : -1;
        rayrawTime = hit ? hit->time : -1;
        rayrawEvent = hit ? static_cast<Long64_t>(hit->event) : -1;
        rayrawDt = hit ? static_cast<double>(hit->time - timestampTicks) / ticksPerNs : missing;
        adcMin.fill(-1);
        adcMax.fill(-1);
        adcCh.clear();
        adcCoarse.clear();
        adc.clear();
        adcSampleTimeNs.clear();
        adcTimeL0Ns.clear();
    }
};

void fill(TTree& tree)
{
    if (tree.Fill() < 0) throw std::runtime_error(std::string("cannot fill ") + tree.GetName());
}

void write(TTree& tree)
{
    if (tree.Write() <= 0) throw std::runtime_error(std::string("cannot write ") + tree.GetName());
}

void writeChannelMap()
{
    std::string source, detector;
    UInt_t channel = 0;
    TTree map("channel_map", "Physical channels and detector wiring");
    map.Branch("source", &source);
    map.Branch("channel", &channel, "channel/i");
    map.Branch("detector", &detector);
    source = "lr";
    for (channel = 0; channel < lrChannelCount; ++channel) {
        detector = channel < 2 ? "mcppmt_coincidence_" + std::to_string(channel)
            : channel == 2 ? "L0" : "lr_ch" + std::to_string(channel);
        fill(map);
    }
    source = "hr";
    for (channel = 0; channel < hrNames.size(); ++channel) {
        detector = hrNames[channel];
        fill(map);
    }
    source = "rayraw";
    for (const auto& [ch, name] : adcNames) {
        channel = ch;
        detector = name;
        fill(map);
    }
    write(map);
}

void writeConfig(const TimestampCommandPaths& paths, Options options, const std::array<HrOffset, hrNames.size()>& shifts, const std::array<HrOffset, lrChannelCount>& lrShifts)
{
    auto amaneq = std::filesystem::absolute(paths.amaneq).string();
    auto rayraw = std::filesystem::absolute(paths.rayraw).string();
    TTree config("build_config", "Input files and matching windows in ns");
    auto eventTimeReference = options.unique() ? std::string("HR ch8") : std::string("LR ch0/ch1 midpoint");
    auto hitReusePolicy = options.unique() ? std::string("forbid") : std::string("allow");
    config.Branch("event_selection", &options.eventSelection);
    config.Branch("event_time_reference", &eventTimeReference);
    config.Branch("hit_reuse_policy", &hitReusePolicy);
    std::string hbfEpoch = "unwrap_per_board_24bit";
    config.Branch("amaneq_hbf_epoch", &hbfEpoch);
    config.Branch("amaneq_input", &amaneq);
    config.Branch("rayraw_input", &rayraw);
    config.Branch("mcppmt_veto_ns", &options.mcppmtVeto, "mcppmt_veto_ns/L");
    auto vetoPolicy = options.unique() ? options.mcppmtVetoPolicy : std::string("keep_first");
    auto fingerPolicy = options.unique() ? options.fingerHitPolicy : std::string("legacy_span");
    std::string vetoDefinition = vetoPolicy == "reject_all"
        ? "reject every MCP hit having any other decoded leading MCP hit within +/-mcppmt_veto_ns, inclusive; before LR coincidence; 0 ns option disables MCP isolation"
        : "keep first accepted HR ch8; inclusive upper bound; rejected hits do not extend veto";
    std::string fingerPopulation = options.unique()
        ? "all decoded leading LR hits before consumption; each ch separately; raw LR + fixed offset - MCP; inclusive +/-coincidence_window_ns"
        : "not applied; legacy three-channel span selection";
    config.Branch("mcppmt_veto_policy", &vetoPolicy);
    config.Branch("mcppmt_veto_definition", &vetoDefinition);
    config.Branch("finger_hit_policy", &fingerPolicy);
    config.Branch("finger_multiplicity_population", &fingerPopulation);
    config.Branch("coincidence_window_ns", &options.coincidence, "coincidence_window_ns/L");
    Bool_t lrOffsetCorrected = options.unique();
    std::string lrTimeDefinition = options.unique() ? "raw LR timestamp + lr_sync_offsets.timestamp_shift_ns - raw MCP HR8 timestamp" : "raw LR timestamp - raw MCP HR8 timestamp; legacy span selection";
    config.Branch("lr_offset_correction", &lrOffsetCorrected, "lr_offset_correction/O");
    config.Branch("lr_coincidence_time_definition", &lrTimeDefinition);
    std::string hrTimeDefinition = "hr_dt_ns = raw HR timestamp + hr_sync_offsets.timestamp_shift_ns - raw MCP HR8 timestamp; hr_raw_dt_ns = same hit without the shift; hit chosen with the shift applied";
    config.Branch("hr_time_definition", &hrTimeDefinition);
    config.Branch("lr_calibration_window_ns", &options.hrCalibration, "lr_calibration_window_ns/L");
    UInt_t lrChannels = lrChannelCount, schemaVersion = 2;
    std::string lrSupplementaryPolicy = "LR3..47: nearest offset-corrected leading hit to MCP HR8 within +/-lr_sync_window_ns; offsets from nearest raw hits within +/-hr_calibration_window_ns; no event veto; hit reuse follows hit_reuse_policy";
    config.Branch("event_schema_version", &schemaVersion, "event_schema_version/i");
    config.Branch("lr_channel_count", &lrChannels, "lr_channel_count/i");
    config.Branch("lr_supplementary_policy", &lrSupplementaryPolicy);
    config.Branch("lr_sync_window_ns", &options.lrSync, "lr_sync_window_ns/L");
    config.Branch("hr_sync_window_ns", &options.hrSync, "hr_sync_window_ns/L");
    config.Branch("hr_calibration_window_ns", &options.hrCalibration, "hr_calibration_window_ns/L");
    config.Branch("rayraw_lookback_ns", &options.rayrawLookback, "rayraw_lookback_ns/L");
    config.Branch("adc_sample_rate_mhz", &options.adcSampleRateMHz, "adc_sample_rate_mhz/D");
    config.Branch("adc_timestamp_offset_ns", &options.adcTimestampOffsetNs, "adc_timestamp_offset_ns/D");
    std::string adcTimeReference = "LR ch2";
    UInt_t l0Channel = 2;
    config.Branch("l0_channel", &l0Channel, "l0_channel/i");
    config.Branch("l0_match_window_ns", &options.l0Window, "l0_match_window_ns/L");
    config.Branch("adc_time_reference", &adcTimeReference);
    fill(config);
    write(config);

    UInt_t channel = 0;
    ULong64_t pairs = 0;
    Double_t shift = 0;
    TTree offsets("hr_sync_offsets", "Shift added to HR timestamps to align to HR ch8");
    offsets.Branch("channel", &channel, "channel/i");
    offsets.Branch("pairs", &pairs, "pairs/l");
    offsets.Branch("timestamp_shift_ns", &shift, "timestamp_shift_ns/D");
    for (channel = 0; channel < shifts.size(); ++channel) {
        pairs = shifts[channel].pairs;
        shift = pairs || channel == referenceChannel ? shifts[channel].meanNs : missing;
        fill(offsets);
    }
    write(offsets);
    TTree lrOffsets("lr_sync_offsets", "Shift added to LR0..47 timestamps; LR2 L0 stays unshifted");
    lrOffsets.Branch("channel", &channel, "channel/i");
    lrOffsets.Branch("pairs", &pairs, "pairs/l");
    lrOffsets.Branch("timestamp_shift_ns", &shift, "timestamp_shift_ns/D");
    for (channel = 0; channel < lrShifts.size(); ++channel) {
        pairs = lrShifts[channel].pairs;
        shift = channel == 2 || (channel < 2 && !options.unique()) ? 0
            : pairs ? lrShifts[channel].meanNs : missing;
        fill(lrOffsets);
    }
    write(lrOffsets);
}

const Timestamp* findRayraw(const std::vector<Timestamp>& times, Time reference, Time window)
{
    const auto after = std::upper_bound(times.begin(), times.end(), reference,
        [](Time time, const Timestamp& hit) { return time < hit.time; });
    if (after == times.begin()) return nullptr;
    const auto previous = std::prev(after);
    return reference - previous->time <= window ? &*previous : nullptr;
}

void buildEvents(const TimestampCommandPaths& paths, const Options& options, const OutputDirectory& output)
{
    AmaneqChannelSelection selection;
    selection[lr] = AmaneqBoardChannels{TdcBoard::parse("lr").fem, {}};
    for (unsigned ch = 0; ch < lrChannelCount; ++ch) selection[lr]->channels.push_back(ch);
    selection[hr] = AmaneqBoardChannels{TdcBoard::parse("hr").fem, {}};
    for (unsigned ch = 0; ch < hrNames.size(); ++ch) selection[hr]->channels.push_back(ch);
    // Unwrap the 24-bit HBF separately per board before matching across the rollover.
    const auto amaneq = readAmaneqChannels(paths.amaneq, selection, true, HbfEpoch::unwrap);
    const auto& hrChannels = amaneq.samples[hr];
    const auto& references = hrChannels.at(referenceChannel);
    const auto& l0Hits = amaneq.samples[lr].at(2);
    const std::optional<Time> veto = options.mcppmtVeto ? std::optional<Time>(options.mcppmtVeto * ticksPerNs) : std::nullopt;
    std::array<HrOffset, lrChannelCount> lrOffsets{};
    for (unsigned ch = 0; ch < lrOffsets.size(); ++ch)
        if (ch != 2 && (ch >= 3 || options.unique())) lrOffsets[ch] = measureHrOffset(amaneq.samples[lr].at(ch), references, options.hrCalibration * ticksPerNs);
    McppmtSelectionSummary selectionCounts;
    const auto coincidences = options.unique()
        ? findUniqueMcppmtCoincidences(amaneq, options.coincidence * ticksPerNs, veto, {lrOffsets[0].meanNs, lrOffsets[1].meanNs},
            {options.mcppmtVetoPolicy == "reject_all", options.fingerHitPolicy == "single"}, &selectionCounts)
        : findMcppmtCoincidences(amaneq, options.coincidence * ticksPerNs, veto);

    std::array<HrOffset, hrNames.size()> offsets{};
    for (const auto& [ch, hits] : hrChannels) {
        if (ch != referenceChannel) offsets[ch] = measureHrOffset(hits, references, options.hrCalibration * ticksPerNs);
    }

    TimeSeries rayTimes;
    rayTimes.firstFrame = amaneq.firstFrame;
    readRayrawTimes(paths.rayraw, rayTimes);
    std::array<std::optional<UniqueTimestampSelector>, hrNames.size()> hrAvailable;
    std::array<std::optional<UniqueTimestampSelector>, lrChannelCount> lrAvailable;
    std::optional<UniqueTimestampSelector> l0Available, rayAvailable;
    if (options.unique()) {
        for (const auto& [ch, hits] : hrChannels) {
            if (ch != referenceChannel) hrAvailable[ch].emplace(hits);
        }
        for (unsigned ch = 3; ch < lrChannelCount; ++ch) lrAvailable[ch].emplace(amaneq.samples[lr].at(ch));
        l0Available.emplace(l0Hits);
        rayAvailable.emplace(rayTimes.samples[rayraw]);
    }
    std::unique_ptr<JetRecordMatcher> jets;
    std::array<std::unique_ptr<JetTdcRecordReader>, 2> jetReaders;
    if (!options.jetConfig.empty()) {
        if (!amaneq.firstFrame) throw std::runtime_error("missing AMANEQ epoch for Jet matching");
        jets = std::make_unique<JetRecordMatcher>(options.jetConfig, options.jetPaths, *amaneq.firstFrame);
        const auto tickNs = jets->configuration().at("tdc").at("nominal_tick_ns").get<double>();
        for (unsigned i = 0; i < jetReaders.size(); ++i)
            jetReaders[i] = std::make_unique<JetTdcRecordReader>(options.jetPaths[i], tickNs);
    }
    RootInput raw(paths.rayraw, {"adc_ch", "adc_coarse", "adc"});
    TTreeReader reader(raw.tree());
    TTreeReaderValue<std::vector<UInt_t>> channels(reader, "adc_ch"), coarse(reader, "adc_coarse"), samples(reader, "adc");
    std::array<bool, RayrawAdcExtrema::channelCount> wired{};
    for (const auto& adc : adcNames) wired[adc.first] = true;

    const auto path = output.file("events.root");
    TFile result(path.c_str(), "RECREATE");
    if (result.IsZombie()) throw std::runtime_error("cannot create " + path.string());
    EventRow row;
    TTree events("events", options.unique()
        ? "MCP-PMT centered coincidences with no reused hits"
        : "One event per LR ch0, LR ch1 and HR ch8 coincidence");
    row.branch(events);
    std::size_t matched = 0, l0Matched = 0;
    std::array<std::size_t, 2> jetMatched{};
    for (const auto& trigger : coincidences) {
        row.setTrigger(trigger, options.unique(), lrOffsets);
        const auto* l0Hit = options.unique()
            ? l0Available->closest(row.timestampTicks, options.l0Window * ticksPerNs)
            : closestTimestamp(l0Hits, row.timestampTicks, options.l0Window * ticksPerNs);
        row.setL0(l0Hit);
        if (options.unique() && l0Hit) l0Available->consume(l0Hit);
        l0Matched += row.l0HasHit;
        const auto reference = trigger.hr8->time;
        const auto jetHits = jets ? jets->match(reference) : std::array<const Timestamp*, 2>{};
        for (unsigned i = 0; i < 2; ++i) {
            const auto* hit = jetHits[i];
            row.jetHasMatch[i] = hit != nullptr;
            row.jetEntry[i] = hit ? hit->entry : -1;
            row.jetTime[i] = hit ? hit->time : -1;
            row.jetRawDt[i] = hit ? double(hit->time - reference) / ticksPerNs : missing;
            row.jetCorrectedDt[i] = hit ? row.jetRawDt[i] - jets->offsets()[i] : missing;
            row.jetTdc[i] = hit ? jetReaders[i]->read(hit->entry) : JetTdcRecord{};
            jetMatched[i] += hit != nullptr;
        }
        for (unsigned ch = 3; ch < lrChannelCount; ++ch) {
            const auto& offset = lrOffsets[ch];
            const Timestamp* hit = nullptr;
            if (offset.pairs) {
                hit = options.unique()
                    ? lrAvailable[ch]->closest(reference, options.lrSync * ticksPerNs, offset.meanNs * ticksPerNs)
                    : closestCorrectedHit(amaneq.samples[lr].at(ch), reference, offset.meanNs * ticksPerNs, options.lrSync * ticksPerNs);
                if (options.unique() && hit) lrAvailable[ch]->consume(hit);
            }
            row.setLr(ch, hit, reference, offset.meanNs);
        }
        for (const auto& [ch, hits] : hrChannels) {
            const auto& offset = offsets[ch];
            const Timestamp* hit = nullptr;
            if (ch == referenceChannel) hit = trigger.hr8;
            else if (offset.pairs) {
                hit = options.unique()
                    ? hrAvailable[ch]->closest(reference, options.hrSync * ticksPerNs, offset.meanNs * ticksPerNs)
                    : closestCorrectedHit(hits, reference, offset.meanNs * ticksPerNs, options.hrSync * ticksPerNs);
                if (options.unique() && hit) hrAvailable[ch]->consume(hit);
            }
            row.setHr(ch, hit, reference, offset.meanNs);
        }

        const auto* ray = options.unique()
            ? rayAvailable->closestPast(row.timestampTicks, options.rayrawLookback * ticksPerNs)
            : findRayraw(rayTimes.samples[rayraw], row.timestampTicks, options.rayrawLookback * ticksPerNs);
        row.setRayraw(ray);
        if (ray) {
            if (options.unique()) rayAvailable->consume(ray);
            ++matched;
            if (reader.SetEntry(ray->entry) != TTreeReader::kEntryValid) {
                raw.fail("cannot read matched entry " + std::to_string(ray->entry));
            }
            const auto& adcChannels = *channels;
            const auto& adcSamples = *samples;
            const auto& coarseTimes = *coarse;
            const RayrawAdcExtrema extrema(raw, adcChannels, adcSamples);
            if (coarseTimes.size() != adcSamples.size()) raw.fail("inconsistent ADC coarse-time vector");
            std::array<std::size_t, RayrawAdcExtrema::channelCount> sampleCounts{};
            const auto samplePeriodNs = 1000.0 / options.adcSampleRateMHz;
            const auto rayrawFromL0Ns = row.l0HasHit
                ? static_cast<double>(ray->time - row.lrTime[2]) / ticksPerNs + options.adcTimestampOffsetNs
                : missing;
            for (std::size_t i = 0; i < adcSamples.size(); ++i) {
                const auto ch = adcChannels[i];
                if (!wired[ch]) continue;
                row.adcCh.push_back(ch);
                row.adcCoarse.push_back(coarseTimes[i]);
                row.adc.push_back(adcSamples[i]);
                row.adcSampleTimeNs.push_back(sampleCounts[ch]++ * samplePeriodNs);
                row.adcTimeL0Ns.push_back(rayrawFromL0Ns - coarseTimes[i] * samplePeriodNs);
            }
            for (const auto& adc : adcNames) {
                const auto ch = adc.first;
                if (extrema.minima[ch] != RayrawAdcExtrema::missing) {
                    row.adcMin[ch] = extrema.minima[ch];
                    row.adcMax[ch] = extrema.maxima[ch];
                }
            }
        }
        fill(events);
        ++row.eventNumber;
    }
    result.cd();
    write(events);
    writeChannelMap();
    writeConfig(paths, options, offsets, lrOffsets);
    if (options.unique()) {
        ULong64_t references = selectionCounts.references, close = selectionCounts.rejectedCloseMcppmt;
        ULong64_t acceptedVeto = selectionCounts.rejectedAcceptedVeto, multiple = selectionCounts.rejectedFingerMultiplicity;
        ULong64_t missing = selectionCounts.missingFinger, accepted = selectionCounts.accepted;
        ULong64_t multipleLr[2]{selectionCounts.multipleFingerHits[0], selectionCounts.multipleFingerHits[1]};
        TTree summary("event_selection_summary", "Exclusive rejection categories, MCP first then finger multiplicity; per-channel multiple counts may overlap");
        summary.Branch("mcppmt_hits", &references, "mcppmt_hits/l");
        summary.Branch("rejected_mcppmt_close", &close, "rejected_mcppmt_close/l");
        summary.Branch("rejected_accepted_veto", &acceptedVeto, "rejected_accepted_veto/l");
        summary.Branch("rejected_finger_multiple", &multiple, "rejected_finger_multiple/l");
        summary.Branch("finger_multiple_lr", multipleLr, "finger_multiple_lr[2]/l");
        summary.Branch("missing_finger", &missing, "missing_finger/l");
        summary.Branch("accepted", &accepted, "accepted/l");
        fill(summary); write(summary);
        std::ofstream table(output.file("selection_summary.tsv"));
        table.exceptions(std::ios::failbit | std::ios::badbit);
        table << "mcppmt_hits\trejected_mcppmt_close\trejected_accepted_veto\trejected_finger_multiple\tmultiple_lr0\tmultiple_lr1\tmissing_finger\taccepted\n"
              << references << '\t' << close << '\t' << acceptedVeto << '\t' << multiple << '\t' << multipleLr[0] << '\t' << multipleLr[1] << '\t' << missing << '\t' << accepted << '\n';
        std::cout << "Selection: MCP policy " << options.mcppmtVetoPolicy << ", finger policy " << options.fingerHitPolicy
                  << "; close MCP rejected " << close << ", accepted-hit veto " << acceptedVeto
                  << ", multiple finger rejected " << multiple << ", missing finger " << missing << '\n';
    }

    if (jets) {
        TNamed metadata("jet_matching_configuration_json", jets->configuration().dump(2).c_str());
        if (metadata.Write() <= 0) throw std::runtime_error("cannot save Jet configuration");
        TParameter<double> tick("jet_internal_tdc_tick_ns", jets->configuration().at("tdc").at("nominal_tick_ns").get<double>());
        if (tick.Write() <= 0) throw std::runtime_error("cannot save Jet TDC tick");
        TNamed definition("jet_internal_tdc_definition", "All decoded leading/trailing hits from matched record, original order and counts; ns=count*jet_internal_tdc_tick_ns; encoded common-stop values, not global hit timestamps; no XY reconstruction; unmatched record has empty vectors and event_number=-1");
        if (definition.Write() <= 0) throw std::runtime_error("cannot save Jet TDC definition");
        for (unsigned i = 0; i < 2; ++i) {
            TNamed source(("jet" + std::to_string(i + 1) + "_input").c_str(), std::filesystem::canonical(options.jetPaths[i]).c_str());
            if (source.Write() <= 0) throw std::runtime_error("cannot save Jet input");
        }
        std::cout << "Jet record matches: upstream " << jetMatched[0] << ", downstream " << jetMatched[1]
                  << " (offset-corrected +/-" << jets->windowNs() << " ns, unique records; no DC requirement on physics denominator)\n";
    }
    result.Flush();
    if (result.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot write " + path.string());
    std::cout << "Built events: " << coincidences.size() << " (" << options.eventSelection
              << ", MCP-PMT veto " << options.mcppmtVeto << " ns, window " << options.coincidence << " ns), L0 (LR ch2) matches: " << l0Matched << ", RAYRAW matches: " << matched << " (lookback " << options.rayrawLookback << " ns)\n";
}

void usage(std::ostream& out)
{
    out << "Usage: build_events RUN [--raw-dir DIR | --decoded-dir DIR] [--output-dir BASE] [--dry-run] [OPTIONS]\n"
           "   or: build_events AMANEQ.root RAYRAW.root OUTPUT_DIR [OPTIONS]\n"
           "Selection: --event-selection coincidence_span|mcppmt_unique (mcppmt_unique)\n"
           "Options (ns): --coincidence-window-ns N (10), --hr-sync-window-ns N (10),\n"
           "              --lr-sync-window-ns N (LR3..47 only; default: --hr-sync-window-ns)\n"
           "              --mcppmt-veto-ns N (100; 0 disables MCP rejection)\n"
           "              --mcppmt-veto-policy reject_all|keep_first (reject_all; unique mode)\n"
           "              --finger-hit-policy single|nearest (single; unique mode)\n"
           "              --hr-calibration-window-ns N (1000), --rayraw-window-ns N (4000)\n"
           "              --adc-sample-rate-mhz F (75), --adc-timestamp-offset-ns F (0),\n"
           "              --l0-window-ns N (4000, nearest LR ch2 on either side)\n"
           "              --jet-config JSON --jet1-root ROOT --jet2-root ROOT (optional unique DC association)\n"
           "Payload: LR ch0..47; matched Jet full internal leading/trailing TDC counts and ns; no XY reconstruction.\n"
           "RUN mode: decode AMANEQ and RAYRAW0/1/2 from raw input, then build with Jet matching.\n"
           "  Default raw input: /group/itdc/tbl/hadron_tbl/2026ARTBL22/rawdata/2026artbl22/data/00\n"
           "  Default output base: " ARTBL_EVENT_PROJECT_DEFAULT "/output\n"
           "  Decoded ROOT: BASE/decoded/000000/; events: BASE/000000/events/physics/events.root\n"
           "  Default Jet config: " ARTBL_EVENT_PROJECT_DEFAULT "/config/drift_chambers.json\n"
           "  --decoded-dir BASE reads existing BASE/000000 ROOT files and skips decode.\n"
           "  --dry-run prints the plan without decoding or writing files.\n"
           "Explicit ROOT mode keeps OUTPUT_DIR as the exact destination and Jet matching optional.\n";
}
} // namespace

int main(int argc, char** argv)
{
    if (argc < 2 || std::string_view(argv[1]) == "--help") {
        usage(argc < 2 ? std::cerr : std::cout);
        return argc < 2 ? 1 : 0;
    }
    try {
        TimestampCommandPaths paths;
        std::optional<artbl::eventbuild::RunInvocation> run;
        if (artbl::eventbuild::isRunNumber(argv[1])) {
            const auto binaryDirectory = std::filesystem::read_symlink("/proc/self/exe").parent_path();
            run = artbl::eventbuild::prepareRun(argc, argv, ARTBL_EVENT_PROJECT_DEFAULT, binaryDirectory);
            paths = run->paths;
            for (auto& argument : run->options) paths.arguments.push_back(argument.data());
        } else {
            paths = parseTimestampCommandPaths(argc, argv, true);
        }
        const auto options = parseOptions(paths.arguments);
        const auto destination = paths.destination("event_build");
        if (run) {
            std::cout << "Selection: " << options.eventSelection << "; corrected LR0/LR1 +/-"
                      << options.coincidence << " ns; MCP veto " << options.mcppmtVeto << " ns (" << options.mcppmtVetoPolicy << "); finger " << options.fingerHitPolicy << "\n"
                      << "Jet config: " << options.jetConfig << '\n';
            if (run->dryRun) {
                if (!run->decodeCommand.empty()) artbl::eventbuild::printCommand(run->decodeCommand);
                std::vector<std::string> command{argv[0], paths.amaneq.string(), paths.rayraw.string(), destination.string()};
                command.insert(command.end(), run->options.begin(), run->options.end());
                artbl::eventbuild::printCommand(command);
                return 0;
            }
            artbl::eventbuild::requireFile(options.jetConfig);
            // Fail before a potentially long decode if a required raw stream is missing.
            if (!run->decodeCommand.empty()) {
                const auto id = paths.runDir.filename().string();
                for (const auto& prefix : {"run", "rayraw0_run", "rayraw1_run", "rayraw2_run"})
                    artbl::eventbuild::requireFile(run->rawDirectory / (std::string(prefix) + id + ".dat"));
                artbl::eventbuild::runDecode(run->decodeCommand);
            }
            for (const auto& input : {paths.amaneq, paths.rayraw, options.jetPaths[0], options.jetPaths[1]})
                artbl::eventbuild::requireFile(input);
        }
        OutputDirectory output(destination, true);
        buildEvents(paths, options, output);
        output.publish();
        std::cout << "Output: " << (destination / "events.root").string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "build_events: " << error.what() << '\n';
        return 1;
    }
}
