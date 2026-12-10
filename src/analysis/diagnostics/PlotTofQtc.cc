#include "DetailedPlot.h"
#include "DetectorMapping.h"
#include "FixedPairScales.h"
#include "DetectorQtcPanels.h"
#include <TNamed.h>
#include <TParameter.h>
#include <set>
#include "RayrawAdcExtrema.h"
#include "TdcBoard.h"
#include "TimestampCommandPaths.h"

#include <TColor.h>
#include <TFile.h>
#include <TH2D.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReaderValue.h>

#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <utility>

namespace {
// Averaging two timestamps can produce half of an AMANEQ timing tick.
constexpr Time meanTicksPerNs = 2 * ticksPerNs;

#ifdef PLOT_ADC_QTC
constexpr bool adcQtcMode = true;
#else
constexpr bool adcQtcMode = false;
#endif
#if defined(PLOT_TOF_ADC) || defined(PLOT_ADC_QTC)
constexpr bool adcMode = true;
#else
constexpr bool adcMode = false;
#endif
constexpr auto command = adcQtcMode ? "plot_adc_qtc" : (adcMode ? "plot_tof_adc" : "plot_tof_qtc");
constexpr auto stem = adcQtcMode ? "adc_qtc" : (adcMode ? "tof_adc" : "tof_qtc");

struct ChannelRef {
    Source source = hr;
    unsigned channel = 0;

    bool operator==(const ChannelRef& other) const
    {
        return source == other.source && channel == other.channel;
    }

    std::string name() const { return (source == hr ? "hr" : "lr") + std::string("_ch") + std::to_string(channel); }
};

using ChannelGroup = std::vector<ChannelRef>;

ChannelRef parseChannel(std::string_view spec)
{
    const auto colon = spec.find(':');
    if (colon == std::string_view::npos) throw std::runtime_error("specify each channel as hr:CH or lr:CH");
    const auto board = spec.substr(0, colon);
    if (board != "hr" && board != "lr") throw std::runtime_error("channel board must be hr or lr");
    const auto ch = parseUnsigned(spec.substr(colon + 1), 31, "channel (0-31)");
    return {board == "hr" ? hr : lr, static_cast<unsigned>(ch)};
}

ChannelGroup parseGroup(std::string_view spec)
{
    const auto comma = spec.find(',');
    ChannelGroup group{parseChannel(spec.substr(0, comma))};
    if (comma != std::string_view::npos) {
        const auto second = spec.substr(comma + 1);
        if (second.find(',') != std::string_view::npos) throw std::runtime_error("specify one or two channels per timing group");
        group.push_back(parseChannel(second));
        if (group.front() == group.back()) throw std::runtime_error("specify distinct channels within a timing group");
    }
    return group;
}

struct Options {
    ChannelGroup start, stop;
    std::optional<ChannelRef> qtc, qtcPartner;
    double qtcScale = 1;
    QtcFitSettings fitSettings;
    bool detectorPairs = false, plots = true;
    std::filesystem::path scalesPath;
    std::shared_ptr<FixedPairScales> scales;
    std::string detectorPlot, startDetector, stopDetector, qtcDetector;
    std::optional<unsigned> adc;
    Time window = 1000 * ticksPerNs;
    Time rayrawWindow = 4000 * ticksPerNs;
    Time hrSyncWindow = 10 * ticksPerNs;
    bool hrSync = true;
    bool adcFromStart = false, qtcFromStart = false;
    std::optional<unsigned> peakSumPoints;
    AdcPeakWindowOptions adcWindow;
    int xBins = 100, yBins = 100;
    PlotRange xRange, yRange;
    std::optional<double> qtcMin, qtcMax;

    bool useHrSync() const
    {
        const auto isHr = [](ChannelRef channel) { return channel.source == hr; };
        return hrSync && std::all_of(start.begin(), start.end(), isHr) && std::all_of(stop.begin(), stop.end(), isHr);
    }
};

Time parseWindow(const char* value)
{
    const long double ticks = static_cast<long double>(plotNumber(value, "window in ns")) * ticksPerNs;
    if (ticks < 0 || ticks > std::numeric_limits<Time>::max() / 2) {
        throw std::runtime_error("window must be nonnegative and within the supported time range");
    }
    return static_cast<Time>(ticks);
}

bool parseReference(std::string_view name, std::string_view side)
{
    if (side != "start" && side != "stop") throw std::runtime_error(std::string(name) + " must be start or stop");
    return side == "start";
}

Options parse(const std::vector<char*>& args)
{
    Options options;
    bool explicitXBins=false,explicitYBins=false;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view name = args[i];
        if (name == "--fit-disabled") { options.fitSettings.enabled=false; continue; }
        if (name == "--fit-fixed-pedestal") { options.fitSettings.fixedPedestal=true; continue; }
        if (name == "--detector-pairs") { options.detectorPairs = true; continue; }
        if (name == "--no-plots") { options.plots = false; continue; }
        if (adcMode && name == "--peak-sum") {
            if (!options.peakSumPoints) options.peakSumPoints = RayrawPeakSums::defaultPoints;
            continue;
        }
        if (name == "--no-hr-sync") {
            options.hrSync = false;
            continue;
        }
        if (++i == args.size()) throw std::runtime_error("missing value for " + std::string(name));
        const auto* value = args[i];
        if(adcMode&&options.adcWindow.consume(name,value))continue;
        if(name=="--fit-min")options.fitSettings.min=plotNumber(value,"fit minimum");
        else if(name=="--fit-max")options.fitSettings.max=plotNumber(value,"fit maximum");
        else if(name=="--fit-min-entries")options.fitSettings.minEntries=parseUnsigned(value,1000000,"minimum fit bin entries");
        else if(name=="--fit-min-points")options.fitSettings.minPoints=parseUnsigned(value,1000000,"minimum fit points");
        else if(name=="--fit-pedestal")options.fitSettings.pedestal=plotNumber(value,"fit pedestal");
        else if(name=="--fit-pedestal-min")options.fitSettings.pedestalMin=plotNumber(value,"fit pedestal lower limit");
        else if(name=="--fit-pedestal-max")options.fitSettings.pedestalMax=plotNumber(value,"fit pedestal upper limit");
        else if (name == "--qtc-scales") options.scalesPath = value;
        else if (name == "--start") options.start = parseGroup(value);
        else if (name == "--stop") options.stop = parseGroup(value);
        else if ((!adcMode || adcQtcMode) && name == "--qtc") options.qtc = parseChannel(value);
        else if (adcMode && (name == "--adc" || name == "-ADC")) options.adc = parseUnsigned(value, 31, "RAYRAW ADC channel (0-31)");
        else if (adcMode && name == "--peak-sum-points") options.peakSumPoints = RayrawPeakSums::parsePoints(value);
        else if (name == "--window-ns") options.window = parseWindow(value);
        else if (name == "--hr-sync-window-ns") options.hrSyncWindow = parseWindow(value);
        else if (adcMode && name == "--rayraw-window-ns") options.rayrawWindow = parseWindow(value);
        else if (adcMode && name == "--adc-ref") options.adcFromStart = parseReference(name, value);
        else if ((!adcMode || adcQtcMode) && name == "--qtc-ref") options.qtcFromStart = parseReference(name, value);
        else if (name == "--x-bins") {options.xBins = parseUnsigned(value, std::numeric_limits<int>::max() - 2, "x bins");explicitXBins=true;}
        else if (name == "--y-bins") {options.yBins = parseUnsigned(value, std::numeric_limits<int>::max() - 2, "y bins");explicitYBins=true;}
        else if (name == "--x-min") options.xRange.minimum = plotNumber(value, adcMode ? "ADC minimum" : "QTC minimum");
        else if (name == "--x-max") options.xRange.maximum = plotNumber(value, adcMode ? "ADC maximum" : "QTC maximum");
        else if (!adcMode && name == "--qtc-min") options.qtcMin = plotNumber(value, "QTC cut minimum");
        else if (!adcMode && name == "--qtc-max") options.qtcMax = plotNumber(value, "QTC cut maximum");
        else if (name == "--y-min" || name == (adcQtcMode ? "--qtc-min" : "--tof-min")) {
            options.yRange.minimum = plotNumber(value, adcQtcMode ? "QTC minimum" : "TOF minimum");
        } else if (name == "--y-max" || name == (adcQtcMode ? "--qtc-max" : "--tof-max")) {
            options.yRange.maximum = plotNumber(value, adcQtcMode ? "QTC maximum" : "TOF maximum");
        }
        else throw std::runtime_error("unknown option " + std::string(name));
    }
    if(options.detectorPairs&&!adcMode){
        if(!options.yRange.minimum&&!options.yRange.maximum){options.yRange.minimum=-10;options.yRange.maximum=10;}
        if(!explicitXBins)options.xBins=400;
        if(!explicitYBins)options.yBins=200;
    }
    if(options.fitSettings.minEntries<2||options.fitSettings.minPoints<4||
       (options.fitSettings.min&&options.fitSettings.max&&*options.fitSettings.min>=*options.fitSettings.max)||
       (options.fitSettings.pedestalMin&&options.fitSettings.pedestalMax&&*options.fitSettings.pedestalMin>=*options.fitSettings.pedestalMax))throw std::runtime_error("invalid QTC fit settings");
    if (!options.detectorPairs && (options.start.empty() || options.stop.empty())) throw std::runtime_error("specify --start and --stop");
    if (adcMode && !options.adc) throw std::runtime_error("specify --adc");
    if (!options.detectorPairs && (!adcMode || adcQtcMode) && !options.qtc) throw std::runtime_error("specify --qtc");
    if (!options.xBins || !options.yBins) throw std::runtime_error("bin counts must be positive");
    if ((std::int64_t{options.xBins} + 2) * (options.yBins + 2) > std::numeric_limits<int>::max()) {
        throw std::runtime_error("too many histogram bins");
    }
    options.xRange.validate(adcMode ? "ADC range" : "QTC range");
    options.yRange.validate(adcQtcMode ? "QTC range" : "TOF range");
    if (options.qtcMin && options.qtcMax && *options.qtcMin >= *options.qtcMax) {
        throw std::runtime_error("--qtc-max must exceed --qtc-min");
    }
    if(options.detectorPairs && (!adcMode || adcQtcMode)) {
        if(options.scalesPath.empty())throw std::runtime_error("--detector-pairs requires --qtc-scales for QTC correlations");
        options.scales=std::make_shared<FixedPairScales>(options.scalesPath);
    }
    options.adcWindow.validate();
    return options;
}

std::string groupName(const ChannelGroup& group, std::string_view separator)
{
    auto name = group.front().name();
    if (group.size() == 2) name += std::string(separator) + group.back().name();
    return name;
}

struct Detector { std::string name; ChannelGroup tdc, qtc; };
std::vector<Detector> detectors()
{
    std::vector<Detector> result;
    for(const auto* name:{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm","mcppmt"}) {
        Detector d;d.name=name;
        for(unsigned i=0;i<artbl::hrNames.size();++i) {
            const std::string channel=artbl::hrNames[i];
            if(channel==d.name||channel==d.name+"_1"||channel==d.name+"_2")d.tdc.push_back({hr,i});
            if(channel=="qt_"+d.name||channel=="qt_"+d.name+"_1"||channel=="qt_"+d.name+"_2")d.qtc.push_back({hr,i});
        }
        if(d.tdc.empty()||d.qtc.size()!=d.tdc.size())throw std::runtime_error("incomplete detector map");
        result.push_back(std::move(d));
    }
    return result;
}

std::vector<Options> detectorPlans(const Options& base)
{
    const auto mapped=detectors();std::vector<Options> result;
    for(unsigned a=0;a<mapped.size();++a)for(unsigned b=a+1;b<mapped.size();++b) {
        for(unsigned side=0;side<((!adcMode||adcQtcMode)?2u:1u);++side) {
            Options o=base;o.detectorPairs=false;
            if(!adcMode){o.qtcMin.reset();o.qtcMax.reset();}o.start=mapped[a].tdc;o.stop=mapped[b].tdc;
            o.startDetector=mapped[a].name;o.stopDetector=mapped[b].name;
            o.detectorPlot=o.startDetector+"__"+o.stopDetector;
            o.qtc.reset();o.qtcPartner.reset();o.qtcScale=1;
            if(!adcMode||adcQtcMode) {
                const auto& d=mapped[side?b:a];o.qtc=d.qtc.front();o.qtcDetector=d.name;o.qtcFromStart=!side;
                o.detectorPlot+="/qtc_"+d.name;
                if(d.qtc.size()==2) {
                    o.qtcPartner=d.qtc.back();const auto& row=o.scales->at(o.qtc->channel,o.qtcPartner->channel);
                    if(row.at("detector")!=d.name||row.at("calibration_model")!="landau")throw std::runtime_error("QTC scale table detector/mapping mismatch");
                    o.qtcScale=FixedPairScales::value(row,"partner_scale");
                }
            }
            result.push_back(std::move(o));
        }
    }
    return result;
}

AmaneqChannelTimes readHits(const std::filesystem::path& path, const Options& options)
{
    AmaneqChannelSelection selection;
    auto add = [&](ChannelRef channel) {
        auto& board = selection[channel.source];
        if (!board) board = AmaneqBoardChannels{TdcBoard::parse(channel.source == hr ? "hr" : "lr").fem, {}};
        board->channels.push_back(channel.channel);
    };
    if(options.detectorPairs)for(const auto& detector:detectors()) {
        for(const auto ch:detector.tdc)add(ch);
        if(!adcMode||adcQtcMode)for(const auto ch:detector.qtc)add(ch);
    }
    for (const auto channel : options.start) add(channel);
    for (const auto channel : options.stop) add(channel);
    if (options.qtc) add(*options.qtc);
    if (options.qtcPartner) add(*options.qtcPartner);
    return readAmaneqChannels(path, selection, true);
}

struct Coincidence {
    Time meanTime;
    std::array<const Timestamp*, 2> hits;
};

std::vector<Coincidence> makeCoincidences(const AmaneqChannelTimes& data, const ChannelGroup& group, Time window)
{
    const auto& first = data.samples[group.front().source].at(group.front().channel);
    std::vector<Coincidence> coincidences;
    coincidences.reserve(first.size());
    if (group.size() == 1) {
        for (const auto& hit : first) coincidences.push_back({2 * hit.time, {&hit, nullptr}});
        return coincidences;
    }
    const auto& second = data.samples[group.back().source].at(group.back().channel);
    for (const auto& hit : first) {
        if (const auto* other = closestTimestamp(second, hit.time, window)) {
            coincidences.push_back({hit.time + other->time, {&hit, other}});
        }
    }
    std::stable_sort(coincidences.begin(), coincidences.end(), [](const auto& a, const auto& b) {
        return a.meanTime < b.meanTime;
    });
    return coincidences;
}

const Timestamp* findQtcHit(const Coincidence& reference, const ChannelGroup& group, ChannelRef channel,
                            const std::vector<Timestamp>& hits, Time window)
{
    for (std::size_t i = 0; i < group.size(); ++i) {
        if (group[i] == channel) return reference.hits[i];
    }
    return closestByTime(hits, reference.meanTime, window, [](const Timestamp& hit) { return 2 * hit.time; });
}

struct TimingPair {
    Coincidence start, stop;
    const Timestamp* qtc;
    long double tofNs;
    const Timestamp* qtcPartner = nullptr;

    long double rawTofNs() const
    {
        return static_cast<long double>(stop.meanTime - start.meanTime) / meanTicksPerNs;
    }
};

const Timestamp* associatedQtc(const AmaneqChannelTimes& data, const Options& options,
                               const Coincidence& start, const Coincidence& stop)
{
    if (!options.qtc) return nullptr;
    const auto channel = *options.qtc;
    const auto& hits = data.samples[channel.source].at(channel.channel);
    return findQtcHit(options.qtcFromStart ? start : stop, options.qtcFromStart ? options.start : options.stop,
                      channel, hits, 2 * options.window);
}

std::vector<TimingPair> findHrTimingPairs(const AmaneqChannelTimes& data, const Options& options,
                                        const OutputDirectory& output)
{
    const auto refCh = options.stop.front().channel;
    const auto& channels = data.samples[hr];
    const auto& references = channels.at(refCh);
    std::array<HrOffset, 32> offsets{};
    std::set<unsigned> wanted;
    for(const auto ch:options.start)wanted.insert(ch.channel);
    for(const auto ch:options.stop)wanted.insert(ch.channel);
    if(options.qtc&&options.qtc->source==hr)wanted.insert(options.qtc->channel);
    if(options.qtcPartner)wanted.insert(options.qtcPartner->channel);
    std::ofstream table(output.file("hr_sync_offsets.txt"));
    table.exceptions(std::ios::failbit | std::ios::badbit);
    table << "ref_channel\tchannel\tpairs\tmean_ns\toffset_ns\n"
          << std::setprecision(std::numeric_limits<long double>::max_digits10);
    for (const auto& [ch, hits] : channels) {
        if(!wanted.count(ch))continue;
        auto& offset = offsets[ch];
        if (ch != refCh) {
            offset = measureHrOffset(hits, references, options.window);
        }
        table << refCh << '\t' << ch << '\t' << offset.pairs << '\t';
        if (ch == refCh) table << "NA\t0";
        else if (offset.pairs == 0) table << "NA\tNA";
        else table << offset.meanNs << '\t' << (offset.meanNs == 0 ? 0 : -offset.meanNs);
        table << '\n';
    }
    table.close();

    const auto groupShift = [&](const ChannelGroup& group) {
        const auto first = offsets[group.front().channel].meanNs;
        return group.size() == 1 ? first : (first + offsets[group.back().channel].meanNs) / 2;
    };
    const auto tofShift = groupShift(options.stop) - groupShift(options.start);
    std::vector<TimingPair> pairs;
    for (const auto& reference : references) {
        std::array<const Timestamp*, 32> selected{};
        selected[refCh] = &reference;
        bool complete = true;
        for (const auto& [ch, hits] : channels) {
            if (ch == refCh || !wanted.count(ch)) continue;
            const auto& offset = offsets[ch];
            if (offset.pairs) selected[ch] = closestCorrectedHit(hits, reference.time, offset.meanNs * ticksPerNs, options.hrSyncWindow);
            if (!selected[ch]) {
                complete = false;
                break;
            }
        }
        if (!complete) continue;
        const auto coincidence = [&](const ChannelGroup& group) {
            const auto* first = selected[group.front().channel];
            const auto* second = group.size() == 1 ? nullptr : selected[group.back().channel];
            return Coincidence{first->time + (second ? second->time : first->time), {first, second}};
        };
        TimingPair pair{coincidence(options.start), coincidence(options.stop), nullptr, 0};
        if (options.qtc) {
            pair.qtc = options.qtc->source == hr ? selected[options.qtc->channel]
                                                 : associatedQtc(data, options, pair.start, pair.stop);
            if (!pair.qtc) continue;
        }
        if(options.qtcPartner)pair.qtcPartner=selected[options.qtcPartner->channel];
        pair.tofNs = pair.rawTofNs() + tofShift;
        pairs.push_back(pair);
    }
    std::cout << "HR synchronization: " << pairs.size() << " / " << references.size()
              << " reference hits (HR ch" << refCh << ", corrected window +/-";
    writeNs(std::cout, options.hrSyncWindow);
    std::cout << " ns)\n";
    return pairs;
}

std::vector<TimingPair> findTimingPairs(const AmaneqChannelTimes& data, const Options& options,
                                       const OutputDirectory& output)
{
    if (options.useHrSync()) return findHrTimingPairs(data, options, output);
    const auto starts = makeCoincidences(data, options.start, options.window);
    const auto stops = makeCoincidences(data, options.stop, options.window);
    std::vector<TimingPair> pairs;
    for (const auto& start : starts) {
        const auto* stop = closestByTime(stops, start.meanTime, 2 * options.window, [](const auto& hit) { return hit.meanTime; });
        if (!stop) continue;
        const auto* qtc = associatedQtc(data, options, start, *stop);
        if (options.qtc && !qtc) continue;
        TimingPair pair{start, *stop, qtc, 0};
        if(options.qtcPartner) {
            const auto ch=*options.qtcPartner;
            pair.qtcPartner=findQtcHit(options.qtcFromStart?start:*stop,options.qtcFromStart?options.start:options.stop,
                                       ch,data.samples[ch.source].at(ch.channel),2*options.window);
            if(!pair.qtcPartner)continue;
        }
        pair.tofNs = pair.rawTofNs();
        pairs.push_back(pair);
    }
    return pairs;
}

void writeHitId(std::ostream& out, const Timestamp* hit)
{
    if (hit) out << hit->entry << '\t' << hit->hit;
    else out << '\t';
}

struct Measurement {
    double value, ordinate;
};

double qtcWidthNs(const Timestamp& hit, Source source)
{
    return source == hr ? static_cast<double>(hit.tot) / ticksPerNs : static_cast<double>(hit.tot);
}

double qtcValue(const TimingPair& pair,const Options& options)
{
    const double first=qtcWidthNs(*pair.qtc,options.qtc->source);
    return first+(options.qtcPartner?options.qtcScale*qtcWidthNs(*pair.qtcPartner,options.qtcPartner->source):0);
}
void qtcPartnerHeader(std::ostream& out,const Options& options)
{
    if(options.qtcPartner)out<<"\tqtc_reference_ns\tqtc_partner_ns\tqtc_partner_scale\tqtc_partner_entry\tqtc_partner_hit_index";
}
void qtcPartnerRow(std::ostream& out,const TimingPair& pair,const Options& options)
{
    if(options.qtcPartner){out<<'\t'<<qtcWidthNs(*pair.qtc,options.qtc->source)<<'\t'<<qtcWidthNs(*pair.qtcPartner,options.qtcPartner->source)<<'\t'<<options.qtcScale<<'\t';writeHitId(out,pair.qtcPartner);}
}

std::vector<Measurement> collectQtcMeasurements(const std::vector<TimingPair>& pairs, const Options& options,
                                                const OutputDirectory& output)
{
    const bool includeRawTof = options.useHrSync();
    std::vector<Measurement> measured;

    std::ofstream table(output.file("tof_qtc.tsv"));
    table.exceptions(std::ios::failbit | std::ios::badbit);
    table << "start_ns\tstop_ns\ttof_ns\tqtc_time_ns\tqtc_ns\tstart1_entry\tstart1_hit_index\tstart2_entry\tstart2_hit_index"
             "\tstop1_entry\tstop1_hit_index\tstop2_entry\tstop2_hit_index\tqtc_entry\tqtc_hit_index";
    if (includeRawTof) table << "\ttof_raw_ns";
    qtcPartnerHeader(table,options);
    table << '\n' << std::fixed << std::setprecision(11);
    for (const auto& pair : pairs) {
        const auto& start=pair.start;const auto& stop=pair.stop;const auto* qtcHit=pair.qtc;const auto tofNs=pair.tofNs;

        const auto startNs = static_cast<long double>(start.meanTime) / meanTicksPerNs;
        const auto stopNs = static_cast<long double>(stop.meanTime) / meanTicksPerNs;
        const auto qtcNs = qtcValue(pair,options);
        measured.push_back({qtcNs, static_cast<double>(tofNs)});
        table << startNs << '\t' << stopNs << '\t' << tofNs << '\t';
        writeNs(table, qtcHit->time);
        table << '\t' << qtcNs;
        for (const auto* hit : {start.hits[0], start.hits[1], stop.hits[0], stop.hits[1], qtcHit}) {
            table << '\t';
            writeHitId(table, hit);
        }
        if (includeRawTof) table << '\t' << pair.rawTofNs();
        qtcPartnerRow(table,pair,options);
        table << '\n';
    }
    table.close();
    std::cout << "TOF-QTC: " << measured.size() << " synchronized matches\n";
    return measured;
}

std::vector<UInt_t> readAdcValues(const std::filesystem::path& path, unsigned ch, std::optional<unsigned> peakSumPoints, const AdcPeakWindowOptions& adcWindow)
{
    RootInput input(path, {"adc_ch", "adc"});
    TTreeReader reader(input.tree());
    TTreeReaderValue<std::vector<UInt_t>> channels(reader, "adc_ch"), adc(reader, "adc");
    RayrawPeakSums sums(peakSumPoints.value_or(RayrawPeakSums::defaultPoints),adcWindow.selection());
    std::vector<UInt_t> values;
    values.reserve(input.tree()->GetEntries());
    while (reader.Next()) {
        if (peakSumPoints) values.push_back(sums.read(input, *channels, *adc, ch)[ch]);
        else values.push_back(RayrawAdcExtrema(input, *channels, *adc,adcWindow.selection()).minima[ch]);
    }
    input.checkEnd(reader);
    return values;
}

struct AdcSource {TimeSeries times;std::vector<UInt_t> values;};

std::vector<Measurement> collectAdcMeasurements(const std::vector<TimingPair>& pairs, const AdcSource& source, const Options& options,
                                                const OutputDirectory& output)
{
    const auto& hits=source.times.samples[rayraw];
    const auto& adc=source.values;
    const bool includeRawTof = options.useHrSync();
    std::vector<Measurement> measured;
    std::ofstream table(output.file(std::string(stem) + ".tsv"));
    table.exceptions(std::ios::failbit | std::ios::badbit);
    table << "start_ns\tstop_ns\ttof_ns\trayraw_time_ns\tadc"
             "\tstart1_entry\tstart1_hit_index\tstart2_entry\tstart2_hit_index\tstop1_entry\tstop1_hit_index"
             "\tstop2_entry\tstop2_hit_index\trayraw_entry\trayraw_event_number\tadc_samples";
    if (options.qtc) table << "\tqtc_time_ns\tqtc_ns\tqtc_entry\tqtc_hit_index";
    if (includeRawTof) table << "\ttof_raw_ns";
    qtcPartnerHeader(table,options);
    table << '\n' << std::fixed << std::setprecision(11);
    for (const auto& pair : pairs) {
        const auto& start=pair.start;const auto& stop=pair.stop;const auto* qtcHit=pair.qtc;const auto tofNs=pair.tofNs;
        const auto reference = options.adcFromStart ? start.meanTime : stop.meanTime;
        const auto after = std::upper_bound(hits.begin(), hits.end(), reference,
            [](Time time, const Timestamp& hit) { return time < 2 * hit.time; });
        if (after == hits.begin()) continue;
        const auto& hit = *std::prev(after);
        if (reference - 2 * hit.time > 2 * options.rayrawWindow) continue;
        const auto value = adc.at(hit.entry);
        if (value == RayrawAdcExtrema::missing) continue;
        const auto startNs = static_cast<long double>(start.meanTime) / meanTicksPerNs;
        const auto stopNs = static_cast<long double>(stop.meanTime) / meanTicksPerNs;
        const auto qtcNs = qtcHit ? qtcValue(pair,options) : 0;
        measured.push_back({static_cast<double>(value), qtcHit ? qtcNs : static_cast<double>(tofNs)});
        table << startNs << '\t' << stopNs << '\t' << tofNs << '\t';
        writeNs(table, hit.time);
        table << '\t' << value;
        for (const auto* timingHit : {start.hits[0], start.hits[1], stop.hits[0], stop.hits[1]}) {
            table << '\t';
            writeHitId(table, timingHit);
        }
        table << '\t' << hit.entry << '\t' << hit.event << '\t' << options.peakSumPoints.value_or(1);
        if (qtcHit) {
            table << '\t';
            writeNs(table, qtcHit->time);
            table << '\t' << qtcNs << '\t';
            writeHitId(table, qtcHit);
        }
        if (includeRawTof) table << '\t' << pair.rawTofNs();
        qtcPartnerRow(table,pair,options);
        table << '\n';
    }
    table.close();
    std::cout << (adcQtcMode ? "ADC-QTC: " : "TOF-ADC: ") << measured.size() << " RAYRAW matches from " << pairs.size() << " timing pairs\n";
    return measured;
}

std::pair<double, double> binLimits(const std::vector<Measurement>& measured, double Measurement::*axis,
                                   const PlotRange& range, double emptyMinimum)
{
    if (range.minimum) return {*range.minimum, *range.maximum};
    if (measured.empty()) return {emptyMinimum, 1};
    const auto bounds = std::minmax_element(measured.begin(), measured.end(), [axis](const auto& a, const auto& b) {
        return a.*axis < b.*axis;
    });
    const double low = (*bounds.first).*axis;
    const double high = (*bounds.second).*axis;
    const double padding = high > low ? (high - low) * 0.05 : 0.5;
    return {low - padding, high + padding};
}

void drawHistogram(TH2D& histogram, const OutputDirectory& output, const std::vector<std::string>& notes)
{
    const auto lines = detailLines(notes);
    TCanvas canvas((std::string(stem) + "_canvas").c_str(), histogram.GetTitle(), 1200, 850);
    detailCanvas(canvas, lines.size());
    canvas.SetRightMargin(0.16);
    detailAxes(*histogram.GetXaxis(), *histogram.GetYaxis());
    auto& z = *histogram.GetZaxis();
    z.SetLabelSize(0.035);
    z.SetTitleSize(0.041);
    z.SetTitleOffset(1.25);
    const auto peak = histogram.GetMaximum();
    if (peak >= 1 && peak <= 5) z.SetNdivisions(-static_cast<int>(peak));
    histogram.SetStats(false);
    gStyle->SetPalette(kViridis);
    TColor::InvertPalette();
    histogram.Draw("COLZ");
    detailNotes(lines);
    saveDetail(canvas, output, stem);
}
void render(const TimestampCommandPaths& paths,const Options& options,const AmaneqChannelTimes& data,const AdcSource* adcSource)
{
        const auto start = groupName(options.start, "_");
        const auto stop = groupName(options.stop, "_");
        const auto channel = adcMode ? "rayraw_ch" + std::to_string(*options.adc) : options.qtc->name();
        auto setting = channel + (options.peakSumPoints ? "_peak_sum" : "");
        if (adcQtcMode) setting += "_qtc_" + options.qtc->name();
        const auto destination = paths.destination("start_" + start + "_stop_" + stop
            + (adcMode ? "_adc_" : "_qtc_") + setting + "/" + stem);
        OutputDirectory output(destination, true);
        gROOT->SetBatch(true);
        const auto pairs = findTimingPairs(data, options, output);
        const auto measured = adcMode ? collectAdcMeasurements(pairs, *adcSource, options, output)
                                      : collectQtcMeasurements(pairs, options, output);
        const auto [xMin, xMax] = binLimits(measured, &Measurement::value, options.xRange, 0);
        const auto [yMin, yMax] = binLimits(measured, &Measurement::ordinate, options.yRange, adcQtcMode ? 0 : -1);
        const auto yLow = adcQtcMode && !options.yRange.minimum ? std::max(0.0, yMin) : yMin;
        const auto run = paths.amaneq.stem().string();
        const std::string xLabel = options.peakSumPoints ? "Sum of " + std::to_string(*options.peakSumPoints) + " raw ADC samples [counts]"
            : (adcMode ? "RAYRAW minimum ADC [counts]" : (!options.detectorPlot.empty()?"corrected QTC [ns]":"QTC [ns]"));
        const auto* tofLabel = options.useHrSync() ? "Offset-corrected TOF [ns]" : "TOF (stop - start) [ns]";
        const auto* yLabel = adcQtcMode ? (options.qtcPartner?"Scaled QTC sum [ns in PMT1 units]":"QTC [ns]") : tofLabel;
        const auto title = run + (adcQtcMode ? " QTC vs ADC;" : (adcMode ? " TOF vs ADC;" : " TOF vs QTC;"))
            + xLabel + ";" + yLabel + ";Matches / bin";
        const auto tofTitle = run + " TOF distribution";
        TH2D histogram(stem, title.c_str(), options.xBins, options.xRange.minimum ? xMin : std::max(0.0, xMin),
                       xMax, options.yBins, yLow, yMax);
        histogram.SetDirectory(nullptr);
        std::unique_ptr<TProfile> profile;
        QtcFit fitted;
        if(!adcMode&&!options.detectorPlot.empty()) {
            profile=std::make_unique<TProfile>("tof_qtc_profile",";corrected QTC [ns];Mean offset-corrected TOF [ns]",histogram.GetNbinsX(),histogram.GetXaxis()->GetXmin(),histogram.GetXaxis()->GetXmax());
            profile->SetDirectory(nullptr);
        }
        std::optional<TH1D> tof;
        if (!adcQtcMode) {
            tof.emplace("tof", (tofTitle + ";" + tofLabel + ";Matches / bin").c_str(), options.yBins, yMin, yMax);
            tof->SetDirectory(nullptr);
        }
        for (const auto& match : measured) {
            histogram.Fill(match.value, match.ordinate);
            if(profile)profile->Fill(match.value,match.ordinate);
            if (tof && (!options.qtcMin || match.value >= *options.qtcMin) && (!options.qtcMax || match.value < *options.qtcMax)) {
                tof->Fill(match.ordinate);
            }
        }
        const auto inRange = static_cast<std::size_t>(histogram.Integral());
        std::ostringstream window;
        writeNs(window, options.window);
        const std::string adcReference = options.adcFromStart ? "start" : "stop";
        const std::string qtcReference = options.useHrSync() && options.qtc && options.qtc->source == hr
            ? "synchronized HR hit" : (options.qtcFromStart ? "start" : "stop");
        std::ostringstream matching;
        if (adcMode) {
            matching << "ADC " << channel << " matched to " << adcReference << " / RAYRAW lookback 0 to ";
            writeNs(matching, options.rayrawWindow);
            matching << " ns";
        } else {
            matching << "QTC: " << channel << " matched to " << qtcReference;
            if (!options.useHrSync()) matching << " / Leading-hit window: +/-" << window.str() << " ns";
        }
        std::vector<std::string> notes{
            "Start: " + groupName(options.start, " + ") + " / Stop: " + groupName(options.stop, " + "),
            matching.str()
        };
        if (options.useHrSync()) {
            std::ostringstream sync;
            sync << "HR reference ch" << options.stop.front().channel << " / Offset-corrected window +/-";
            writeNs(sync, options.hrSyncWindow);
            sync << " ns";
            notes.push_back(sync.str());
        } else if (adcMode) notes.push_back("AMANEQ leading-hit window +/-" + window.str() + " ns");
        if (adcQtcMode) notes.push_back("QTC " + options.qtc->name() + " matched to " + qtcReference);
        if(options.qtcPartner)notes.push_back("QTC = "+options.qtc->name()+" + "+std::to_string(options.qtcScale)+" * "+options.qtcPartner->name()+" (fixed run "+std::to_string(options.scales->sourceRun)+")");
        if(!options.detectorPlot.empty())notes.insert(notes.begin(),options.startDetector+" -> "+options.stopDetector+(options.qtc?"; QTC: "+options.qtcDetector:""));
        notes.push_back("Matches in plotted range: " + std::to_string(inRange) + " / " + std::to_string(measured.size()));
        if(options.plots)drawHistogram(histogram, output, notes);
        if (tof) {
            tof->SetStats(false);
            tof->SetLineColor(TColor::GetColor("#2563a6"));
            tof->SetFillColor(TColor::GetColor("#bfdbfe"));
            const auto tofInRange = static_cast<std::size_t>(tof->Integral());
            const auto tofSelected = static_cast<std::size_t>(tof->GetEntries());
            notes.back() = "Matches in TOF range: " + std::to_string(tofInRange) + " / " + std::to_string(tofSelected);
            const bool hasCut = options.qtcMin || options.qtcMax;
            if (hasCut) {
                std::ostringstream cut;
                cut << std::setprecision(12) << "QTC cut [ns] ";
                if (options.qtcMin) cut << *options.qtcMin << " <= ";
                cut << "QTC";
                if (options.qtcMax) cut << " < " << *options.qtcMax;
                cut << " (" << tofSelected << " / " << measured.size() << " matches passed)";
                notes.push_back(cut.str());
            }
            if(options.plots)detailedHistogram(*tof, output, "tof", tofTitle, hasCut ? "TOF after QTC cut" : "TOF of all matched hits", notes);
            if (hasCut) std::cout << "QTC cut: " << tofSelected << " / " << measured.size() << " matches passed\n";
            std::cout << "TOF histogram: " << tofInRange << " / " << tofSelected << " matches in range\n";
        }
        TFile root(output.file(std::string(stem) + ".root").c_str(), "CREATE");
        if (root.IsZombie() || histogram.Write() <= 0 || (tof && tof->Write() <= 0)) {
            throw std::runtime_error("cannot write TOF correlation ROOT file");
        }
        if(profile) {
            fitted=fitQtcTof(*profile,options.fitSettings,"tof_qtc");
            writeDetectorQtcFit(*profile,fitted,options.fitSettings);
        }
        if(adcMode)options.adcWindow.writeMetadata();
        TNamed("amaneq_input",std::filesystem::absolute(paths.amaneq).c_str()).Write();
        if(adcMode)TNamed("rayraw_input",std::filesystem::absolute(paths.rayraw).c_str()).Write();
        if(!options.detectorPlot.empty()) {
            TNamed("start_detector",options.startDetector.c_str()).Write();TNamed("stop_detector",options.stopDetector.c_str()).Write();
            TNamed("timing_definition","TOF=stop-start; each TOF scintillator time is the mean of its two leading hits; MCP-PMT uses one hit; legacy decoded-ROOT association (not saved physics events)").Write();
            if(options.qtc) {
                TNamed("qtc_detector",options.qtcDetector.c_str()).Write();
                TNamed("qtc_definition",options.qtcPartner?"QTC_PMT1 + fixed_run_reference_scale * QTC_PMT2; both synchronized hits required":"single MCP-PMT QTC; no doubling").Write();
                TParameter<double>("qtc_partner_scale",options.qtcScale).Write();
                if(options.scales){TNamed("qtc_fixed_scales_tsv",options.scales->text.c_str()).Write();TParameter<int>("qtc_scale_source_run",options.scales->sourceRun).Write();}
            }
        }
        root.Close();
        if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("failed to close TOF correlation ROOT file");
        output.publish();
        std::cout << "Output: " << destination.string() << '\n';
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        if (adcMode) {
            std::cerr << "Usage: " << command << " RUN [--output-dir DIR] OPTIONS\n"
                      << "   or: " << command << " AMANEQ.root RAYRAW.root OUTPUT_DIR OPTIONS\n"
                      << "OPTIONS: --start BOARD:CH[,BOARD:CH] --stop BOARD:CH[,BOARD:CH] --adc CH"
                      << (adcQtcMode ? " --qtc BOARD:CH\n" : "\n")
                      << "         [--window-ns 1000] [--rayraw-window-ns 4000] [--adc-ref stop|start]\n"
                         "         [--peak-sum] [--peak-sum-points N] [--x-bins 100] [--y-bins 100] [--x-min ADC --x-max ADC]\n"
                      << (adcQtcMode ? "         [--qtc-ref stop|start] [--qtc-min NS --qtc-max NS]\n"
                                     : "         [--tof-min NS --tof-max NS]\n")
                      << "X = RAYRAW raw ADC minimum, or an odd-length sum centered on it. Y = "
                      << (adcQtcMode ? "QTC (packed TOT in ns).\n" : "TOF (stop - start).\n")
                      << "--peak-sum defaults to 7 samples. --peak-sum-points N enables the sum and sets the count.\n"
                         "The nearest RAYRAW timestamp on or before the selected reference is used.\n";
        } else std::cerr << "Usage: plot_tof_qtc RUN [--output-dir DIR] OPTIONS\n"
                     "   or: plot_tof_qtc AMANEQ.root OUTPUT_DIR OPTIONS\n"
                     "OPTIONS: --start BOARD:CH[,BOARD:CH] --stop BOARD:CH[,BOARD:CH] --qtc BOARD:CH\n"
                     "         [--window-ns 1000] [--qtc-ref stop|start] [--x-bins 100] [--y-bins 100]\n"
                     "         [--x-min NS --x-max NS] [--tof-min NS --tof-max NS] [--qtc-min NS] [--qtc-max NS]\n"
                     "Histogram axes: X = QTC, Y = TOF, color = matches per bin.\n"
                     "--y-min and --y-max are aliases for --tof-min and --tof-max.\n"
                     "--qtc-min (inclusive) and --qtc-max (exclusive) cut only the one-dimensional TOF histogram.\n"
                     "BOARD is hr or lr. TOF = stop - start. A pair uses the mean of its two leading timestamps.\n";
        std::cerr << "--detector-pairs adds all 10 detector pairs; --qtc-scales FILE.tsv supplies fixed sum coefficients.\n"
                     "--no-plots writes ROOT and TSV only. ADC extraction is unchanged.\n"
                     "TOF-QTC detector panels: left before fit, right fit overlay; default TOF axis -10..10 ns.\n"
                     "Fit: a+b/sqrt(corrected_QTC-pedestal); --fit-min/--fit-max set fit-only bounds.\n";
        std::cerr << "HR-only start/stop uses mean offsets and +/- --hr-sync-window-ns (default 10) around the first stop channel.\n"
                     "--window-ns sets the raw offset calibration window. --no-hr-sync uses the raw timing selection.\n";
        return help ? 0 : 1;
    }
    try {
        const auto paths = parseTimestampCommandPaths(argc, argv, adcMode);
        const auto options = parse(paths.arguments);
        const auto data = readHits(paths.amaneq, options);
        std::optional<AdcSource> adcSource;
        if(adcMode){
            adcSource.emplace();adcSource->times.firstFrame=data.firstFrame;readRayrawTimes(paths.rayraw,adcSource->times);
            adcSource->values=readAdcValues(paths.rayraw,*options.adc,options.peakSumPoints,options.adcWindow);
        }
        if(options.detectorPairs) {
            std::vector<DetectorQtcPanelInput> panels;
            for(const auto& plan:detectorPlans(options)) {
                auto target=paths;target.output=paths.destination(std::string(stem)+"_detectors")/plan.detectorPlot;
                render(target,plan,data,adcSource?&*adcSource:nullptr);
                if(!adcMode)panels.push_back({plan.startDetector,plan.stopDetector,plan.qtcDetector,target.output/"tof_qtc.root"});
            }
            if(!adcMode)writeDetectorQtcPanels(panels,paths.destination(std::string(stem)+"_detectors")/"summaries",options.plots);
        }else render(paths,options,data,adcSource?&*adcSource:nullptr);
    } catch (const std::exception& error) {
        std::cerr << command << ": " << error.what() << '\n';
        return 1;
    }
    return 0;
}
