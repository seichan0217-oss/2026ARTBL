#include "TimestampTools.h"
#include "UniqueTimestampSelector.h"
#include "Arguments.h"
#include "RootInput.h"
#include "Timing.h"

#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <limits>
#include <tuple>

namespace {
constexpr std::array<const char*, 3> names{"LR", "HR", "RAYRAW"};
constexpr std::array<std::uint32_t, 2> defaultFemIds{0x0a0b, 0x0a0d};

void sortTimes(std::vector<Timestamp>& times)
{
    std::sort(times.begin(), times.end(), [](const auto& a, const auto& b) {
        return std::tie(a.time, a.entry, a.hit) < std::tie(b.time, b.entry, b.hit);
    });
}

} // namespace

void writeNs(std::ostream& out, Time time)
{
    if (time < 0) {
        out << '-';
        time = -time;
    }
    out << time / ticksPerNs;
    if (const auto fraction = time % ticksPerNs) {
        out << '.' << std::setfill('0') << std::setw(10) << fraction * 9765625 << std::setfill(' ');
    }
}

const Timestamp* closestTimestamp(const std::vector<Timestamp>& hits, Time time, Time window)
{
    return closestByTime(hits, time, window, [](const Timestamp& hit) { return hit.time; });
}

std::vector<McppmtCoincidence> findMcppmtCoincidences(const AmaneqChannelTimes& data, Time window, std::optional<Time> acceptedVeto)
{
    const auto& first = data.samples[lr].at(0);
    const auto& second = data.samples[lr].at(1);
    const auto& third = data.samples[hr].at(8);
    std::vector<McppmtCoincidence> coincidences;
    coincidences.reserve(first.size());
    for (const auto& hit : first) {
        const auto next = std::lower_bound(second.begin(), second.end(), hit.time,
            [](const Timestamp& candidate, Time time) { return candidate.time < time; });
        const auto* previous = next == second.begin() ? nullptr : &*std::prev(next);
        const auto* following = next == second.end() ? nullptr : &*next;
        std::optional<McppmtCoincidence> best;
        Time bestDistance = window;
        // A closer LR1 hit on either side leaves at least as much room for HR8.
        for (const auto* other : {previous, following}) {
            if (!other) continue;
            const auto offset = other->time - hit.time;
            const auto distance = std::abs(offset);
            if (distance > window || (best && distance >= bestDistance)) continue;
            // LR timestamps are integer ns, so the midpoint is exact in ticks.
            const auto midpoint = hit.time + offset / 2;
            if (const auto* thirdHit = closestTimestamp(third, midpoint, window - distance / 2)) {
                best = McppmtCoincidence{&hit, other, thirdHit, midpoint};
                bestDistance = distance;
            }
        }
        if (best) coincidences.push_back(*best);
    }
    if (acceptedVeto) {
        std::stable_sort(coincidences.begin(), coincidences.end(), [](const auto& a, const auto& b) { return a.hr8->time < b.hr8->time; });
        std::optional<Time> lastAccepted;
        coincidences.erase(std::remove_if(coincidences.begin(), coincidences.end(), [&](const auto& trigger) {
            if (lastAccepted && trigger.hr8->time - *lastAccepted <= *acceptedVeto) return true;
            lastAccepted = trigger.hr8->time;
            return false;
        }), coincidences.end());
    }
    return coincidences;
}

std::vector<McppmtCoincidence> findUniqueMcppmtCoincidences(const AmaneqChannelTimes& data, Time window, std::optional<Time> veto, std::array<long double, 2> lrShiftNs, McppmtHitPolicy policy, McppmtSelectionSummary* summary)
{
    const auto& firstHits = data.samples[lr].at(0);
    const auto& secondHits = data.samples[lr].at(1);
    UniqueTimestampSelector first(firstHits), second(secondHits);
    const auto& references = data.samples[hr].at(8);
    McppmtSelectionSummary counts;
    counts.references = references.size();
    const auto multiplicity = [&](const std::vector<Timestamp>& hits, Time reference, long double shift) {
        const auto residual = [&](const Timestamp& hit) { return static_cast<long double>(hit.time - reference) + shift; };
        const auto begin = std::lower_bound(hits.begin(), hits.end(), -static_cast<long double>(window),
            [&](const Timestamp& hit, long double edge) { return residual(hit) < edge; });
        const auto end = std::upper_bound(begin, hits.end(), static_cast<long double>(window),
            [&](long double edge, const Timestamp& hit) { return edge < residual(hit); });
        return static_cast<std::size_t>(end - begin);
    };
    std::vector<McppmtCoincidence> coincidences;
    coincidences.reserve(references.size());
    std::optional<Time> lastAccepted;
    for (std::size_t i = 0; i < references.size(); ++i) {
        const auto& reference = references[i];
        // Inspect both adjacent raw hits before any coincidence decision. This
        // rejects both members of a close pair and every member of a chain.
        if (veto && policy.rejectCloseMcppmt &&
            ((i && reference.time - references[i - 1].time <= *veto) ||
             (i + 1 < references.size() && references[i + 1].time - reference.time <= *veto))) {
            ++counts.rejectedCloseMcppmt;
            continue;
        }
        if (veto && !policy.rejectCloseMcppmt && lastAccepted && reference.time - *lastAccepted <= *veto) {
            ++counts.rejectedAcceptedVeto;
            continue;
        }
        if (policy.requireSingleFingerHit) {
            const auto n0 = multiplicity(firstHits, reference.time, lrShiftNs[0] * ticksPerNs);
            const auto n1 = multiplicity(secondHits, reference.time, lrShiftNs[1] * ticksPerNs);
            counts.multipleFingerHits[0] += n0 > 1;
            counts.multipleFingerHits[1] += n1 > 1;
            if (n0 > 1 || n1 > 1) {
                ++counts.rejectedFingerMultiplicity;
                continue;
            }
        }
        const auto* lr0 = first.closest(reference.time, window, lrShiftNs[0] * ticksPerNs);
        const auto* lr1 = second.closest(reference.time, window, lrShiftNs[1] * ticksPerNs);
        if (!lr0 || !lr1) { ++counts.missingFinger; continue; }
        coincidences.push_back({lr0, lr1, &reference, lr0->time + (lr1->time - lr0->time) / 2});
        first.consume(lr0);
        second.consume(lr1);
        lastAccepted = reference.time;
    }
    counts.accepted = coincidences.size();
    if (summary) *summary = counts;
    return coincidences;
}

HrOffset measureHrOffset(const std::vector<Timestamp>& hits, const std::vector<Timestamp>& references, Time window)
{
    HrOffset offset;
    for (const auto& reference : references) {
        if (const auto* hit = closestTimestamp(hits, reference.time, window)) {
            const auto difference = static_cast<long double>(reference.time - hit->time) / ticksPerNs;
            offset.meanNs += (difference - offset.meanNs) / ++offset.pairs;
        }
    }
    return offset;
}

const Timestamp* closestCorrectedHit(const std::vector<Timestamp>& hits, Time reference, long double shift, Time window)
{
    const auto residual = [&](const Timestamp& hit) { return static_cast<long double>(hit.time - reference) + shift; };
    auto next = std::lower_bound(hits.begin(), hits.end(), 0.0L,
        [&](const Timestamp& hit, long double zero) { return residual(hit) < zero; });
    if (next != hits.begin()) {
        const auto previous = std::prev(next);
        if (next == hits.end() || -residual(*previous) <= residual(*next)) next = previous;
    }
    return next != hits.end() && std::abs(residual(*next)) <= window ? &*next : nullptr;
}

TimestampOptions parseTimestampOptions(int argc, char** argv, int start, bool allowWindow)
{
    TimestampOptions options;
    for (int i = start; i < argc; ++i) {
        const std::string_view name = argv[i];
        if (name == "--lr" || name == "--hr") {
            const auto index = name == "--lr" ? lr : hr;
            if (options.channel[index]) throw std::runtime_error("duplicate option " + std::string(name));
            if (i + 1 >= argc || std::string_view(argv[i + 1]).substr(0, 2) == "--") {
                throw std::runtime_error(std::string(name) + " requires CH (or FEMID CH)");
            }
            const std::string_view first = argv[++i];
            auto fem = defaultFemIds[index];
            auto channel = first;
            // Continue accepting the existing explicit FEMID CH syntax.
            if (i + 1 < argc && std::string_view(argv[i + 1]).substr(0, 2) != "--") {
                fem = static_cast<std::uint32_t>(parseUnsigned(first, 0xffffffff, "FEM ID"));
                channel = argv[++i];
            }
            const auto ch = parseUnsigned(channel, index == lr ? 255 : 127, "channel");
            options.channel[index] = Channel{static_cast<std::uint32_t>(fem), static_cast<unsigned>(ch)};
        } else if (allowWindow && name == "--window-ns") {
            if (++i >= argc) throw std::runtime_error("--window-ns requires an integer");
            options.windowNs = parseUnsigned(argv[i], std::numeric_limits<Time>::max() / ticksPerNs, "window in ns");
        } else {
            throw std::runtime_error("unknown option " + std::string(name));
        }
    }
    if (!options.channel[lr] && !options.channel[hr]) {
        throw std::runtime_error("specify --lr CH, --hr CH, or both");
    }
    return options;
}

AmaneqChannelTimes readAmaneqChannels(const std::filesystem::path& path, const AmaneqChannelSelection& selection,
                                     bool leadingOnly, HbfEpoch epoch)
{
    RootInput input(path, {"fem_id", "fem_type", "has_hbd1", "hbf", "channel", "tdc", "tot", "word_type"});
    TTreeReader tree(input.tree());
    TTreeReaderValue<UInt_t> fem(tree, "fem_id"), type(tree, "fem_type"), hbf(tree, "hbf");
    TTreeReaderValue<Bool_t> hasHbd(tree, "has_hbd1");
    TTreeReaderArray<UInt_t> channel(tree, "channel"), tdc(tree, "tdc"), tot(tree, "tot"), wordType(tree, "word_type");
    std::array<std::optional<UInt_t>, 2> boards;
    std::array<std::optional<Time>, 2> previousFrame;
    constexpr Time hbfPeriod = Time{1} << 24;
    AmaneqChannelTimes series;
    for (const auto source : {lr, hr}) {
        if (!selection[source]) continue;
        for (const auto ch : selection[source]->channels) series.samples[source].try_emplace(ch);
    }
    while (tree.Next()) {
        if (*type != 5 && *type != 6) continue;
        const auto source = *type == 6 ? lr : hr;
        if (!selection[source]) continue;
        const auto& wanted = *selection[source];
        const auto actualFem = wanted.fem > 0xffff ? *fem : *fem & 0xffff;
        if (wanted.fem != actualFem) continue;

        if (boards[source] && *boards[source] != *fem) {
            input.fail("ambiguous short FEM ID, specify the full 32-bit ID");
        }
        boards[source] = *fem;
        if (!*hasHbd) input.fail("missing HBD1 at AMANEQ entry " + std::to_string(tree.GetCurrentEntry()));

        Time frame = *hbf;
        if (epoch == HbfEpoch::unwrap) {
            if (frame >= hbfPeriod) input.fail("invalid HBF at AMANEQ entry " + std::to_string(tree.GetCurrentEntry()));
            if (previousFrame[source]) frame = nearestCycle(frame, *previousFrame[source], hbfPeriod);
            previousFrame[source] = frame;
        }
        const auto start = frame * hbfNs * ticksPerNs;
        series.firstFrame = std::min(series.firstFrame.value_or(start), start);
        const auto n = channel.GetSize();
        if (tdc.GetSize() != n || tot.GetSize() != n || wordType.GetSize() != n) {
            input.fail("inconsistent hit vectors at AMANEQ entry " + std::to_string(tree.GetCurrentEntry()));
        }
        for (std::size_t i = 0; i < n; ++i) {
            const auto word = wordType[i];
            if (word != 0x0b && (leadingOnly || word != 0x0d)) continue;
            auto& samples = series.samples[source];
            const auto hits = samples.find(channel[i]);
            if (hits == samples.end()) continue;
            const auto time = start + tdc[i] * (source == lr ? ticksPerNs : 1);
            hits->second.push_back({time, tree.GetCurrentEntry(), *fem, channel[i],
                                    static_cast<std::uint32_t>(i), *hbf, tdc[i], tot[i], word});
        }
    }
    input.checkEnd(tree);
    for (const auto source : {lr, hr}) {
        if (selection[source] && !boards[source]) input.fail(std::string(names[source]) + " FEM ID not found");
        for (auto& channelTimes : series.samples[source]) sortTimes(channelTimes.second);
    }
    return series;
}

TimeSeries readAmaneqTimes(const std::filesystem::path& path, const TimestampOptions& options)
{
    AmaneqChannelSelection selection;
    for (const auto source : {lr, hr}) {
        if (const auto& channel = options.channel[source]) {
            selection[source] = AmaneqBoardChannels{channel->fem, {channel->number}};
        }
    }
    auto channels = readAmaneqChannels(path, selection);
    TimeSeries series;
    series.firstFrame = channels.firstFrame;
    for (const auto source : {lr, hr}) {
        if (const auto& channel = options.channel[source]) {
            series.samples[source] = std::move(channels.samples[source].at(channel->number));
        }
    }
    return series;
}

void readRayrawTimes(const std::filesystem::path& path, TimeSeries& series)
{
    RootInput input(path, {"event_number", "has_stamp", "stamp"});
    TTreeReader tree(input.tree());
    TTreeReaderValue<UInt_t> event(tree, "event_number"), stamp(tree, "stamp");
    TTreeReaderValue<Bool_t> hasStamp(tree, "has_stamp");
    auto& times = series.samples[rayraw];
    const auto period = rayrawPeriodNs * ticksPerNs;
    while (tree.Next()) {
        if (!*hasStamp) continue;
        if (*stamp >= (1u << 24)) input.fail("invalid RAYRAW stamp");
        const auto reference = times.empty() ? *series.firstFrame : times.back().time;
        const auto value = static_cast<Time>(*stamp) * rayrawTickNs * ticksPerNs;
        Timestamp hit{nearestCycle(value, reference, period), tree.GetCurrentEntry()};
        hit.event = *event;
        hit.stamp = *stamp;
        times.push_back(hit);
    }
    input.checkEnd(tree);
    sortTimes(times);
}

void writeTimes(const std::filesystem::path& path, const TimeSeries& series, Time origin)
{
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "source\ttime_ns\tentry\tevent_number\tfem_id\tchannel\thit_index\thbf\ttdc\ttot\tword_type\tstamp\n";
    std::array<std::size_t, 3> index{};
    while (true) {
        std::size_t source = names.size();
        for (std::size_t i = 0; i < names.size(); ++i) {
            if (index[i] == series.samples[i].size()) continue;
            if (source == names.size() || series.samples[i][index[i]].time < series.samples[source][index[source]].time) {
                source = i;
            }
        }
        if (source == names.size()) break;
        const auto& hit = series.samples[source][index[source]++];
        out << names[source] << '\t';
        writeNs(out, hit.time - origin);
        out << '\t' << hit.entry << '\t';
        if (source == rayraw) {
            out << hit.event << "\t\t\t\t\t\t\t\t" << hit.stamp;
        } else {
            out << "\t0x" << std::hex << hit.fem << std::dec << '\t' << hit.channel
                << '\t' << hit.hit << '\t' << hit.hbf << '\t' << hit.tdc << '\t' << hit.tot
                << "\t0x" << std::hex << hit.wordType << std::dec << '\t';
        }
        out << '\n';
    }
    out.close();
}

std::array<std::size_t, 2> writeMatches(const std::filesystem::path& path, const TimeSeries& series,
                                        Time origin, Time window)
{
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    writeMatchHeader(out);
    std::array<std::size_t, 2> matched{};
    for (const auto& match : matchTimes(series, window)) {
        writeMatchRow(out, match, origin);
        for (const auto source : {lr, hr}) matched[source] += match.hits[source] != nullptr;
    }
    out.close();
    return matched;
}

std::vector<TimestampMatch> matchTimes(const TimeSeries& series, Time window)
{
    std::vector<TimestampMatch> matches;
    matches.reserve(series.samples[rayraw].size());
    for (const auto& ray : series.samples[rayraw]) {
        matches.push_back({&ray, {closestTimestamp(series.samples[lr], ray.time, window),
                                 closestTimestamp(series.samples[hr], ray.time, window)}});
    }
    return matches;
}

void writeMatchHeader(std::ostream& out, bool rayrawMinus)
{
    out << "rayraw_entry\tevent_number\trayraw_ns\t"
           "lr_entry\tlr_hit_index\tlr_ns\t"
        << (rayrawMinus ? "rayraw_minus_lr_ns" : "lr_minus_rayraw_ns")
        << "\thr_entry\thr_hit_index\thr_ns\t"
        << (rayrawMinus ? "rayraw_minus_hr_ns" : "hr_minus_rayraw_ns") << '\n';
}

void writeMatchRow(std::ostream& out, const TimestampMatch& match, Time origin, bool rayrawMinus)
{
    const auto& ray = *match.ray;
    out << ray.entry << '\t' << ray.event << '\t';
    writeNs(out, ray.time - origin);
    for (const auto* hit : match.hits) {
        if (hit) {
            out << '\t' << hit->entry << '\t' << hit->hit << '\t';
            writeNs(out, hit->time - origin);
            out << '\t';
            writeNs(out, rayrawMinus ? ray.time - hit->time : hit->time - ray.time);
        } else {
            out << "\t\t\t\t";
        }
    }
    out << '\n';
}
