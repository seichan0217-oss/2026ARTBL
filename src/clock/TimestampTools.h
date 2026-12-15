#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <iterator>
#include <map>
#include <optional>
#include <ostream>
#include <vector>

enum Source { lr, hr, rayraw };
using Time = std::int64_t; // 1/1024 ns
constexpr Time ticksPerNs = 1024;
constexpr Time defaultWindowNs = 10000;

struct Channel {
    std::uint32_t fem;
    unsigned number;
};

struct TimestampOptions {
    std::array<std::optional<Channel>, 2> channel;
    Time windowNs = defaultWindowNs;
};

struct Timestamp {
    Time time;
    std::int64_t entry;
    std::uint32_t fem = 0, channel = 0, hit = 0, hbf = 0, tdc = 0, tot = 0, wordType = 0;
    std::uint32_t event = 0, stamp = 0;
};

struct TimeSeries {
    std::array<std::vector<Timestamp>, 3> samples;
    std::optional<Time> firstFrame;
};

struct AmaneqBoardChannels {
    std::uint32_t fem;
    std::vector<unsigned> channels;
};

using AmaneqChannelSelection = std::array<std::optional<AmaneqBoardChannels>, 2>;

struct AmaneqChannelTimes {
    std::array<std::map<unsigned, std::vector<Timestamp>>, 2> samples;
    std::optional<Time> firstFrame;
};

enum class HbfEpoch { recorded, unwrap };

// Pointers refer to a TimeSeries whose samples must remain unchanged.
struct TimestampMatch {
    const Timestamp* ray;
    std::array<const Timestamp*, 2> hits;
};

struct McppmtCoincidence {
    const Timestamp* lr0;
    const Timestamp* lr1;
    const Timestamp* hr8;
    Time lrMidpoint;
};

struct HrOffset {
    std::size_t pairs = 0;
    long double meanNs = 0; // Add to the channel timestamp to align it to the reference.
};

TimestampOptions parseTimestampOptions(int argc, char** argv, int start, bool allowWindow);
AmaneqChannelTimes readAmaneqChannels(const std::filesystem::path& path, const AmaneqChannelSelection& selection,
                                     bool leadingOnly = false, HbfEpoch epoch = HbfEpoch::recorded);
TimeSeries readAmaneqTimes(const std::filesystem::path& path, const TimestampOptions& options);
void readRayrawTimes(const std::filesystem::path& path, TimeSeries& series);
void writeTimes(const std::filesystem::path& path, const TimeSeries& series, Time origin);
const Timestamp* closestTimestamp(const std::vector<Timestamp>& sortedHits, Time time, Time window);
// Pointers in the result refer to the input channel samples.
std::vector<McppmtCoincidence> findMcppmtCoincidences(const AmaneqChannelTimes& data, Time window,
                                                       std::optional<Time> acceptedVeto = std::nullopt);
// Reject-close uses ALL decoded MCP hits, including candidates that fail LR
// coincidence. Single-finger counts ALL hits before consumption, after applying
// the LR offset, inside the inclusive MCP-centered +/-window.
struct McppmtHitPolicy {
    bool rejectCloseMcppmt = true;
    bool requireSingleFingerHit = true;
};
struct McppmtSelectionSummary {
    std::size_t references = 0, rejectedCloseMcppmt = 0, rejectedAcceptedVeto = 0;
    std::size_t rejectedFingerMultiplicity = 0, missingFinger = 0, accepted = 0;
    std::array<std::size_t, 2> multipleFingerHits{};
};
// Legacy control: McppmtHitPolicy{false,false} retains the first accepted MCP
// and chooses the nearest unused LR hit. Null veto disables MCP isolation only.
std::vector<McppmtCoincidence> findUniqueMcppmtCoincidences(const AmaneqChannelTimes& data, Time window,
    std::optional<Time> veto = std::nullopt, std::array<long double, 2> lrShiftNs = {},
    McppmtHitPolicy policy = {}, McppmtSelectionSummary* summary = nullptr);

HrOffset measureHrOffset(const std::vector<Timestamp>& hits, const std::vector<Timestamp>& references, Time window);
const Timestamp* closestCorrectedHit(const std::vector<Timestamp>& hits, Time reference, long double shift, Time window);

template<class Hit, class GetTime>
const Hit* closestByTime(const std::vector<Hit>& sortedHits, Time time, Time window, GetTime getTime)
{
    auto next = std::lower_bound(sortedHits.begin(), sortedHits.end(), time, [&](const auto& hit, Time target) {
        return getTime(hit) < target;
    });
    if (next != sortedHits.begin()) {
        const auto previous = std::prev(next);
        if (next == sortedHits.end() || time - getTime(*previous) <= getTime(*next) - time) next = previous;
    }
    if (next == sortedHits.end() || std::abs(getTime(*next) - time) > window) return nullptr;
    return &*next;
}

std::vector<TimestampMatch> matchTimes(const TimeSeries& series, Time window);
void writeNs(std::ostream& out, Time time);
void writeMatchHeader(std::ostream& out, bool rayrawMinus = false);
void writeMatchRow(std::ostream& out, const TimestampMatch& match, Time origin, bool rayrawMinus = false);
std::array<std::size_t, 2> writeMatches(const std::filesystem::path& path, const TimeSeries& series,
                                        Time origin, Time window);
