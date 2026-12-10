#pragma once

#include "Arguments.h"
#include "TimestampTools.h"
#include "TdcChannelSelection.h"
#include "PlotRange.h"

#include <limits>
#include <set>
#include <string_view>

struct MatchedAnalysisOptions {
    TimestampOptions timing;
    int bins = 100;
    std::optional<std::uint64_t> maxEvents;
    std::set<std::uint32_t> eventNumbers;
    TdcChannelSelection waveformChannels;
    PlotRange xRange, timeRange;
};

inline MatchedAnalysisOptions parseMatchedAnalysisOptions(const std::vector<char*>& args, bool extraction)
{
    MatchedAnalysisOptions options;
    std::vector<char*> timingArgs;
    for (std::size_t i = 0; i < args.size(); ++i) {
        const std::string_view name = args[i];
        if (name == "--x-min" || name == "--x-max" ||
            (!extraction && (name == "--bins" || name == "--time-min-s" || name == "--time-max-s")) ||
            (extraction && (name == "--max-events" || name == "--event-number" || name == "--ch"))) {
            if (++i == args.size()) throw std::runtime_error("missing value for " + std::string(name));
            if (name == "--x-min") options.xRange.minimum = plotNumber(args[i], "x minimum");
            else if (name == "--x-max") options.xRange.maximum = plotNumber(args[i], "x maximum");
            else if (name == "--time-min-s") options.timeRange.minimum = plotNumber(args[i], "time minimum");
            else if (name == "--time-max-s") options.timeRange.maximum = plotNumber(args[i], "time maximum");
            else if (name == "--ch") options.waveformChannels.add(args[i]);
            else if (name == "--bins") {
                options.bins = parseUnsigned(args[i], std::numeric_limits<int>::max(), "bins");
                if (options.bins == 0) throw std::runtime_error("--bins must be positive");
            } else if (name == "--max-events") {
                options.maxEvents = parseUnsigned(args[i], std::numeric_limits<std::uint64_t>::max(), "max events");
                if (*options.maxEvents == 0) throw std::runtime_error("--max-events must be positive");
            } else {
                options.eventNumbers.insert(parseUnsigned(args[i], 65535, "event number"));
            }
        } else {
            timingArgs.push_back(args[i]);
        }
    }
    options.timing = parseTimestampOptions(static_cast<int>(timingArgs.size()), timingArgs.data(), 0, true);
    options.xRange.validate("x range");
    options.timeRange.validate("time range");
    return options;
}
