#pragma once

#include "Arguments.h"

#include <algorithm>
#include <numeric>
#include <string>
#include <string_view>
#include <vector>

struct TdcChannelSelection {
    std::vector<unsigned> requested;

    bool detailsOnly() const { return !requested.empty(); }

    void add(std::string_view list)
    {
        while (true) {
            const auto comma = list.find(',');
            const auto item = list.substr(0, comma);
            if (item.empty()) throw std::runtime_error("--ch requires CH or a comma-separated channel list (0-31)");
            requested.push_back(parseUnsigned(item, 31, "channel"));
            if (comma == std::string_view::npos) break;
            list.remove_prefix(comma + 1);
        }
        std::sort(requested.begin(), requested.end());
        requested.erase(std::unique(requested.begin(), requested.end()), requested.end());
    }

    bool contains(unsigned channel) const
    {
        return requested.empty() || std::binary_search(requested.begin(), requested.end(), channel);
    }

    std::vector<unsigned> channels() const
    {
        if (!requested.empty()) return requested;
        std::vector<unsigned> result(32);
        std::iota(result.begin(), result.end(), 0);
        return result;
    }

    std::string suffix() const
    {
        if (requested.empty()) return "_all";
        std::string result;
        for (auto ch : requested) result += "_ch" + std::to_string(ch);
        return result;
    }
};

inline unsigned tdcPlotColumns(unsigned count)
{
    return count == 1 ? 1 : count <= 4 ? 2 : count <= 9 ? 3 : 4;
}

inline unsigned tdcPlotRows(unsigned count)
{
    const auto columns = tdcPlotColumns(count);
    return (count + columns - 1) / columns;
}
