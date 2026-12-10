#pragma once

#include <cstdint>

constexpr std::int64_t hbfNs = 524288;
constexpr std::int64_t rayrawTickNs = 1024;
constexpr std::int64_t rayrawPeriodNs = (std::int64_t{1} << 24) * rayrawTickNs;

inline std::int64_t nearestCycle(std::int64_t sample, std::int64_t reference, std::int64_t period)
{
    const auto difference = reference - sample;
    auto cycles = difference / period;
    const auto remainder = difference % period;
    if (remainder >= period / 2) ++cycles;
    if (remainder < -period / 2) --cycles;
    return sample + cycles * period;
}
