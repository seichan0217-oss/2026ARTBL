#pragma once

#include <charconv>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <string_view>

inline std::uint64_t parseUnsigned(std::string_view value, std::uint64_t max, const char* label)
{
    int base = 10;
    if (value.substr(0, 2) == "0x" || value.substr(0, 2) == "0X") {
        value.remove_prefix(2);
        base = 16;
    }
    std::uint64_t result = 0;
    const auto end = value.data() + value.size();
    const auto parsed = std::from_chars(value.data(), end, result, base);
    if (parsed.ec != std::errc{} || parsed.ptr != end || result > max) {
        throw std::runtime_error(std::string("invalid ") + label);
    }
    return result;
}
