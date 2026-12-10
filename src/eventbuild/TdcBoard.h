#pragma once

#include "TimestampTools.h"

#include <stdexcept>
#include <string>
#include <string_view>

// All analysis times use 1/1024 ns internally. LR TDC and TOT fields use ns.
struct TdcBoard {
    std::string name = "hr", label = "HR", id = "0x0a0d";
    unsigned type = 5, fem = 0x0a0d, channels = 32, tdcBits = 29, totBits = 22;
    Time fieldTicks = 1;

    static TdcBoard parse(std::string_view value)
    {
        if (value == "hr") return {};
        if (value == "lr") return {"lr", "LR", "0x0a0b", 6, 0x0a0b, 32, 19, 16, ticksPerNs};
        throw std::runtime_error("--tdc must be hr or lr");
    }

    std::string description() const { return label + " " + id; }
    unsigned hardwareChannels() const { return type == 5 ? 128 : 256; }
};
