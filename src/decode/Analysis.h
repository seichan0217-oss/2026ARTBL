#pragma once

#include "Timing.h"

#include <TFile.h>

#include <cstdint>
#include <filesystem>
#include <optional>
#include <stdexcept>
#include <vector>

struct AmaneqResult {
    std::optional<std::uint32_t> minHbf;
    std::vector<std::int64_t> times;
    std::uint64_t frames = 0;
};

struct RayrawResult {
    std::vector<std::int64_t> times;
    std::uint64_t events = 0;
};

AmaneqResult decodeAmaneq(const std::filesystem::path& raw, const std::filesystem::path& root,
                         std::uint32_t femid, unsigned channel);
RayrawResult decodeRayraw(const std::filesystem::path& raw, const std::filesystem::path& tree,
                         const std::filesystem::path& hist);

inline void checkRootFile(const TFile& file)
{
    if (file.IsZombie() || file.TestBit(TFile::kWriteError)) {
        throw std::runtime_error(std::string("cannot write ROOT file: ") + file.GetName());
    }
}
