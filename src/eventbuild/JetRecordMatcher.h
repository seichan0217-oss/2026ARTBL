#pragma once
#include "TimestampTools.h"
#include "UniqueTimestampSelector.h"
#include <nlohmann/json.hpp>
#include <fstream>
#include <memory>
#include <stdexcept>

// This association aligns record stamps, not the internal common-stop TDC clock.
// Match only already accepted physical events, in MCP timestamp order.
class JetRecordMatcher {
public:
    using Json = nlohmann::ordered_json;
    JetRecordMatcher(const std::filesystem::path& configuration,
                     const std::array<std::filesystem::path, 2>& paths, Time firstFrame)
    {
        std::ifstream file(configuration);
        if (!file) throw std::runtime_error("cannot open Jet matching configuration");
        file >> config_;
        const auto& match = config_.at("timestamp_match");
        windowNs_ = match.at("half_width_ns").get<double>();
        if (!std::isfinite(windowNs_) || windowNs_ < 0 || windowNs_ > 1e9)
            throw std::runtime_error("invalid Jet matching half-width");
        for (unsigned i = 0; i < 2; ++i) {
            offsets_[i] = match.at("offset_subtracted_ns").at("rayraw" + std::to_string(i + 1)).get<double>();
            if (!std::isfinite(offsets_[i]) || std::abs(offsets_[i]) > 1e9)
                throw std::runtime_error("invalid Jet stamp offset");
            times_[i].firstFrame = firstFrame;
            readRayrawTimes(paths[i], times_[i]);
            selectors_[i] = std::make_unique<UniqueTimestampSelector>(times_[i].samples[rayraw]);
        }
    }
    JetRecordMatcher(const JetRecordMatcher&) = delete;
    JetRecordMatcher& operator=(const JetRecordMatcher&) = delete;
    std::array<const Timestamp*, 2> match(Time mcp)
    {
        if (last_ && mcp < *last_) throw std::runtime_error("Jet matching requires chronological MCP events");
        last_ = mcp;
        std::array<const Timestamp*, 2> result{};
        for (unsigned i = 0; i < 2; ++i) {
            result[i] = selectors_[i]->closest(mcp, std::llround(windowNs_ * ticksPerNs), -offsets_[i] * ticksPerNs);
            if (result[i]) selectors_[i]->consume(result[i]);
        }
        return result;
    }
    const Json& configuration() const { return config_; }
    double windowNs() const { return windowNs_; }
    const std::array<double, 2>& offsets() const { return offsets_; }
private:
    Json config_;
    double windowNs_ = 0;
    std::array<double, 2> offsets_{};
    std::array<TimeSeries, 2> times_;
    std::array<std::unique_ptr<UniqueTimestampSelector>, 2> selectors_;
    std::optional<Time> last_;
};
