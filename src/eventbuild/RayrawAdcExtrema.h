#pragma once

#include "Arguments.h"
#include "AdcPeakWindow.h"
#include "RootInput.h"

#include <algorithm>
#include <array>
#include <limits>
#include <numeric>
#include <optional>
#include <vector>

struct RayrawAdcExtrema {
    static constexpr unsigned channelCount = 32;
    static constexpr auto missing = std::numeric_limits<UInt_t>::max();
    using Values = std::array<UInt_t, channelCount>;
    Values minima;
    Values maxima{};

    RayrawAdcExtrema(const RootInput& input, const std::vector<UInt_t>& channels, const std::vector<UInt_t>& adc, std::optional<AdcSampleWindow> window = {})
    {
        if (channels.size() != adc.size()) input.fail("inconsistent ADC vectors");
        minima.fill(missing);
        std::array<std::uint64_t,channelCount> sampleIndex{};
        for (std::size_t i = 0; i < adc.size(); ++i) {
            const auto ch = channels[i];
            if (ch >= channelCount) input.fail("invalid ADC channel");
            if(window&&!window->contains(sampleIndex[ch]++))continue;
            minima[ch] = std::min(minima[ch], adc[i]);
            maxima[ch] = std::max(maxima[ch], adc[i]);
        }
    }
};

class RayrawPeakSums {
public:
    static constexpr unsigned defaultPoints = 7;
    static constexpr auto maxPoints = (std::numeric_limits<UInt_t>::max() - 1) / 1023;

    explicit RayrawPeakSums(unsigned points, std::optional<AdcSampleWindow> window = {}) : points_(points), halfWidth_(points / 2), window_(window) {}

    static unsigned parsePoints(std::string_view value)
    {
        const auto points = parseUnsigned(value, maxPoints, "peak-sum point count");
        if (points % 2 == 0) throw std::runtime_error("--peak-sum-points must be a positive odd number");
        return static_cast<unsigned>(points);
    }

    RayrawAdcExtrema::Values read(const RootInput& input, const std::vector<UInt_t>& channels,
                                 const std::vector<UInt_t>& adc, std::optional<unsigned> selected = {})
    {
        if (channels.size() != adc.size()) input.fail("inconsistent ADC vectors");
        for (auto& waveform : waveforms_) waveform.clear();
        std::array<std::uint64_t,RayrawAdcExtrema::channelCount> sampleIndex{};
        for (std::size_t i = 0; i < adc.size(); ++i) {
            const auto ch = channels[i];
            if (ch >= waveforms_.size()) input.fail("invalid ADC channel");
            const auto index=sampleIndex[ch]++;
            if ((!selected || ch == *selected) && (!window_ || window_->contains(index))) waveforms_[ch].push_back(adc[i]);
        }
        RayrawAdcExtrema::Values sums;
        sums.fill(RayrawAdcExtrema::missing);
        for (std::size_t ch = 0; ch < waveforms_.size(); ++ch) {
            const auto& waveform = waveforms_[ch];
            if (waveform.size() < points_) continue;
            const auto peak = std::min_element(waveform.begin(), waveform.end());
            if (peak - waveform.begin() < halfWidth_ || waveform.end() - peak <= halfWidth_) continue;
            sums[ch] = std::accumulate(peak - halfWidth_, peak + halfWidth_ + 1, UInt_t{0});
        }
        return sums;
    }

private:
    unsigned points_;
    int halfWidth_;
    std::optional<AdcSampleWindow> window_;
    std::array<std::vector<UInt_t>, RayrawAdcExtrema::channelCount> waveforms_;
};
