#pragma once

#include "TimestampTools.h"

#include <cmath>
#include <set>
#include <stdexcept>

// The source must stay sorted and alive while the selector is in use.
// Merely querying does not reserve a hit; consume only after accepting an event.
class UniqueTimestampSelector {
public:
    explicit UniqueTimestampSelector(const std::vector<Timestamp>& hits) : hits_(hits)
    {
        for (std::size_t i = 0; i < hits_.size(); ++i) available_.insert(available_.end(), i);
    }

    const Timestamp* closest(Time reference, Time window, long double shift = 0) const
    {
        const auto residual = [&](const Timestamp& hit) {
            return static_cast<long double>(hit.time - reference) + shift;
        };
        const auto position = std::lower_bound(hits_.begin(), hits_.end(), 0.0L,
            [&](const Timestamp& hit, long double zero) { return residual(hit) < zero; }) - hits_.begin();
        const auto next = available_.lower_bound(position);
        const Timestamp* best = next == available_.end() ? nullptr : &hits_[*next];
        if (next != available_.begin()) {
            const auto* previous = &hits_[*std::prev(next)];
            if (!best || -residual(*previous) <= residual(*best)) best = previous;
        }
        return best && std::abs(residual(*best)) <= window ? best : nullptr;
    }

    const Timestamp* closestPast(Time reference, Time window) const
    {
        const auto position = std::upper_bound(hits_.begin(), hits_.end(), reference,
            [](Time time, const Timestamp& hit) { return time < hit.time; }) - hits_.begin();
        const auto after = available_.lower_bound(position);
        if (after == available_.begin()) return nullptr;
        const auto* previous = &hits_[*std::prev(after)];
        return reference - previous->time <= window ? previous : nullptr;
    }

    void consume(const Timestamp* hit)
    {
        if (!hit || available_.erase(hit - hits_.data()) != 1) {
            throw std::logic_error("attempted to reuse a selected timestamp");
        }
    }

private:
    const std::vector<Timestamp>& hits_;
    std::set<std::size_t> available_;
};
