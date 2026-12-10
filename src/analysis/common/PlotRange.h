#pragma once

#include <TAxis.h>

#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

inline double plotNumber(const char* value, const char* label)
{
    const std::string text(value);
    std::size_t used = 0;
    double number;
    try { number = std::stod(text, &used); }
    catch (const std::exception&) { throw std::runtime_error(std::string("invalid ") + label); }
    if (used != text.size() || !std::isfinite(number)) throw std::runtime_error(std::string("invalid ") + label);
    return number;
}

struct PlotRange {
    std::optional<double> minimum, maximum;

    void validate(const char* label) const
    {
        if (minimum.has_value() != maximum.has_value()) {
            throw std::runtime_error(std::string(label) + ": specify both minimum and maximum");
        }
        if (minimum && (*minimum >= *maximum || !std::isfinite(*maximum - *minimum))) {
            throw std::runtime_error(std::string(label) + ": maximum must exceed minimum and the range must be finite");
        }
    }

    void histogram(TAxis& axis) const { if (minimum) axis.SetRangeUser(*minimum, *maximum); }
    void graph(TAxis& axis) const { if (minimum) axis.SetLimits(*minimum, *maximum); }
};
