#pragma once

#include <TF1.h>
#include <TFitResult.h>
#include <TGraphErrors.h>
#include <TProfile.h>

#include <memory>
#include <optional>
#include <string>

struct QtcFitSettings {
    bool enabled = true, fixedPedestal = false;
    unsigned minEntries = 5, minPoints = 6;
    double pedestal = 0;
    std::optional<double> min, max, pedestalMin, pedestalMax;
};

struct QtcFit {
    std::string status = "disabled";
    std::unique_ptr<TGraphErrors> points;
    std::unique_ptr<TF1> curve;
    std::unique_ptr<TFitResult> result;
    double min = 0, max = 0, pedestalMin = 0, pedestalMax = 0;
    bool atLimit = false;
    bool usable() const { return result && result->IsValid() && result->Status() == 0; }
};

QtcFit fitQtcTof(const TProfile& profile, const QtcFitSettings& settings, const std::string& name);
