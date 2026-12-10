#include "QtcTofFit.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
void require(bool value, const std::string& message)
{
    if (!value) throw std::runtime_error(message);
}

TProfile data(const char* name, double sign = -1)
{
    TProfile result(name, "", 160, 0, 160);
    result.SetDirectory(nullptr);
    for (unsigned bin = 21; bin <= 150; ++bin) {
        const double x = result.GetBinCenter(bin);
        const double mean = 1.4 + sign * 12 / std::sqrt(x - 6);
        for (int event = 0; event < 20; ++event) result.Fill(x, mean + (event - 9.5) * 0.01);
    }
    // Sparse and zero-spread bins must not receive arbitrary statistical weights.
    result.Fill(10.5, 1000);
    for (unsigned event = 0; event < 20; ++event) result.Fill(11.5, 999);
    return result;
}

void checkRecovery(double sign)
{
    auto profile = data(sign < 0 ? "negative" : "positive", sign);
    QtcFitSettings config;
    config.min = 20; config.max = 150;
    const auto result = fitQtcTof(profile, config, sign < 0 ? "negative_fit" : "positive_fit");
    require(result.status == "ok", "three-parameter fit did not converge: " + result.status);
    require(result.result->NFreeParameters() == 3, "pedestal should be a free parameter");
    require(std::abs(result.result->Parameter(0) - 1.4) < 0.002, "a recovery failed");
    require(std::abs(result.result->Parameter(1) - sign * 12) < 0.03, "b recovery failed");
    require(std::abs(result.result->Parameter(2) - 6) < 0.05, "pedestal recovery failed");
    require(result.result->ParError(2) > 0, "free pedestal has no uncertainty");
    require(result.points->GetN() == 130, "wrong profile bin selection");
    require(result.result->Ndf() == 127, "wrong degrees of freedom");
    require(result.pedestalMax < result.min, "sqrt domain not constrained");
    require(std::isfinite(result.curve->Eval(result.min)), "curve invalid at lower endpoint");

    config.fixedPedestal = true; config.pedestal = 6; config.min.reset();
    const auto fixed = fitQtcTof(profile, config, sign < 0 ? "negative_fixed" : "positive_fixed");
    require(fixed.status == "ok", "fixed pedestal fit failed");
    require(fixed.result->NFreeParameters() == 2, "fixed pedestal counted as a free parameter");
    require(fixed.result->Parameter(2) == 6 && fixed.result->ParError(2) == 0, "pedestal not fixed exactly");
    require(std::abs(fixed.result->Parameter(1) - sign * 12) < 1e-5, "fixed b recovery failed");
    require(fixed.points->GetN() == 130, "sparse or zero-error bins accepted");
}
}

int main()
{
    try {
        checkRecovery(-1); checkRecovery(1);
        TProfile empty("empty", "", 20, 0, 20); empty.SetDirectory(nullptr);
        QtcFitSettings settings;
        auto insufficient = fitQtcTof(empty, settings, "empty_fit");
        require(insufficient.status == "insufficient_points" && !insufficient.result, "empty fit reported success");
        settings.enabled = false;
        require(fitQtcTof(empty, settings, "disabled").status == "disabled", "fit disable ignored");
        auto profile = data("bounds");
        settings.enabled = true; settings.min = 20; settings.max = 150;
        settings.pedestalMin = 30; settings.pedestalMax = 40;
        require(fitQtcTof(profile, settings, "invalid_domain").status == "invalid_pedestal_bounds", "invalid sqrt domain accepted");
        settings.pedestalMin.reset(); settings.pedestalMax = 5;
        const auto limited = fitQtcTof(profile, settings, "limited");
        require(limited.usable() && limited.atLimit && limited.status == "pedestal_at_limit", "pedestal limit not reported");
        std::cout << "Free/fixed pedestal, both b signs, bin statistics, covariance and domain checks passed.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n'; return 1;
    }
    return 0;
}
