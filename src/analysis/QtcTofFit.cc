#include "QtcTofFit.h"

#include <TFitResultPtr.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

QtcFit fitQtcTof(const TProfile& profile, const QtcFitSettings& settings, const std::string& name)
{
    QtcFit output;
    output.points = std::make_unique<TGraphErrors>();
    output.points->SetName((name + "__fit_points").c_str());
    output.points->SetTitle("Mean TOF per QTC bin;QTC [ns];Mean offset-corrected TOF [ns]");
    if (!settings.enabled) return output;
    output.status = "insufficient_points";
    double firstEdge = 0, lastEdge = 0, binWidth = 0;
    for (int bin = 1; bin <= profile.GetNbinsX(); ++bin) {
        const double x = profile.GetBinCenter(bin), y = profile.GetBinContent(bin), error = profile.GetBinError(bin);
        if (profile.GetBinEntries(bin) < settings.minEntries || !std::isfinite(y) || !std::isfinite(error) || error <= 0) continue;
        if ((settings.min && x < *settings.min) || (settings.max && x > *settings.max)) continue;
        if (settings.fixedPedestal && profile.GetXaxis()->GetBinLowEdge(bin) <= settings.pedestal) continue;
        if (output.points->GetN() == 0) {
            firstEdge = profile.GetXaxis()->GetBinLowEdge(bin);
            binWidth = profile.GetBinWidth(bin);
        }
        lastEdge = profile.GetXaxis()->GetBinUpEdge(bin);
        const auto point = output.points->GetN();
        output.points->SetPoint(point, x, y);
        output.points->SetPointError(point, 0, error);
    }
    const auto n = output.points->GetN();
    if (n < static_cast<int>(std::max(settings.minPoints, settings.fixedPedestal ? 3u : 4u))) return output;
    output.min = firstEdge;
    output.max = lastEdge;
    const double span = lastEdge - firstEdge;
    output.pedestalMin = settings.pedestalMin.value_or(firstEdge - std::max(100.0, 10 * span));
    output.pedestalMax = std::min(settings.pedestalMax.value_or(firstEdge), firstEdge - std::max(1e-6, binWidth * 1e-3));
    if (!settings.fixedPedestal && !(output.pedestalMin < output.pedestalMax)) {
        output.status = "invalid_pedestal_bounds";
        return output;
    }
    if (settings.fixedPedestal) output.pedestalMin = output.pedestalMax = settings.pedestal;
    std::vector<double> seeds{settings.pedestal};
    if (!settings.fixedPedestal) {
        seeds.push_back(firstEdge - span * 0.05);
        seeds.push_back(firstEdge - span * 0.5);
    }
    for (auto pedestal : seeds) {
        if (!settings.fixedPedestal) {
            const double margin = (output.pedestalMax - output.pedestalMin) * 1e-5;
            pedestal = std::clamp(pedestal, output.pedestalMin + margin, output.pedestalMax - margin);
        }
        // For each pedestal seed, solve a+b*z linearly (z=1/sqrt(QTC-pedestal)).
        double weight = 0, meanZ = 0, meanY = 0;
        for (int i = 0; i < n; ++i) {
            const double w = 1 / std::pow(output.points->GetErrorY(i), 2);
            weight += w;
            meanZ += w / std::sqrt(output.points->GetX()[i] - pedestal);
            meanY += w * output.points->GetY()[i];
        }
        meanZ /= weight; meanY /= weight;
        double covariance = 0, variance = 0;
        for (int i = 0; i < n; ++i) {
            const double w = 1 / std::pow(output.points->GetErrorY(i), 2);
            const double z = 1 / std::sqrt(output.points->GetX()[i] - pedestal) - meanZ;
            covariance += w * z * (output.points->GetY()[i] - meanY);
            variance += w * z * z;
        }
        if (!(variance > 0) || !std::isfinite(variance)) continue;
        auto curve = std::make_unique<TF1>((name + "__fit").c_str(), "[0]+[1]/sqrt(x-[2])", firstEdge, lastEdge);
        curve->AddToGlobalList(false);
        curve->SetParNames("a", "b", "pedestal");
        curve->SetParameters(meanY - covariance / variance * meanZ, covariance / variance, pedestal);
        if (settings.fixedPedestal) curve->FixParameter(2, settings.pedestal);
        else curve->SetParLimits(2, output.pedestalMin, output.pedestalMax);
        auto fitted = output.points->Fit(curve.get(), "QSRN0");
        if (!fitted.Get()) continue;
        bool finite = std::isfinite(fitted->Chi2());
        for (unsigned i = 0; i < 3; ++i) finite = finite && std::isfinite(fitted->Parameter(i)) && std::isfinite(fitted->ParError(i));
        if (!finite) continue;
        const bool valid = fitted->IsValid() && fitted->Status() == 0;
        // A valid fit takes precedence over an unsuccessful minimum with a smaller chi2.
        if (output.result && (output.usable() && !valid)) continue;
        if (output.result && output.usable() == valid && fitted->Chi2() >= output.result->Chi2()) continue;
        output.result = std::make_unique<TFitResult>(*fitted.Get());
        output.curve = std::move(curve);
    }
    if (!output.result) { output.status = "fit_failed"; return output; }
    output.status = output.usable() ? "ok" : "fit_failed";
    if (output.usable() && output.result->CovMatrixStatus() < 3) output.status = "poor_covariance";
    if (output.usable() && !settings.fixedPedestal) {
        const double fitted = output.result->Parameter(2);
        const double tolerance = std::max(1e-4, (output.pedestalMax - output.pedestalMin) * 1e-4);
        output.atLimit = fitted - output.pedestalMin <= tolerance || output.pedestalMax - fitted <= tolerance;
        if (output.atLimit) output.status = "pedestal_at_limit";
    }
    return output;
}
