#pragma once
#include <TF1.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TMath.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// ADC fit types, models and signed-spectrum conversion are kept together here.
struct AdcFitRange {double min, max;};
struct AdcComponentFit {
    std::unique_ptr<TF1> curve;
    std::unique_ptr<TFitResult> result;
    std::string status = "insufficient_data";
    double entries = 0;
    bool usable() const {return result && result->IsValid() && result->Status() == 0 && result->CovMatrixStatus() >= 2;}
};
inline AdcComponentFit fitAdcComponent(TH1D& data, AdcFitRange range, bool landau, const std::string& name);
constexpr double adcLandauModeShift = 0.22278298;

// Gamma density has origin fixed at zero: N*x^(k-1)*exp(-x/theta)/(Gamma(k)*theta^k).
// Parameters: event normalization, shape k > 1, scale theta > 0.
inline AdcComponentFit fitAdcGamma(TH1D& data, AdcFitRange range, const std::string& name);
inline double adcGammaMode(const TFitResult& result);
inline double adcGammaModeError(const TFitResult& result);

// Additive Poisson/Gaussian convolution, fixed origin: x = gain*n + Gaussian(0,sigma).
// Parameters: normalization, Poisson lambda, gain ADC/count, Gaussian sigma ADC.
inline AdcComponentFit fitAdcPoissonGaussian(TH1D& data, AdcFitRange range, const std::string& name, std::optional<double> fixedGain = std::nullopt);
inline double adcPoissonGaussianBin(double x, const double* parameters, double binWidth);
inline double adcPoissonGaussianMode(const TFitResult& result, AdcFitRange range);
inline double adcPoissonGaussianModeError(const TFitResult& result, AdcFitRange range);

// Compound Poisson-Gamma: n~Poisson(lambda), x|n>0~Gamma(n*k,theta), n=0 atom at zero.
inline AdcComponentFit fitAdcPoissonGamma(TH1D& data, AdcFitRange range, const std::string& name);
inline double adcPoissonGammaBin(double x, const double* parameters, double binWidth);
inline double adcPoissonGammaMode(const TFitResult& result, AdcFitRange range);
inline double adcPoissonGammaModeError(const TFitResult& result, AdcFitRange range);

// Reflect the original raw-sum bins exactly: x = Gaussian pedestal mean - raw sum.
// Under/overflow swap sides; no absolute value and no clipping of negative values.
inline std::unique_ptr<TH1D> adcPedestalSubtracted(const TH1D& raw, double mean, const std::string& name) {
    if (!std::isfinite(mean) || raw.GetNbinsX() < 1) throw std::runtime_error("invalid pedestal/raw histogram");
    const double width = raw.GetBinWidth(1);
    for (int bin = 1; bin <= raw.GetNbinsX(); ++bin) {
        if (std::abs(raw.GetBinWidth(bin)-width) > 1e-10) throw std::runtime_error("raw ADC sums require uniform bins");
    }
    auto h = std::make_unique<TH1D>(name.c_str(), ";Pedestal Gaussian mean - ADC sample sum [counts];Events / ADC bin", raw.GetNbinsX(), mean-raw.GetXaxis()->GetXmax(), mean-raw.GetXaxis()->GetXmin());
    h->SetDirectory(nullptr);h->SetStats(false);
    for (int bin = 0; bin <= raw.GetNbinsX()+1; ++bin) {
        const auto content = raw.GetBinContent(bin), error = raw.GetBinError(bin);
        if (!std::isfinite(content) || content < 0 || !std::isfinite(error) || error < 0) throw std::runtime_error("invalid raw ADC counts/errors");
        const auto reflected = raw.GetNbinsX()+1-bin;
        h->SetBinContent(reflected, content);h->SetBinError(reflected, error);
    }
    h->ResetStats();h->SetEntries(raw.GetEntries());return h;
}

// AdcPeakFit implementation
inline AdcComponentFit fitAdcComponent(TH1D& data, AdcFitRange range, bool landau, const std::string& name)
{
    AdcComponentFit best;
    if (!std::isfinite(range.min) || !std::isfinite(range.max) || !(range.min < range.max)) throw std::runtime_error("invalid ADC fit range");
    const auto binWidth = data.GetBinWidth(1);
    double maximum = -1, mode = (range.min + range.max)/2, entries = 0;unsigned occupied = 0;
    for (int bin = 1; bin <= data.GetNbinsX(); ++bin) {
        if (std::abs(data.GetBinWidth(bin) - binWidth) > 1e-10) throw std::runtime_error("ADC fits require uniform bins");
        const auto x = data.GetBinCenter(bin), y = data.GetBinContent(bin);
        if (x < range.min || x > range.max) continue;
        if (y < 0 || !std::isfinite(y)) throw std::runtime_error("invalid ADC histogram counts");
        entries += y;occupied += y > 0;
        double smoothed = 0;unsigned bins = 0;
        for (int b = std::max(1, bin - 2); b <= std::min(data.GetNbinsX(), bin + 2); ++b) {
            const auto center = data.GetBinCenter(b);if (center < range.min || center > range.max) continue;
            smoothed += data.GetBinContent(b);++bins;
        }
        if (bins && smoothed/bins > maximum) {maximum = smoothed/bins;mode = x;}
    }
    best.entries = entries;
    if (entries < 100 || occupied <= 3) return best;
    const double span = range.max - range.min, widthMin = binWidth * 0.1;
    if (span < 2*binWidth) return best;
    std::ostringstream formula;formula << std::setprecision(17);
    if (landau) formula << "[0]*(TMath::LandauI((x+" << binWidth/2 << "-[1]-0.22278298*[2])/[2])-TMath::LandauI((x-" << binWidth/2 << "-[1]-0.22278298*[2])/[2]))";
    else formula << "[0]*0.5*(TMath::Erf((x+" << binWidth/2 << "-[1])/(sqrt(2)*[2]))-TMath::Erf((x-" << binWidth/2 << "-[1])/(sqrt(2)*[2])))";
    const std::vector<double> fractions = landau ? std::vector<double>{0.05, 0.1, 0.2} : std::vector<double>{0.1, 1.0/6, 1.0/3};
    unsigned seed = 0;
    for (const auto fraction : fractions) {
        auto curve = std::make_unique<TF1>((name + "__seed" + std::to_string(seed++)).c_str(), formula.str().c_str(), range.min, range.max);
        curve->AddToGlobalList(false);curve->SetParNames("normalization_events", landau ? "physical_MPV_adc" : "gaussian_mean_adc", landau ? "landau_width_adc" : "gaussian_sigma_adc");
        const double width = std::clamp(span*fraction, widthMin*2, span*0.9);
        const double normalization = std::max(entries, maximum*width*(landau ? 6 : std::sqrt(2*std::acos(-1)))/binWidth);
        curve->SetParameters(normalization, std::clamp(mode, range.min, range.max), width);
        curve->SetParLimits(0, 0.001, std::max(1000.0, data.GetEntries()*100));
        curve->SetParLimits(1, range.min, range.max);curve->SetParLimits(2, widthMin, span);
        const auto result = data.Fit(curve.get(), "QRSN0");
        if (!result.Get()) continue;
        const bool usable = result->IsValid() && result->Status() == 0 && result->CovMatrixStatus() >= 2;
        const bool replace = !best.result || (usable && !best.usable()) || (usable == best.usable() && result->Chi2() < best.result->Chi2());
        if (!replace) continue;
        best.curve = std::move(curve);best.curve->SetName(name.c_str());best.result = std::make_unique<TFitResult>(*result.Get());
        best.status = usable ? "ok" : "fit_failed";
        if (usable) {
            for (unsigned p = 0; p < 3; ++p) {
                double lower = 0, upper = 0;best.curve->GetParLimits(p, lower, upper);
                const auto value = best.result->Parameter(p);
                const auto tolerance = std::max(1e-6, std::max(1.0, std::abs(value))*1e-5);
                if (value <= lower+tolerance || value >= upper-tolerance) best.status = "parameter_at_limit";
            }
        }
    }
    return best;
}

inline AdcComponentFit fitAdcGamma(TH1D& data, AdcFitRange range, const std::string& name)
{
    AdcComponentFit best;
    if (!std::isfinite(range.min) || !std::isfinite(range.max) || range.min < 0 || !(range.min < range.max)) throw std::runtime_error("Gamma fit range must be finite, increasing and nonnegative");
    const double binWidth = data.GetBinWidth(1), span = range.max-range.min;
    double entries = 0, maximum = -1, mode = (range.min+range.max)/2;unsigned occupied = 0;
    for (int bin = 1;bin <= data.GetNbinsX();++bin) {
        if (std::abs(data.GetBinWidth(bin)-binWidth) > 1e-10) throw std::runtime_error("Gamma fit requires uniform bins");
        const double x = data.GetBinCenter(bin), y = data.GetBinContent(bin);
        if (x < range.min || x > range.max) continue;
        if (!std::isfinite(y) || y < 0) throw std::runtime_error("invalid Gamma histogram counts");
        entries += y;occupied += y > 0;
        double smoothed = 0;unsigned bins = 0;
        for (int b = std::max(1,bin-2);b <= std::min(data.GetNbinsX(),bin+2);++b) {
            const auto center = data.GetBinCenter(b);if (center < range.min || center > range.max) continue;
            smoothed += data.GetBinContent(b);++bins;
        }
        if (bins && smoothed/bins > maximum) {maximum = smoothed/bins;mode = x;}
    }
    best.entries = entries;if (entries < 100 || occupied <= 3 || span < 2*binWidth) return best;
    std::ostringstream formula;formula << std::setprecision(17);
    formula << "[0]*(TMath::Gamma([1],TMath::Max(0.,x+" << binWidth/2 << ")/[2])-TMath::Gamma([1],TMath::Max(0.,x-" << binWidth/2 << ")/[2]))";
    unsigned seed = 0;
    for (double shape : {2.,4.,8.,16.,32.}) {
        auto curve = std::make_unique<TF1>((name+"__seed"+std::to_string(seed++)).c_str(),formula.str().c_str(),range.min,range.max);
        curve->AddToGlobalList(false);curve->SetParNames("normalization_events","gamma_shape_k","gamma_scale_adc");
        const double scaleMin = binWidth*0.01, scaleMax = span*10;
        const double scale = std::clamp(mode/(shape-1),2*scaleMin,0.9*scaleMax);
        const double fraction = TMath::Gamma(shape,range.max/scale)-TMath::Gamma(shape,range.min/scale);
        const double normMax = std::max(1000.,data.GetEntries()*100), normalization = std::clamp(entries/std::max(1e-6,fraction),1.,normMax*0.9);
        curve->SetParameters(normalization,shape,scale);
        curve->SetParLimits(0,0.001,normMax);curve->SetParLimits(1,1.000001,1000);curve->SetParLimits(2,scaleMin,scaleMax);
        const auto result = data.Fit(curve.get(),"QRSN0");if (!result.Get()) continue;
        const bool usable = result->IsValid() && result->Status() == 0 && result->CovMatrixStatus() >= 2;
        const bool replace = !best.result || (usable && !best.usable()) || (usable == best.usable() && result->Chi2() < best.result->Chi2());
        if (!replace) continue;
        best.curve = std::move(curve);best.curve->SetName(name.c_str());best.result = std::make_unique<TFitResult>(*result.Get());best.status = usable ? "ok" : "fit_failed";
        if (usable) for (unsigned p = 0;p < 3;++p) {
            double lower = 0,upper = 0;best.curve->GetParLimits(p,lower,upper);const double value = best.result->Parameter(p), tolerance = std::max(1e-6,std::max(1.,std::abs(value))*1e-5);
            if (value <= lower+tolerance || value >= upper-tolerance) best.status = "parameter_at_limit";
        }
    }
    return best;
}
inline double adcGammaMode(const TFitResult& result) {return (result.Parameter(1)-1)*result.Parameter(2);}
inline double adcGammaModeError(const TFitResult& result) {
    const double shape = result.Parameter(1), scale = result.Parameter(2);
    const double variance = scale*scale*result.CovMatrix(1,1)+(shape-1)*(shape-1)*result.CovMatrix(2,2)+2*scale*(shape-1)*result.CovMatrix(1,2);
    if (variance < -1e-10 || !std::isfinite(variance)) throw std::runtime_error("invalid Gamma mode covariance");
    return std::sqrt(std::max(0.,variance));
}

// PoissonGaussianFit implementation
namespace artbl_adc_fit_detail::poisson_gaussian {
// The discarded Poisson tail is below ~1e-18 over the bounded lambda range.
inline unsigned lastCount(double lambda) {return static_cast<unsigned>(std::ceil(lambda+12*std::sqrt(lambda)+25));}
inline const std::vector<double>& probabilities(double lambda) {
    thread_local double previous = -1;thread_local std::vector<double> weights;
    if (lambda != previous) {
        weights.assign(lastCount(lambda)+1,0.);
        const unsigned center = static_cast<unsigned>(std::floor(lambda));
        weights[center] = std::exp(-lambda+center*std::log(lambda)-std::lgamma(center+1.));
        for (unsigned n = center;n > 0;--n) weights[n-1] = weights[n]*n/lambda;
        for (unsigned n = center+1;n < weights.size();++n) weights[n] = weights[n-1]*lambda/n;
        previous = lambda;
    }
    return weights;
}
inline double density(double x,const double* p) {
    if (!(p[1] > 0 && p[2] > 0 && p[3] > 0)) return 0;
    const auto& weights = probabilities(p[1]);double y = 0;
    const int first = std::max(0,static_cast<int>(std::ceil((x-10*p[3])/p[2])));
    const int last = std::min(static_cast<int>(weights.size())-1,static_cast<int>(std::floor((x+10*p[3])/p[2])));
    for (int n = first;n <= last;++n) y += weights[n]*TMath::Gaus(x,n*p[2],p[3],true);
    return p[0]*y;
}
inline double mode(const std::array<double,4>& p,AdcFitRange range) {
    // A grid locates the global maximum even if individual count peaks are resolved.
    const double span = range.max-range.min;
    const unsigned steps = static_cast<unsigned>(std::clamp(std::ceil(span/std::max(0.01,p[3]/4)),1000.,100000.));
    const double step = span/steps;double best = -1,xbest = range.min;
    for (unsigned i = 0;i <= steps;++i) {const double x = range.min+i*step,y = density(x,p.data());if (y > best) {best = y;xbest = x;}}
    double left = std::max(range.min,xbest-step),right = std::min(range.max,xbest+step);
    for (unsigned i = 0;i < 60;++i) {const double a = left+(right-left)/3,b = right-(right-left)/3;if (density(a,p.data()) < density(b,p.data())) left = a;else right = b;}
    return (left+right)/2;
}
inline std::string portableFormula(unsigned limit,double binWidth) {
    std::ostringstream formula;formula << std::setprecision(17) << "[0]*(";
    for (unsigned n = 0;n <= limit;++n) {
        if (n) formula << '+';
        formula << "TMath::Poisson(" << n << ",[1])*0.5*(TMath::Erf((x+" << binWidth/2 << '-' << n << "*[2])/(sqrt(2)*[3]))-TMath::Erf((x-" << binWidth/2 << '-' << n << "*[2])/(sqrt(2)*[3])))";
    }
    return formula.str()+")";
}
}
inline double adcPoissonGaussianBin(double x,const double* p,double binWidth) {
    if (!(p[1] > 0 && p[2] > 0 && p[3] > 0)) return 0;
    const auto& weights = artbl_adc_fit_detail::poisson_gaussian::probabilities(p[1]);double y = 0;
    const int first = std::max(0,static_cast<int>(std::ceil((x-binWidth/2-10*p[3])/p[2])));
    const int last = std::min(static_cast<int>(weights.size())-1,static_cast<int>(std::floor((x+binWidth/2+10*p[3])/p[2])));
    for (int n = first;n <= last;++n) y += weights[n]*0.5*(std::erf((x+binWidth/2-n*p[2])/(std::sqrt(2.)*p[3]))-std::erf((x-binWidth/2-n*p[2])/(std::sqrt(2.)*p[3])));
    return p[0]*y;
}
inline AdcComponentFit fitAdcPoissonGaussian(TH1D& data,AdcFitRange range,const std::string& name,std::optional<double> fixedGain) {
    AdcComponentFit best;
    if (!std::isfinite(range.min) || !std::isfinite(range.max) || !(range.min < range.max)) throw std::runtime_error("invalid Poisson-Gaussian fit range");
    const double binWidth = data.GetBinWidth(1),span = range.max-range.min;double entries = 0,sum = 0,sum2 = 0;unsigned occupied = 0;
    for (int bin = 1;bin <= data.GetNbinsX();++bin) {
        if (std::abs(data.GetBinWidth(bin)-binWidth) > 1e-10) throw std::runtime_error("Poisson-Gaussian requires uniform bins");
        const double x = data.GetBinCenter(bin),y = data.GetBinContent(bin);if (x < range.min || x > range.max) continue;
        if (!std::isfinite(y) || y < 0) throw std::runtime_error("invalid ADC histogram counts");
        entries += y;sum += x*y;sum2 += x*x*y;occupied += y > 0;
    }
    if (fixedGain && (!std::isfinite(*fixedGain) || *fixedGain < binWidth*0.1 || *fixedGain > span*2)) throw std::runtime_error("fixed gain outside supported positive ADC range");
    best.entries = entries;if (entries < 100 || occupied <= (fixedGain ? 3u : 4u) || span < 2*binWidth) return best;
    const double mean = sum/entries,variance = std::max(binWidth*binWidth,sum2/entries-mean*mean);
    const std::array<double,4> lower{0.001,0.1,binWidth*0.1,binWidth*0.1};
    const double lambdaMax = fixedGain ? std::min(5000.,std::max(200.,2*std::max(0.,range.max)/ *fixedGain)) : 200.;
    const std::array<double,4> upper{std::max(1000.,data.GetEntries()*100),lambdaMax,span*2,span};
    unsigned seed = 0;
    std::vector<double> seeds{2.,4.,8.,16.,32.};
    if (fixedGain) {const double center = std::clamp(mean/ *fixedGain,2*lower[1],0.8*upper[1]);seeds = {0.8*center,center,1.2*center};}
    for (double lambda : seeds) {
        TF1 curve((name+"__seed"+std::to_string(seed++)).c_str(),[binWidth](double* x,double* p){return adcPoissonGaussianBin(x[0],p,binWidth);},range.min,range.max,4);
        curve.AddToGlobalList(false);curve.SetParNames("normalization_events","poisson_lambda","gain_adc_per_count","gaussian_sigma_adc");
        const double gain = fixedGain.value_or(std::clamp(mean/lambda,2*lower[2],0.9*upper[2]));
        const double sigma = std::clamp(std::sqrt(std::max(variance*0.15,variance-lambda*gain*gain)),2*lower[3],0.9*upper[3]);
        double p[]{1,lambda,gain,sigma};
        const double fraction = adcPoissonGaussianBin((range.min+range.max)/2,p,span);
        curve.SetParameters(std::clamp(entries/std::max(1e-6,fraction),1.,0.9*upper[0]),lambda,gain,sigma);
        for (unsigned j = 0;j < 4;++j) curve.SetParLimits(j,lower[j],upper[j]);
        if (fixedGain) curve.FixParameter(2,*fixedGain);
        const auto result = data.Fit(&curve,"QRSN0");if (!result.Get()) continue;
        const bool usable = result->IsValid() && result->Status() == 0 && result->CovMatrixStatus() >= 2;
        const bool replace = !best.result || (usable && !best.usable()) || (usable == best.usable() && result->Chi2() < best.result->Chi2());
        if (!replace) continue;
        best.result = std::make_unique<TFitResult>(*result.Get());best.status = usable ? "ok" : "fit_failed";
        if (usable) for (unsigned j = 0;j < 4;++j) {
            if (fixedGain && j == 2) continue;
            const double value = best.result->Parameter(j),tolerance = std::max(1e-6,std::max(1.,std::abs(value))*1e-5);
            if (value <= lower[j]+tolerance || value >= upper[j]-tolerance) best.status = "parameter_at_limit";
        }
    }
    if (best.result) {
        const auto expression = artbl_adc_fit_detail::poisson_gaussian::portableFormula(artbl_adc_fit_detail::poisson_gaussian::lastCount(best.result->Parameter(1)),binWidth);
        best.curve = std::make_unique<TF1>(name.c_str(),expression.c_str(),range.min,range.max);
        best.curve->AddToGlobalList(false);best.curve->SetParNames("normalization_events","poisson_lambda","gain_adc_per_count","gaussian_sigma_adc");
        for (unsigned j = 0;j < 4;++j) {best.curve->SetParameter(j,best.result->Parameter(j));best.curve->SetParError(j,best.result->ParError(j));best.curve->SetParLimits(j,lower[j],upper[j]);}
        if (fixedGain) best.curve->FixParameter(2,*fixedGain);
        best.curve->SetChisquare(best.result->Chi2());best.curve->SetNDF(best.result->Ndf());best.curve->SetNpx(2000);
    }
    return best;
}
inline double adcPoissonGaussianMode(const TFitResult& result,AdcFitRange range) {
    return artbl_adc_fit_detail::poisson_gaussian::mode({result.Parameter(0),result.Parameter(1),result.Parameter(2),result.Parameter(3)},range);
}
inline double adcPoissonGaussianModeError(const TFitResult& result,AdcFitRange range) {
    const std::array<double,4> p{result.Parameter(0),result.Parameter(1),result.Parameter(2),result.Parameter(3)};std::array<double,4> gradient{};
    const double center = artbl_adc_fit_detail::poisson_gaussian::mode(p,range);
    if (center <= range.min+1e-6 || center >= range.max-1e-6) return std::numeric_limits<double>::quiet_NaN();
    for (unsigned j = 1;j < 4;++j) {
        if (result.IsParameterFixed(j)) continue;
        const double step = std::max(1e-5,std::abs(p[j])*1e-4);if (p[j] <= step) return std::numeric_limits<double>::quiet_NaN();
        // A local covariance error is unsuitable if a one-error parameter variation
        // switches the highest count peak. Keep the point estimate, report no error.
        const double error = result.ParError(j);
        if (std::isfinite(error) && error > 0 && p[j] > error) {
            auto plusError = p,minusError = p;plusError[j] += error;minusError[j] -= error;
            if (std::abs(artbl_adc_fit_detail::poisson_gaussian::mode(plusError,range)-artbl_adc_fit_detail::poisson_gaussian::mode(minusError,range)) > std::max(p[3],0.02*(range.max-range.min))) return std::numeric_limits<double>::quiet_NaN();
        }
        auto plus = p,minus = p;plus[j] += step;minus[j] -= step;
        const double high = artbl_adc_fit_detail::poisson_gaussian::mode(plus,range),low = artbl_adc_fit_detail::poisson_gaussian::mode(minus,range);
        if (std::abs(high-low) > std::max(p[3],0.02*(range.max-range.min))) return std::numeric_limits<double>::quiet_NaN();
        gradient[j] = (high-low)/(2*step);
    }
    double variance = 0;for (unsigned i = 1;i < 4;++i) for (unsigned j = 1;j < 4;++j) variance += gradient[i]*result.CovMatrix(i,j)*gradient[j];
    return variance >= 0 && std::isfinite(variance) ? std::sqrt(variance) : std::numeric_limits<double>::quiet_NaN();
}

// PoissonGammaFit implementation
namespace artbl_adc_fit_detail::poisson_gamma {
// The discarded Poisson tail is below ~1e-18 over the bounded lambda range.
inline unsigned lastCount(double lambda) {return static_cast<unsigned>(std::ceil(lambda+12*std::sqrt(lambda)+25));}
inline const std::vector<double>& probabilities(double lambda) {
    thread_local double previous = -1;thread_local std::vector<double> weights;
    if (lambda != previous) {
        weights.resize(lastCount(lambda)+1);weights[0] = std::exp(-lambda);
        for (unsigned n = 1;n < weights.size();++n) weights[n] = weights[n-1]*lambda/n;
        previous = lambda;
    }
    return weights;
}
inline double density(double x,const double* p) {
    if (x <= 0 || !(p[1] > 0 && p[2] > 0 && p[3] > 0)) return 0;
    const auto& weights = probabilities(p[1]);double y = 0;
    for (unsigned n = 1;n < weights.size();++n) if (weights[n] > 1e-20) y += weights[n]*TMath::GammaDist(x,n*p[2],0,p[3]);
    return p[0]*y;
}
inline double mode(const std::array<double,4>& p,AdcFitRange range) {
    // A grid locates the global maximum even if individual count peaks are resolved.
    const double span = range.max-range.min;
    const unsigned steps = static_cast<unsigned>(std::clamp(std::ceil(span/std::max(0.01,p[3]/4)),1000.,100000.));
    const double step = span/steps;double best = -1,xbest = range.min;
    for (unsigned i = 0;i <= steps;++i) {const double x = range.min+i*step,y = density(x,p.data());if (y > best) {best = y;xbest = x;}}
    double left = std::max(range.min,xbest-step),right = std::min(range.max,xbest+step);
    for (unsigned i = 0;i < 60;++i) {const double a = left+(right-left)/3,b = right-(right-left)/3;if (density(a,p.data()) < density(b,p.data())) left = a;else right = b;}
    return (left+right)/2;
}
inline std::string portableFormula(unsigned limit,double binWidth) {
    std::ostringstream formula;formula << std::setprecision(17) << "[0]*(TMath::Poisson(0,[1])*((x-" << binWidth/2 << "<=0 && x+" << binWidth/2 << ">0)?1.:0.)";
    for (unsigned n = 1;n <= limit;++n) formula << "+TMath::Poisson(" << n << ",[1])*(TMath::Gamma(" << n << "*[2],TMath::Max(0.,x+" << binWidth/2 << ")/[3])-TMath::Gamma(" << n << "*[2],TMath::Max(0.,x-" << binWidth/2 << ")/[3]))";
    return formula.str()+")";
}
}
inline double adcPoissonGammaBin(double x,const double* p,double binWidth) {
    if (!(p[1] > 0 && p[2] > 0 && p[3] > 0)) return 0;
    const auto& weights = artbl_adc_fit_detail::poisson_gamma::probabilities(p[1]);const double low = std::max(0.,x-binWidth/2),high = std::max(0.,x+binWidth/2);
    double y = x-binWidth/2 <= 0 && x+binWidth/2 > 0 ? weights[0] : 0;
    if (high > low) for (unsigned n = 1;n < weights.size();++n) if (weights[n] > 1e-20) y += weights[n]*(TMath::Gamma(n*p[2],high/p[3])-TMath::Gamma(n*p[2],low/p[3]));
    return p[0]*y;
}
inline AdcComponentFit fitAdcPoissonGamma(TH1D& data,AdcFitRange range,const std::string& name) {
    AdcComponentFit best;
    if (!std::isfinite(range.min) || !std::isfinite(range.max) || range.min < 0 || !(range.min < range.max)) throw std::runtime_error("invalid Poisson-Gamma fit range");
    const double binWidth = data.GetBinWidth(1),span = range.max-range.min;double entries = 0,sum = 0,sum2 = 0;unsigned occupied = 0;
    for (int bin = 1;bin <= data.GetNbinsX();++bin) {
        if (std::abs(data.GetBinWidth(bin)-binWidth) > 1e-10) throw std::runtime_error("Poisson-Gamma requires uniform bins");
        const double x = data.GetBinCenter(bin),y = data.GetBinContent(bin);if (x < range.min || x > range.max) continue;
        if (!std::isfinite(y) || y < 0) throw std::runtime_error("invalid ADC histogram counts");
        entries += y;sum += x*y;sum2 += x*x*y;occupied += y > 0;
    }
    best.entries = entries;if (entries < 100 || occupied <= 4 || span < 2*binWidth) return best;
    const double mean = sum/entries,variance = std::max(binWidth*binWidth,sum2/entries-mean*mean);
    const std::array<double,4> lower{0.001,0.02,0.05,binWidth*0.1};
    const std::array<double,4> upper{std::max(1000.,data.GetEntries()*100),100.,100.,span*10};
    unsigned seed = 0;
    for (double lambda : {0.2,1.,2.,8.,24.,64.}) {
        TF1 curve((name+"__seed"+std::to_string(seed++)).c_str(),[binWidth](double* x,double* p){return adcPoissonGammaBin(x[0],p,binWidth);},range.min,range.max,4);
        curve.AddToGlobalList(false);curve.SetParNames("normalization_events","poisson_lambda","single_response_gamma_shape","gamma_scale_adc");
        const double momentShape = mean*mean/variance;
        const double shape = std::clamp(lambda > momentShape ? momentShape/(lambda-momentShape) : momentShape,2*lower[2],0.9*upper[2]);
        const double scale = std::clamp(mean*(-std::expm1(-lambda))/(lambda*shape),2*lower[3],0.9*upper[3]);
        double p[]{1,lambda,shape,scale};
        const double fraction = adcPoissonGammaBin((range.min+range.max)/2,p,span);
        curve.SetParameters(std::clamp(entries/std::max(1e-6,fraction),1.,0.9*upper[0]),lambda,shape,scale);
        for (unsigned j = 0;j < 4;++j) curve.SetParLimits(j,lower[j],upper[j]);
        const auto result = data.Fit(&curve,"QRSN0");if (!result.Get()) continue;
        const bool usable = result->IsValid() && result->Status() == 0 && result->CovMatrixStatus() >= 2;
        const bool replace = !best.result || (usable && !best.usable()) || (usable == best.usable() && result->Chi2() < best.result->Chi2());
        if (!replace) continue;
        best.result = std::make_unique<TFitResult>(*result.Get());best.status = usable ? "ok" : "fit_failed";
        if (usable) for (unsigned j = 0;j < 4;++j) {
            const double value = best.result->Parameter(j),tolerance = std::max(1e-6,std::max(1.,std::abs(value))*1e-5);
            if (value <= lower[j]+tolerance || value >= upper[j]-tolerance) best.status = "parameter_at_limit";
        }
    }
    if (best.result) {
        const auto expression = artbl_adc_fit_detail::poisson_gamma::portableFormula(artbl_adc_fit_detail::poisson_gamma::lastCount(best.result->Parameter(1)),binWidth);
        best.curve = std::make_unique<TF1>(name.c_str(),expression.c_str(),range.min,range.max);
        best.curve->AddToGlobalList(false);best.curve->SetParNames("normalization_events","poisson_lambda","single_response_gamma_shape","gamma_scale_adc");
        for (unsigned j = 0;j < 4;++j) {best.curve->SetParameter(j,best.result->Parameter(j));best.curve->SetParError(j,best.result->ParError(j));best.curve->SetParLimits(j,lower[j],upper[j]);}
        best.curve->SetChisquare(best.result->Chi2());best.curve->SetNDF(best.result->Ndf());best.curve->SetNpx(2000);
    }
    return best;
}
inline double adcPoissonGammaMode(const TFitResult& result,AdcFitRange range) {
    return artbl_adc_fit_detail::poisson_gamma::mode({result.Parameter(0),result.Parameter(1),result.Parameter(2),result.Parameter(3)},range);
}
inline double adcPoissonGammaModeError(const TFitResult& result,AdcFitRange range) {
    const std::array<double,4> p{result.Parameter(0),result.Parameter(1),result.Parameter(2),result.Parameter(3)};std::array<double,4> gradient{};
    const double center = artbl_adc_fit_detail::poisson_gamma::mode(p,range);
    if (center <= range.min+1e-6 || center >= range.max-1e-6) return std::numeric_limits<double>::quiet_NaN();
    for (unsigned j = 1;j < 4;++j) {
        const double step = std::max(1e-5,std::abs(p[j])*1e-4);if (p[j] <= step) return std::numeric_limits<double>::quiet_NaN();
        auto plus = p,minus = p;plus[j] += step;minus[j] -= step;
        const double high = artbl_adc_fit_detail::poisson_gamma::mode(plus,range),low = artbl_adc_fit_detail::poisson_gamma::mode(minus,range);
        if (std::abs(high-low) > std::max(p[3],0.02*(range.max-range.min))) return std::numeric_limits<double>::quiet_NaN();
        gradient[j] = (high-low)/(2*step);
    }
    double variance = 0;for (unsigned i = 1;i < 4;++i) for (unsigned j = 1;j < 4;++j) variance += gradient[i]*result.CovMatrix(i,j)*gradient[j];
    return variance >= 0 && std::isfinite(variance) ? std::sqrt(variance) : std::numeric_limits<double>::quiet_NaN();
}


// Pedestal-only fit: sigma is calibrated on the pedestal run and never released.
// Fit bin centers are selected in [low, high); Gaussian peak (mean) is bounded to [0,10] ADC.
inline AdcComponentFit fitAdcFixedSigma(TH1D& data, AdcFitRange range, double sigma,
                                       double meanSeed, const std::string& name) {
    if (!(sigma>0 && std::isfinite(sigma) && std::isfinite(meanSeed) &&
          std::isfinite(range.min) && std::isfinite(range.max) && range.min<range.max))
        throw std::runtime_error("invalid fixed-sigma Gaussian fit");
    AdcComponentFit best;const double width=data.GetBinWidth(1);
    for(int b=1;b<=data.GetNbinsX();++b){
        if(std::abs(data.GetBinWidth(b)-width)>1e-10)throw std::runtime_error("fixed-sigma fit requires uniform bins");
        const auto x=data.GetBinCenter(b);if(x>=range.min&&x<range.max)best.entries+=data.GetBinContent(b);
    }
    if(best.entries<100)return best;
    std::ostringstream formula;formula<<std::setprecision(17)<<"[0]*0.5*(TMath::Erf((x+"<<width/2<<"-[1])/(sqrt(2)*[2]))-TMath::Erf((x-"<<width/2<<"-[1])/(sqrt(2)*[2])))";
    for(double trial:{meanSeed,0.,5.,10.}){
        const double seed=std::clamp(trial,0.,10.);
        auto curve=std::make_unique<TF1>(name.c_str(),formula.str().c_str(),range.min,std::nextafter(range.max,range.min));
        curve->AddToGlobalList(false);curve->SetParNames("normalization_events","gaussian_mean_adc","gaussian_sigma_adc");
        const double fraction=.5*(std::erf((range.max-seed)/(std::sqrt(2.)*sigma))-std::erf((range.min-seed)/(std::sqrt(2.)*sigma)));
        curve->SetParameters(best.entries/std::max(1e-6,fraction),seed,sigma);
        curve->SetParLimits(0,.001,std::max(1e6,data.GetEntries()*1000));
        curve->SetParLimits(1,0.,10.);curve->FixParameter(2,sigma);
        const auto result=data.Fit(curve.get(),"QRSN0");if(!result.Get())continue;
        const bool usable=result->IsValid()&&result->Status()==0&&result->CovMatrixStatus()>=2;
        if(best.result && !(usable&&!best.usable()) && !(usable==best.usable()&&result->Chi2()<best.result->Chi2()))continue;
        best.curve=std::move(curve);best.result=std::make_unique<TFitResult>(*result.Get());best.status=usable?"ok":"fit_failed";
        if(usable){double lo=0,hi=0;best.curve->GetParLimits(1,lo,hi);if(result->Parameter(1)<lo+1e-3*sigma||result->Parameter(1)>hi-1e-3*sigma)best.status="mean_at_limit";}
    }
    return best;
}


// Empirical pedestal shape: only a multiplier is fitted, on unselected data.
// Pearson count variance for the data plus finite reference-bin variance.
struct AdcTemplateFit {
    double scale=0,error=0,chi2=0,dataEntries=0,referenceEntries=0;
    int ndf=0,usedBins=0;
    std::string status="insufficient_data";
};

inline AdcTemplateFit fitAdcTemplate(const TH1D& data,const TH1D& reference,AdcFitRange range){
    if(!(std::isfinite(range.min)&&std::isfinite(range.max)&&range.min<range.max))throw std::runtime_error("invalid ADC template fit range");
    if(data.GetNbinsX()!=reference.GetNbinsX())throw std::runtime_error("ADC template bin count differs");
    struct Bin {double d,t,vd,vt;};std::vector<Bin> bins;AdcTemplateFit fit;
    for(int b=1;b<=data.GetNbinsX();++b){
        if(data.GetBinLowEdge(b)!=reference.GetBinLowEdge(b)||data.GetBinWidth(b)!=reference.GetBinWidth(b))throw std::runtime_error("ADC template bin edges differ");
        const double d=data.GetBinContent(b),t=reference.GetBinContent(b),vd=std::pow(data.GetBinError(b),2),vt=std::pow(reference.GetBinError(b),2);
        if(!std::isfinite(d)||!std::isfinite(t)||d<0||t<0||!std::isfinite(vd)||!std::isfinite(vt))throw std::runtime_error("invalid ADC template bin");
        const double x=data.GetBinCenter(b);if(x<range.min||x>=range.max)continue;
        fit.dataEntries+=d;fit.referenceEntries+=t;
        if(d==0&&t==0)continue;
        if((d>0&&vd<=0)||(t>0&&vt<=0))throw std::runtime_error("occupied ADC template bin has zero error");
        bins.push_back({d,t,vd,vt});
    }
    fit.usedBins=bins.size();fit.ndf=std::max(0,fit.usedBins-1);
    if(fit.dataEntries<=0||fit.referenceEntries<=0||fit.usedBins<2)return fit;
    const auto objective=[&](const double* p){double chi=0;for(const auto& bin:bins){
        const double variance=bin.t>0?p[0]*bin.t+p[0]*p[0]*bin.vt:bin.vd;
        if(variance>0)chi+=std::pow(bin.d-p[0]*bin.t,2)/variance;
        else if(bin.d>0)chi+=1e100;
    }return chi;};
    auto minimizer=std::unique_ptr<ROOT::Math::Minimizer>(ROOT::Math::Factory::CreateMinimizer("Minuit2","Migrad"));
    if(!minimizer)throw std::runtime_error("Minuit2 unavailable for ADC template fit");
    ROOT::Math::Functor functor(objective,1);minimizer->SetFunction(functor);minimizer->SetPrintLevel(-1);minimizer->SetErrorDef(1);minimizer->SetTolerance(1e-7);minimizer->SetMaxFunctionCalls(20000);
    const double seed=fit.dataEntries/fit.referenceEntries,upper=std::max(1.,seed*100);
    minimizer->SetLimitedVariable(0,"template_scale",seed,std::max(1e-8,seed*.01),0.,upper);
    const bool converged=minimizer->Minimize();minimizer->Hesse();
    fit.scale=minimizer->X()[0];fit.error=minimizer->Errors()[0];fit.chi2=minimizer->MinValue();
    fit.status=converged&&minimizer->Status()==0&&minimizer->CovMatrixStatus()>=2&&std::isfinite(fit.error)?"ok":"fit_failed";
    return fit;
}
