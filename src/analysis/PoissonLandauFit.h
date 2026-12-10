#pragma once
#include "AdcPeakFit.h"
// N~Poisson(lambda), X=sum_{j=1}^N Landau(actual mode=m, width=c).
// N=0 is an atom at zero; origin is fixed at zero. No extra Gaussian noise.
// p = normalization, lambda, single-response mode, single-response width.
double poissonLandauBin(double x, const double* p, double binWidth);
AdcComponentFit fitPoissonLandau(TH1D& data, AdcFitRange range, const std::string& name);
double poissonLandauMode(const TFitResult& fit, AdcFitRange range);
