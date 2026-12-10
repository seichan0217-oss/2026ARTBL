#pragma once
#include <TFile.h>
#include <TH1.h>
#include <TNamed.h>
#include <TParameter.h>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <string>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <tuple>

namespace efficiency_map {
inline void require(bool ok,const std::string& message) {
    if(!ok)throw std::runtime_error("efficiency statistics: "+message);
}
inline bool close(double a,double b) {
    return std::abs(a-b)<=1e-8*std::max({1.,std::abs(a),std::abs(b)});
}
template<class T>T parameter(TFile& file,const std::string& key) {
    auto* value=file.Get<TParameter<T>>(key.c_str());
    require(value,"missing "+key);return value->GetVal();
}
inline constexpr const char* errorDefinition =
    "Approximate 1-sigma delta-method statistical error of clipped pedestal-subtracted efficiency. "
    "Positive residual bins define the local active set. P and C are fixed. "
    "Includes selected-count/ALL-denominator covariance, finite pedestal statistics, "
    "and the common alpha Hessian error coherently across active bins. "
    "Repeated runs at the same coordinate share pedestal-bin fluctuations. "
    "Alpha/template covariance, overlap of selected/unselected normalization samples, "
    "and cross-run alpha covariance are omitted. Not a boundary confidence interval.";

struct Statistics {
    struct Cell {double count=0,variance=0,coefficient=0;};
    // Canonical pedestal source, transformed bin low edge and width identify a shared bin.
    std::map<std::tuple<std::string,double,double>,Cell> pedestal;
    double activeBeam=0,alphaVariance=0;
    std::string thresholdIdentity;

    double pedestalVariance() const {
        double result=0;
        for(const auto& [key,cell]:pedestal) {
            (void)key;result+=cell.coefficient*cell.coefficient*cell.variance;
        }
        return result;
    }
    double numeratorVariance() const {return activeBeam+pedestalVariance()+alphaVariance;}
    double percentError(double matched,double reference) const {
        require(reference>0&&activeBeam<=reference+1e-7,"invalid total denominator");
        const double p=matched/reference;
        // Var(S/N): Cov(S,N)=B_active. This reduces to the binomial error without subtraction.
        const double countVariance=activeBeam*std::pow(1-p,2)+std::max(0.,reference-activeBeam)*p*p;
        return 100*std::sqrt(countVariance+pedestalVariance()+alphaVariance)/reference;
    }
    void add(TFile& file,unsigned channel,double matched,std::uint64_t reference) {
        require(channel==1||channel==2,"--stat-errors supports AC1/AC2");
        require(parameter<Long64_t>(file,"physics_events")==static_cast<Long64_t>(reference),"ROOT/TSV denominator mismatch");
        const std::string tag=channel==1?"_ch1_ch2":"_ch5_ch6";
        if(auto* method=file.Get<TNamed>("efficiency_method");method&&std::string(method->GetTitle())=="pedestal_quantile_threshold") {
            require(close(matched,std::round(matched)),"threshold signal count must be integer");
            require(parameter<Long64_t>(file,"signal_events"+tag)==static_cast<Long64_t>(matched),"threshold ROOT/TSV numerator mismatch");
            auto* h=file.Get<TH1>(("H_signal"+tag).c_str());require(h&&close(h->GetEntries(),matched)&&close(h->Integral(0,h->GetNbinsX()+1),matched),"threshold histogram count mismatch");
            auto* source=file.Get<TNamed>("fixed_calibration_root");require(source,"missing fixed threshold reference");
            std::ostringstream identity;identity<<std::setprecision(17)<<source->GetTitle()<<':'<<parameter<double>(file,"threshold_adc"+tag)<<':'<<parameter<double>(file,"pedestal_quantile")<<':'<<parameter<double>(file,"pedestal_bin_width")<<':'<<parameter<double>(file,"scale_C"+tag);
            if(thresholdIdentity.empty())thresholdIdentity=identity.str();
            require(thresholdIdentity==identity.str(),"fixed threshold differs between runs at the same coordinate");
            activeBeam+=matched;return;
        }
        auto* beam=file.Get<TH1>(("H_beam"+tag).c_str());
        auto* ped=file.Get<TH1>(("H_ped"+tag).c_str());
        auto* clipped=file.Get<TH1>(("H_signal_clipped"+tag).c_str());
        require(beam&&ped&&clipped,"missing pair histograms "+tag);
        require(beam->GetNbinsX()==ped->GetNbinsX()&&beam->GetNbinsX()==clipped->GetNbinsX(),"bin count mismatch");
        const double alpha=parameter<double>(file,"alpha"+tag),error=parameter<double>(file,"alpha_error"+tag);
        require(std::isfinite(alpha)&&alpha>=0&&std::isfinite(error)&&error>=0,"invalid alpha/error");
        auto* source=file.Get<TNamed>("pedestal_root");require(source,"missing pedestal source");
        std::ostringstream identity;identity<<std::setprecision(17)<<source->GetTitle()<<tag
            <<':'<<parameter<double>(file,channel==1?"pedestal_peak_ch1":"pedestal_peak_ch5")
            <<':'<<parameter<double>(file,channel==1?"pedestal_peak_ch2":"pedestal_peak_ch6")
            <<':'<<parameter<double>(file,"scale_C"+tag);
        double total=0,active=0,templateActive=0;
        for(int b=0;b<=beam->GetNbinsX()+1;++b) {
            const double n=beam->GetBinContent(b),t=ped->GetBinContent(b),v=std::pow(ped->GetBinError(b),2);
            require(std::isfinite(n)&&n>=0&&std::isfinite(t)&&t>=0&&std::isfinite(v),"invalid bin counts");
            require(close(std::pow(beam->GetBinError(b),2),n)&&close(v,t),"expected unweighted count spectra");
            if(b==0||b==beam->GetNbinsX()+1) {
                require(n==0&&t==0,"overflow needs explicit treatment");continue;
            }
            require(beam->GetBinLowEdge(b)==ped->GetBinLowEdge(b)&&beam->GetBinWidth(b)==ped->GetBinWidth(b),"bin edges differ");
            const double residual=n-alpha*t;
            require(close(clipped->GetBinContent(b),std::max(0.,residual)),"clipped subtraction differs");
            total+=std::max(0.,residual);
            if(residual<=0)continue;
            active+=n;templateActive+=t;
            if(t>0) {
                const auto key=std::make_tuple(identity.str(),ped->GetBinLowEdge(b),ped->GetBinWidth(b));
                auto [it,inserted]=pedestal.try_emplace(key,Cell{t,v,0});
                require(inserted||(close(it->second.count,t)&&close(it->second.variance,v)),"shared pedestal bins differ");
                it->second.coefficient+=alpha;
            }
        }
        require(close(total,matched)&&close(clipped->GetEntries(),matched),"ROOT/TSV numerator mismatch");
        require(active<=reference,"active selected counts exceed ALL events");
        activeBeam+=active;
        alphaVariance+=templateActive*templateActive*error*error;
    }
};
} // namespace efficiency_map
