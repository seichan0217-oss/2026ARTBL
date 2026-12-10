#pragma once
// ROOT-independent argument handling shared by ./artbl and every analysis executable.
#include <cmath>
#include <iomanip>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace artbl::plot {
struct HistogramRange {double min,max;};
struct HistogramOptions {
    std::optional<HistogramRange> xRange,yRange;
    std::optional<double> binWidth,yBinWidth;
    std::string match;
    bool enabled() const {return xRange||yRange||binWidth||yBinWidth;}
    std::vector<std::string> arguments() const {
        std::vector<std::string> result;
        const auto number=[](double v){std::ostringstream s;s<<std::setprecision(17)<<v;return s.str();};
        if(xRange){result.insert(result.end(),{"--hist-x-range",number(xRange->min),number(xRange->max)});}
        if(yRange){result.insert(result.end(),{"--hist-y-range",number(yRange->min),number(yRange->max)});}
        if(binWidth)result.insert(result.end(),{"--hist-bin-width",number(*binWidth)});
        if(yBinWidth)result.insert(result.end(),{"--hist-y-bin-width",number(*yBinWidth)});
        if(!match.empty())result.insert(result.end(),{"--hist-match",match});
        return result;
    }
};
inline HistogramOptions& histogramOptions(){static HistogramOptions value;return value;}
inline double histogramNumber(const std::string& value){
    std::size_t end=0;double result=0;
    try{result=std::stod(value,&end);}catch(const std::exception&){throw std::runtime_error("Expected a finite histogram value: "+value);}
    if(end!=value.size()||!std::isfinite(result))throw std::runtime_error("Expected a finite histogram value: "+value);
    return result;
}
inline HistogramOptions extractHistogramOptions(std::vector<std::string>& args){
    HistogramOptions result;std::vector<std::string> remaining;
    for(std::size_t i=0;i<args.size();++i){
        auto key=args[i];const auto eq=key.find('=');std::optional<std::string> attached;
        if(eq!=std::string::npos){attached=key.substr(eq+1);key.resize(eq);}
        if(key!="--hist-x-range"&&key!="--hist-y-range"&&key!="--hist-bin-width"&&key!="--hist-y-bin-width"&&key!="--hist-match") {remaining.push_back(args[i]);continue;}
        const auto next=[&](){if(attached){auto v=*attached;attached.reset();return v;}if(i+1>=args.size())throw std::runtime_error("Missing value for "+key);return args[++i];};
        if(key=="--hist-match"){result.match=next();if(result.match.empty())throw std::runtime_error("--hist-match needs a nonempty glob pattern");}
        else if(key=="--hist-bin-width"||key=="--hist-y-bin-width"){
            const auto width=histogramNumber(next());if(width<=0)throw std::runtime_error(key+" must be positive");
            (key=="--hist-bin-width"?result.binWidth:result.yBinWidth)=width;
        }else{
            const double low=histogramNumber(next()),high=histogramNumber(next());
            if(!(low<high))throw std::runtime_error(key+" needs increasing MIN MAX");
            (key=="--hist-x-range"?result.xRange:result.yRange)=HistogramRange{low,high};
        }
    }
    args=std::move(remaining);return result;
}
inline constexpr const char* histogramOptionsHelp=R"(Common histogram options:
  --hist-x-range MIN MAX       Horizontal display range; axis units
  --hist-bin-width WIDTH       Output X bin width (integer multiple of stored width)
  --hist-y-range MIN MAX       Y display range (also works for 1D event counts)
  --hist-y-bin-width WIDTH     Output Y bin width for 2D histograms
  --hist-match GLOB            Apply only to matching histogram names or image paths
With overrides, each image also has a .hist.root containing its output histograms/canvas.
Rebinning sums counts and variances; event cuts and channel labels are retained.
For adc_baseline_pair_sums, an unfiltered bin-width override refills event values and refits alpha.
)";
} // namespace artbl::plot
