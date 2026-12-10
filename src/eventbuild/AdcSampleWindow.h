#pragma once
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
// Bounds use the original per-channel sample ordinal, before analysis selection.
class AdcSampleWindow {
public:
    AdcSampleWindow(double rateMHz,double startNs,double endNs,bool enabled):enabled_(enabled){
        if(!enabled)return;
        if(!std::isfinite(rateMHz)||rateMHz<=0||rateMHz>10000||!std::isfinite(startNs)||!std::isfinite(endNs)||startNs<0||startNs>endNs||endNs>1e9)throw std::runtime_error("invalid ADC sample window/rate");
        const auto first=std::ceil(std::nextafter(startNs*rateMHz/1000.,-std::numeric_limits<double>::infinity()));
        const auto last=std::floor(std::nextafter(endNs*rateMHz/1000.,std::numeric_limits<double>::infinity()));
        if(last<first)throw std::runtime_error("ADC sample window contains no sample at this sampling rate");
        first_=static_cast<std::uint64_t>(first);last_=static_cast<std::uint64_t>(last);
    }
    // Inclusive integer bounds bypass time conversion and sampling-rate rounding.
    static AdcSampleWindow fromIndices(std::uint64_t first,std::uint64_t last){
        if(first>last||last>std::numeric_limits<std::uint32_t>::max())throw std::runtime_error("invalid ADC sample-index window");
        AdcSampleWindow window(0,0,0,false);window.enabled_=true;window.first_=first;window.last_=last;return window;
    }
    bool contains(std::uint64_t index)const{return !enabled_||(index>=first_&&index<=last_);}
    bool complete(std::uint64_t count)const{return count>0&&(!enabled_||count==expected());}
    std::uint64_t expected()const{return enabled_?last_-first_+1:0;}
    std::uint64_t first()const{return first_;}
    std::uint64_t last()const{return last_;}
private:
    bool enabled_;std::uint64_t first_=0,last_=0;
};
