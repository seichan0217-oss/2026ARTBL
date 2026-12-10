#pragma once
#include "AdcSampleWindow.h"
#include <TNamed.h>
#include <TParameter.h>
#include <optional>
#include <string>
#include <string_view>
struct AdcPeakWindowOptions {
    std::optional<double> start,end;double rateMHz=75;bool rateSeen=false;
    static bool recognizes(std::string_view name){return name=="--adc-window-start-ns"||name=="--adc-window-end-ns"||name=="--adc-sample-rate-mhz";}
    bool consume(std::string_view name,const char* value){
        if(!recognizes(name))return false;
        std::size_t n=0;const std::string s(value);double v=std::stod(s,&n);if(n!=s.size()||!std::isfinite(v))throw std::runtime_error("invalid ADC window/rate number");
        if(name=="--adc-window-start-ns"){if(start)throw std::runtime_error("duplicate ADC window start");start=v;}
        else if(name=="--adc-window-end-ns"){if(end)throw std::runtime_error("duplicate ADC window end");end=v;}
        else{if(rateSeen)throw std::runtime_error("duplicate ADC sampling rate");rateSeen=true;rateMHz=v;}
        return true;
    }
    void validate()const{
        if(!std::isfinite(rateMHz)||rateMHz<=0||rateMHz>10000||bool(start)!=bool(end))throw std::runtime_error("ADC window needs both start/end and a positive sampling rate");
        if(start)(void)AdcSampleWindow(rateMHz,*start,*end,true);
    }
    std::optional<AdcSampleWindow> selection()const{validate();if(!start)return {};return AdcSampleWindow(rateMHz,*start,*end,true);}
    void writeMetadata()const{
        validate();
        const std::string label=start?"Analysis-only: first per-channel sample=0 ns; restrict minimum search and all N summed neighbors to inclusive window; first equal minimum wins; reject incomplete N-point sums; full input waveforms unchanged":"Full waveform; first equal minimum wins; reject incomplete N-point sums";
        if(TNamed("adc_sample_selection",label.c_str()).Write()<=0||TParameter<double>("adc_sample_rate_mhz",rateMHz).Write()<=0)throw std::runtime_error("cannot write ADC window metadata");
        if(start){auto window=selection();if(TParameter<double>("adc_window_start_ns",*start).Write()<=0||TParameter<double>("adc_window_end_ns",*end).Write()<=0||TParameter<Long64_t>("adc_window_first_index",window->first()).Write()<=0||TParameter<Long64_t>("adc_window_last_index",window->last()).Write()<=0)throw std::runtime_error("cannot write ADC window bounds");}
    }
};
