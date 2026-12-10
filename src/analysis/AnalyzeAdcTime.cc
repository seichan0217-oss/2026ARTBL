#include "common/HistogramLegend.h"
#include "RootInput.h"
#include "DetectorMapping.h"
#include "OutputDirectory.h"
#include <TH2I.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <vector>
namespace fs=std::filesystem;
struct Channel {
    std::string name;Long64_t waveforms=0,samples=0,invalidTime=0;double low=std::numeric_limits<double>::infinity(),high=-std::numeric_limits<double>::infinity();
    std::unique_ptr<TH2I> histogram;
};
double number(const std::string& s){std::size_t n=0;const double v=std::stod(s,&n);if(n!=s.size()||!std::isfinite(v))throw std::runtime_error("invalid finite number");return v;}
void write(const TObject& object){if(object.Write()<=0)throw std::runtime_error("cannot save ROOT object");}
void draw(Channel& c,unsigned ch,const std::string& title){
    artbl::plot::setHistogramEventCount(*c.histogram,c.waveforms);
    gPad->SetMargin(.13,.20,.14,.13);gPad->SetLogz();auto& h=*c.histogram;
    h.SetTitle((c.name+" (ADC ch"+std::to_string(ch)+");"+title+";Raw ADC [counts];Samples / bin").c_str());h.SetStats(false);h.SetMinimum(.5);h.Draw("COLZ");
    h.GetXaxis()->SetNdivisions(505);h.GetYaxis()->SetNdivisions(505);h.GetZaxis()->SetLabelSize(.032);h.GetZaxis()->SetTitleSize(.032);h.GetZaxis()->SetTitleOffset(1.6);h.GetZaxis()->CenterTitle();
    h.GetXaxis()->SetTitleSize(.042);h.GetYaxis()->SetTitleSize(.042);h.GetXaxis()->SetTitleOffset(1.25);h.GetYaxis()->SetTitleOffset(1.35);

}
int main(int argc,char** argv){try{
    if(argc<3)throw std::runtime_error("usage: analyze_adc_time EVENTS.root OUTPUT_DIR [--skip-empty] [--input-source physics|rayraw] [--adc-sample-rate-mhz 75] [--time-axis l0|sample|run|index] [--time-bin-width VALUE] [--ch CH,CH] [--no-plots]; width unit ns for l0/sample, s for run, integer samples for index");
    std::string axis="l0",inputSource="physics";bool axisExplicit=false;double sampleRate=75;std::optional<double> width;std::set<unsigned> selected;bool plots=true,skipEmpty=false;
    for(int i=3;i<argc;++i){const std::string flag(argv[i]);if(flag=="--no-plots"){plots=false;continue;}if(flag=="--skip-empty"){skipEmpty=true;continue;}if(++i==argc)throw std::runtime_error("missing option value");
        if(flag=="--time-axis"){axis=argv[i];axisExplicit=true;}
        else if(flag=="--input-source")inputSource=argv[i];
        else if(flag=="--adc-sample-rate-mhz"){sampleRate=number(argv[i]);if(sampleRate<=0||sampleRate>10000)throw std::runtime_error("ADC sample rate must be in (0,10000] MHz");}
        else if(flag=="--time-bin-width"){width=number(argv[i]);if(*width<=0)throw std::runtime_error("time bin width must be positive");}
        else if(flag=="--ch"){std::istringstream list(argv[i]);for(std::string s;std::getline(list,s,',');){const double ch=number(s);if(ch<0||ch>=32||ch!=std::floor(ch))throw std::runtime_error("invalid ADC channel");selected.insert(unsigned(ch));}if(selected.empty())throw std::runtime_error("empty ADC channel list");}
        else throw std::runtime_error("unknown option: "+flag);
    }
    if(inputSource!="physics"&&inputSource!="rayraw")throw std::runtime_error("input source must be physics or rayraw");
    const bool direct=inputSource=="rayraw";
    if(direct&&!axisExplicit)axis="sample";
    if(direct&&axis!="sample"&&axis!="index")throw std::runtime_error("RAYRAW input supports sample or index axes; L0-relative time needs AMANEQ physics events");
    if(axis!="l0"&&axis!="sample"&&axis!="run"&&axis!="index")throw std::runtime_error("unknown time axis");
    if(axis=="index" && width && (*width<1 || std::floor(*width)!=*width))throw std::runtime_error("index bin width must be a positive integer");
    RootInput input(argv[1],{"adc_ch","adc"},direct?"tree":"events");
    auto* source=input.tree()->GetCurrentFile();
    if(input.tree()->GetEntries()==0&&!(direct&&skipEmpty))
        input.fail(direct?"no RAYRAW entries":"no saved physics events (0 entries); for pedestal runs use --adc-time-source rayraw in artbl (or --input-source rayraw here)");
    std::map<unsigned,Channel> channels;
    TTree* mapping=nullptr;TTree* config=nullptr;
    double period=1000/sampleRate;
    if(direct){
        for(const auto& [ch,name]:artbl::adcNames)channels[ch].name=name;
    }else{
        mapping=source->Get<TTree>("channel_map");config=source->Get<TTree>("build_config");
        if(!mapping||!config)input.fail("missing channel_map/build_config");
        for(const auto* branch:{"rayraw_has_match","l0_has_hit","timestamp_ticks"})
            if(!input.tree()->GetBranch(branch))input.fail(std::string("missing branch ")+branch);
        {TTreeReader reader(mapping);TTreeReaderValue<std::string> board(reader,"source"),detector(reader,"detector");TTreeReaderValue<UInt_t> ch(reader,"channel");
            while(reader.Next())if(*board=="rayraw"){if(*ch>=32||channels.count(*ch))input.fail("invalid/duplicate ADC mapping");channels[*ch].name=*detector;}
            input.checkEnd(reader);}
        {TTreeReader reader(config);TTreeReaderValue<Double_t> rate(reader,"adc_sample_rate_mhz");TTreeReaderValue<UInt_t> l0(reader,"l0_channel");
            if(!reader.Next()||!std::isfinite(*rate)||*rate<=0)input.fail("invalid ADC sampling rate");
            sampleRate=*rate;period=1000/sampleRate;
            if(axis=="l0"&&*l0!=2)input.fail("L0 time axis requires LR ch2 event-build definition");}
    }
    if(!selected.empty()){for(unsigned ch:selected)if(!channels.count(ch))input.fail("requested unmapped ADC channel");for(auto i=channels.begin();i!=channels.end();)if(!selected.count(i->first))i=channels.erase(i);else ++i;}
    if(channels.empty())input.fail("no ADC channels");
    const char* branch=axis=="sample"?"adc_sample_time_ns":"adc_time_l0_ns";
    if(!direct&&axis!="run"&&axis!="index"&&!input.tree()->GetBranch(branch))input.fail("missing saved ADC time branch");
    TTreeReader reader(input.tree());TTreeReaderValue<std::vector<UInt_t>> ch(reader,"adc_ch"),adc(reader,"adc");
    std::unique_ptr<TTreeReaderValue<Bool_t>> ray,l0;
    std::unique_ptr<TTreeReaderValue<Long64_t>> timestamp;
    if(!direct){
        ray=std::make_unique<TTreeReaderValue<Bool_t>>(reader,"rayraw_has_match");
        l0=std::make_unique<TTreeReaderValue<Bool_t>>(reader,"l0_has_hit");
        timestamp=std::make_unique<TTreeReaderValue<Long64_t>>(reader,"timestamp_ticks");
    }
    std::unique_ptr<TTreeReaderArray<Double_t>> times;
    if(!direct&&axis!="run"&&axis!="index")times=std::make_unique<TTreeReaderArray<Double_t>>(reader,branch);
    std::unique_ptr<TTreeReaderArray<UInt_t>> indices;
    if(!direct&&axis=="index"&&input.tree()->GetBranch("adc_sample_index"))indices=std::make_unique<TTreeReaderArray<UInt_t>>(reader,"adc_sample_index");
    Long64_t events=0,matched=0,l0Events=0,origin=0;bool first=true;double globalLow=std::numeric_limits<double>::infinity(),globalHigh=-std::numeric_limits<double>::infinity();
    std::array<Channel*,32> channelLookup{};
    for(auto& [number,channel]:channels)channelLookup[number]=&channel;
    const auto scan=[&](bool filling){
        while(reader.Next()){
            const auto& channelValues=*ch;const auto& adcValues=*adc;const auto size=adcValues.size();
            if(first){if(timestamp)origin=**timestamp;first=false;}
            if(!filling){++events;if(!direct){matched+=**ray;l0Events+=**l0;}}
            if(channelValues.size()!=size||(times&&times->GetSize()!=size)||(indices&&indices->GetSize()!=size))input.fail("inconsistent ADC sample vectors");
            if(!direct&&!**ray&&size)input.fail("ADC samples without RAYRAW match");
            std::array<bool,32> present{};std::array<std::size_t,32> sampleIndex{};
            for(std::size_t i=0;i<size;++i){const auto channel=channelValues[i],value=adcValues[i];if(channel>=32||value>1023)input.fail("invalid ADC channel/value");if(!channelLookup[channel])continue;auto& c=*channelLookup[channel];
                const auto ordinal=sampleIndex[channel]++;
                const double t=direct?(axis=="index"?double(ordinal):ordinal*period):axis=="index"?double(indices?(*indices)[i]:ordinal):axis=="run"?(static_cast<long double>(**timestamp)-origin)/(1024.L*1e9L):(*times)[i];
                if((axis=="l0"&&!**l0)||!std::isfinite(t)){if(!filling)++c.invalidTime;continue;}
                if(filling)c.histogram->Fill(t,value);else{++c.samples;present[channel]=true;c.low=std::min(c.low,t);c.high=std::max(c.high,t);globalLow=std::min(globalLow,t);globalHigh=std::max(globalHigh,t);}
            }
            if(!filling)for(auto& [channel,c]:channels)c.waveforms+=present[channel];
        }input.checkEnd(reader);
    };
    scan(false);
    const bool emptySamples=!std::isfinite(globalLow);
    if(emptySamples){
        if(!direct||!skipEmpty)input.fail("no finite ADC sample times");
        globalLow=globalHigh=0;plots=false;
        std::cout<<"No ADC samples in selected channels; saving empty-stream counts and skipping plots\n";
    }
    const double binWidth=width.value_or(axis=="index"?1.:axis=="run"?std::max(1e-9,(globalHigh-globalLow)/200):period);
    // Center ordinal/sample-time bins on samples, avoiding floating-point edge splitting after cropping.
    const double shift=axis=="index"?.5:axis=="sample"?binWidth/2:0;
    const double low=std::floor((globalLow+shift)/binWidth)*binWidth-shift;
    const double high=(std::floor((globalHigh+shift)/binWidth)+1)*binWidth-shift;
    const double nBins=std::round((high-low)/binWidth);if(!std::isfinite(nBins)||nBins<1||nBins>10000||nBins*1024*channels.size()>50000000)throw std::runtime_error("time histogram too large; increase time bin width");
    const std::string xlabel=axis=="index"?"Sample index (per channel, first sample = 0)":axis=="run"?"Time since first saved physics event [s]":axis=="sample"?"Time from first sample in each channel [ns]":"Sample time relative to L0 (LR ch2) [ns]";
    for(auto& [channel,c]:channels){c.histogram=std::make_unique<TH2I>(("adc_time_ch"+std::to_string(channel)).c_str(),(";"+xlabel+";Raw ADC [counts];Samples / bin").c_str(),int(nBins),low,high,1024,-.5,1023.5);c.histogram->SetDirectory(nullptr);}
    reader.Restart();scan(true);
    const fs::path destination(argv[2]);const auto target=destination/"adc_time.root";if(fs::exists(target)&&fs::equivalent(target,argv[1]))throw std::runtime_error("output would replace input");
    OutputDirectory output(destination,true);TFile root(output.file("adc_time.root").c_str(),"CREATE");if(root.IsZombie())throw std::runtime_error("cannot create output");
    write(TNamed(direct?"rayraw_input":"events_input",fs::absolute(argv[1]).c_str()));write(TNamed("input_source",inputSource.c_str()));write(TNamed("status",emptySamples?"no_adc_samples":"ok"));write(TNamed("time_axis",axis.c_str()));write(TNamed("selection",direct?"All decoded RAYRAW entries; all raw ADC samples in each mapped channel; no AMANEQ coincidence, L0, ADC/QTC or sample-window cut":"Saved physics events; all matched RAYRAW ADC samples, raw values unchanged; no ADC/QTC/TOF/fit-range cut; each valid sample fills one bin; no-time samples skipped; l0 axis requires L0 match; no reconstructed waveform interpolation"));
    write(TNamed("time_definition",direct?(axis=="index"?"Zero-based per-channel sample ordinal in decoded RAYRAW adc_ch/adc array order; independent of adc_coarse and timestamps":"Per-channel sample ordinal multiplied by 1000 / adc_sample_rate_mhz ns; first sample zero; no L0 time reference") : axis=="index"?"Original zero-based per-channel adc_sample_index when available (preserves pre-crop index); otherwise count channel samples in array order; no use of timestamps or adc_coarse":axis=="l0"?"Saved adc_time_l0_ns relative to LR ch2; uses recorded RAYRAW timestamp and configured offset; timestamp quantization/path offsets remain, not a precise phase alignment":axis=="sample"?"Saved adc_sample_time_ns, per-channel sample ordinal times sample period; first sample is zero":"Saved event timestamp_ticks minus first saved event timestamp_ticks, divided by 1024e9 to seconds; same x for all samples of an event; not a per-event ADC minimum"));
    write(TParameter<Long64_t>("physics_events",direct?0:events));write(TParameter<Long64_t>("input_entries",events));write(TParameter<Long64_t>("rayraw_entries",direct?events:0));write(TParameter<double>("adc_sample_rate_mhz",sampleRate));write(TParameter<Long64_t>("rayraw_matched_events",matched));write(TParameter<Long64_t>("l0_matched_events",l0Events));write(TParameter<double>("time_bin_width",binWidth));write(TParameter<Long64_t>("origin_timestamp_ticks",origin));
    if(!direct){for(auto* tree:{mapping,config}){root.cd();auto* copy=tree->CloneTree();write(*copy);delete copy;}}
    else{root.cd();std::string board="rayraw",detector;UInt_t mappedChannel=0;TTree map("channel_map","RAYRAW detector wiring");map.Branch("source",&board);map.Branch("channel",&mappedChannel,"channel/i");map.Branch("detector",&detector);for(const auto& [number,name]:artbl::adcNames){mappedChannel=number;detector=name;map.Fill();}write(map);}
    std::ofstream table(output.file("adc_time.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17)<<"channel\tdetector\ttime_axis\ttime_unit\tphysics_events\twaveforms\tvalid_samples\tinvalid_time_samples\tmin_time\tmax_time\ttime_bin_width\tin_range_samples\tinput_source\tinput_entries\trayraw_entries\tstatus\n";
    gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetPalette(kViridis);
    for(auto& [channel,c]:channels){root.cd();if(c.histogram->Integral()!=c.samples||c.histogram->GetEntries()!=c.samples)throw std::runtime_error("samples lost outside histogram");write(*c.histogram);
        table<<channel<<'\t'<<c.name<<'\t'<<axis<<'\t'<<(axis=="index"?"sample":axis=="run"?"s":"ns")<<'\t'<<(direct?0:events)<<'\t'<<c.waveforms<<'\t'<<c.samples<<'\t'<<c.invalidTime<<'\t';if(c.samples)table<<c.low<<'\t'<<c.high;else table<<"NA\tNA";table<<'\t'<<binWidth<<'\t'<<c.histogram->Integral()<<'\t'<<inputSource<<'\t'<<events<<'\t'<<(direct?events:0)<<'\t'<<(emptySamples?"no_adc_samples":"ok")<<'\n';
        if(plots){TCanvas canvas("channel","",1050,750);draw(c,channel,xlabel);const auto stem="adc_time_ch"+std::to_string(channel);saveHistogramCanvas(canvas, output.file(stem+".png").c_str());saveHistogramCanvas(canvas, output.file(stem+".pdf").c_str());}
    }
    if(plots){const unsigned rows=(channels.size()+2)/3;TCanvas canvas("overview","",1500,450*rows);canvas.Divide(3,rows);unsigned panel=0;for(auto& [channel,c]:channels){canvas.cd(++panel);draw(c,channel,xlabel);}saveHistogramCanvas(canvas, output.file("adc_time_all.png").c_str());saveHistogramCanvas(canvas, output.file("adc_time_all.pdf").c_str());}
    table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("ROOT write error");output.publish();std::cout<<"ADC versus "<<axis<<" time: "<<events<<(direct?" RAYRAW entries, ":" physics events, ")<<matched<<" physics RAYRAW matches; "<<channels.size()<<" channels; bin width="<<binWidth<<(axis=="index"?" samples":axis=="run"?" s":" ns")<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<"analyze_adc_time: "<<e.what()<<'\n';return 1;}}
