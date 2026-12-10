#include "common/HistogramLegend.h"
#include "RootInput.h"
#include "OutputDirectory.h"
#include "AdcSampleWindow.h"
#include "DetectorMapping.h"
#include <TCanvas.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReaderValue.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>

namespace {
namespace fs=std::filesystem;
struct Options {
    fs::path input,output;
    std::string source="physics",run="unspecified";
    double rate=75;
    unsigned points=5;
    bool plots=true,skipEmpty=false;
    std::map<unsigned,std::pair<std::uint64_t,std::uint64_t>> windows{{1,{18,28}},{2,{19,29}},{5,{22,32}},{6,{18,29}}};
};
double number(const char* arg){std::size_t end=0;const std::string s(arg);const auto v=std::stod(s,&end);if(end!=s.size()||!std::isfinite(v))throw std::runtime_error("expected finite number");return v;}
unsigned integer(const char* arg,unsigned maximum){const double v=number(arg);if(v<0||v>maximum||v!=std::floor(v))throw std::runtime_error("invalid unsigned integer");return static_cast<unsigned>(v);}
void write(const TObject& object){if(object.Write()<=0)throw std::runtime_error("cannot write "+std::string(object.GetName()));}
Options parse(int argc,char** argv){
    Options o;o.input=argv[1];o.output=argv[2];bool custom=false,legacyNs=false;
    std::map<unsigned,std::pair<double,double>> nsWindows;
    for(int i=3;i<argc;++i){const std::string flag(argv[i]);
        if(flag=="--no-plots"){o.plots=false;continue;}
        if(flag=="--skip-empty"){o.skipEmpty=true;continue;}
        if(++i>=argc)throw std::runtime_error("missing value for "+flag);
        if(flag=="--input-source")o.source=argv[i];
        else if(flag=="--run")o.run=argv[i];
        else if(flag=="--adc-sample-rate-mhz")o.rate=number(argv[i]);
        else if(flag=="--points")o.points=integer(argv[i],255);
        else if(flag=="--sample-window"||flag=="--window"){
            if(i+2>=argc)throw std::runtime_error(flag+" needs CH FIRST LAST (inclusive)");
            const bool ns=flag=="--window";
            if(custom&&ns!=legacyNs)throw std::runtime_error("cannot mix --sample-window and legacy --window");
            if(!custom){o.windows.clear();custom=true;legacyNs=ns;}
            const auto ch=integer(argv[i],31);
            if(ns){
                const double start=number(argv[++i]),end=number(argv[++i]);
                if(!nsWindows.emplace(ch,std::make_pair(start,end)).second)throw std::runtime_error("duplicate channel window");
            }else{
                const auto first=integer(argv[++i],std::numeric_limits<unsigned>::max()),last=integer(argv[++i],std::numeric_limits<unsigned>::max());
                if(!o.windows.emplace(ch,std::make_pair(first,last)).second)throw std::runtime_error("duplicate channel window");
            }
        }else throw std::runtime_error("unknown option "+flag);
    }
    if(o.source!="physics"&&o.source!="rayraw")throw std::runtime_error("input source must be physics or rayraw");
    if(!o.points||o.points%2==0||o.rate<=0||o.rate>10000)throw std::runtime_error("points must be odd in 1..255; sampling rate must be positive");
    for(const auto& [ch,w]:nsWindows){const AdcSampleWindow window(o.rate,w.first,w.second,true);o.windows.emplace(ch,std::make_pair(window.first(),window.last()));}
    for(const auto& [ch,w]:o.windows){(void)ch;const auto window=AdcSampleWindow::fromIndices(w.first,w.second);if(window.expected()<o.points)throw std::runtime_error("channel window has fewer than N samples");}
    return o;
}
struct Spectrum {
    std::string name;
    AdcSampleWindow window;
    Long64_t waveforms=0,valid=0,noBaseline=0,noWindow=0,incomplete=0,negative=0;
    std::unique_ptr<TH1D> histogram;
    Spectrum(unsigned ch,const std::pair<std::uint64_t,std::uint64_t>& bounds,const Options& o):window(AdcSampleWindow::fromIndices(bounds.first,bounds.second)){
        for(const auto& item:artbl::adcNames)if(item.first==ch)name=item.second;
        if(name.empty())name="adc_ch"+std::to_string(ch);
        const int maximum=1023*o.points;
        histogram=std::make_unique<TH1D>(("adc_baseline_subtracted_ch"+std::to_string(ch)).c_str(),";First N-sample baseline sum - minimum-centered N-sample sum [ADC counts];Events / ADC bin",2*maximum+1,-maximum-.5,maximum+.5);
        histogram->SetDirectory(nullptr);histogram->SetStats(false);
    }
};
void analyze(const Options& o){
    const bool physics=o.source=="physics";
    RootInput input(o.input,{"adc_ch","adc"},physics?"events":"tree");
    auto* source=input.tree()->GetCurrentFile();
    if(physics){
        for(const auto* key:{"event_number","rayraw_has_match"})if(!input.tree()->GetBranch(key))input.fail(std::string("missing ")+key);
        auto* config=source->Get<TTree>("build_config");
        if(!config||!config->GetBranch("adc_sample_rate_mhz"))input.fail("missing ADC build_config");
        TTreeReader r(config);TTreeReaderValue<Double_t> rate(r,"adc_sample_rate_mhz");
        if(!r.Next()||!std::isfinite(*rate)||std::abs(*rate-o.rate)>1e-9)input.fail("sampling rate differs from saved event build_config");
    }
    const auto destination=o.output/"adc_baseline.root";
    if(fs::exists(destination)&&fs::equivalent(destination,o.input))throw std::runtime_error("input ROOT must differ from output ROOT");
    std::map<unsigned,Spectrum> spectra;
    for(const auto& [ch,w]:o.windows)spectra.emplace(std::piecewise_construct,std::forward_as_tuple(ch),std::forward_as_tuple(ch,w,o));
    std::array<bool,32> selected{};for(const auto& item:spectra)selected[item.first]=true;
    OutputDirectory directory(o.output,true);TFile root(directory.file("adc_baseline.root").c_str(),"CREATE");
    if(root.IsZombie())throw std::runtime_error("cannot create baseline ROOT");
    write(TNamed("input_root",fs::absolute(o.input).c_str()));write(TNamed("input_source",o.source.c_str()));write(TNamed("run",o.run.c_str()));
    write(TNamed("definition","Per event/channel: sum(adc[0..N-1]) minus sum(adc[k-N/2..k+N/2]); k is the FIRST minimum in that channel's inclusive sample-time window; ALL N signal samples must lie inside the window; no absolute value, pedestal-run calibration, scaling, threshold, or fit"));
    write(TNamed("time_definition","Original per-channel sample index * 1000 / adc_sample_rate_mhz; first sample = 0 ns; independent of L0 and RAYRAW timestamps"));
    write(TNamed("event_selection",physics?"Saved physics events with rayraw_has_match; no further L0/QTC selection; stored event multiplicity retained":"All decoded RAYRAW entries; no AMANEQ coincidence selection"));
    write(TNamed("window_definition","Inclusive original per-channel sample indices, first sample = 0; all N signal samples must be inside; time bounds are derived from indices and sample rate"));
    write(TNamed("fit_method","none"));write(TParameter<int>("sum_points",o.points));write(TParameter<double>("adc_sample_rate_mhz",o.rate));
    Long64_t sourceEntry=0,eventNumber=-1;UInt_t channel=0,baseline=0,pulse=0,minimumIndex=0;Int_t difference=0;Double_t minimumTime=0;
    TTree rows("adc_baseline_values","Per-event/channel baseline and minimum-centered sample sums");
    rows.Branch("source_entry",&sourceEntry,"source_entry/L");rows.Branch("physics_event_number",&eventNumber,"physics_event_number/L");rows.Branch("channel",&channel,"channel/i");rows.Branch("baseline_sum_adc",&baseline,"baseline_sum_adc/i");rows.Branch("minimum_sum_adc",&pulse,"minimum_sum_adc/i");rows.Branch("baseline_minus_minimum_adc",&difference,"baseline_minus_minimum_adc/I");rows.Branch("minimum_sample_index",&minimumIndex,"minimum_sample_index/i");rows.Branch("minimum_sample_time_ns",&minimumTime,"minimum_sample_time_ns/D");
    TTreeReader reader(input.tree());TTreeReaderValue<std::vector<UInt_t>> channels(reader,"adc_ch"),adc(reader,"adc");
    std::unique_ptr<TTreeReaderValue<Bool_t>> matched;
    std::unique_ptr<TTreeReaderValue<Long64_t>> event;
    std::unique_ptr<TTreeReaderValue<std::vector<UInt_t>>> indices;
    if(physics){matched=std::make_unique<TTreeReaderValue<Bool_t>>(reader,"rayraw_has_match");event=std::make_unique<TTreeReaderValue<Long64_t>>(reader,"event_number");}
    if(input.tree()->GetBranch("adc_sample_index"))indices=std::make_unique<TTreeReaderValue<std::vector<UInt_t>>>(reader,"adc_sample_index");
    std::array<std::vector<UInt_t>,32> waves;
    Long64_t entries=0,matchedEntries=0;
    while(reader.Next()){
        ++entries;sourceEntry=reader.GetCurrentEntry();eventNumber=event?**event:-1;
        if(channels->size()!=adc->size()||(indices&&(**indices).size()!=adc->size()))input.fail("inconsistent ADC vectors");
        for(auto& wave:waves)wave.clear();
        std::array<unsigned,32> ordinal{};
        for(std::size_t j=0;j<adc->size();++j){
            const auto ch=(*channels)[j],value=(*adc)[j];if(ch>=32||value>1023)input.fail("invalid ADC channel/value");
            if(indices&&(**indices)[j]!=ordinal[ch])input.fail("cropped/nonconsecutive waveform: baseline requires original sample indices starting at zero");
            ++ordinal[ch];if(selected[ch])waves[ch].push_back(value);
        }
        if(physics&&!**matched){if(!adc->empty())input.fail("unmatched physics event contains ADC samples");continue;}
        ++matchedEntries;
        for(auto& [ch,s]:spectra){
            const auto& wave=waves[ch];if(wave.empty())continue;++s.waveforms;
            if(wave.size()<o.points){++s.noBaseline;continue;}
            const auto first=s.window.first(),last=std::min<std::uint64_t>(s.window.last(),wave.size()-1);
            if(first>last){++s.noWindow;continue;}
            const auto minimum=std::min_element(wave.begin()+first,wave.begin()+last+1);
            const auto index=static_cast<std::uint64_t>(minimum-wave.begin());const auto half=o.points/2;
            if(index<first+half||index+half>last){++s.incomplete;continue;}
            channel=ch;baseline=std::accumulate(wave.begin(),wave.begin()+o.points,0u);pulse=std::accumulate(minimum-half,minimum+half+1,0u);
            difference=static_cast<Int_t>(baseline)-static_cast<Int_t>(pulse);minimumIndex=index;minimumTime=index*1000./o.rate;
            if(rows.Fill()<0)throw std::runtime_error("cannot save baseline row");
            s.histogram->Fill(difference);++s.valid;s.negative+=difference<0;
        }
    }input.checkEnd(reader);
    root.cd();write(rows);rows.SetDirectory(nullptr);write(TParameter<Long64_t>("input_entries",entries));write(TParameter<Long64_t>("rayraw_matched_entries",matchedEntries));
    if(physics){write(TParameter<Long64_t>("physics_events",entries));for(const auto* key:{"build_config","channel_map"})if(auto* tree=source->Get<TTree>(key)){root.cd();auto* copy=tree->CloneTree();write(*copy);delete copy;}}
    std::ofstream table(directory.file("adc_baseline.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17);
    table<<"channel\tdetector\tstatus\tinput_entries\tmatched_entries\twith_waveform\tvalid_sums\tnegative_entries\tmissing_baseline\tno_window\tincomplete_window\tpoints\twindow_start_ns\twindow_end_ns\tfirst_index\tlast_index\n";
    Long64_t validTotal=0;
    for(auto& [ch,s]:spectra){
        const auto& bounds=o.windows.at(ch);root.cd();write(*s.histogram);validTotal+=s.valid;
        write(TParameter<Long64_t>(("sample_first_index_ch"+std::to_string(ch)).c_str(),s.window.first()));
        write(TParameter<Long64_t>(("sample_last_index_ch"+std::to_string(ch)).c_str(),s.window.last()));
        if(s.histogram->Integral(0,s.histogram->GetNbinsX()+1)!=s.valid)throw std::runtime_error("baseline histogram lost entries");
        if(s.waveforms!=s.valid+s.noBaseline+s.noWindow+s.incomplete)throw std::runtime_error("baseline selection counters disagree");
        table<<ch<<'\t'<<s.name<<'\t'<<(s.valid?"ok":"no_valid_sums")<<'\t'<<entries<<'\t'<<matchedEntries<<'\t'<<s.waveforms<<'\t'<<s.valid<<'\t'<<s.negative<<'\t'<<s.noBaseline<<'\t'<<s.noWindow<<'\t'<<s.incomplete<<'\t'<<o.points<<'\t'<<bounds.first*1000./o.rate<<'\t'<<bounds.second*1000./o.rate<<'\t'<<s.window.first()<<'\t'<<s.window.last()<<'\n';
        std::cout<<"ch"<<ch<<": "<<s.valid<<" / "<<s.waveforms<<" waveforms; negative="<<s.negative<<'\n';
    }
    if(!validTotal&&!o.skipEmpty)throw std::runtime_error("no valid baseline/minimum sums");
    if(o.plots&&validTotal){
        gStyle->SetOptStat(0);
        const auto draw=[&](unsigned ch,Spectrum& s,bool full,bool log){
            gPad->SetMargin(.14,.04,.15,.18);gPad->SetGrid();gPad->SetLogy(log);auto& h=*s.histogram;
            h.SetTitle(("Run "+o.run+", "+s.name+" (ADC ch"+std::to_string(ch)+");Baseline "+std::to_string(o.points)+"-point sum - minimum "+std::to_string(o.points)+"-point sum [ADC counts];Events / ADC bin").c_str());
            h.SetLineColor(kBlue+1);h.SetMarkerStyle(20);h.SetMarkerSize(.35);
            int first=h.FindFirstBinAbove(),last=h.FindLastBinAbove();
            if(first<1){first=h.FindBin(0);last=first;}
            double low=h.GetBinLowEdge(first),high=h.GetBinLowEdge(last+1);
            if(!full&&s.valid){double q[2]{},fractions[]{.001,.999};h.GetQuantiles(2,q,fractions);low=q[0];high=q[1];}
            const double pad=std::max(5.,.08*(high-low));low=std::min(0.,low-pad);high=std::max(1.,high+pad);h.GetXaxis()->SetRangeUser(low,high);
            h.SetMinimum(log?.5:0);h.SetMaximum(std::max(1.,h.GetBinContent(h.GetMaximumBin())*(log?2:1.2)));h.Draw("E");
            for(auto* axis:{h.GetXaxis(),h.GetYaxis()}){axis->SetTitleSize(.04);axis->SetLabelSize(.033);axis->SetNdivisions(505);}h.GetYaxis()->SetTitleOffset(1.5);
        };
        for(bool full:{false,true}){
            const std::string stem=full?"adc_baseline_subtracted_full_log":"adc_baseline_subtracted";
            TCanvas canvas(stem.c_str(),"AC baseline minus minimum sum",1400,500*((spectra.size()+1)/2));canvas.Divide(2,(spectra.size()+1)/2);unsigned panel=0;
            for(auto& [ch,s]:spectra){canvas.cd(++panel);draw(ch,s,full,full);}
            for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas, directory.file(stem+ext).c_str());
        }
        for(auto& [ch,s]:spectra){TCanvas canvas(("adc_baseline_ch"+std::to_string(ch)).c_str(),"AC ADC",1100,750);draw(ch,s,false,false);for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas, directory.file("adc_baseline_subtracted_ch"+std::to_string(ch)+ext).c_str());}
    }
    table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("cannot save baseline ROOT");directory.publish();
    std::cout<<entries<<" input entries; source="<<o.source<<"; no fit; output "<<o.output<<'\n';
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: analyze_adc_baseline INPUT.root OUT_DIR [--input-source physics|rayraw] [--run RUN] [--points 5] [--adc-sample-rate-mhz 75] [--sample-window CH FIRST_INDEX LAST_INDEX ...] [--skip-empty] [--no-plots]\nSample indices start at 0; both endpoints are included. Legacy --window CH START_NS END_NS is also accepted, but cannot be mixed with --sample-window.\n";return 0;}
    if(argc<3){std::cerr<<"specify input ROOT and output directory\n";return 1;}
    try{gROOT->SetBatch(true);analyze(parse(argc,argv));return 0;}catch(const std::exception& e){std::cerr<<"analyze_adc_baseline: "<<e.what()<<'\n';return 1;}
}
