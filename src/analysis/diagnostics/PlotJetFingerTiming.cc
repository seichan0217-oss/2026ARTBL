#include "../common/HistogramLegend.h"
#include "RootInput.h"
#include "OutputDirectory.h"
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TLegend.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <nlohmann/json.hpp>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
namespace {
namespace fs=std::filesystem;
using Json=nlohmann::ordered_json;
void require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
void write(const TObject& object){require(object.Write()>0,"cannot save "+std::string(object.GetName()));}
// Bin in encoded count units first, preserving the original integer TDC bin edges.
// Scale the displayed axis and exact filled moments to ns afterwards.
double snapCount(double value){const double integer=std::round(value);return std::abs(value-integer)<1e-9?integer:value;}
void countsAxisToNs(TH1D& histogram,double tick){
    Double_t stats[4]{};histogram.GetStats(stats);
    const double low=histogram.GetXaxis()->GetXmin()*tick,high=histogram.GetXaxis()->GetXmax()*tick;
    histogram.GetXaxis()->Set(histogram.GetNbinsX(),low,high);
    stats[2]*=tick;stats[3]*=tick*tick;histogram.PutStats(stats);
}

struct Event {bool l0=false;std::array<Long64_t,3> lr{};std::array<bool,2> matched{};std::array<Long64_t,2> jet{};};
struct Plane {
    std::string name,stream;unsigned channel=0;Long64_t records=0,hits=0;
    std::array<std::unique_ptr<TH1D>,3> raw,centered;
    std::array<std::vector<double>,3> values;
    std::array<double,3> peak{};
};
constexpr const char* tags[]={"internal_tdc","finger1_minus_jet_l0_proxy","finger2_minus_jet_l0_proxy"};
constexpr const char* labels[]={"Internal TDC","Finger1 (L0 proxy)","Finger2 (L0 proxy)"};
std::array<double,2> axisRange(const Json& value){require(value.is_array()&&value.size()==2,"invalid plot range");std::array<double,2> a{value[0],value[1]};require(std::isfinite(a[0])&&std::isfinite(a[1])&&a[0]<a[1],"invalid plot range");return a;}
void draw(std::array<std::unique_ptr<TH1D>,3>& hist,const std::array<double,2>& range,bool log){
    gPad->SetMargin(.13,.04,.13,.08);gPad->SetLogy(log);double max=0;
    const int colors[]={kBlue+1,kRed+1,kGreen+2};
    for(unsigned i=0;i<3;++i){auto& h=*hist[i];h.GetXaxis()->SetRangeUser(range[0],range[1]);h.SetLineColor(colors[i]);h.SetLineWidth(2);h.SetStats(false);max=std::max(max,h.GetBinContent(h.GetMaximumBin()));}
    hist[0]->SetMinimum(log?.5:0);hist[0]->SetMaximum(std::max(1.,max)*(log?5:1.35));
    // Short names belong only to disposable drawing copies; saved ROOT keys stay stable.
    for(unsigned i=0;i<3;++i){auto* visible=static_cast<TH1D*>(hist[i]->DrawClone(i?"HIST SAME":"HIST"));visible->SetName(labels[i]);}
}
void analyze(const fs::path& cfgPath,const fs::path& eventsPath,const fs::path& peaksPath,const fs::path& destination){
    Json cfg;{std::ifstream file(cfgPath);require(bool(file),"cannot open configuration");file>>cfg;}
    const auto settings=cfg.at("finger_timing_plot");require(settings.at("stop_reference")=="LR ch2 L0 proxy","only explicit LR2/L0 proxy supported");
    const double tick=cfg.at("tdc").at("nominal_tick_ns"),fixed=settings.at("stop_minus_l0_fixed_offset_ns");const unsigned modulus=cfg.at("tdc").at("count_modulus"),width=settings.at("bin_width_counts");
    require(std::isfinite(tick)&&tick>0&&modulus==32768&&width>0&&width<=modulus&&modulus%width==0&&std::isfinite(fixed)&&std::abs(fixed)<=1e6,"invalid timing settings");
    const auto view=axisRange(settings.at("display_range_ns")),centerView=axisRange(settings.at("centered_display_range_ns"));
    const double referenceWidth=settings.at("reference_delta_bin_width_ns");require(std::isfinite(referenceWidth)&&referenceWidth>0,"invalid reference bin width");
    RootInput events(eventsPath,{"event_number","lr_timestamp_ticks","l0_has_hit","jet_has_match","jet_entry"},"events");
    TFile peaks(peaksPath.c_str(),"READ");require(!peaks.IsZombie(),"cannot open selected TDC ROOT");
    auto* provenance=peaks.Get<TNamed>("events_input");require(provenance&&fs::equivalent(provenance->GetTitle(),eventsPath),"peak records belong to different physics event ROOT");
    auto* original=peaks.Get<TNamed>("configuration_json");require(original,"missing peak configuration");const auto old=Json::parse(original->GetTitle());
    require(old.at("tdc")==cfg.at("tdc")&&old.at("planes")==cfg.at("planes"),"TDC/plane settings differ from selected records");
    std::map<Long64_t,Event> saved;std::array<std::vector<double>,2> referenceDeltas;Long64_t missingL0=0;
    TTreeReader reader(events.tree());TTreeReaderValue<Long64_t> number(reader,"event_number");TTreeReaderValue<Bool_t> l0(reader,"l0_has_hit");
    TTreeReaderArray<Long64_t> lr(reader,"lr_timestamp_ticks"),jet(reader,"jet_entry");TTreeReaderArray<Bool_t> match(reader,"jet_has_match");
    double minDelta=0,maxDelta=0;
    while(reader.Next()){
        require(lr.GetSize()>=3&&jet.GetSize()==2&&match.GetSize()==2,"invalid event array lengths");Event e;e.l0=*l0;
        for(unsigned i=0;i<3;++i)e.lr[i]=lr[i];
        for(unsigned i=0;i<2;++i){e.jet[i]=jet[i];e.matched[i]=match[i];}
        if(e.l0){require(e.lr[2]>=0,"L0 flag without timestamp");for(unsigned i=0;i<2;++i){const double d=double(e.lr[i]-e.lr[2])/1024.;referenceDeltas[i].push_back(d);minDelta=std::min(minDelta,d-fixed);maxDelta=std::max(maxDelta,d-fixed);}}
        else ++missingL0;
        require(saved.emplace(*number,e).second,"duplicate physical event number");
    }events.checkEnd(reader);require(!referenceDeltas[0].empty(),"no physics event with L0");
    const double lowCount=std::floor(minDelta/tick/width)*width,highCount=std::ceil((modulus+maxDelta/tick)/width)*width;
    const double binWidth=width*tick;const int bins=std::llround((highCount-lowCount)/width);
    require(bins>0&&bins<=200000,"too many timing bins");
    std::vector<Plane> planes;std::set<std::string> names;std::string runTitle;
    for(const auto& p:cfg.at("planes")){
        Plane plane;plane.name=p.at("name");plane.stream=p.at("stream");plane.channel=p.at("channel");require(names.insert(plane.name).second&&plane.channel<128&&(plane.stream=="rayraw1"||plane.stream=="rayraw2"),"invalid plane");
        auto* originalHist=peaks.Get<TH1D>((plane.name+"_tdc_counts").c_str());require(originalHist,"missing plane TDC histogram");runTitle=originalHist->GetTitle();
        for(unsigned i=0;i<3;++i){plane.raw[i]=std::make_unique<TH1D>((plane.name+"_"+tags[i]+"_ns").c_str(),(runTitle+";Time value [ns];Leading hits / bin").c_str(),bins,lowCount,highCount);plane.raw[i]->SetDirectory(nullptr);plane.raw[i]->Sumw2();}
        planes.push_back(std::move(plane));
    }require(planes.size()==4,"need four DC planes");
    OutputDirectory out(destination,true);TFile output(out.file("jet_finger_timing.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create timing ROOT");
    write(TNamed("configuration_json",cfg.dump(2).c_str()));write(TNamed("events_input",fs::canonical(eventsPath).c_str()));write(TNamed("selected_tdc_input",fs::canonical(peaksPath).c_str()));
    write(TNamed("definition","PROVISIONAL L0-proxy comparison. Assume common-stop follows LR2/L0 with fixed latency. Value_i=encoded_TDC*nominal_tick+(raw_LR_i_time-raw_LR2_time)/1024-fixed_stop_minus_L0_ns, i=0 or1. Unknown fixed stop/encoding offsets remain. Shared firmware does not establish deployed wiring/bitstream; these are not calibrated absolute finger-minus-Jet times. Keep original physical events and matched Jet records, all leading hits and overflow; require an L0 hit for this comparison. No stamp-minus-local-TDC mixing. Centered overlay separately subtracts each series maximum-bin center; does not change uncentered histograms."));
    write(TParameter<Long64_t>("physics_events",saved.size()));write(TParameter<Long64_t>("physics_events_missing_l0",missingL0));
    for(unsigned i=0;i<2;++i){
        const auto& d=referenceDeltas[i];const auto extrema=std::minmax_element(d.begin(),d.end());const double lo=std::floor(*extrema.first/referenceWidth)*referenceWidth-referenceWidth,hi=std::ceil(*extrema.second/referenceWidth)*referenceWidth+referenceWidth;
        require((hi-lo)/referenceWidth<=200000,"reference range has too many bins");TH1D control(("finger"+std::to_string(i+1)+"_minus_l0_ns").c_str(),(runTitle+";t_{finger} - t_{L0} [ns];Physical events / bin").c_str(),std::llround((hi-lo)/referenceWidth),lo,hi);control.SetDirectory(nullptr);control.SetStats(false);for(double value:d)control.Fill(value);artbl::plot::setHistogramEventCount(control,d.size());write(control);
        std::ostringstream summary;summary<<std::setprecision(12)<<"finger"<<i+1<<" minus L0: N="<<d.size()<<", mean="<<control.GetMean()<<", SD="<<control.GetStdDev()<<" ns\n";std::cout<<summary.str();
        for(bool log:{false,true}){TCanvas canvas(("finger_control"+std::to_string(i)).c_str(),"Finger minus L0",1200,800);canvas.SetMargin(.13,.04,.13,.08);canvas.SetLogy(log);control.SetMinimum(log?.5:0);control.SetMaximum(std::max(1.,control.GetBinContent(control.GetMaximumBin()))*(log?3:1.3));control.Draw("HIST");const auto stem="finger"+std::to_string(i+1)+"_minus_l0"+(log?"_logy":"");for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    }
    for(unsigned s=0;s<2;++s){
        const auto stream="rayraw"+std::to_string(s+1);auto* tree=peaks.Get<TTree>((stream+"_selected_records").c_str());require(tree,"missing matched record audit");TTreeReader raw(tree);
        TTreeReaderValue<Long64_t> event(raw,"event_number"),entry(raw,"jet_entry");TTreeReaderValue<Bool_t> over(raw,"overflow");TTreeReaderValue<std::vector<UInt_t>> ch(raw,"tdc_lead_ch"),tdc(raw,"tdc_lead");
        output.cd();TTree audit((stream+"_finger_timing").c_str(),"L0-proxy reference correction and all local hit values; missing L0 rows retained with no converted values");
        Long64_t eventId=0,jetEntry=0,l0Time=-1,fingerTime[2]{};Bool_t hasL0=false,overflow=false;Double_t delta[2]{};std::vector<UInt_t> channels,counts;std::vector<Double_t> f1,f2;
        audit.Branch("event_number",&eventId);audit.Branch("jet_entry",&jetEntry);audit.Branch("l0_has_hit",&hasL0);audit.Branch("l0_timestamp_ticks",&l0Time);audit.Branch("finger_timestamp_ticks",fingerTime,"finger_timestamp_ticks[2]/L");audit.Branch("finger_minus_l0_ns",delta,"finger_minus_l0_ns[2]/D");audit.Branch("overflow",&overflow);audit.Branch("tdc_lead_ch",&channels);audit.Branch("tdc_lead",&counts);audit.Branch("finger1_minus_jet_l0_proxy_ns",&f1);audit.Branch("finger2_minus_jet_l0_proxy_ns",&f2);
        std::set<Long64_t> seen;
        while(raw.Next()){
            require(seen.insert(*entry).second&&saved.count(*event),"reused/unknown matched event");const auto& e=saved.at(*event);require(e.matched[s]&&e.jet[s]==*entry,"Jet audit does not match physics event");require(ch->size()==tdc->size(),"local TDC vector mismatch");
            eventId=*event;jetEntry=*entry;hasL0=e.l0;l0Time=e.l0?e.lr[2]:-1;overflow=*over;channels=*ch;counts=*tdc;f1.clear();f2.clear();
            for(unsigned i=0;i<2;++i){fingerTime[i]=e.lr[i];delta[i]=e.l0?double(e.lr[i]-e.lr[2])/1024.:std::numeric_limits<double>::quiet_NaN();}
            for(auto count:counts){require(count<modulus,"invalid TDC count");if(e.l0){f1.push_back(count*tick+delta[0]-fixed);f2.push_back(count*tick+delta[1]-fixed);}}
            if(e.l0)for(auto& p:planes)if(p.stream==stream){bool any=false;for(std::size_t j=0;j<channels.size();++j)if(channels[j]==p.channel){const std::array<double,3> values{counts[j]*tick,f1[j],f2[j]};for(unsigned i=0;i<3;++i){p.raw[i]->Fill(i?snapCount(counts[j]+(delta[i-1]-fixed)/tick):counts[j]);p.values[i].push_back(values[i]);}++p.hits;any=true;}p.records+=any;}
            require(audit.Fill()>0,"cannot save per-record timing audit");
        }require(raw.GetEntryStatus()==TTreeReader::kEntryBeyondEnd,"incomplete selected record reader");output.cd();write(audit);audit.SetDirectory(nullptr);
    }
    std::ofstream table(out.file("peaks.tsv"));table.exceptions(std::ios::badbit|std::ios::failbit);table<<std::setprecision(17)<<"plane\trecords_with_hits_and_l0\tleading_hits\tinternal_peak_ns\tfinger1_l0_proxy_peak_ns\tfinger2_l0_proxy_peak_ns\tinternal_stddev_ns\tfinger1_stddev_ns\tfinger2_stddev_ns\tbin_width_ns\n";
    const int centerBins=2*bins+1;const double centerExtent=(bins+.5)*binWidth;
    for(auto& p:planes){
        for(unsigned i=0;i<3;++i){auto& h=*p.raw[i];countsAxisToNs(h,tick);require(h.Integral()==p.hits,"lost raw timing entries");p.peak[i]=p.hits?h.GetBinCenter(h.GetMaximumBin()):std::numeric_limits<double>::quiet_NaN();
            artbl::plot::setHistogramEventCount(h,p.records);std::ostringstream info;info<<"Peak bin = "<<std::fixed<<std::setprecision(2)<<p.peak[i]<<" ns";artbl::plot::setHistogramFitSummary(h,info.str());output.cd();write(h);
            p.centered[i]=std::make_unique<TH1D>((p.name+"_"+tags[i]+"_peak_centered_ns").c_str(),(runTitle+";Time value - own peak [ns];Leading hits / bin").c_str(),centerBins,-centerExtent/tick,centerExtent/tick);p.centered[i]->SetDirectory(nullptr);p.centered[i]->Sumw2();for(double value:p.values[i])p.centered[i]->Fill(snapCount((value-p.peak[i])/tick));countsAxisToNs(*p.centered[i],tick);require(p.centered[i]->Integral()==p.hits,"lost centered entries");artbl::plot::setHistogramEventCount(*p.centered[i],p.records);write(*p.centered[i]);
        }
        table<<p.name<<'\t'<<p.records<<'\t'<<p.hits;for(double peak:p.peak)table<<'\t'<<peak;for(const auto& h:p.raw)table<<'\t'<<h->GetStdDev();table<<'\t'<<binWidth<<'\n';
        std::cout<<p.name<<": hits="<<p.hits<<", peaks "<<p.peak[0]<<", "<<p.peak[1]<<", "<<p.peak[2]<<" ns; SD "<<p.raw[0]->GetStdDev()<<", "<<p.raw[1]->GetStdDev()<<", "<<p.raw[2]->GetStdDev()<<" ns\n";
        for(bool centered:{false,true})for(bool log:{false,true}){const auto stem=p.name+(centered?"_finger_timing_centered":"_finger_timing")+(log?"_logy":"");TCanvas canvas(stem.c_str(),"Jet / finger L0-proxy comparison",1300,900);draw(centered?p.centered:p.raw,centered?centerView:view,log);for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    }
    for(bool centered:{false,true})for(bool log:{false,true}){const auto stem=std::string("jet_finger_timing")+(centered?"_centered":"")+(log?"_logy":"");TCanvas canvas(stem.c_str(),"Jet / finger L0-proxy comparison",1800,1250);canvas.Divide(2,2);for(std::size_t i=0;i<planes.size();++i){canvas.cd(i+1);draw(centered?planes[i].centered:planes[i].raw,centered?centerView:view,log);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    table.close();output.Close();require(!output.TestBit(TFile::kWriteError),"cannot close timing ROOT");out.publish();
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: plot_jet_finger_timing DRIFT_CONFIG.json EVENTS.root JET_TDC_PEAKS.root OUT_DIR\nProvisional LR2/L0 common-stop proxy; unknown fixed offsets retained.\n";return 0;}
    try{require(argc==5,"need DRIFT_CONFIG.json EVENTS.root JET_TDC_PEAKS.root OUT_DIR; see --help");gROOT->SetBatch(true);analyze(argv[1],argv[2],argv[3],argv[4]);}catch(const std::exception& e){std::cerr<<"plot_jet_finger_timing: "<<e.what()<<'\n';return 1;}return 0;
}
