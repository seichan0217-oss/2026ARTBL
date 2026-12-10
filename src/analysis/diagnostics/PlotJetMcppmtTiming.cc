#include "../common/HistogramLegend.h"
#include "TimestampTools.h"
#include "Timing.h"
#include "TdcBoard.h"
#include "OutputDirectory.h"
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <vector>
#include <nlohmann/json.hpp>
#include <fstream>
#include <iostream>
#include <limits>

namespace {
namespace fs=std::filesystem;
using Json=nlohmann::ordered_json;
void require(bool ok,const std::string& msg){if(!ok)throw std::runtime_error(msg);}
void write(const TObject& object){require(object.Write()>0,"cannot save "+std::string(object.GetName()));}
struct Options {unsigned ch=8;double search=50000,width=100,core=2048,view=10000,localView=11000,residualView=3000,tick=0;unsigned modulus=0;};
struct Chamber {std::string name,stream;unsigned x=0,y=0;bool hasX=false,hasY=false;};
double ns(Time ticks){return double(ticks)/ticksPerNs;}
double quantile(const std::vector<double>& sorted,double p){require(!sorted.empty(),"empty quantile sample");const double index=p*(sorted.size()-1);const auto lo=static_cast<std::size_t>(index),hi=std::min(lo+1,sorted.size()-1);return sorted[lo]+(sorted[hi]-sorted[lo])*(index-lo);}
std::pair<std::size_t,std::size_t> candidates(const std::vector<Timestamp>& mcp,Time ray,double shift,double window){
    const long double center=static_cast<long double>(ray)-shift*ticksPerNs,half=window*ticksPerNs;
    const auto low=std::lower_bound(mcp.begin(),mcp.end(),center-half,[](const auto& h,long double t){return h.time<t;});
    const auto high=std::upper_bound(low,mcp.end(),center+half,[](long double t,const auto& h){return t<h.time;});return {std::size_t(low-mcp.begin()),std::size_t(high-mcp.begin())};
}
void save1D(TH1D& h,const std::string& stem,OutputDirectory& directory){
    const double peak=h.GetBinContent(h.GetMaximumBin());
    for(bool log:{false,true}){TCanvas canvas((stem+(log?"_log":"")).c_str(),"Jet / MCP-PMT timestamp difference",1200,800);canvas.SetMargin(.14,.04,.14,.09);canvas.SetLogy(log);h.SetMinimum(log?.5:0);h.SetMaximum(std::max(1.,peak*(log?3.:1.3)));h.Draw("HIST");for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file(stem+(log?"_logy":"")+ext));}
}
void save2D(TH2D& h,const std::string& stem,double ymax,double xmax,OutputDirectory& directory){
    TCanvas canvas(stem.c_str(),"DC local TDC versus record timestamp residual",1200,900);canvas.SetMargin(.14,.20,.14,.09);canvas.SetLogz();h.GetXaxis()->SetRangeUser(0,xmax);h.GetYaxis()->SetRangeUser(-ymax,ymax);h.GetZaxis()->SetTitleOffset(1.5);h.SetMinimum(.5);h.Draw("COLZ");for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file(stem+ext));h.GetXaxis()->SetRange(0,0);h.GetYaxis()->SetRange(0,0);
}
void process(const Chamber& c,const fs::path& path,const AmaneqChannelTimes& amaneq,const Options& o,TFile& output,OutputDirectory& directory,std::ofstream& table){
    const auto& mcp=amaneq.samples[hr].at(o.ch);TimeSeries rays;rays.firstFrame=amaneq.firstFrame;readRayrawTimes(path,rays);const auto& records=rays.samples[rayraw];require(!records.empty(),"empty Jet timestamp stream");
    std::map<Long64_t,Time> recordTimes;for(const auto& r:records)require(recordTimes.emplace(r.entry,r.time).second,"duplicate Jet record entry");
    const int bins=static_cast<int>(std::ceil(2*o.search/o.width));const double half=bins*o.width/2;
    TH1D raw((c.name+"_stamp_minus_mcp_raw").c_str(),(";Jet stamp time - MCP-PMT HR"+std::to_string(o.ch)+" time [ns];Timestamp candidate pairs / bin").c_str(),bins,-half,half);raw.SetDirectory(nullptr);raw.SetStats(false);raw.Sumw2();
    std::vector<double> differences;Long64_t recordsWithCandidates=0;
    for(const auto& r:records){const auto [lo,hi]=candidates(mcp,r.time,0,o.search);recordsWithCandidates+=lo<hi;for(std::size_t i=lo;i<hi;++i){const double d=ns(r.time-mcp[i].time);raw.Fill(d);differences.push_back(d);}}
    require(!differences.empty(),"no Jet/MCP candidates in diagnostic search range");
    const double peak=raw.GetXaxis()->GetBinCenter(raw.GetMaximumBin());std::vector<double> core;for(double d:differences)if(std::abs(d-peak)<=o.core)core.push_back(d);std::sort(core.begin(),core.end());
    const double offset=quantile(core,.5);std::vector<double> centered;centered.reserve(core.size());for(double d:core)centered.push_back(d-offset);
    TH1D corrected((c.name+"_stamp_minus_mcp_corrected").c_str(),";Jet stamp time - MCP-PMT time - offset [ns];Timestamp candidate pairs / bin",bins,-half-offset,half-offset);corrected.SetDirectory(nullptr);corrected.SetStats(false);corrected.Sumw2();for(double d:differences)corrected.Fill(d-offset);
    artbl::plot::setHistogramEventCount(raw,recordsWithCandidates);artbl::plot::setHistogramEventCount(corrected,recordsWithCandidates);
    std::ostringstream info;info<<std::fixed<<std::setprecision(3)<<"Offset (core median) = "<<offset<<" ns\nCore median residual = 0 ns\nCore central 99.73% = ["<<quantile(centered,.00135)<<", "<<quantile(centered,.99865)<<"] ns";
    artbl::plot::setHistogramFitSummary(raw,info.str());artbl::plot::setHistogramFitSummary(corrected,info.str());
    output.cd();write(raw);write(corrected);write(TParameter<double>((c.name+"_offset_ns").c_str(),offset));write(TParameter<double>((c.name+"_offset_mode_bin_center_ns").c_str(),peak));write(TParameter<Long64_t>((c.name+"_offset_core_pairs").c_str(),core.size()));
    const double totalTime=o.modulus*o.tick;const int localBins=512,yBins=static_cast<int>(std::ceil(2*o.search/o.width));
    TH2D xCorrelation((c.name+"_x_tdc_vs_stamp_residual").c_str(),(";X ch"+std::to_string(c.x)+" encoded common-stop TDC [ns];Jet stamp - MCP time - offset [ns];Leading hits / bin").c_str(),localBins,0,totalTime,yBins,-half,half);
    TH2D yCorrelation((c.name+"_y_tdc_vs_stamp_residual").c_str(),(";Y ch"+std::to_string(c.y)+" encoded common-stop TDC [ns];Jet stamp - MCP time - offset [ns];Leading hits / bin").c_str(),localBins,0,totalTime,yBins,-half,half);
    for(auto* h:{&xCorrelation,&yCorrelation}){h->SetDirectory(nullptr);h->SetStats(false);h->Sumw2();}
    TFile input(path.c_str(),"READ");require(!input.IsZombie(),"cannot open Jet root");auto* tree=input.Get<TTree>("tree");require(tree,"missing Jet tree");TTreeReader reader(tree);TTreeReaderValue<std::vector<UInt_t>> channels(reader,"tdc_lead_ch"),values(reader,"tdc_lead");TTreeReaderValue<Bool_t> overflow(reader,"overflow");
    output.cd();TTree audit((c.name+"_record_candidates").c_str(),"Nearest corrected-time candidate for diagnostic use only; NOT an adopted physical-event match");
    Long64_t entry=-1,mcpEntry=-1,mcpTime=0,jetTime=0;UInt_t mcpHit=0,candidateCount=0;Bool_t hasStamp=false,hasCandidate=false,over=false;Double_t rawDt=0,residual=0;std::vector<UInt_t> leadCh,leadTdc;std::vector<Double_t> encodedStopNs;
    audit.Branch("jet_entry",&entry);audit.Branch("has_stamp",&hasStamp);audit.Branch("jet_timestamp_ticks",&jetTime);audit.Branch("mcp_entry",&mcpEntry);audit.Branch("mcp_hit_index",&mcpHit);audit.Branch("mcp_timestamp_ticks",&mcpTime);audit.Branch("has_candidate",&hasCandidate);audit.Branch("candidate_count_in_search_window",&candidateCount);audit.Branch("stamp_minus_mcp_ns",&rawDt);audit.Branch("stamp_minus_mcp_corrected_ns",&residual);audit.Branch("overflow",&over);audit.Branch("tdc_lead_ch",&leadCh);audit.Branch("tdc_lead",&leadTdc);audit.Branch("tdc_encoded_common_stop_ns",&encodedStopNs);
    Long64_t withCandidate=0,multi=0,all=0,overflowCount=0,xRecords=0,yRecords=0;
    while(reader.Next()){
        entry=reader.GetCurrentEntry();over=*overflow;overflowCount+=over;leadCh=*channels;leadTdc=*values;require(leadCh.size()==leadTdc.size(),"Jet TDC vector mismatch");encodedStopNs.clear();for(auto n:leadTdc){require(n<o.modulus,"invalid TDC count");encodedStopNs.push_back(n*o.tick);}
        hasStamp=recordTimes.count(entry);hasCandidate=false;mcpEntry=-1;mcpTime=0;mcpHit=0;jetTime=hasStamp?recordTimes.at(entry):0;candidateCount=0;rawDt=residual=std::numeric_limits<double>::quiet_NaN();
        if(hasStamp){const auto [lo,hi]=candidates(mcp,jetTime,offset,o.search);require(hi-lo<=std::numeric_limits<UInt_t>::max(),"too many MCP candidates");candidateCount=hi-lo;
            if(lo<hi){std::size_t best=lo;for(std::size_t i=lo+1;i<hi;++i)if(std::abs(ns(jetTime-mcp[i].time)-offset)<std::abs(ns(jetTime-mcp[best].time)-offset))best=i;
                hasCandidate=true;++withCandidate;multi+=candidateCount>1;mcpEntry=mcp[best].entry;mcpHit=mcp[best].hit;mcpTime=mcp[best].time;rawDt=ns(jetTime-mcpTime);residual=rawDt-offset;
                bool hasX=false,hasY=false;for(std::size_t i=0;i<leadCh.size();++i){if(leadCh[i]==c.x){xCorrelation.Fill(encodedStopNs[i],residual);hasX=true;}if(leadCh[i]==c.y){yCorrelation.Fill(encodedStopNs[i],residual);hasY=true;}}xRecords+=hasX;yRecords+=hasY;
            }
        }
        require(audit.Fill()>0,"cannot save diagnostic record");++all;
    }
    require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd&&all==tree->GetEntries(),"incomplete Jet reader");
    artbl::plot::setHistogramEventCount(xCorrelation,xRecords);artbl::plot::setHistogramEventCount(yCorrelation,yRecords);
    output.cd();write(xCorrelation);write(yCorrelation);write(audit);audit.SetDirectory(nullptr);write(TParameter<Long64_t>((c.name+"_records").c_str(),all));write(TParameter<Long64_t>((c.name+"_records_with_candidates").c_str(),withCandidate));write(TParameter<Long64_t>((c.name+"_records_with_multiple_candidates").c_str(),multi));write(TNamed((c.name+"_source_root").c_str(),fs::canonical(path).c_str()));
    table<<std::setprecision(17)<<c.name<<'\t'<<c.stream<<'\t'<<all<<'\t'<<mcp.size()<<'\t'<<differences.size()<<'\t'<<offset<<'\t'<<core.size()<<'\t'<<quantile(centered,.00135)<<'\t'<<quantile(centered,.99865)<<'\t'<<withCandidate<<'\t'<<multi<<'\t'<<overflowCount<<'\n';
    raw.GetXaxis()->SetRangeUser(offset-o.view,offset+o.view);save1D(raw,c.name+"_stamp_minus_mcp_raw",directory);corrected.GetXaxis()->SetRangeUser(-o.view,o.view);save1D(corrected,c.name+"_stamp_minus_mcp_corrected",directory);save2D(xCorrelation,c.name+"_x_tdc_vs_stamp_residual",o.residualView,o.localView,directory);save2D(yCorrelation,c.name+"_y_tdc_vs_stamp_residual",o.residualView,o.localView,directory);
    std::cout<<c.name<<": records="<<all<<", all MCP candidate pairs="<<differences.size()<<", offset="<<offset<<" ns, core central 99.73%=["<<quantile(centered,.00135)<<", "<<quantile(centered,.99865)<<"] ns; no adoption cut\n";
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: plot_jet_mcppmt_timing CONFIG.json AMANEQ.root RAYRAW1.root RAYRAW2.root OUT_DIR\nTimestamp association diagnostic only; no physical-event selection, adopted match, or absolute stop calibration.\n";return 0;}
    try{require(argc==6,"need CONFIG.json AMANEQ.root RAYRAW1.root RAYRAW2.root OUT_DIR");Json config;std::ifstream file(argv[1]);require(bool(file),"cannot open DC configuration");file>>config;const auto c=config.value("timestamp_diagnostic",Json::object());Options o;o.ch=c.value("mcppmt_hr_channel",8u);o.search=c.value("search_half_width_ns",50000.);o.width=c.value("dt_bin_width_ns",100.);o.core=c.value("offset_core_half_width_ns",2048.);o.view=c.value("plot_half_width_ns",10000.);o.localView=c.value("local_tdc_plot_max_ns",11000.);o.residualView=c.value("local_residual_plot_half_width_ns",3000.);o.tick=config.at("tdc").at("nominal_tick_ns");o.modulus=config.at("tdc").at("count_modulus");
        for(double v:{o.search,o.width,o.core,o.view,o.localView,o.residualView,o.tick})require(std::isfinite(v)&&v>0,"invalid timing setting");
        require(o.ch<128&&o.modulus==32768&&o.search<=1e9&&std::ceil(2*o.search/o.width)<=10000,"invalid channel/modulus or too many timing bins");
        std::map<std::string,Chamber> chambers;for(const auto& plane:config.at("planes")){const auto name=plane.at("chamber").get<std::string>();auto& p=chambers[name];p.name=name;const auto stream=plane.at("stream").get<std::string>();require(p.stream.empty()||p.stream==stream,"X/Y stream differs");p.stream=stream;const auto axis=plane.at("coordinate").get<std::string>();const unsigned ch=plane.at("channel");require(ch<128,"invalid DC channel");if(axis=="x"){require(!p.hasX,"duplicate X");p.x=ch;p.hasX=true;}else if(axis=="y"){require(!p.hasY,"duplicate Y");p.y=ch;p.hasY=true;}else throw std::runtime_error("invalid coordinate");}
        require(chambers.size()==2,"need two chambers");for(const auto& [name,p]:chambers){(void)name;require(p.hasX&&p.hasY&&p.x!=p.y&&(p.stream=="rayraw1"||p.stream=="rayraw2"),"invalid chamber config");}
        AmaneqChannelSelection selection;selection[hr]=AmaneqBoardChannels{TdcBoard::parse("hr").fem,{o.ch}};const auto mcp=readAmaneqChannels(argv[2],selection,true);require(mcp.firstFrame&&!mcp.samples[hr].at(o.ch).empty(),"no MCP leading timestamps");
        gROOT->SetBatch(true);gStyle->SetPalette(kViridis);OutputDirectory directory(argv[5],true);TFile output(directory.file("jet_mcppmt_timing.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create timing ROOT");write(TNamed("configuration_json",config.dump(2).c_str()));write(TNamed("amaneq_root",fs::canonical(argv[2]).c_str()));write(TParameter<double>("nominal_local_tdc_tick_ns",o.tick));write(TParameter<Long64_t>("global_stamp_tick_ns",rayrawTickNs));write(TParameter<double>("search_half_width_ns",o.search));write(TParameter<double>("offset_core_half_width_ns",o.core));
        write(TNamed("definition","All HR8 leading hits, no LR/finger/veto selection. Unwrap Jet24-bit stamp with shared timing reader relative to AMANEQ epoch. Offset from median of all-pair dt samples within configured core around maximum raw-dt bin. Corrected dt=Jet stamp - MCP time - offset. Broad search/core are diagnostic settings, not physical-event adoption cuts. Per-record audit includes nearest corrected-time candidate with reuse allowed; do not interpret as accepted match. Local TDC arrays stay encoded common-stop values times nominal tick; no direct stamp-minus-local-TDC subtraction or absolute hit-time reconstruction, since stamp/stop offset and fine timing are uncalibrated. No position reconstruction."));
        std::ofstream table(directory.file("offsets.tsv"));table.exceptions(std::ios::badbit|std::ios::failbit);table<<"chamber\tstream\tjet_records\tmcp_leading_hits\tall_timestamp_pairs\toffset_subtracted_ns\tcore_pairs\tcore_q00135_ns\tcore_q99865_ns\trecords_with_candidates\trecords_with_multiple_candidates\toverflow_records\n";
        for(const auto& [name,p]:chambers){(void)name;process(p,argv[p.stream=="rayraw1"?3:4],mcp,o,output,directory,table);}table.close();output.Close();require(!output.TestBit(TFile::kWriteError),"cannot close timing ROOT");directory.publish();
    }catch(const std::exception& e){std::cerr<<"plot_jet_mcppmt_timing: "<<e.what()<<'\n';return 1;}return 0;
}
