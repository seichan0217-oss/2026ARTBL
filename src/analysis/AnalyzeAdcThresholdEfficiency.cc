#include "common/HistogramLegend.h"
#include "OutputDirectory.h"
#include <TFile.h>
#include <TH1D.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <array>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>

namespace {
namespace fs=std::filesystem;
using Pair=std::pair<unsigned,unsigned>;
const std::array<Pair,2> pairs{{{1,2},{5,6}}};
void require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
template<class T>T parameter(TFile& f,const std::string& name){auto* p=f.Get<TParameter<T>>(name.c_str());require(p,"missing "+name);return p->GetVal();}
std::string named(TFile& f,const char* name){auto* p=f.Get<TNamed>(name);require(p,"missing "+std::string(name));return p->GetTitle();}
std::string suffix(Pair p){return "_ch"+std::to_string(p.first)+"_ch"+std::to_string(p.second);}
void write(const TObject& object){require(object.Write()>0,"cannot save "+std::string(object.GetName()));}
double number(const char* s){std::size_t used=0;double v=std::stod(s,&used);require(used==std::string(s).size()&&std::isfinite(v),"expected finite number");return v;}
struct Sample {Long64_t entry,event;double q1,q2;};
struct Data {double p1=0,p2=0,scale=0,threshold=0;std::vector<Sample> ped,beam;};
using Inputs=std::map<Pair,Data>;
double sum(const Sample& row,const Data& d){return (row.q1-d.p1)+d.scale*(row.q2-d.p2);}

// Paired pedestal charges must come from the same original waveform entry.
// Read only the saved P, C and pedestal values; no fit/normalization result is used.
void pedestal(TFile& reference,Inputs& data){
    for(auto p:pairs){auto& d=data[p];d.p1=parameter<double>(reference,"pedestal_peak_ch"+std::to_string(p.first));d.p2=parameter<double>(reference,"pedestal_peak_ch"+std::to_string(p.second));d.scale=parameter<double>(reference,"scale_C"+suffix(p));
        require(std::isfinite(d.p1)&&std::isfinite(d.p2)&&std::isfinite(d.scale)&&d.scale>0,"invalid fixed calibration");}
    auto* tree=reference.Get<TTree>("adc_baseline_pair_values");require(tree,"missing saved paired pedestal samples");
    TTreeReader reader(tree);TTreeReaderValue<Int_t> kind(reader,"input_kind");TTreeReaderValue<UInt_t> a(reader,"first_ch"),b(reader,"second_ch");
    TTreeReaderValue<Long64_t> entry(reader,"source_entry"),event(reader,"physics_event_number");TTreeReaderValue<Double_t> q1(reader,"Q1"),q2(reader,"Q2");
    std::map<Pair,Long64_t> last;
    while(reader.Next()){
        if(*kind!=1)continue;
        const Pair p{*a,*b};if(!data.count(p))continue;
        auto& d=data.at(p);require(*entry>=0&&(d.ped.empty()||*entry>last[p])&&std::isfinite(*q1)&&std::isfinite(*q2),"invalid/duplicate pedestal pair");
        d.ped.push_back({*entry,*event,*q1,*q2});last[p]=*entry;
    }
    require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd,"cannot read pedestal pairs");
    for(auto& [p,d]:data)require(!d.ped.empty(),"empty pedestal pair "+suffix(p));
}

// Invalid/missing ADC pairs are omitted from the numerator, never the denominator.
void beam(TFile& input,TFile& reference,Inputs& data){
    require(named(input,"input_source")=="physics","threshold efficiency needs selected physical-event baseline values");
    require(parameter<int>(input,"sum_points")==parameter<int>(reference,"sum_points")&&parameter<double>(input,"adc_sample_rate_mhz")==parameter<double>(reference,"adc_sample_rate_mhz"),"sample count/rate differs from fixed pedestal");
    for(unsigned ch:{1,2,5,6})for(const auto* bound:{"sample_first_index_ch","sample_last_index_ch"}){
        const auto key=std::string(bound)+std::to_string(ch);require(parameter<Long64_t>(input,key)==parameter<Long64_t>(reference,key),"sample-index window differs: "+key);
    }
    auto* tree=input.Get<TTree>("adc_baseline_values");require(tree,"missing per-event baseline values");
    TTreeReader reader(tree);TTreeReaderValue<Long64_t> entry(reader,"source_entry"),event(reader,"physics_event_number");
    TTreeReaderValue<UInt_t> ch(reader,"channel");TTreeReaderValue<Int_t> q(reader,"baseline_minus_minimum_adc");
    Long64_t current=-1,currentEvent=-1;std::array<bool,32> present{};std::array<int,32> charge{};
    const auto flush=[&](){if(current<0)return;for(auto& [p,d]:data)if(present[p.first]&&present[p.second])d.beam.push_back({current,currentEvent,double(charge[p.first]),double(charge[p.second])});};
    while(reader.Next()){
        require(*entry>=0&&*entry>=current&&*ch<32,"unordered/invalid baseline audit");
        if(*entry!=current){flush();present.fill(false);current=*entry;currentEvent=*event;}
        require(*event==currentEvent&&!present[*ch],"duplicate/inconsistent baseline event");present[*ch]=true;charge[*ch]=*q;
    }
    require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd,"cannot read beam baseline values");flush();
}
std::unique_ptr<TH1D> spectrum(const std::string& name,const std::vector<Sample>& rows,const Data& d,double width,double low,double high,bool signal=false){
    const double n=std::round((high-low)/width);require(n>=1&&n<=1000000,"histogram range too large");
    auto h=std::make_unique<TH1D>(name.c_str(),";Scaled pedestal-subtracted ADC sum [counts];Events / bin",int(n),low,high);h->SetDirectory(nullptr);h->SetStats(false);h->Sumw2();
    for(const auto& row:rows){const double x=sum(row,d);require(std::isfinite(x),"nonfinite corrected sum");if(!signal||x>d.threshold)h->Fill(x);}
    require(h->Integral()==h->GetEntries(),"histogram overflow");return h;
}
std::pair<double,double> range(const Data& d,double width,bool includeBeam){
    double low=0,high=0;for(const auto& row:d.ped){const double x=sum(row,d);require(std::isfinite(x),"nonfinite pedestal sum");low=std::min(low,x);high=std::max(high,x);}
    if(includeBeam)for(const auto& row:d.beam){const double x=sum(row,d);require(std::isfinite(x),"nonfinite beam sum");low=std::min(low,x);high=std::max(high,x);}
    return {std::floor(low/width)*width,(std::floor(high/width)+1)*width};
}
// Both y-axis views share the same saved bins, threshold and statistics.
void renderPlots(TH1D& pedestalHist,TH1D& beamHist,TH1D& signalHist,
                 const std::string& run,const std::string& pedestalRun,Pair pair,
                 double threshold,OutputDirectory& directory){
    const auto tag=suffix(pair);
    const double pedestalPeak=pedestalHist.GetBinContent(pedestalHist.GetMaximumBin());
    const double beamPeak=beamHist.GetBinContent(beamHist.GetMaximumBin());
    for(bool logarithmic:{true,false}){
        const double minimum=logarithmic?.5:0;
        const double headroom=logarithmic?3.:1.3;
        const auto stem="adc_threshold"+tag+(logarithmic?"":"_linear");
        TCanvas canvas(("threshold"+tag+(logarithmic?"_log":"_linear")).c_str(),"ADC threshold efficiency",1500,700);canvas.Divide(2,1);
        canvas.cd(1);gPad->SetMargin(.14,.04,.14,.08);gPad->SetLogy(logarithmic);
        pedestalHist.SetTitle(("Run "+pedestalRun+";Scaled pedestal-subtracted ADC sum [counts];Pedestal events / bin").c_str());
        pedestalHist.SetMinimum(minimum);pedestalHist.SetMaximum(std::max(1.,pedestalPeak*headroom));pedestalHist.Draw("HIST");
        TLine cut(threshold,minimum,threshold,pedestalHist.GetMaximum());cut.SetLineColor(kRed+1);cut.SetLineStyle(2);cut.DrawClone();
        TLegend leg(.50,.68,.94,.87);leg.AddEntry(&cut,("Threshold = "+artbl::plot::number(threshold)).c_str(),"l");leg.Draw();
        canvas.cd(2);gPad->SetMargin(.14,.04,.14,.08);gPad->SetLogy(logarithmic);
        beamHist.SetTitle(("Run "+run+";Scaled pedestal-subtracted ADC sum [counts];Physical events / bin").c_str());
        beamHist.SetMinimum(minimum);beamHist.SetMaximum(std::max(1.,beamPeak*headroom));beamHist.Draw("HIST");
        signalHist.SetLineColor(kGreen+2);signalHist.Draw("HIST SAME");
        TLine beamCut(threshold,minimum,threshold,beamHist.GetMaximum());beamCut.SetLineColor(kRed+1);beamCut.SetLineStyle(2);beamCut.DrawClone();
        TLegend result(.48,.64,.94,.87);result.AddEntry(&beamHist,"Valid physical pairs","l");result.AddEntry(&signalHist,"Q_{sum} > threshold","l");result.Draw();
        for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file(stem+ext));
    }
}
void renderSavedPlots(const fs::path& source,const fs::path& destination){
    TFile input(source.c_str(),"READ");require(!input.IsZombie(),"cannot open saved threshold ROOT");
    require(named(input,"efficiency_method")=="pedestal_quantile_threshold","unexpected saved efficiency method");
    const auto run=named(input,"run"),pedestalRun=named(input,"pedestal_run");
    const auto total=parameter<Long64_t>(input,"physics_events");require(total>0,"invalid saved denominator");
    OutputDirectory directory(destination,true);
    for(auto pair:pairs){
        const auto tag=suffix(pair);
        auto* ped=input.Get<TH1D>(("H_pedestal_threshold"+tag).c_str());
        auto* beam=input.Get<TH1D>(("H_beam"+tag).c_str());auto* signal=input.Get<TH1D>(("H_signal"+tag).c_str());
        require(ped&&beam&&signal,"missing saved histograms "+tag);
        const double threshold=parameter<double>(input,"threshold_adc"+tag);require(std::isfinite(threshold),"invalid saved threshold");
        renderPlots(*ped,*beam,*signal,run,pedestalRun,pair,threshold,directory);
    }
    directory.publish();
}
void analyze(const fs::path& refPath,const fs::path& beamPath,const fs::path& destination,double quantile,double pedestalWidth,double width,bool plots){
    TFile reference(refPath.c_str(),"READ"),input(beamPath.c_str(),"READ");require(!reference.IsZombie()&&!input.IsZombie(),"cannot open fixed reference or selected baseline ROOT");
    Inputs data;pedestal(reference,data);beam(input,reference,data);
    const Long64_t total=parameter<Long64_t>(input,"physics_events");require(total>0,"no physical-event denominator");
    OutputDirectory directory(destination,true);TFile output(directory.file("adc_threshold_efficiency.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create threshold output");
    const auto run=named(input,"run");write(TNamed("run",run.c_str()));write(TNamed("pedestal_run",named(reference,"pedestal_run").c_str()));write(TNamed("calibration_run",named(reference,"calibration_run").c_str()));
    write(TNamed("efficiency_method","pedestal_quantile_threshold"));write(TNamed("fixed_calibration_root",fs::canonical(refPath).c_str()));write(TNamed("beam_root",fs::canonical(beamPath).c_str()));
    write(TNamed("definition","Same-entry Qsum=(Q1-P1)+C*(Q2-P2), fixed saved P/C and pedestal1173 samples. Threshold=upper edge of first zero-anchored pedestal bin reaching the full-distribution CDF quantile (negative side included). Signal=strictly Qsum>threshold. Denominator=ALL physical coincidence events including unavailable ADC. No fit, normalization, or pedestal subtraction."));
    write(TNamed("statistical_error_definition","Binomial 1-sigma error conditional on fixed pedestal threshold, P and C. Finite calibration/quantile uncertainty is not included."));
    write(TParameter<Long64_t>("physics_events",total));write(TParameter<double>("pedestal_quantile",quantile));write(TParameter<double>("pedestal_bin_width",pedestalWidth));write(TParameter<double>("plot_bin_width",width));
    for(const auto* key:{"sum_points","adc_sample_rate_mhz"})write(*reference.Get(key));
    for(unsigned ch:{1,2,5,6}){write(TParameter<double>(("pedestal_peak_ch"+std::to_string(ch)).c_str(),parameter<double>(reference,"pedestal_peak_ch"+std::to_string(ch))));for(const auto* bound:{"sample_first_index_ch","sample_last_index_ch"})write(*reference.Get((std::string(bound)+std::to_string(ch)).c_str()));}
    std::ofstream efficiency(directory.file("efficiency.tsv")),table(directory.file("thresholds.tsv"));efficiency.exceptions(std::ios::badbit|std::ios::failbit);table.exceptions(std::ios::badbit|std::ios::failbit);
    efficiency<<std::setprecision(17)<<"board\tchannel\tmatched_events\treference_events\tefficiency_percent\n";
    table<<std::setprecision(17)<<"first_ch\tsecond_ch\tscale_C\tpedestal_events\tquantile\tthreshold_adc\tpedestal_cdf_at_threshold\tpedestal_above_threshold\tvalid_beam_pairs\tsignal_events\tphysics_events\tefficiency_percent\tstat_error_percent\n";
    TTree audit("adc_threshold_values","Per physical pair; signal iff Q_sum > threshold");UInt_t first=0,second=0;Long64_t entry=0,event=0;Double_t qsum=0;Bool_t signal=false;
    audit.Branch("first_ch",&first);audit.Branch("second_ch",&second);audit.Branch("source_entry",&entry);audit.Branch("physics_event_number",&event);audit.Branch("Q_sum",&qsum);audit.Branch("signal",&signal);
    int detector=0;
    for(auto p:pairs){++detector;auto& d=data.at(p);const auto tag=suffix(p);require(d.beam.size()<=static_cast<std::size_t>(total),"pairs exceed denominator");
        const auto [pedLow,pedHigh]=range(d,pedestalWidth,false);auto thresholdHist=spectrum("H_pedestal_threshold"+tag,d.ped,d,pedestalWidth,pedLow,pedHigh);
        double cumulative=0;int bin=0;for(bin=1;bin<=thresholdHist->GetNbinsX();++bin){cumulative+=thresholdHist->GetBinContent(bin);if(cumulative>=quantile*d.ped.size())break;}
        require(bin<=thresholdHist->GetNbinsX(),"quantile outside pedestal histogram");d.threshold=thresholdHist->GetXaxis()->GetBinUpEdge(bin);
        Long64_t pedAbove=0;for(const auto& row:d.ped)pedAbove+=sum(row,d)>d.threshold;
        const double cdf=1.-double(pedAbove)/d.ped.size();require(cdf+1e-14>=quantile,"threshold CDF below requested quantile");
        const auto [low,high]=range(d,width,true);auto hBeam=spectrum("H_beam"+tag,d.beam,d,width,low,high);auto hPed=spectrum("H_ped"+tag,d.ped,d,width,low,high);auto hSignal=spectrum("H_signal"+tag,d.beam,d,width,low,high,true);
        const Long64_t count=static_cast<Long64_t>(hSignal->GetEntries());const double eff=double(count)/total,err=std::sqrt(eff*(1-eff)/total);
        std::ostringstream pedSummary;pedSummary<<std::fixed<<std::setprecision(3)<<"Target CDF = "<<100*quantile<<" %\nActual CDF = "<<100*cdf<<" %";
        artbl::plot::setHistogramFitSummary(*thresholdHist,pedSummary.str());
        std::ostringstream beamSummary;beamSummary<<std::fixed<<std::setprecision(3)<<"All physics events = "<<total<<"\nEfficiency = "<<100*eff<<" #pm "<<100*err<<" %";
        artbl::plot::setHistogramFitSummary(*hSignal,beamSummary.str());
        output.cd();for(auto* h:{thresholdHist.get(),hBeam.get(),hPed.get(),hSignal.get()})write(*h);
        write(TParameter<double>(("threshold_adc"+tag).c_str(),d.threshold));write(TParameter<double>(("scale_C"+tag).c_str(),d.scale));write(TParameter<double>(("pedestal_cdf_at_threshold"+tag).c_str(),cdf));
        write(TParameter<Long64_t>(("signal_events"+tag).c_str(),count));write(TParameter<Long64_t>(("valid_beam_pairs"+tag).c_str(),d.beam.size()));write(TParameter<Long64_t>(("pedestal_events"+tag).c_str(),d.ped.size()));
        write(TParameter<double>(("efficiency_percent"+tag).c_str(),100*eff));write(TParameter<double>(("stat_error_percent"+tag).c_str(),100*err));
        efficiency<<"ac\t"<<detector<<'\t'<<count<<'\t'<<total<<'\t'<<100*eff<<'\n';
        table<<p.first<<'\t'<<p.second<<'\t'<<d.scale<<'\t'<<d.ped.size()<<'\t'<<quantile<<'\t'<<d.threshold<<'\t'<<cdf<<'\t'<<pedAbove<<'\t'<<d.beam.size()<<'\t'<<count<<'\t'<<total<<'\t'<<100*eff<<'\t'<<100*err<<'\n';
        first=p.first;second=p.second;for(const auto& row:d.beam){entry=row.entry;event=row.event;qsum=sum(row,d);signal=qsum>d.threshold;require(audit.Fill()>0,"cannot save threshold audit");}
        std::cout<<tag<<": threshold="<<d.threshold<<", pedestal CDF="<<cdf<<", signal="<<count<<'/'<<total<<", efficiency="<<100*eff<<" +/- "<<100*err<<" %\n";
        if(plots)renderPlots(*thresholdHist,*hBeam,*hSignal,run,named(reference,"pedestal_run"),p,d.threshold,directory);
    }
    output.cd();write(audit);audit.SetDirectory(nullptr);efficiency.close();table.close();output.Close();require(!output.TestBit(TFile::kWriteError),"cannot close threshold output");directory.publish();
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: analyze_adc_threshold_efficiency FIXED_PAIRS.root SELECTED_BASELINE.root OUT_DIR [--quantile 0.99865] [--pedestal-bin-width 2] [--bin-width 2] [--no-plots]\n       analyze_adc_threshold_efficiency --plots-only SAVED_THRESHOLD.root OUT_DIR\n";return 0;}
    try{if(argc>=2&&std::string(argv[1])=="--plots-only"){require(argc==4,"--plots-only needs SAVED_THRESHOLD.root OUT_DIR");gROOT->SetBatch(true);renderSavedPlots(argv[2],argv[3]);return 0;}
        require(argc>=4,"need FIXED_PAIRS.root SELECTED_BASELINE.root OUT_DIR; see --help");double quantile=.99865,pedestalWidth=2,width=2;bool plots=true;
        for(int i=4;i<argc;++i){const std::string flag=argv[i];if(flag=="--no-plots"){plots=false;continue;}require(i+1<argc,"missing value for "+flag);const double value=number(argv[++i]);if(flag=="--quantile")quantile=value;else if(flag=="--pedestal-bin-width")pedestalWidth=value;else if(flag=="--bin-width")width=value;else throw std::runtime_error("unknown option "+flag);}
        if(const auto& format=artbl::plot::histogramOptions();format.binWidth&&format.match.empty())width=*format.binWidth;
        require(quantile>0&&quantile<1&&pedestalWidth>0&&width>0,"invalid quantile/bin width");gROOT->SetBatch(true);analyze(argv[1],argv[2],argv[3],quantile,pedestalWidth,width,plots);
    }catch(const std::exception& e){std::cerr<<"analyze_adc_threshold_efficiency: "<<e.what()<<'\n';return 1;}return 0;
}
