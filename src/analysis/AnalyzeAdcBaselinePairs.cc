#include "AdcPeakFit.h"
#include "common/HistogramLegend.h"
#include "OutputDirectory.h"
#include <TFile.h>
#include <TDirectory.h>
#include <Math/MinimizerOptions.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TKey.h>
#include <regex>
#include <array>
#include <fstream>
#include <iostream>
#include <map>
#include <set>

namespace {
namespace fs=std::filesystem;
using Pair=std::pair<unsigned,unsigned>;
void require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
void write(const TObject& object){require(object.Write()>0,"cannot save "+std::string(object.GetName()));}
std::string named(TFile& file,const char* key){auto* value=file.Get<TNamed>(key);require(value,"missing metadata "+std::string(key));return value->GetTitle();}
template<class T>T parameter(TFile& file,const std::string& key){auto* value=file.Get<TParameter<T>>(key.c_str());require(value,"missing metadata "+key);return value->GetVal();}
std::string suffix(Pair pair){return "_ch"+std::to_string(pair.first)+"_ch"+std::to_string(pair.second);}
struct Options {
    fs::path pedestal,calibration,beam,unselected,output,fixedCalibration;
    std::vector<Pair> pairs{{1,2},{5,6}};
    AdcFitRange signalRange{50,600};
    std::map<unsigned,AdcFitRange> signalRanges;
    std::optional<AdcFitRange> normalizationRange;
    std::map<Pair,AdcFitRange> normalizationRanges;
    double binWidth=2;
    bool plots=true;
};
double number(const char* arg){std::size_t n=0;const std::string s(arg);const double x=std::stod(s,&n);require(n==s.size()&&std::isfinite(x),"expected finite number");return x;}
unsigned channel(const char* arg){const double x=number(arg);require(x>=0&&x<32&&x==std::floor(x),"invalid ADC channel");return static_cast<unsigned>(x);}
Options parse(int argc,char** argv){
    Options o;o.pedestal=argv[1];o.calibration=argv[2];o.beam=argv[3];o.unselected=argv[4];o.output=argv[5];bool customPairs=false;
    for(int i=6;i<argc;++i){const std::string flag(argv[i]);
        if(flag=="--no-plots"){o.plots=false;continue;}
        const auto need=[&](int n){require(i+n<argc,"missing values for "+flag);};
        if(flag=="--pair"){
            need(2);const unsigned a=channel(argv[++i]),b=channel(argv[++i]);require(a!=b,"pair needs distinct channels");
            if(!customPairs){o.pairs.clear();customPairs=true;}o.pairs.emplace_back(a,b);
        }else if(flag=="--bin-width"){need(1);o.binWidth=number(argv[++i]);}
        else if(flag=="--fixed-calibration"){need(1);o.fixedCalibration=argv[++i];}
        else if(flag=="--signal-fit-range"||flag=="--signal-range"||flag=="--normalization-fit-range"||flag=="--normalization-range"){
            const bool perChannel=flag=="--signal-range",perPair=flag=="--normalization-range";
            need(2+(perChannel?1:perPair?2:0));unsigned ch=0;Pair pair{};
            if(perChannel)ch=channel(argv[++i]);
            if(perPair){pair.first=channel(argv[++i]);pair.second=channel(argv[++i]);}
            const double low=number(argv[++i]),high=number(argv[++i]);require(low<high,"fit range must increase");
            if(flag.find("signal")!=std::string::npos){require(low>=0,"Poisson-Gamma fit range must be nonnegative");if(perChannel)require(o.signalRanges.emplace(ch,AdcFitRange{low,high}).second,"duplicate signal range");else o.signalRange={low,high};}
            else if(perPair)require(o.normalizationRanges.emplace(pair,AdcFitRange{low,high}).second,"duplicate normalization range");else o.normalizationRange=AdcFitRange{low,high};
        }else throw std::runtime_error("unknown option "+flag);
    }
    const auto& formatting=artbl::plot::histogramOptions();
    if(formatting.binWidth&&formatting.match.empty())o.binWidth=*formatting.binWidth;
    require(o.binWidth>0&&std::set<Pair>(o.pairs.begin(),o.pairs.end()).size()==o.pairs.size(),"invalid bin width or duplicate pairs");return o;
}
struct Event {Long64_t entry,event;int first,second;};
struct Paired {std::vector<Event> values;Long64_t firstOnly=0,secondOnly=0;};
struct Input {
    TFile file;
    std::string run,source;
    int points;
    double rate;
    std::map<Pair,Paired> pairs;
    std::map<unsigned,TH1D*> histograms;
    Input(const fs::path& path,const char* expected,const std::vector<Pair>& requested):file(path.c_str(),"READ"){
        require(!file.IsZombie(),"cannot open "+path.string());run=named(file,"run");source=named(file,"input_source");require(source==expected,"unexpected baseline source in "+path.string());
        points=parameter<int>(file,"sum_points");rate=parameter<double>(file,"adc_sample_rate_mhz");
        std::set<unsigned> channels;
        for(auto pair:requested){pairs.emplace(pair,Paired{});channels.insert(pair.first);channels.insert(pair.second);}
        for(auto ch:channels){auto* h=file.Get<TH1D>(("adc_baseline_subtracted_ch"+std::to_string(ch)).c_str());require(h&&h->GetEntries()>0,"missing/empty baseline histogram ch"+std::to_string(ch));histograms.emplace(ch,h);}
        auto* tree=file.Get<TTree>("adc_baseline_values");require(tree,"missing per-event baseline values");
        for(const auto* key:{"source_entry","physics_event_number","channel","baseline_minus_minimum_adc"})require(tree->GetBranch(key),"missing audit branch "+std::string(key));
        TTreeReader reader(tree);TTreeReaderValue<Long64_t> entry(reader,"source_entry"),event(reader,"physics_event_number");
        TTreeReaderValue<UInt_t> ch(reader,"channel");TTreeReaderValue<Int_t> q(reader,"baseline_minus_minimum_adc");
        Long64_t current=-1,currentEvent=-1;std::array<int,32> charge{};std::array<bool,32> present{};std::map<unsigned,Long64_t> counts;
        const auto flush=[&](){if(current<0)return;for(auto& [pair,data]:pairs){const auto a=pair.first,b=pair.second;if(present[a]&&present[b])data.values.push_back({current,currentEvent,charge[a],charge[b]});else{data.firstOnly+=present[a];data.secondOnly+=present[b];}}};
        while(reader.Next()){
            require(*entry>=0&&*entry>=current&&*ch<32,"baseline audit must have ordered nonnegative entries and valid channels");
            if(*entry!=current){flush();present.fill(false);current=*entry;currentEvent=*event;}
            require(*event==currentEvent&&!present[*ch],"inconsistent event identity or duplicate entry/channel");present[*ch]=true;charge[*ch]=*q;
            require(std::abs(static_cast<double>(*q))<=1023.*points,"invalid baseline ADC value");++counts[*ch];
        }
        require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd,"cannot read baseline audit rows");flush();
        for(auto ch:channels)require(histograms.at(ch)->GetEntries()==counts[ch],"baseline histogram/audit count differs");
    }
};
void compatible(Input& reference,Input& other){
    require(reference.points==other.points&&reference.rate==other.rate,"baseline sample count/rate mismatch");
    for(const auto& [ch,h]:reference.histograms){(void)h;for(const auto* bound:{"sample_first_index_ch","sample_last_index_ch"}){
        const auto key=std::string(bound)+std::to_string(ch);require(parameter<Long64_t>(reference.file,key)==parameter<Long64_t>(other.file,key),"baseline sample-index window differs: "+key);
    }}
}
// ROOT status 1 means a positive-definite covariance repair, not a failed minimum.
// This analysis uses only the mode as a fixed coefficient, never the parameter errors.
bool usablePeakMinimum(const AdcComponentFit& fit){
    return fit.result&&fit.result->IsValid()&&fit.result->CovMatrixStatus()>=2&&
        (fit.result->Status()==0||(fit.result->Status()==1&&fit.result->CovMatrixStatus()==2));
}
struct PreciseFitOptions {
    int calls=ROOT::Math::MinimizerOptions::DefaultMaxFunctionCalls(),iterations=ROOT::Math::MinimizerOptions::DefaultMaxIterations(),strategy=ROOT::Math::MinimizerOptions::DefaultStrategy();
    PreciseFitOptions(){ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(200000);ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(200000);ROOT::Math::MinimizerOptions::SetDefaultStrategy(2);}
    ~PreciseFitOptions(){ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(calls);ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(iterations);ROOT::Math::MinimizerOptions::SetDefaultStrategy(strategy);}
};
struct Calibration {double pedestal=0,signal=0,delta=0;AdcFitRange range;std::unique_ptr<TH1D> normalized,shifted;AdcComponentFit fit;};
std::unique_ptr<TH1D> clone(const TH1D& source,const std::string& name){auto h=std::unique_ptr<TH1D>(static_cast<TH1D*>(source.Clone(name.c_str())));h->SetDirectory(nullptr);h->GetListOfFunctions()->Clear();h->GetXaxis()->SetRange(0,0);h->SetStats(false);return h;}
std::unique_ptr<TH1D> shifted(const TH1D& source,double offset,const std::string& name){
    auto h=std::make_unique<TH1D>(name.c_str(),";Q - pedestal peak [ADC counts];Events / bin",source.GetNbinsX(),source.GetXaxis()->GetXmin()-offset,source.GetXaxis()->GetXmax()-offset);h->SetDirectory(nullptr);h->SetStats(false);
    for(int b=0;b<=source.GetNbinsX()+1;++b){require(source.GetBinWidth(b)==source.GetBinWidth(1),"baseline requires uniform bins");h->SetBinContent(b,source.GetBinContent(b));h->SetBinError(b,source.GetBinError(b));}
    h->ResetStats();h->SetEntries(source.GetEntries());return h;
}
struct Result {
    Pair pair;double scale=0,removed=0,remaining=0;
    AdcFitRange normalizationRange;
    AdcTemplateFit fit;
    std::unique_ptr<TH1D> beam,pedestal,unselected,model,signal,clipped;
};
double sum(const Event& event,const Calibration& a,const Calibration& b,double scale){return (event.first-a.pedestal)+scale*(event.second-b.pedestal);}
std::unique_ptr<TH1D> spectrum(const std::string& name,int bins,double low,double high,const std::vector<Event>& data,const Calibration& a,const Calibration& b,double scale){
    auto h=std::make_unique<TH1D>(name.c_str(),";Scaled pedestal-subtracted ADC sum [counts];Events / bin",bins,low,high);h->SetDirectory(nullptr);h->SetStats(false);h->Sumw2();for(const auto& event:data)h->Fill(sum(event,a,b,scale));return h;
}
// Compare individual charges for exactly the physical-event pairs used in H_beam.
// The stored calibration is reused; this export does not refit or subtract pedestal counts.
void exportPairAlignment(TFile& source,const fs::path& sourcePath,OutputDirectory& directory,bool plots){
    TDirectory::TContext restore;
    struct Samples {double p1=0,p2=0,scale=0;Long64_t lastEntry=-1;std::vector<std::array<double,3>> values;};
    std::map<Pair,Samples> paired;
    auto* tree=source.Get<TTree>("adc_baseline_pair_values");require(tree,"missing saved ADC pair values");
    for(const auto* key:{"input_kind","source_entry","first_ch","second_ch","Q1","Q2"})require(tree->GetBranch(key),"missing pair branch "+std::string(key));
    {
        TTreeReader reader(tree);TTreeReaderValue<Int_t> kind(reader,"input_kind");TTreeReaderValue<Long64_t> entry(reader,"source_entry");
        TTreeReaderValue<UInt_t> first(reader,"first_ch"),second(reader,"second_ch");TTreeReaderValue<Double_t> q1(reader,"Q1"),q2(reader,"Q2");
        while(reader.Next()){
            require(*kind>=0&&*kind<=2,"invalid ADC pair input kind");if(*kind!=0)continue;
            require(*first<32&&*second<32&&*first!=*second&&*entry>=0&&std::isfinite(*q1)&&std::isfinite(*q2),"invalid saved ADC pair");
            const Pair pair{*first,*second};auto& data=paired[pair];
            if(data.values.empty()){
                data.p1=parameter<double>(source,"pedestal_peak_ch"+std::to_string(*first));data.p2=parameter<double>(source,"pedestal_peak_ch"+std::to_string(*second));data.scale=parameter<double>(source,"scale_C"+suffix(pair));
                require(std::isfinite(data.p1)&&std::isfinite(data.p2)&&std::isfinite(data.scale)&&data.scale>0,"invalid saved ADC pair calibration");
            }
            require(*entry>data.lastEntry,"duplicate/unordered physical pair entry");data.lastEntry=*entry;
            const double a=*q1-data.p1,b=*q2-data.p2,c=data.scale*b;require(std::isfinite(a)&&std::isfinite(b)&&std::isfinite(c),"nonfinite aligned ADC charge");
            data.values.push_back({a,b,c});
        }
        require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd,"cannot read saved pair values");
    }
    require(!paired.empty(),"no physical pair values for alignment");
    TFile output(directory.file("adc_pair_alignment.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create ADC alignment ROOT");
    const auto run=named(source,"run");write(TNamed("run",run.c_str()));write(TNamed("source_result_root",fs::absolute(sourcePath).c_str()));
    write(TNamed("definition","Same selected physical entries as H_beam; reference=Q1-P1, partner_before=Q2-P2, partner_scaled=C*(Q2-P2); same counts and common binning; raw event counts, no vertical normalization or pedestal-event subtraction; stored P/C fixed, no refit."));
    for(const auto& [pair,data]:paired){
        const auto tag=suffix(pair);auto* beam=source.Get<TH1D>(("H_beam"+tag).c_str());require(beam&&beam->GetEntries()==static_cast<double>(data.values.size()),"alignment pair count differs from H_beam");
        double width=beam->GetBinWidth(1);
        const auto& formatting=artbl::plot::histogramOptions();
        const auto image=directory.file("adc_pair_alignment"+tag+".png").string();
        bool applies=formatting.match.empty()||fnmatch(formatting.match.c_str(),image.c_str(),0)==0;
        for(const auto* name:{"reference","partner_before","partner_scaled"})if(fnmatch(formatting.match.c_str(),(std::string(name)+tag).c_str(),0)==0)applies=true;
        // This output has original event-level Q values, so arbitrary widths are exact: refill all three together.
        if(formatting.binWidth&&applies)width=*formatting.binWidth;
        require(std::isfinite(width)&&width>0,"invalid alignment bin width");
        double low=0,high=0;for(const auto& row:data.values)for(double x:row){low=std::min(low,x);high=std::max(high,x);}
        low=std::floor(low/width)*width;high=(std::floor(high/width)+1)*width;const double bins=std::round((high-low)/width);require(std::isfinite(bins)&&bins>=1&&bins<=1000000,"alignment range too large");
        std::array<std::unique_ptr<TH1D>,3> spectra;
        const std::array<std::string,3> names{"reference","partner_before","partner_scaled"};
        for(unsigned i=0;i<spectra.size();++i){spectra[i]=std::make_unique<TH1D>((names[i]+tag).c_str(),";Pedestal-subtracted ADC [counts];Selected paired events / bin",static_cast<int>(bins),low,high);spectra[i]->SetDirectory(nullptr);spectra[i]->SetStats(false);spectra[i]->Sumw2();}
        for(const auto& row:data.values)for(unsigned i=0;i<spectra.size();++i)spectra[i]->Fill(row[i]);
        output.cd();for(auto& h:spectra){require(h->Integral(0,h->GetNbinsX()+1)==beam->GetEntries(),"alignment lost event counts");write(*h);}
        write(TParameter<double>(("scale_C"+tag).c_str(),data.scale));write(TParameter<double>(("pedestal_first"+tag).c_str(),data.p1));write(TParameter<double>(("pedestal_second"+tag).c_str(),data.p2));write(TParameter<Long64_t>(("paired_events"+tag).c_str(),data.values.size()));
        if(plots){
            TCanvas canvas(("alignment"+tag).c_str(),"ADC charge peak alignment",1200,800);canvas.SetMargin(.14,.04,.14,.12);canvas.SetGrid();
            double viewLow=0,viewHigh=0;for(auto& h:spectra){double q[2]{},p[2]{.001,.999};h->GetQuantiles(2,q,p);viewLow=std::min(viewLow,q[0]);viewHigh=std::max(viewHigh,q[1]);}
            const double padding=std::max(10.,.08*(viewHigh-viewLow));double peak=0;
            for(auto& h:spectra){h->GetXaxis()->SetRangeUser(std::max(low,viewLow-padding),std::min(high,viewHigh+padding));h->SetMinimum(0);peak=std::max(peak,h->GetMaximum());h->SetLineWidth(2);}
            spectra[0]->SetLineColor(kBlue+1);spectra[1]->SetLineColor(kGray+2);spectra[1]->SetLineStyle(2);spectra[2]->SetLineColor(kRed+1);
            spectra[0]->SetTitle(("Run "+run+", ADC ch"+std::to_string(pair.first)+" / ch"+std::to_string(pair.second)+";Pedestal-subtracted ADC [counts];Selected paired events / bin").c_str());spectra[0]->SetMaximum(std::max(1.,peak*1.3));
            spectra[0]->Draw("HIST");spectra[1]->Draw("HIST SAME");spectra[2]->Draw("HIST SAME");
            TLegend legend(.53,.55,.94,.86);std::ostringstream label;label<<std::setprecision(6)<<"ch"<<pair.second<<" scaled (C="<<data.scale<<")";
            legend.AddEntry(spectra[0].get(),("ch"+std::to_string(pair.first)+" reference (scale=1)").c_str(),"l");legend.AddEntry(spectra[1].get(),("ch"+std::to_string(pair.second)+" before scaling").c_str(),"l");legend.AddEntry(spectra[2].get(),label.str().c_str(),"l");legend.Draw();
            for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file("adc_pair_alignment"+tag+ext));
        }
        std::cout<<"Alignment"<<tag<<": "<<data.values.size()<<" selected pairs, C="<<data.scale<<'\n';
    }
    output.Close();require(!output.TestBit(TFile::kWriteError),"cannot save ADC alignment ROOT");
}

void renderPlots(std::map<unsigned,Calibration>& channels,std::vector<Result>& results,
                 const std::string& pedestalRun,const std::string& calibrationRun,
                 const std::string& beamRun,OutputDirectory& directory){
gStyle->SetOptStat(0);
        for(auto& [ch,c]:channels){TCanvas canvas(("calibration_ch"+std::to_string(ch)).c_str(),"ADC peak calibration",1500,700);canvas.Divide(2,1);
            canvas.cd(1);gPad->SetMargin(.14,.04,.14,.13);c.normalized->SetTitle(("Run "+pedestalRun+", pedestal ADC ch"+std::to_string(ch)+";Baseline - minimum sum [ADC counts];Probability / bin").c_str());double p[2]{.001,.999},q[2]{};c.normalized->GetQuantiles(2,q,p);c.normalized->GetXaxis()->SetRangeUser(q[0]-5,q[1]+5);c.normalized->Draw("E");
            canvas.cd(2);gPad->SetMargin(.14,.04,.14,.13);c.shifted->SetTitle(("Run "+calibrationRun+", ADC ch"+std::to_string(ch)+";Q - pedestal peak [ADC counts];Events / bin").c_str());c.shifted->GetXaxis()->SetRangeUser(std::min(-50.,c.range.min),c.range.max+20);c.shifted->SetMaximum(-1111);c.shifted->Draw("E");c.fit.curve->SetLineColor(kRed+1);c.fit.curve->Draw("SAME");
            for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file("calibration_ch"+std::to_string(ch)+ext));
        }
        enum class PairPanel {Normalization,Beam,Signal};
        const auto draw=[&](Result& r,PairPanel panel){
            const bool normalization=panel==PairPanel::Normalization,signal=panel==PairPanel::Signal;
            gPad->SetMargin(.14,.04,.14,.13);gPad->SetGrid();
            auto& h=normalization?*r.unselected:signal?*r.clipped:*r.beam;
            // Keep normalization-fit values readable in the narrower overview pad.
            if(normalization)if(auto* summary=dynamic_cast<TNamed*>(h.GetListOfFunctions()->FindObject("artbl_fit_summary"))){
                std::istringstream lines(summary->GetTitle());std::ostringstream wrapped;std::string line;
                while(std::getline(lines,line)){
                    const auto uncertainty=line.find(" #pm ");
                    const auto ratio=line.rfind(" = ");
                    if(uncertainty!=std::string::npos)wrapped<<line.substr(0,uncertainty)<<"\nAlpha error = "<<line.substr(uncertainty+5)<<'\n';
                    else if(line.find("#chi")!=std::string::npos&&ratio!=std::string::npos&&line.find(" = ")!=ratio)wrapped<<line.substr(0,ratio)<<"\nRatio = "<<line.substr(ratio+3)<<'\n';
                    else wrapped<<line<<'\n';
                }
                artbl::plot::setHistogramFitSummary(h,wrapped.str());
            }
            h.SetTitle(("Run "+beamRun+", ADC ch"+std::to_string(r.pair.first)+" + ch"+std::to_string(r.pair.second)+";Scaled pedestal-subtracted ADC sum [counts];"+(signal?"Remaining counts / bin":normalization?"Unselected events / bin":"Selected events / bin")).c_str());
            double q[2]{},p[2]{.001,.999};auto rangeHistogram=clone(*r.beam,"plot_quantiles");rangeHistogram->GetQuantiles(2,q,p);
            h.GetXaxis()->SetRangeUser(std::min(-100.,q[0]),std::max(600.,q[1]+20));h.SetLineColor(signal?kBlue+1:kBlack);h.SetMinimum(0);h.SetMaximum(-1111);
            double peak=h.GetMaximum();
            if(!signal){r.model->GetXaxis()->SetRangeUser(h.GetXaxis()->GetBinLowEdge(h.GetXaxis()->GetFirst()),h.GetXaxis()->GetBinUpEdge(h.GetXaxis()->GetLast()));peak=std::max(peak,r.model->GetMaximum());}
            h.SetMaximum(std::max(1.,1.5*peak));h.Draw("E");
            if(!signal){r.model->SetLineColor(kRed+1);r.model->SetLineWidth(2);r.model->Draw("HIST SAME");}
        };
        for(auto& r:results){
            TCanvas canvas(("pair"+suffix(r.pair)).c_str(),"Scaled ADC sums and pedestal subtraction",2100,750);canvas.Divide(3,1);
            int pad=0;for(const auto panel:{PairPanel::Normalization,PairPanel::Beam,PairPanel::Signal}){canvas.cd(++pad);draw(r,panel);}
            for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file("adc_baseline_pair_sum"+suffix(r.pair)+ext));
            TCanvas norm(("normalization"+suffix(r.pair)).c_str(),"Unselected pair template normalization",1100,750);draw(r,PairPanel::Normalization);
            for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(norm,directory.file("normalization"+suffix(r.pair)+ext));
        }
}

// Saved histograms and fit parameters are rendered directly; no baseline inputs or fits are evaluated.
void renderSavedPlots(const fs::path& input,const fs::path& output){
    TFile source(input.c_str(),"READ");require(!source.IsZombie(),"cannot open saved pair result");
    const auto loadHistogram=[&](const std::string& key){
        auto* h=source.Get<TH1D>(key.c_str());require(h,"missing saved histogram "+key);
        auto copy=std::unique_ptr<TH1D>(static_cast<TH1D*>(h->Clone()));
        copy->SetDirectory(nullptr);copy->GetXaxis()->SetRange(0,0);copy->SetStats(false);
        return copy; // Keep saved artbl_fit_summary for the normalization legend.
    };
    std::vector<Result> results;std::set<unsigned> usedChannels;
    const std::regex pattern("H_beam_ch([0-9]+)_ch([0-9]+)");
    TIter next(source.GetListOfKeys());
    while(auto* key=next()){
        const std::string name=key->GetName();std::smatch match;
        if(!std::regex_match(name,match,pattern))continue;
        Result r;r.pair={static_cast<unsigned>(std::stoul(match[1].str())),static_cast<unsigned>(std::stoul(match[2].str()))};
        require(r.pair.first<32&&r.pair.second<32&&r.pair.first!=r.pair.second,"invalid saved pair");
        const auto tag=suffix(r.pair);r.scale=parameter<double>(source,"scale_C"+tag);
        r.beam=loadHistogram("H_beam"+tag);r.pedestal=loadHistogram("H_ped"+tag);
        r.unselected=loadHistogram("H_unselected"+tag);r.model=loadHistogram("alpha_H_ped"+tag);
        r.signal=loadHistogram("H_signal"+tag);r.clipped=loadHistogram("H_signal_clipped"+tag);
        usedChannels.insert(r.pair.first);usedChannels.insert(r.pair.second);results.push_back(std::move(r));
    }
    require(!results.empty(),"no saved ADC pairs");
    std::map<unsigned,Calibration> channels;
    for(auto ch:usedChannels){
        Calibration c;const auto tag="_ch"+std::to_string(ch);
        c.normalized=loadHistogram("pedestal_unit_area"+tag);
        c.shifted=loadHistogram("beam_calibration_minus_pedestal"+tag);
        auto* curve=source.Get<TF1>(("physical_poisson_gamma"+tag).c_str());
        auto* fit=source.Get<TFitResult>(("poisson_gamma_result"+tag).c_str());
        require(curve&&fit,"missing saved Poisson-Gamma calibration "+tag);
        c.fit.curve.reset(static_cast<TF1*>(curve->Clone()));c.fit.result.reset(static_cast<TFitResult*>(fit->Clone()));
        c.range={curve->GetXmin(),curve->GetXmax()};channels.emplace(ch,std::move(c));
    }
    OutputDirectory directory(output,true);
    exportPairAlignment(source,input,directory,true);
    // This existing ROOT was produced with the scan; keep it byte-for-byte when adding figures.
    if(fs::is_regular_file(output/"adc_pair_alignment.root"))fs::remove(directory.file("adc_pair_alignment.root"));
    renderPlots(channels,results,named(source,"pedestal_run"),named(source,"calibration_run"),named(source,"run"),directory);
    directory.publish();
    std::cout<<"Rendered saved pair figures for run "<<named(source,"run")<<" from "<<input<<" (no refits).\n";
}

void analyze(const Options& o){
    Input pedestal(o.pedestal,"rayraw",o.pairs),calibration(o.calibration,"physics",o.pairs),beam(o.beam,"physics",o.pairs),raw(o.unselected,"rayraw",o.pairs);
    compatible(pedestal,calibration);compatible(pedestal,beam);compatible(pedestal,raw);require(beam.run==raw.run,"selected/unselected beam runs differ");
    std::unique_ptr<TFile> fixed;
    if(!o.fixedCalibration.empty()){
        fixed=std::make_unique<TFile>(o.fixedCalibration.c_str(),"READ");require(!fixed->IsZombie(),"cannot open fixed calibration ROOT");
        require(named(*fixed,"pedestal_run")==pedestal.run&&named(*fixed,"calibration_run")==calibration.run,"fixed calibration reference runs differ");
        require(parameter<int>(*fixed,"sum_points")==pedestal.points&&parameter<double>(*fixed,"adc_sample_rate_mhz")==pedestal.rate,"fixed calibration sample count/rate mismatch");
        for(const auto& [ch,h]:pedestal.histograms){(void)h;for(const auto* field:{"sample_first_index_ch","sample_last_index_ch"})require(parameter<Long64_t>(*fixed,std::string(field)+std::to_string(ch))==parameter<Long64_t>(pedestal.file,std::string(field)+std::to_string(ch)),"fixed calibration sample window mismatch");}
    }
    std::cout<<"Pair ADC bin width="<<o.binWidth<<"; calibration="<<(fixed?o.fixedCalibration.string():"Poisson-Gamma fit")<<std::endl;
    std::map<unsigned,Calibration> channels;
    for(const auto& [ch,reference]:pedestal.histograms){
        Calibration c;const auto tag="_ch"+std::to_string(ch);c.normalized=clone(*reference,"pedestal_unit_area"+tag);
        require(c.normalized->Integral()>0,"empty pedestal normal-bin integral");c.normalized->Scale(1/c.normalized->Integral());
        c.pedestal=reference->GetBinCenter(reference->GetMaximumBin());
        c.shifted=shifted(*calibration.histograms.at(ch),c.pedestal,"beam_calibration_minus_pedestal"+tag);
        c.range=o.signalRanges.count(ch)?o.signalRanges.at(ch):o.signalRange;
        if(fixed){
            require(parameter<double>(*fixed,"pedestal_peak"+tag)==c.pedestal,"fixed pedestal peak differs from supplied pedestal run");
            auto* shape=fixed->Get<TH1D>(("pedestal_unit_area"+tag).c_str());require(shape&&shape->GetNbinsX()==c.normalized->GetNbinsX()&&shape->GetXaxis()->GetXmin()==c.normalized->GetXaxis()->GetXmin()&&shape->GetXaxis()->GetXmax()==c.normalized->GetXaxis()->GetXmax(),"fixed pedestal shape binning mismatch");
            for(int bin=0;bin<shape->GetNcells();++bin)require(std::abs(shape->GetBinContent(bin)-c.normalized->GetBinContent(bin))<1e-12,"fixed pedestal shape differs");
            auto* curve=fixed->Get<TF1>(("physical_poisson_gamma"+tag).c_str());auto* fit=fixed->Get<TFitResult>(("poisson_gamma_result"+tag).c_str());
            auto* shiftedReference=fixed->Get<TH1D>(("beam_calibration_minus_pedestal"+tag).c_str());
            require(curve&&fit&&shiftedReference,"missing saved reference Poisson-Gamma calibration");
            c.fit.curve.reset(static_cast<TF1*>(curve->Clone()));c.fit.result.reset(static_cast<TFitResult*>(fit->Clone()));c.fit.status="fixed_reference";
            require(usablePeakMinimum(c.fit),"saved reference minimum is invalid");
            c.shifted=clone(*shiftedReference,"beam_calibration_minus_pedestal"+tag);c.range={curve->GetXmin(),curve->GetXmax()};
            c.delta=parameter<double>(*fixed,"delta"+tag);c.signal=parameter<double>(*fixed,"signal_peak"+tag);
            require(std::abs(c.signal-c.pedestal-c.delta)<1e-9,"inconsistent saved signal/pedestal peak");
        }else{
            c.fit=fitAdcPoissonGamma(*c.shifted,c.range,"physical_poisson_gamma"+tag);
            if(!usablePeakMinimum(c.fit)){PreciseFitOptions retry;c.fit=fitAdcPoissonGamma(*c.shifted,c.range,"physical_poisson_gamma"+tag);}
            require(usablePeakMinimum(c.fit),"Poisson-Gamma minimum failed for ch"+std::to_string(ch)+": "+c.fit.status);
            if(c.fit.result->Status()==1)c.fit.status="covariance_forced_positive";
            c.delta=adcPoissonGammaMode(*c.fit.result,c.range);c.signal=c.pedestal+c.delta;
        }
        require(std::isfinite(c.delta)&&c.delta>c.range.min+1e-5&&c.delta<c.range.max-1e-5,"signal mode is not an interior positive peak; revise signal fit range for ch"+std::to_string(ch));
        std::cout<<"ch"<<ch<<": P="<<c.pedestal<<", S="<<c.signal<<", S-P="<<c.delta<<", fit="<<c.fit.status<<std::endl;
        channels.emplace(ch,std::move(c));
    }
    for(const auto& item:o.signalRanges)require(channels.count(item.first),"signal fit range specified for unused channel");
    std::vector<Result> results;
    for(auto pair:o.pairs){
        const auto& a=channels.at(pair.first);const auto& b=channels.at(pair.second);Result r;r.pair=pair;r.scale=fixed?parameter<double>(*fixed,"scale_C"+suffix(pair)):a.delta/b.delta;
        require(std::abs(r.scale-a.delta/b.delta)<1e-10,"saved scale differs from saved peak differences");
        require(std::isfinite(r.scale)&&r.scale>0,"invalid ADC scale");double low=0,high=0;
        for(const auto* data:{&beam.pairs.at(pair).values,&pedestal.pairs.at(pair).values,&raw.pairs.at(pair).values}){
            require(!data->empty(),"no common-entry ADC pair "+suffix(pair));for(const auto& event:*data){const double x=sum(event,a,b,r.scale);require(std::isfinite(x),"nonfinite scaled ADC sum");low=std::min(low,x);high=std::max(high,x);}
        }
        low=std::floor(low/o.binWidth)*o.binWidth;high=(std::floor(high/o.binWidth)+1)*o.binWidth;
        const double bins=std::round((high-low)/o.binWidth);require(std::isfinite(bins)&&bins>=1&&bins<=1000000,"too many ADC sum bins; increase bin_width");
        const auto tag=suffix(pair);
        r.beam=spectrum("H_beam"+tag,bins,low,high,beam.pairs.at(pair).values,a,b,r.scale);
        r.pedestal=spectrum("H_ped"+tag,bins,low,high,pedestal.pairs.at(pair).values,a,b,r.scale);
        r.unselected=spectrum("H_unselected"+tag,bins,low,high,raw.pairs.at(pair).values,a,b,r.scale);
        double q=0,f=.005;r.pedestal->GetQuantiles(1,&q,&f);const double lower=r.pedestal->GetBinLowEdge(std::max(1,r.pedestal->FindFixBin(q)));
        r.normalizationRange=o.normalizationRanges.count(pair)?o.normalizationRanges.at(pair):o.normalizationRange.value_or(AdcFitRange{lower,0});
        r.fit=fitAdcTemplate(*r.unselected,*r.pedestal,r.normalizationRange);require(r.fit.status=="ok","unselected pair-template normalization failed: "+tag);
        r.model=clone(*r.pedestal,"alpha_H_ped"+tag);r.signal=clone(*r.beam,"H_signal"+tag);r.clipped=clone(*r.beam,"H_signal_clipped"+tag);
        for(int bin=0;bin<=r.beam->GetNbinsX()+1;++bin){
            const double n=r.beam->GetBinContent(bin),t=r.pedestal->GetBinContent(bin),model=r.fit.scale*t;
            const double variance=r.fit.scale*r.fit.scale*std::pow(r.pedestal->GetBinError(bin),2)+t*t*r.fit.error*r.fit.error;
            const double value=n-model,error=std::sqrt(std::pow(r.beam->GetBinError(bin),2)+variance);
            r.model->SetBinContent(bin,model);r.model->SetBinError(bin,std::sqrt(variance));
            r.signal->SetBinContent(bin,value);r.signal->SetBinError(bin,error);
            r.clipped->SetBinContent(bin,std::max(0.,value));r.clipped->SetBinError(bin,value>0?error:0);r.removed+=std::min(n,model);
        }
        r.remaining=std::max(0.,r.beam->GetEntries()-r.removed);
        r.model->ResetStats();r.model->SetEntries(r.fit.scale*r.pedestal->GetEntries());
        r.signal->ResetStats();r.signal->SetEntries(r.beam->GetEntries()-r.fit.scale*r.pedestal->GetEntries());artbl::plot::markSignedBinDifference(*r.signal);
        r.clipped->ResetStats();r.clipped->SetEntries(r.remaining);
        std::ostringstream info;info<<std::setprecision(5)<<"Pair pedestal template fit\nFit range = ["<<r.normalizationRange.min<<", "<<r.normalizationRange.max<<")\nAlpha = "<<r.fit.scale<<" #pm "<<r.fit.error<<"\n#chi^{2}/NDF = "<<r.fit.chi2<<" / "<<r.fit.ndf<<" = "<<(r.fit.ndf>0?r.fit.chi2/r.fit.ndf:0);
        artbl::plot::setHistogramFitSummary(*r.unselected,info.str());
        std::cout<<tag<<": C="<<r.scale<<", alpha="<<r.fit.scale<<", chi2/NDF="<<r.fit.chi2<<'/'<<r.fit.ndf<<", paired selected="<<r.beam->GetEntries()<<", clipped remaining="<<r.remaining<<std::endl;
        results.push_back(std::move(r));
    }
    for(const auto& item:o.normalizationRanges)require(std::find(o.pairs.begin(),o.pairs.end(),item.first)!=o.pairs.end(),"normalization range specified for unused pair");
    const auto destination=o.output/"adc_baseline_pair_sums.root";if(fs::exists(destination))for(const auto& path:{o.pedestal,o.calibration,o.beam,o.unselected})require(!fs::equivalent(path,destination),"output must differ from input");
    OutputDirectory directory(o.output,true);TFile output(directory.file("adc_baseline_pair_sums.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create pair output");
    write(TNamed("pedestal_root",fs::absolute(o.pedestal).c_str()));write(TNamed("calibration_beam_root",fs::absolute(o.calibration).c_str()));write(TNamed("beam_root",fs::absolute(o.beam).c_str()));write(TNamed("unselected_beam_root",fs::absolute(o.unselected).c_str()));
    write(TNamed("run",beam.run.c_str()));write(TNamed("calibration_run",calibration.run.c_str()));write(TNamed("pedestal_run",pedestal.run.c_str()));write(TParameter<int>("sum_points",pedestal.points));write(TParameter<double>("adc_sample_rate_mhz",pedestal.rate));
    write(TNamed("calibration_mode",fixed?"fixed_reference":"poisson_gamma_fit"));
    if(fixed)write(TNamed("fixed_calibration_root",fs::absolute(o.fixedCalibration).c_str()));
    write(TParameter<double>("pair_bin_width",o.binWidth));
    if(auto* config=beam.file.Get<TTree>("build_config")){output.cd();auto* copy=config->CloneTree();write(*copy);delete copy;}
    write(TNamed("definition","Q is per-entry baseline first-N sum minus minimum-centered N sum; P is maximum normal-bin center of pedestal-run histogram (first maximum on ties); unit-area copy is diagnostic only; fit Poisson-Gamma to calibration Q-P, delta=density mode, S=P+delta; C=delta1/delta2; fill (Q1-P1)+C*(Q2-P2) only for identical source_entry; use same P,C for selected, unselected, pedestal. Fit alpha only on unselected pair sum. H_signal=H_beam-alpha*H_ped; separate H_signal_clipped=max(0,H_signal). No event deletion or selected fitting/normalization."));
    write(TNamed("uncertainty","P and C treated as fixed point estimates. Bin errors include beam counts, finite pedestal counts and alpha Hessian error; cross-bin/alpha-template correlations and overlap of selected/unselected samples omitted. Signed Entries is net weighted count; clipped Entries subtract actual removed counts. Clipped zero bins have zero local-derivative error, not a boundary confidence interval."));
    std::ofstream calibrationTable(directory.file("calibration.tsv"));calibrationTable.exceptions(std::ios::failbit|std::ios::badbit);calibrationTable<<std::setprecision(17)<<"channel\tpedestal_peak_adc\tsignal_peak_adc\tdelta_adc\tfit_status\troot_status\tcovariance_status\tfit_min_adc\tfit_max_adc\tchi2\tndf\tpoisson_lambda\tgamma_shape\tgamma_scale_adc\n";
    for(auto& [ch,c]:channels){const auto tag="_ch"+std::to_string(ch);output.cd();write(*c.normalized);write(*c.shifted);write(*c.fit.curve);c.fit.result->SetName(("poisson_gamma_result"+tag).c_str());write(*c.fit.result);
        for(const auto* bound:{"sample_first_index_ch","sample_last_index_ch"})write(*pedestal.file.Get((std::string(bound)+std::to_string(ch)).c_str()));
        write(TParameter<double>(("pedestal_peak"+tag).c_str(),c.pedestal));write(TParameter<double>(("signal_peak"+tag).c_str(),c.signal));write(TParameter<double>(("delta"+tag).c_str(),c.delta));
        calibrationTable<<ch<<'\t'<<c.pedestal<<'\t'<<c.signal<<'\t'<<c.delta<<'\t'<<c.fit.status<<'\t'<<c.fit.result->Status()<<'\t'<<c.fit.result->CovMatrixStatus()<<'\t'<<c.range.min<<'\t'<<c.range.max<<'\t'<<c.fit.result->Chi2()<<'\t'<<c.fit.result->Ndf()<<'\t'<<c.fit.result->Parameter(1)<<'\t'<<c.fit.result->Parameter(2)<<'\t'<<c.fit.result->Parameter(3)<<'\n';
    }
    std::ofstream table(directory.file("adc_baseline_pair_sums.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17)<<"first_ch\tsecond_ch\tscale_C\talpha\talpha_error\tnormalization_min\tnormalization_max_exclusive\tchi2\tndf\tbeam_paired\tbeam_first_only\tbeam_second_only\tpedestal_paired\tunselected_paired\tsigned_bin_sum\tactual_removed\tclipped_remaining\n";
    std::ofstream efficiency;
    const auto* physics=beam.file.Get<TParameter<Long64_t>>("physics_events");
    if(physics){
        require(physics->GetVal()>0,"efficiency denominator must be a positive physical-event count");
        write(TParameter<Long64_t>("physics_events",physics->GetVal()));
        write(TNamed("efficiency_definition","Numerator=H_signal_clipped Entries after pedestal subtraction and negative-bin clipping. Denominator=ALL saved LR0/LR1/MCP coincidence events before ADC matching/window requirements. Alpha fitted on unselected data for each run; pedestal shape, P and C fixed when reference mode is enabled."));
        efficiency.open(directory.file("efficiency.tsv"));efficiency.exceptions(std::ios::failbit|std::ios::badbit);
        efficiency<<std::setprecision(17)<<"board\tchannel\tmatched_events\treference_events\tefficiency_percent\n";
        for(const auto& r:results){
            require(r.beam->GetEntries()<=physics->GetVal()&&r.remaining>=0&&r.remaining<=physics->GetVal(),"ADC count exceeds physical-event denominator");
            const int detector=r.pair==Pair{1,2}?1:r.pair==Pair{5,6}?2:0;require(detector,"efficiency map requires AC pairs ch1/ch2 and ch5/ch6");
            const double percent=100*r.remaining/physics->GetVal();
            efficiency<<"ac\t"<<detector<<'\t'<<r.remaining<<'\t'<<physics->GetVal()<<'\t'<<percent<<'\n';
            write(TParameter<double>(("efficiency_percent"+suffix(r.pair)).c_str(),percent));
        }
        efficiency.close();
    }
    TTree rows("adc_baseline_pair_values","Same-entry scaled sums, input kind 0=selected, 1=pedestal, 2=unselected");Int_t kind=0;UInt_t firstCh=0,secondCh=0;Long64_t entry=0,event=0;Double_t q1=0,q2=0,qsum=0;
    rows.Branch("input_kind",&kind,"input_kind/I");rows.Branch("first_ch",&firstCh,"first_ch/i");rows.Branch("second_ch",&secondCh,"second_ch/i");rows.Branch("source_entry",&entry,"source_entry/L");rows.Branch("physics_event_number",&event,"physics_event_number/L");rows.Branch("Q1",&q1,"Q1/D");rows.Branch("Q2",&q2,"Q2/D");rows.Branch("Q_sum",&qsum,"Q_sum/D");
    for(auto& r:results){output.cd();const auto tag=suffix(r.pair);for(auto* h:{r.beam.get(),r.pedestal.get(),r.unselected.get(),r.model.get(),r.signal.get(),r.clipped.get()})write(*h);
        for(const auto& value:std::vector<std::pair<std::string,double>>{{"scale_C",r.scale},{"alpha",r.fit.scale},{"alpha_error",r.fit.error},{"actual_removed",r.removed},{"clipped_remaining",r.remaining}})write(TParameter<double>((value.first+tag).c_str(),value.second));
        const auto& paired=beam.pairs.at(r.pair);table<<r.pair.first<<'\t'<<r.pair.second<<'\t'<<r.scale<<'\t'<<r.fit.scale<<'\t'<<r.fit.error<<'\t'<<r.normalizationRange.min<<'\t'<<r.normalizationRange.max<<'\t'<<r.fit.chi2<<'\t'<<r.fit.ndf<<'\t'<<paired.values.size()<<'\t'<<paired.firstOnly<<'\t'<<paired.secondOnly<<'\t'<<r.pedestal->GetEntries()<<'\t'<<r.unselected->GetEntries()<<'\t'<<r.signal->Integral(0,r.signal->GetNbinsX()+1)<<'\t'<<r.removed<<'\t'<<r.remaining<<'\n';
        firstCh=r.pair.first;secondCh=r.pair.second;for(kind=0;kind<3;++kind){const auto& data=(kind==0?beam:kind==1?pedestal:raw).pairs.at(r.pair).values;for(const auto& value:data){entry=value.entry;event=value.event;q1=value.first;q2=value.second;qsum=sum(value,channels.at(firstCh),channels.at(secondCh),r.scale);require(rows.Fill()>0,"cannot save pair audit row");}}
    }
    output.cd();write(rows);rows.SetDirectory(nullptr);
    output.Flush();exportPairAlignment(output,destination,directory,o.plots);
    if(o.plots)renderPlots(channels,results,pedestal.run,calibration.run,beam.run,directory);
    table.close();calibrationTable.close();output.Close();require(!output.TestBit(TFile::kWriteError),"cannot save pair ROOT");directory.publish();
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){
        std::cout<<"Usage: analyze_adc_baseline_pairs PEDESTAL_BASELINE.root CALIBRATION_SELECTED.root BEAM_SELECTED.root BEAM_UNSELECTED.root OUT_DIR [--pair CH CH] [--bin-width 2] [--fixed-calibration PAIR_REFERENCE.root] [--signal-fit-range LOW HIGH] [--signal-range CH LOW HIGH] [--normalization-fit-range LOW HIGH] [--normalization-range CH CH LOW HIGH] [--no-plots]\n"
                 <<"       analyze_adc_baseline_pairs --plots-only SAVED_PAIR_RESULT.root OUT_DIR\n"
                 <<"       analyze_adc_baseline_pairs --alignment-only SAVED_PAIR_RESULT.root OUT_DIR [--no-plots]\n";return 0;
    }
    try{
        gROOT->SetBatch(true);
        if(argc>=2&&std::string(argv[1])=="--plots-only"){
            require(argc==4,"--plots-only needs SAVED_PAIR_RESULT.root OUT_DIR");
            renderSavedPlots(argv[2],argv[3]);return 0;
        }
        if(argc>=2&&std::string(argv[1])=="--alignment-only"){
            require(argc==4||(argc==5&&std::string(argv[4])=="--no-plots"),"--alignment-only needs SAVED_PAIR_RESULT.root OUT_DIR [--no-plots]");
            const fs::path input=argv[2],output=argv[3];const auto destination=output/"adc_pair_alignment.root";
            if(fs::exists(destination))require(!fs::equivalent(input,destination),"alignment input must differ from output");
            TFile saved(input.c_str(),"READ");require(!saved.IsZombie(),"cannot open saved pair result");OutputDirectory directory(output,true);
            exportPairAlignment(saved,input,directory,argc==4);directory.publish();return 0;
        }
        require(argc>=6,"specify pedestal, calibration, selected and unselected beam ROOT files and output directory");
        analyze(parse(argc,argv));return 0;
    }catch(const std::exception& e){std::cerr<<"analyze_adc_baseline_pairs: "<<e.what()<<'\n';return 1;}
}
