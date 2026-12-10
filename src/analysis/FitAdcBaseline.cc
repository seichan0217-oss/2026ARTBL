#include "common/HistogramLegend.h"
#include "AdcPeakFit.h"
#include "RootInput.h"
#include "OutputDirectory.h"
#include "DetectorMapping.h"
#include <TCanvas.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <fstream>
#include <iostream>
#include <map>
namespace {
namespace fs=std::filesystem;
struct Options {
    fs::path input,output;
    std::optional<double> low,high;
    std::map<unsigned,AdcFitRange> ranges;
    bool plots=true;
};
double number(const char* arg){std::size_t n=0;const std::string text(arg);const auto value=std::stod(text,&n);if(n!=text.size()||!std::isfinite(value))throw std::runtime_error("expected finite ADC value");return value;}
Options parse(int argc,char** argv){
    Options o;o.input=argv[1];o.output=argv[2];
    for(int i=3;i<argc;++i){const std::string flag(argv[i]);if(flag=="--no-plots"){o.plots=false;continue;}if(++i==argc)throw std::runtime_error("missing value for "+flag);
        if(flag=="--fit-min")o.low=number(argv[i]);
        else if(flag=="--fit-max")o.high=number(argv[i]);
        else if(flag=="--range"){
            if(i+2>=argc)throw std::runtime_error("--range needs CH MIN MAX");
            const double channel=number(argv[i]);
            if(channel<0||channel>=32||channel!=std::floor(channel))throw std::runtime_error("invalid ADC channel");
            const auto low=number(argv[++i]),high=number(argv[++i]);if(!o.ranges.emplace(static_cast<unsigned>(channel),AdcFitRange{low,high}).second)throw std::runtime_error("duplicate channel fit range");
        }else throw std::runtime_error("unknown option "+flag);
    }
    if(bool(o.low)!=bool(o.high)||(o.low&&*o.low>=*o.high))throw std::runtime_error("provide both increasing --fit-min and --fit-max");
    for(const auto& [ch,r]:o.ranges){(void)ch;if(r.min>=r.max)throw std::runtime_error("fit minimum must be less than maximum");}
    return o;
}
void write(const TObject& object){if(object.Write()<=0)throw std::runtime_error("cannot save "+std::string(object.GetName()));}
std::string named(TFile& file,const char* key){auto* value=file.Get<TNamed>(key);return value?value->GetTitle():"unspecified";}
struct Spectrum {unsigned channel;std::string name;std::unique_ptr<TH1D> histogram;AdcFitRange range;AdcComponentFit fit;};
void analyze(const Options& o){
    TFile input(o.input.c_str(),"READ");if(input.IsZombie())throw std::runtime_error("cannot read adc_baseline ROOT");
    const auto destination=o.output/"adc_baseline_gaussian.root";
    if(fs::exists(destination)&&fs::equivalent(o.input,destination))throw std::runtime_error("input ROOT must differ from output ROOT");
    std::vector<Spectrum> spectra;
    for(unsigned ch=0;ch<32;++ch){
        const auto suffix="_ch"+std::to_string(ch);auto* h=input.Get<TH1D>(("adc_baseline_subtracted"+suffix).c_str());if(!h)continue;
        Spectrum s;s.channel=ch;s.name="ADC ch"+std::to_string(ch);for(const auto& item:artbl::adcNames)if(item.first==ch)s.name=item.second;
        s.histogram.reset(static_cast<TH1D*>(h->Clone()));s.histogram->SetDirectory(nullptr);s.histogram->GetXaxis()->SetRange(0,0);
        if(o.ranges.count(ch))s.range=o.ranges.at(ch);
        else if(o.low)s.range={*o.low,*o.high};
        else if(h->GetEntries()>0){
            double q[2]{},fractions[]{.005,.995};s.histogram->GetQuantiles(2,q,fractions);auto* axis=h->GetXaxis();
            s.range={axis->GetBinLowEdge(std::max(1,axis->FindFixBin(q[0]))),axis->GetBinUpEdge(std::min(h->GetNbinsX(),axis->FindFixBin(q[1])))};
        }else s.range={-.5,.5};
        s.fit=fitAdcComponent(*s.histogram,s.range,false,"baseline_gaussian"+suffix);spectra.push_back(std::move(s));
    }
    if(spectra.empty())throw std::runtime_error("no adc_baseline_subtracted_chN histograms; run adc_baseline first");
    for(const auto& [ch,r]:o.ranges){(void)r;if(std::none_of(spectra.begin(),spectra.end(),[&](const auto& s){return s.channel==ch;}))throw std::runtime_error("fit range specified for missing histogram ch"+std::to_string(ch));}
    OutputDirectory directory(o.output,true);TFile output(directory.file("adc_baseline_gaussian.root").c_str(),"CREATE");if(output.IsZombie())throw std::runtime_error("cannot create Gaussian fit ROOT");
    write(TNamed("source_baseline_root",fs::absolute(o.input).c_str()));
    for(const auto* key:{"input_root","input_source","run","time_definition","event_selection","sum_points","adc_sample_rate_mhz","input_entries","rayraw_matched_entries","physics_events"})if(const auto* object=input.Get(key))write(*object);
    write(TNamed("source_definition",named(input,"definition").c_str()));
    write(TNamed("definition","Gaussian fit of the saved per-event baseline sum minus minimum-centered sample sum; original histogram bins and event selection retained"));
    write(TNamed("fit_method","Gaussian chi-square with observed sqrt(N) bin errors; empty bins excluded; bin-integrated model; normalization, mean and sigma free; fit range only restricts the fit, no distribution/event cuts"));
    write(TNamed("fit_range_policy","Per-channel manual range overrides common manual range; otherwise automatic lower 0.5% bin edge to upper 99.5% bin edge of the complete saved signed distribution"));
    std::ofstream table(directory.file("adc_baseline_gaussian.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17);
    table<<"channel\tdetector\tstatus\tentries\tfit_entries\tfit_min_adc\tfit_max_adc\tmean_adc\tmean_error_adc\tsigma_adc\tsigma_error_adc\tchi2\tndf\troot_status\tcovariance_status\n";
    for(auto& s:spectra){
        auto& fit=s.fit;output.cd();write(*s.histogram);write(TNamed(("fit_status_ch"+std::to_string(s.channel)).c_str(),fit.status.c_str()));
        write(TParameter<double>(("fit_min_ch"+std::to_string(s.channel)).c_str(),s.range.min));write(TParameter<double>(("fit_max_ch"+std::to_string(s.channel)).c_str(),s.range.max));
        table<<s.channel<<'\t'<<s.name<<'\t'<<fit.status<<'\t'<<s.histogram->GetEntries()<<'\t'<<fit.entries<<'\t'<<s.range.min<<'\t'<<s.range.max;
        if(fit.usable())table<<'\t'<<fit.result->Parameter(1)<<'\t'<<fit.result->ParError(1)<<'\t'<<fit.result->Parameter(2)<<'\t'<<fit.result->ParError(2)<<'\t'<<fit.result->Chi2()<<'\t'<<fit.result->Ndf();
        else table<<"\tNA\tNA\tNA\tNA\tNA\tNA";
        if(fit.result)table<<'\t'<<fit.result->Status()<<'\t'<<fit.result->CovMatrixStatus();else table<<"\tNA\tNA";table<<'\n';
        if(fit.curve)write(*fit.curve);
        if(fit.result){fit.result->SetName(("gaussian_fit_result_ch"+std::to_string(s.channel)).c_str());write(*fit.result);}
        std::cout<<"ch"<<s.channel<<": "<<fit.status;if(fit.usable())std::cout<<" mean="<<fit.result->Parameter(1)<<" sigma="<<fit.result->Parameter(2)<<" chi2/ndf="<<fit.result->Chi2()<<'/'<<fit.result->Ndf();std::cout<<'\n';
    }
    if(o.plots){
        gStyle->SetOptStat(0);const auto run=named(input,"run");
        const auto draw=[&](Spectrum& s,bool log){
            auto& h=*s.histogram;auto& fit=s.fit;gPad->SetMargin(.14,.04,.15,.14);gPad->SetGrid();gPad->SetLogy(log);
            h.SetTitle(("Run "+run+", "+s.name+" (ADC ch"+std::to_string(s.channel)+");Baseline 5-point sum - minimum 5-point sum [ADC counts];Events / ADC bin").c_str());
            double q[2]{},fractions[]{.001,.999};if(h.GetEntries()>0)h.GetQuantiles(2,q,fractions);const double span=std::max(10.,s.range.max-s.range.min);
            h.GetXaxis()->SetRangeUser(std::min(q[0],s.range.min)-.08*span,std::max(q[1],s.range.max)+.08*span);
            h.SetLineColor(kBlue+1);h.SetMarkerStyle(20);h.SetMarkerSize(.35);h.SetMinimum(log?.5:0);h.SetMaximum(std::max(1.,h.GetBinContent(h.GetMaximumBin())*(log?2:1.2)));h.Draw("E");
            for(auto* axis:{h.GetXaxis(),h.GetYaxis()}){axis->SetTitleSize(.04);axis->SetLabelSize(.033);axis->SetNdivisions(505);}h.GetYaxis()->SetTitleOffset(1.5);
            if(fit.curve){fit.curve->SetLineColor(kRed+1);fit.curve->SetLineWidth(2);fit.curve->Draw("SAME");}
        };
        for(bool log:{false,true}){
            const auto stem=std::string("adc_baseline_gaussian")+(log?"_log":"");TCanvas canvas(stem.c_str(),"Baseline Gaussian fit",1400,500*((spectra.size()+1)/2));canvas.Divide(2,(spectra.size()+1)/2);unsigned panel=0;
            for(auto& s:spectra){canvas.cd(++panel);draw(s,log);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas, directory.file(stem+ext).c_str());
        }
        for(auto& s:spectra){TCanvas canvas(("baseline_fit_ch"+std::to_string(s.channel)).c_str(),"Gaussian fit",1100,750);draw(s,false);for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas, directory.file("adc_baseline_gaussian_ch"+std::to_string(s.channel)+ext).c_str());}
    }
    table.close();output.Close();if(output.TestBit(TFile::kWriteError))throw std::runtime_error("cannot save Gaussian output");directory.publish();
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: fit_adc_baseline ADC_BASELINE.root OUTPUT_DIR [--fit-min ADC --fit-max ADC] [--range CH MIN MAX ...] [--no-plots]\nDefault fit range: per-channel 0.5% to 99.5% quantile bin edges.\n";return 0;}
    if(argc<3){std::cerr<<"specify saved baseline ROOT and output directory\n";return 1;}
    try{gROOT->SetBatch(true);analyze(parse(argc,argv));return 0;}catch(const std::exception& e){std::cerr<<"fit_adc_baseline: "<<e.what()<<'\n';return 1;}
}
