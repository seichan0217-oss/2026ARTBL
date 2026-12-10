#include "AdcPeakFit.h"
#include "common/HistogramLegend.h"
#include "OutputDirectory.h"
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TLegend.h>
#include <fstream>
#include <iostream>
#include <map>
namespace {
namespace fs=std::filesystem;
struct Options {
    fs::path pedestal,raw,selected,output;
    std::optional<AdcFitRange> fit;
    std::map<unsigned,AdcFitRange> ranges;
    bool plots=true;
};
void require(bool value,const std::string& message){if(!value)throw std::runtime_error(message);}
double number(const char* arg){std::size_t n=0;const std::string s(arg);double v=std::stod(s,&n);require(n==s.size()&&std::isfinite(v),"expected finite ADC value");return v;}
Options parse(int argc,char** argv){
    Options o;o.pedestal=argv[1];o.raw=argv[2];o.selected=argv[3];o.output=argv[4];
    for(int i=5;i<argc;++i){const std::string flag=argv[i];if(flag=="--no-plots"){o.plots=false;continue;}
        unsigned ch=0;if(flag=="--range"){require(i+3<argc,"--range needs CH LOW HIGH");double v=number(argv[++i]);require(v>=0&&v<32&&v==std::floor(v),"invalid channel");ch=v;}
        else require(flag=="--fit-range"&&i+2<argc,"expected --fit-range LOW HIGH or --range CH LOW HIGH; selected fitting/normalization is not supported");
        double low=number(argv[++i]),high=number(argv[++i]);require(low<high,"fit range must have LOW < HIGH");
        if(flag=="--range")require(o.ranges.emplace(ch,AdcFitRange{low,high}).second,"duplicate channel range");else o.fit=AdcFitRange{low,high};
    }return o;
}
void write(const TObject& obj){require(obj.Write()>0,"cannot save "+std::string(obj.GetName()));}
std::string named(TFile& f,const char* key){const auto* obj=f.Get<TNamed>(key);return obj?obj->GetTitle():"unspecified";}
std::unique_ptr<TH1D> clone(const TH1D& h,const std::string& name){auto result=std::unique_ptr<TH1D>(static_cast<TH1D*>(h.Clone(name.c_str())));result->SetDirectory(nullptr);result->GetListOfFunctions()->Clear();result->GetXaxis()->SetRange(0,0);return result;}
struct Spectrum {
    unsigned ch;double sigma,sigmaError,removedCount=0,remainingEntries=0;unsigned clippedBins=0;
    AdcFitRange fitRange;AdcComponentFit fit;
    std::unique_ptr<TH1D> raw,selected,pedestal,residual,removed,gradientNorm,gradientMean;
};
void analyze(const Options& o){
    TFile calibration(o.pedestal.c_str()),raw(o.raw.c_str()),selected(o.selected.c_str());
    require(!calibration.IsZombie()&&!raw.IsZombie()&&!selected.IsZombie(),"cannot open saved baseline inputs");
    for(const auto& path:{o.pedestal,o.raw,o.selected})if(fs::exists(o.output/"adc_pedestal_subtract.root"))require(!fs::equivalent(path,o.output/"adc_pedestal_subtract.root"),"output must differ from input");
    require(named(raw,"input_source")=="rayraw"&&named(selected,"input_source")=="physics","require unselected RAYRAW and selected physics baseline histograms");
    require(named(raw,"run")==named(selected,"run"),"raw/selected runs differ");
    for(auto* input:{&calibration,&raw}){
        auto* points=input->Get<TParameter<int>>("sum_points");auto* target=selected.Get<TParameter<int>>("sum_points");
        require(points&&target&&points->GetVal()==target->GetVal(),"baseline sum point counts differ or are missing");
        auto* rate=input->Get<TParameter<double>>("adc_sample_rate_mhz");auto* targetRate=selected.Get<TParameter<double>>("adc_sample_rate_mhz");
        require(rate&&targetRate&&rate->GetVal()==targetRate->GetVal(),"baseline sampling rates differ or are missing");
    }
    std::vector<Spectrum> spectra;
    for(unsigned ch=0;ch<32;++ch){
        const auto suffix="_ch"+std::to_string(ch),key="adc_baseline_subtracted"+suffix;
        auto* target=selected.Get<TH1D>(key.c_str());if(!target)continue;
        auto* source=raw.Get<TH1D>(key.c_str());auto* ref=calibration.Get<TFitResult>(("gaussian_fit_result"+suffix).c_str());
        require(source&&ref&&ref->IsValid()&&ref->Status()==0&&ref->CovMatrixStatus()>=2,"missing/invalid input or pedestal Gaussian for ch"+std::to_string(ch));
        auto* axis=source->GetXaxis();require(target->GetNbinsX()==source->GetNbinsX()&&target->GetXaxis()->GetXmin()==axis->GetXmin()&&target->GetXaxis()->GetXmax()==axis->GetXmax(),"raw/selected binning differs");
        Spectrum s;s.ch=ch;s.sigma=ref->Parameter(2);s.sigmaError=ref->ParError(2);require(std::isfinite(s.sigma)&&s.sigma>0,"invalid pedestal sigma");
        s.raw=clone(*source,"unselected"+suffix);s.selected=clone(*target,"selected"+suffix);
        s.fitRange=o.ranges.count(ch)?o.ranges.at(ch):o.fit.value_or(AdcFitRange{std::max(axis->GetXmin(),-3*s.sigma),0});
        s.fit=fitAdcFixedSigma(*s.raw,s.fitRange,s.sigma,ref->Parameter(1),"pedestal_gaussian"+suffix);
        require(s.fit.usable()&&(s.fit.status=="ok"||s.fit.status=="mean_at_limit"),"unselected fixed-sigma pedestal fit failed for ch"+std::to_string(ch)+": "+s.fit.status);
        s.pedestal=clone(*target,"pedestal_template"+suffix);s.pedestal->Reset("ICES");s.residual=clone(*target,"signal_subtracted"+suffix);s.removed=clone(*s.pedestal,"pedestal_removed"+suffix);
        s.gradientNorm=clone(*s.pedestal,"gradient_normalization"+suffix);s.gradientMean=clone(*s.pedestal,"gradient_mean"+suffix);
        const double norm=s.fit.result->Parameter(0),mean=s.fit.result->Parameter(1);
        for(int b=1;b<=target->GetNbinsX();++b){
            require(target->GetBinLowEdge(b)==source->GetBinLowEdge(b),"raw/selected bin edges differ");
            const double y=target->GetBinContent(b);require(std::isfinite(y)&&y>=0,"invalid selected bin counts");
            const double expected=s.fit.curve->Eval(target->GetBinCenter(b)),p=expected/norm;
            const double low=(target->GetBinLowEdge(b)-mean)/s.sigma,high=(target->GetBinLowEdge(b+1)-mean)/s.sigma;
            const double dMean=norm*(std::exp(-.5*low*low)-std::exp(-.5*high*high))/(std::sqrt(2*std::acos(-1))*s.sigma);
            const double variance=p*p*s.fit.result->CovMatrix(0,0)+dMean*dMean*s.fit.result->CovMatrix(1,1)+2*p*dMean*s.fit.result->CovMatrix(0,1);
            require(std::isfinite(expected)&&expected>=0&&std::isfinite(variance)&&variance>=-1e-8,"invalid fitted template");
            s.pedestal->SetBinContent(b,expected);s.pedestal->SetBinError(b,std::sqrt(std::max(0.,variance)));
            const double removed=std::min(y,expected),remaining=std::max(0.,y-expected);
            s.removedCount+=removed;s.clippedBins+=y>0&&remaining==0;
            s.removed->SetBinContent(b,removed);s.removed->SetBinError(b,y<=expected?target->GetBinError(b):std::sqrt(std::max(0.,variance)));
            s.residual->SetBinContent(b,remaining);
            s.residual->SetBinError(b,remaining>0?std::sqrt(std::pow(target->GetBinError(b),2)+std::max(0.,variance)):0);
            s.gradientNorm->SetBinContent(b,p);s.gradientMean->SetBinContent(b,dMean);
        }
        s.pedestal->ResetStats();s.pedestal->SetEntries(norm);s.removed->ResetStats();s.removed->SetEntries(s.removedCount);
        s.remainingEntries=std::max(0.,target->GetEntries()-s.removedCount);
        s.residual->ResetStats();s.residual->SetEntries(s.remainingEntries);
        spectra.push_back(std::move(s));
    }
    require(!spectra.empty(),"no selected baseline histograms");
    for(const auto& item:o.ranges)require(std::any_of(spectra.begin(),spectra.end(),[&](const auto& s){return s.ch==item.first;}),"fit range specified for missing channel");
    OutputDirectory directory(o.output,true);TFile output(directory.file("adc_pedestal_subtract.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create subtraction ROOT");
    write(TNamed("pedestal_gaussian_root",fs::absolute(o.pedestal).c_str()));write(TNamed("unselected_baseline_root",fs::absolute(o.raw).c_str()));write(TNamed("selected_baseline_root",fs::absolute(o.selected).c_str()));
    write(TNamed("run",named(selected,"run").c_str()));
    write(TNamed("definition","Fit ONLY unselected baseline ADC pedestal with sigma fixed from pedestal run. Overlay the SAME amplitude, mean and sigma on selected histogram, with scale factor exactly 1. Subtract Gaussian predicted counts in ALL regular bins down to zero, extrapolating beyond fit range. For each regular bin save max(0, selected-Gaussian), removing min(selected,Gaussian). No selected fit, count matching, normalization or event deletion. Under/overflow unchanged. Residual Entries=input Entries-actual removed counts. Gaussian peak constrained to [0,10] ADC."));
    write(TNamed("fit_method","Unselected histogram only: bin-integrated Gaussian observed-error chi-square (variance=N, empty bins excluded), amplitude free, Gaussian mean restricted to [0,10] ADC, sigma fixed; half-open [low,high) bin-center fit ranges."));
    write(TNamed("uncertainty","Template amplitude/mean covariance propagated conditional on fixed calibrated sigma. For residual>0, bin variance = selected bin variance + template prediction variance. Zero-clipped bins use zero local-derivative variance (piecewise delta-method approximation, not a boundary confidence interval). Covariance between selected data and unselected fit is NOT included; inputs may overlap, so these are approximate errors. Sigma calibration uncertainty/model mismatch not included. Residual GetEntries equals input Entries minus sum(min(selected,Gaussian)) in regular bins. Remaining counts can be fractional. Gaussian mean-at-limit covariance is a local approximation."));
    write(TNamed("template_covariance","Template Cov(i,j)=gradient_i^T C_rawfit gradient_j, gradients=(gradient_normalization_chN,gradient_mean_chN), C_rawfit from pedestal_fit_result_chN free parameters 0,1. Remaining positive residual bins inherit template correlations; clipped bins use zero derivatives."));
    write(TParameter<double>("template_scale_factor",1.));
    write(TParameter<double>("gaussian_peak_min_adc",0.));write(TParameter<double>("gaussian_peak_max_adc",10.));
    std::ofstream table(directory.file("adc_pedestal_subtract.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17);
    table<<"channel\tstatus\tselected_entries\tsigma_adc_fixed\tsigma_calibration_error_adc\tmean_adc\tmean_error_adc\tfit_min_adc\tfit_max_adc_exclusive\tunselected_fit_entries\tunselected_chi2\tunselected_ndf\tgaussian_total_events\tgaussian_events_error\ttemplate_scale_factor\ttemplate_regular_bin_integral\tselected_regular_bin_integral\tremaining_regular_bin_integral\tactual_removed_events\tremaining_entries\tfully_removed_occupied_bins\n";
    for(auto& s:spectra){
        const auto suffix="_ch"+std::to_string(s.ch);output.cd();
        for(auto* h:{s.raw.get(),s.selected.get(),s.pedestal.get(),s.residual.get(),s.removed.get(),s.gradientNorm.get(),s.gradientMean.get()})write(*h);
        write(*s.fit.curve);s.fit.result->SetName(("pedestal_fit_result"+suffix).c_str());write(*s.fit.result);
        write(TParameter<double>(("fit_min"+suffix).c_str(),s.fitRange.min));write(TParameter<double>(("fit_max_exclusive"+suffix).c_str(),s.fitRange.max));
        write(TParameter<double>(("sigma_calibration_error"+suffix).c_str(),s.sigmaError));
        const std::string status=s.fit.status;
        write(TNamed(("status"+suffix).c_str(),status.c_str()));
        table<<s.ch<<'\t'<<status<<'\t'<<s.selected->GetEntries()<<'\t'<<s.sigma<<'\t'<<s.sigmaError<<'\t'<<s.fit.result->Parameter(1)<<'\t'<<s.fit.result->ParError(1)<<'\t'<<s.fitRange.min<<'\t'<<s.fitRange.max<<'\t'<<s.fit.entries<<'\t'<<s.fit.result->Chi2()<<'\t'<<s.fit.result->Ndf()<<'\t'<<s.fit.result->Parameter(0)<<'\t'<<s.fit.result->ParError(0)<<"\t1\t"<<s.pedestal->Integral()<<'\t'<<s.selected->Integral()<<'\t'<<s.residual->Integral(1,s.residual->GetNbinsX())<<'\t'<<s.removedCount<<'\t'<<s.remainingEntries<<'\t'<<s.clippedBins<<'\n';
        std::cout<<"ch"<<s.ch<<": raw fit Gaussian="<<s.fit.result->Parameter(0)<<", mean="<<s.fit.result->Parameter(1)<<", sigma="<<s.sigma<<", scale=1; selected="<<s.selected->Integral()<<", remaining="<<s.residual->Integral(1,s.residual->GetNbinsX())<<'\n';
    }
    if(o.plots){
        gStyle->SetOptStat(0);
        const auto draw=[&](Spectrum& s,int panel){
            gPad->SetMargin(.13,.04,.14,.13);gPad->SetGrid();
            auto& h=panel==0?*s.raw:panel==1?*s.selected:*s.residual;
            const auto title="Run "+named(selected,"run")+", ADC ch"+std::to_string(s.ch);
            h.SetTitle((title+";Baseline sum - minimum sum [ADC counts];"+(panel==0?"Unselected events / bin":panel==1?"Selected events / bin":"Remaining counts / bin")).c_str());
            h.GetXaxis()->SetRangeUser(-4*s.sigma,panel==0?4*s.sigma:600);h.SetMinimum(-1111);h.SetMaximum(-1111);h.SetLineColor(panel==2?kBlue+1:kBlack);
            double peak=h.GetMaximum(),minimum=h.GetMinimum();
            if(panel!=2){s.pedestal->GetXaxis()->SetRangeUser(-4*s.sigma,panel==0?4*s.sigma:600);peak=std::max(peak,s.pedestal->GetMaximum());}
            h.SetMaximum(std::max(1.,peak*1.3));h.SetMinimum(minimum<0?minimum*1.15:0);h.Draw("E");
            if(panel!=2){s.pedestal->SetLineColor(kRed+1);s.pedestal->SetLineWidth(2);s.pedestal->Draw("HIST SAME");
                if(panel==0){s.fit.curve->SetLineColor(kMagenta+2);s.fit.curve->SetLineWidth(2);s.fit.curve->Draw("SAME");}
                TLegend legend(.5,.7,.95,.88);legend.AddEntry(&h,panel==0?"Unselected data":"Selected physics events","l");legend.AddEntry(s.pedestal.get(),"Unselected Gaussian, scale = 1","l");legend.DrawClone();}
        };
        for(auto& s:spectra){TCanvas canvas(("subtraction_ch"+std::to_string(s.ch)).c_str(),"Direct pedestal subtraction",2100,750);canvas.Divide(3,1);for(int panel=0;panel<3;++panel){canvas.cd(panel+1);draw(s,panel);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file("adc_pedestal_subtract_ch"+std::to_string(s.ch)+ext));}
        TCanvas canvas("pedestal_subtraction","Direct pedestal subtraction",2100,600*spectra.size());canvas.Divide(3,spectra.size());unsigned pad=0;for(auto& s:spectra)for(int panel=0;panel<3;++panel){canvas.cd(++pad);draw(s,panel);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file(std::string("adc_pedestal_subtract")+ext));
    }
    table.close();output.Close();require(!output.TestBit(TFile::kWriteError),"ROOT write error");directory.publish();
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: subtract_adc_pedestal PEDESTAL_GAUSSIAN.root UNSELECTED_BASELINE.root SELECTED_BASELINE.root OUTPUT_DIR [--fit-range LOW HIGH] [--range CH LOW HIGH ...] [--no-plots]\nDefault unselected fit range: [-3*pedestal_sigma,0). Gaussian peak constrained to [0,10] ADC. Subtract the unchanged fitted Gaussian in ALL regular bins, floor at zero, and decrement Entries by actual removed counts. No selected fitting/normalization.\n";return 0;}
    if(argc<5){std::cerr<<"specify pedestal Gaussian, unselected baseline, selected baseline ROOT and output directory\n";return 1;}
    try{gROOT->SetBatch(true);analyze(parse(argc,argv));return 0;}catch(const std::exception& e){std::cerr<<"subtract_adc_pedestal: "<<e.what()<<'\n';return 1;}
}
