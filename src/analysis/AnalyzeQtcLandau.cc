#include "common/HistogramLegend.h"
#include "AdcPeakFit.h"
#include "PoissonLandauFit.h"
#include "RootInput.h"
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <vector>
namespace fs = std::filesystem;
struct Spectrum {
    unsigned ch; std::string detector; std::vector<double> values;
    Long64_t missing = 0, invalid = 0, zero = 0;
    std::unique_ptr<TH1D> histogram; AdcComponentFit fit; AdcFitRange range{};
};
double number(const char* text) {
    std::size_t end = 0; const std::string s(text); double v = std::stod(s, &end);
    if (end != s.size() || !std::isfinite(v)) throw std::runtime_error("expected finite number: " + s);
    return v;
}
void draw(Spectrum& s, bool compound) {
    auto& h = *s.histogram; h.SetLineColor(kBlack); h.SetTitle((s.detector + " (HR ch" + std::to_string(s.ch) + ");QTC [ns];Events / bin").c_str());
    h.SetMaximum(std::max(1.0, 1.7*h.GetBinContent(h.GetMaximumBin())));
    h.Draw("E"); if (s.fit.curve) {s.fit.curve->SetLineColor(kRed+1); s.fit.curve->SetLineWidth(2); s.fit.curve->Draw("SAME");}
    TLatex text; text.SetNDC(); text.SetTextSize(0.027);
    text.DrawLatex(0.14,0.94,Form("Fit status: %s",s.fit.status.c_str()));
    if(compound&&s.fit.result)text.DrawLatex(.14,.90,Form("Compound mode = %.3g ns",poissonLandauMode(*s.fit.result,s.range)));
}
int main(int argc, char** argv) {
    try {
        if (argc < 3) throw std::runtime_error("usage: analyze_qtc_landau EVENTS.root OUTPUT_DIR [--bin-width NS] [--range HR_CH MIN_NS MAX_NS] [--model landau|poisson_landau] [--no-plots]");
        std::string model="landau";
        double binWidth = 2; bool plots = true; std::map<unsigned,AdcFitRange> ranges;
        for (int i=3; i<argc; ++i) {
            const std::string arg(argv[i]);
            if (arg == "--model" && i+1<argc) model=argv[++i];
            else if (arg == "--bin-width" && i+1<argc) {binWidth=number(argv[++i]); if (!(binWidth>0)) throw std::runtime_error("bin width must be positive");}
            else if (arg == "--range" && i+3<argc) {
                const double ch=number(argv[++i]), low=number(argv[++i]), high=number(argv[++i]);
                if (ch<0 || ch>=19 || std::floor(ch)!=ch || low<0 || low>=high || !ranges.emplace(unsigned(ch),AdcFitRange{low,high}).second) throw std::runtime_error("invalid/duplicate QTC range");
            } else if (arg == "--no-plots") plots=false;
            else throw std::runtime_error("unknown/incomplete argument: "+arg);
        }
        if(model!="landau" && model!="poisson_landau") throw std::runtime_error("unknown QTC model");
        const bool compound=model=="poisson_landau";
        const std::string stem=compound?"qtc_poisson_landau":"qtc_landau";
        RootInput input(argv[1],{"hr_has_hit","hr_qtc_ns"},"events");
        auto* source=input.tree()->GetCurrentFile(); auto* map=source->Get<TTree>("channel_map");
        if (!map) input.fail("missing channel_map");
        std::map<std::string,unsigned> wiring; std::set<unsigned> used;
        {
            TTreeReader reader(map); TTreeReaderValue<std::string> board(reader,"source"), detector(reader,"detector");TTreeReaderValue<UInt_t> ch(reader,"channel");
            while(reader.Next()) if(*board=="hr") {
                if (*ch>=19 || !used.insert(*ch).second || !wiring.emplace(*detector,*ch).second) input.fail("invalid/duplicate HR map");
            }
            input.checkEnd(reader);
        }
        std::vector<Spectrum> spectra;
        for (const auto& [name,ch]:wiring) if(name.rfind("qt_",0)==0 && name!="qt_unused") {
            const auto detector=name.substr(3); if(!wiring.count(detector)) input.fail("missing TDC detector mapping for "+name);
            Spectrum s{}; s.ch=ch; s.detector=detector; spectra.push_back(std::move(s));
        }
        if(spectra.empty()) input.fail("no mapped QTC channels");
        std::sort(spectra.begin(),spectra.end(),[](const auto& a,const auto& b){return a.ch<b.ch;});
        for(const auto& [ch,range]:ranges) {
            (void)range;
            if(std::none_of(spectra.begin(),spectra.end(),[ch](const auto& s){return s.ch==ch;})) throw std::runtime_error("fit range is not a mapped QTC channel");
        }
        TTreeReader reader(input.tree());TTreeReaderArray<Bool_t> has(reader,"hr_has_hit"); TTreeReaderArray<Double_t> qtc(reader,"hr_qtc_ns");
        Long64_t events=0;
        while(reader.Next()) {
            ++events; if(has.GetSize()!=19 || qtc.GetSize()!=19) input.fail("expected 19-element HR arrays");
            for(auto& s:spectra) {
                if(!has[s.ch]) {++s.missing;continue;}
                const double q=qtc[s.ch]; if(!std::isfinite(q) || q<0) {++s.invalid;continue;}
                s.values.push_back(q); if(q==0) ++s.zero;
            }
        }
        input.checkEnd(reader);
        // Retain every finite nonnegative QTC in the spectrum, including zero.
        // Automatic fit bounds are empirical 0.5%/99.5% quantiles of positive values.
        for(auto& s:spectra) {
            std::sort(s.values.begin(),s.values.end());
            const double upper=std::max(binWidth,s.values.empty()?binWidth:binWidth*(std::floor(s.values.back()/binWidth)+1));
            if(upper/binWidth>1000000) throw std::runtime_error("QTC histogram exceeds one million bins; increase bin width");
            s.histogram=std::make_unique<TH1D>(("qtc_ch"+std::to_string(s.ch)).c_str(),"",int(std::llround(upper/binWidth)),0,upper);s.histogram->SetDirectory(nullptr);
            for(double q:s.values) s.histogram->Fill(q);
            if(ranges.count(s.ch)) s.range=ranges.at(s.ch);
            else {
                const auto first=std::upper_bound(s.values.begin(),s.values.end(),0.0);const auto n=std::distance(first,s.values.end());
                if(n>1) s.range={*(first+std::ptrdiff_t(.005*(n-1))),*(first+std::ptrdiff_t(.995*(n-1)))};
                if(s.range.max<=s.range.min) s.range={0,upper};
            }
            std::cout<<"Fitting "<<model<<" HR ch"<<s.ch<<std::endl;
            s.fit=compound?fitPoissonLandau(*s.histogram,s.range,"poisson_landau_ch"+std::to_string(s.ch)):fitAdcComponent(*s.histogram,s.range,true,"landau_ch"+std::to_string(s.ch));
            if(s.fit.curve && !compound) s.fit.curve->SetParNames("normalization_events","physical_MPV_ns","landau_width_ns");
        }
        const fs::path directory(argv[2]);fs::create_directories(directory);
        std::ofstream table(directory/(stem+".tsv"));if(!table) throw std::runtime_error("cannot write fit table");
        table<<std::setprecision(17)<<"detector\thr_channel\tphysics_events\tqtc_entries\tmissing\tinvalid\tzero\tbin_width_ns\tfit_min_ns\tfit_max_ns\tfit_entries\trange_policy\tstatus\tmpv_ns\tmpv_error_ns\twidth_ns\twidth_error_ns\tchi2\tndf\tchi2_ndf\tprobability";
        if(compound) table<<"\tlambda\tlambda_error\tsingle_mpv_ns\tsingle_mpv_error_ns\tsingle_width_ns\tsingle_width_error_ns";
        table<<"\n";
        TFile output((directory/(stem+".root")).c_str(),"RECREATE");if(output.IsZombie()) throw std::runtime_error("cannot write ROOT output");
        TNamed("events_input",fs::absolute(argv[1]).c_str()).Write();
        TNamed("selection","Saved physical events; require only the QTC channel's hr_has_hit and finite nonnegative hr_qtc_ns; no extra TDC, TOF, ADC or region cuts; zeros retained in spectra").Write();
        TNamed("fit_definition",compound?"Compound Poisson-Landau: X=sum of N independent ROOT Landau responses, N~Poisson(lambda); zero origin fixed; n-fold location=n*(single_MPV+width*(0.22278298+log(n))), n-fold width=n*width; n=0 atom at zero; free normalization, lambda [0.02,50], single MPV [0,2*max(fit_max,span)], width [0.01*bin_width,span]; bin-integrated observed-error chi-square excluding empty bins; mode is maximum of continuous mixture within fit range, uncertainty not estimated; no total Landau width; lambda is a statistical parameter, QTC need not be linear in charge":"Bin-integrated Landau, observed-error chi-square (ROOT QRSN0); empty bins excluded; free normalization, actual density MPV and width; zero excluded only from automatic quantile-bound calculation; probabilities assume a single Landau model").Write();
        for(const char* name:{"channel_map","build_config"}) if(auto* tree=source->Get<TTree>(name)){output.cd();auto* copy=tree->CloneTree();copy->Write();delete copy;}
        gROOT->SetBatch();gStyle->SetOptStat(0);
        for(auto& s:spectra) {
            output.cd();s.histogram->Write();if(s.fit.curve) s.fit.curve->Write();if(s.fit.result) s.fit.result->Write(("fit_result_ch"+std::to_string(s.ch)).c_str());
            table<<s.detector<<'\t'<<s.ch<<'\t'<<events<<'\t'<<s.values.size()<<'\t'<<s.missing<<'\t'<<s.invalid<<'\t'<<s.zero<<'\t'<<binWidth<<'\t'<<s.range.min<<'\t'<<s.range.max<<'\t'<<s.fit.entries<<'\t'<<(ranges.count(s.ch)?"manual":"positive_quantile_0.005_0.995")<<'\t'<<s.fit.status;
            if(s.fit.result) {const auto& r=*s.fit.result;if(compound) table<<'\t'<<poissonLandauMode(r,s.range)<<"\tNA\tNA\tNA";else table<<'\t'<<r.Parameter(1)<<'\t'<<r.ParError(1)<<'\t'<<r.Parameter(2)<<'\t'<<r.ParError(2);table<<'\t'<<r.Chi2()<<'\t'<<r.Ndf()<<'\t'<<(r.Ndf()?r.Chi2()/r.Ndf():0)<<'\t'<<r.Prob();}
            else table<<"\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA";
            if(compound) {if(s.fit.result) {const auto& r=*s.fit.result;for(unsigned j=1;j<4;++j)table<<'\t'<<r.Parameter(j)<<'\t'<<r.ParError(j);}else table<<"\tNA\tNA\tNA\tNA\tNA\tNA";}
            table<<'\n';
            if(plots) {
                TCanvas canvas("channel","",1000,700);draw(s,compound);
                const auto plotStem=(directory/(stem+"_ch"+std::to_string(s.ch))).string();
                saveHistogramCanvas(canvas, (plotStem+".png").c_str());saveHistogramCanvas(canvas, (plotStem+".pdf").c_str());
                canvas.SetLogy();s.histogram->SetMinimum(.5);saveHistogramCanvas(canvas, (plotStem+"_log.png").c_str());s.histogram->SetMinimum(0);
            }
        }
        if(plots) {
            TCanvas overview("overview","",1500,1100);const int rows=int((spectra.size()+2)/3);overview.Divide(3,rows);
            for(std::size_t i=0;i<spectra.size();++i){overview.cd(int(i+1));draw(spectra[i],compound);}
            saveHistogramCanvas(overview, (directory/(stem+"_all.png")).c_str());saveHistogramCanvas(overview, (directory/(stem+"_all.pdf")).c_str());
        }
        output.Close();if(!table) throw std::runtime_error("failed writing fit table");
        std::cout<<events<<" physical events; "<<spectra.size()<<" QTC spectra; outputs: "<<directory<<'\n';return 0;
    }catch(const std::exception& error){std::cerr<<"analyze_qtc_landau: "<<error.what()<<'\n';return 1;}
}
