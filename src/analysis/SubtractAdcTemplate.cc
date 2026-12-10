#include "AdcPeakFit.h"
#include "common/HistogramLegend.h"
#include "OutputDirectory.h"
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <fstream>
#include <iostream>
#include <map>
namespace {
namespace fs=std::filesystem;
void require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
struct Options{fs::path reference,raw,selected,output;std::optional<AdcFitRange> range;std::map<unsigned,AdcFitRange> ranges;bool plots=true;};
double number(const char* arg){std::size_t n=0;std::string s(arg);double x=std::stod(s,&n);require(n==s.size()&&std::isfinite(x),"expected finite number");return x;}
Options parse(int argc,char** argv){Options o;o.reference=argv[1];o.raw=argv[2];o.selected=argv[3];o.output=argv[4];
 for(int i=5;i<argc;++i){std::string flag=argv[i];if(flag=="--no-plots"){o.plots=false;continue;}unsigned ch=0;
  if(flag=="--range"){require(i+3<argc,"--range needs CH LOW HIGH");double x=number(argv[++i]);require(x>=0&&x<32&&x==std::floor(x),"invalid channel");ch=x;}
  else require(flag=="--fit-range"&&i+2<argc,"expected --fit-range LOW HIGH or --range CH LOW HIGH");
  double low=number(argv[++i]),high=number(argv[++i]);require(low<high,"range must increase");
  if(flag=="--range")require(o.ranges.emplace(ch,AdcFitRange{low,high}).second,"duplicate channel range");else o.range=AdcFitRange{low,high};
 }return o;}
void write(const TObject& obj){require(obj.Write()>0,"cannot write "+std::string(obj.GetName()));}
std::string named(TFile& file,const char* key){auto* value=file.Get<TNamed>(key);return value?value->GetTitle():"unspecified";}
std::unique_ptr<TH1D> clone(const TH1D& source,const std::string& name){auto h=std::unique_ptr<TH1D>(static_cast<TH1D*>(source.Clone(name.c_str())));h->SetDirectory(nullptr);h->GetListOfFunctions()->Clear();h->GetXaxis()->SetRange(0,0);return h;}
double integral(const TH1D& h){return h.Integral(1,h.GetNbinsX());}
double localPeak(const TH1D& h){double best=-1,peak=0;for(int b=1;b<=h.GetNbinsX();++b){const double x=h.GetBinCenter(b);if(x< -20||x>20)continue;double sum=0;for(int j=std::max(1,b-2);j<=std::min(h.GetNbinsX(),b+2);++j)sum+=h.GetBinContent(j);if(sum>best){best=sum;peak=x;}}return peak;}
struct Spectrum{unsigned ch,clipped=0;double removedCount=0,remaining=0,referencePeak=0,rawPeak=0;AdcFitRange range;AdcTemplateFit fit;std::unique_ptr<TH1D> reference,raw,selected,model,residual,removed;};
void analyze(const Options& o){
 TFile reference(o.reference.c_str()),raw(o.raw.c_str()),selected(o.selected.c_str());require(!reference.IsZombie()&&!raw.IsZombie()&&!selected.IsZombie(),"cannot open saved baseline ROOT inputs");
 const auto destination=o.output/"adc_pedestal_template.root";if(fs::exists(destination))for(const auto& path:{o.reference,o.raw,o.selected})require(!fs::equivalent(path,destination),"output must differ from inputs");
 require(named(reference,"input_source")=="rayraw"&&named(raw,"input_source")=="rayraw"&&named(selected,"input_source")=="physics","expected pedestal RAYRAW, unselected RAYRAW and selected physics baseline histograms");
 require(named(raw,"run")==named(selected,"run"),"unselected and selected runs differ");
 for(auto* source:{&reference,&raw}){
  auto* points=source->Get<TParameter<int>>("sum_points");auto* target=selected.Get<TParameter<int>>("sum_points");require(points&&target&&points->GetVal()==target->GetVal(),"baseline sum point counts differ or are missing");
  auto* rate=source->Get<TParameter<double>>("adc_sample_rate_mhz");auto* targetRate=selected.Get<TParameter<double>>("adc_sample_rate_mhz");require(rate&&targetRate&&rate->GetVal()==targetRate->GetVal(),"baseline sampling rates differ or are missing");
 }
 std::vector<Spectrum> spectra;
 for(unsigned ch=0;ch<32;++ch){const auto suffix="_ch"+std::to_string(ch),key="adc_baseline_subtracted"+suffix;auto* target=selected.Get<TH1D>(key.c_str());if(!target)continue;
  auto* ped=reference.Get<TH1D>(key.c_str());auto* data=raw.Get<TH1D>(key.c_str());require(ped&&data,"missing reference/unselected channel "+std::to_string(ch));
  require(target->GetNbinsX()==ped->GetNbinsX(),"selected/template bin count differs");
  Spectrum s;s.ch=ch;s.reference=clone(*ped,"pedestal_reference"+suffix);s.raw=clone(*data,"unselected"+suffix);s.selected=clone(*target,"selected"+suffix);
  double q=0,fraction=.005;s.reference->GetQuantiles(1,&q,&fraction);const auto lower=s.reference->GetXaxis()->GetBinLowEdge(std::max(1,s.reference->FindFixBin(q)));
  s.range=o.ranges.count(ch)?o.ranges.at(ch):o.range.value_or(AdcFitRange{lower,0});
  s.fit=fitAdcTemplate(*s.raw,*s.reference,s.range);require(s.fit.status=="ok","unselected template fit failed for ch"+std::to_string(ch)+": "+s.fit.status);
  s.referencePeak=localPeak(*s.reference);s.rawPeak=localPeak(*s.raw);
  s.model=clone(*s.reference,"pedestal_template"+suffix);s.model->Reset("ICES");s.removed=clone(*s.model,"pedestal_removed"+suffix);s.residual=clone(*s.selected,"signal_subtracted"+suffix);
  for(int b=1;b<=target->GetNbinsX();++b){require(target->GetBinLowEdge(b)==ped->GetBinLowEdge(b)&&target->GetBinWidth(b)==ped->GetBinWidth(b),"selected/template bin edges differ");
   const double n=target->GetBinContent(b),t=ped->GetBinContent(b),expected=s.fit.scale*t;require(n>=0&&std::isfinite(n),"invalid selected counts");
   const double variance=t*t*s.fit.error*s.fit.error+s.fit.scale*s.fit.scale*std::pow(ped->GetBinError(b),2);
   s.model->SetBinContent(b,expected);s.model->SetBinError(b,std::sqrt(variance));
   const double removed=std::min(n,expected),remaining=std::max(0.,n-expected);s.removedCount+=removed;s.clipped+=n>0&&remaining==0;
   s.removed->SetBinContent(b,removed);s.removed->SetBinError(b,n<=expected?target->GetBinError(b):std::sqrt(variance));
   s.residual->SetBinContent(b,remaining);s.residual->SetBinError(b,remaining>0?std::sqrt(std::pow(target->GetBinError(b),2)+variance):0);
  }
  s.model->ResetStats();s.model->SetEntries(integral(*s.model));s.removed->ResetStats();s.removed->SetEntries(s.removedCount);
  s.remaining=std::max(0.,target->GetEntries()-s.removedCount);s.residual->ResetStats();s.residual->SetEntries(s.remaining);
  std::ostringstream summary;summary<<std::setprecision(4)<<"Pedestal template fit\nFit range = ["<<s.range.min<<", "<<s.range.max<<")\nScale = "<<s.fit.scale<<" #pm "<<s.fit.error<<"\n#chi^{2}/NDF = "<<s.fit.chi2<<" / "<<s.fit.ndf<<" = "<<(s.fit.ndf>0?s.fit.chi2/s.fit.ndf:0);
  artbl::plot::setHistogramFitSummary(*s.raw,summary.str());spectra.push_back(std::move(s));
 }
 require(!spectra.empty(),"no saved selected baseline histograms");for(const auto& item:o.ranges)require(std::any_of(spectra.begin(),spectra.end(),[&](const auto& s){return s.ch==item.first;}),"fit range specified for missing channel");
 OutputDirectory directory(o.output,true);TFile output(directory.file("adc_pedestal_template.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create template output");
 write(TNamed("pedestal_reference_root",fs::absolute(o.reference).c_str()));write(TNamed("unselected_baseline_root",fs::absolute(o.raw).c_str()));write(TNamed("selected_baseline_root",fs::absolute(o.selected).c_str()));
 write(TNamed("run",named(raw,"run").c_str()));write(TNamed("pedestal_run",named(reference,"run").c_str()));
 write(TNamed("definition","Pedestal run empirical baseline histogram, no Gaussian, horizontal shift, smoothing or rebinning. Fit only multiplier A to unselected data. Apply identical A*T to selected data in all regular bins; residual=max(0,selected-A*T), removed=min(selected,A*T), residual Entries=input Entries-actual removed counts. No selected fitting/normalization or event deletion. Under/overflow retained."));
 write(TNamed("fit_method","Unselected Pearson chi-square=sum((D-A*T)^2/(A*T+A^2*Var(T))), one nonnegative scale parameter, Minuit2; data variance uses expected counts so data-zero/template-positive bins remain usable. Template-zero/data-positive bins contribute (D^2/Var(D)) independently of A. Empty-empty bins excluded; half-open bin-center ranges. Default range is template lower 0.5% quantile bin edge to 0 ADC."));
 write(TNamed("uncertainty","Scale error from chi-square Hessian. Template prediction variance=T_i^2*Var(A)+A^2*Var(T_i). Scale/template-bin covariance and overlap between unselected fit and selected data are not included; approximate errors. Positive residual variance adds selected bin variance; clipped zero bins use zero local-derivative variance, not a boundary confidence interval. Template shape is empirical with finite statistics."));
 write(TNamed("peak_diagnostic","Five-bin moving sum maximum in [-20,20] ADC; diagnostic only, never shifts or deforms reference bins."));
 std::ofstream table(directory.file("adc_pedestal_template.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17);
 table<<"channel\tstatus\tinput_selected_entries\tfit_min_adc\tfit_max_adc_exclusive\tunselected_fit_entries\treference_fit_entries\tscale\tscale_error\tchi2\tndf\treference_peak_adc\tunselected_peak_adc\treference_total_counts\tscaled_template_total_counts\tactual_removed_events\tremaining_entries\tremaining_regular_bin_integral\tfully_removed_occupied_bins\n";
 for(auto& s:spectra){output.cd();const auto suffix="_ch"+std::to_string(s.ch);for(auto* h:{s.reference.get(),s.raw.get(),s.selected.get(),s.model.get(),s.residual.get(),s.removed.get()})write(*h);
  const auto parameter=[&](const char* key,double value){write(TParameter<double>((std::string(key)+suffix).c_str(),value));};
  parameter("scale",s.fit.scale);parameter("scale_error",s.fit.error);parameter("fit_chi2",s.fit.chi2);parameter("fit_ndf",s.fit.ndf);parameter("fit_min",s.range.min);parameter("fit_max_exclusive",s.range.max);parameter("removed_events",s.removedCount);parameter("remaining_entries",s.remaining);write(TNamed(("fit_status"+suffix).c_str(),s.fit.status.c_str()));
  table<<s.ch<<'\t'<<s.fit.status<<'\t'<<s.selected->GetEntries()<<'\t'<<s.range.min<<'\t'<<s.range.max<<'\t'<<s.fit.dataEntries<<'\t'<<s.fit.referenceEntries<<'\t'<<s.fit.scale<<'\t'<<s.fit.error<<'\t'<<s.fit.chi2<<'\t'<<s.fit.ndf<<'\t'<<s.referencePeak<<'\t'<<s.rawPeak<<'\t'<<integral(*s.reference)<<'\t'<<integral(*s.model)<<'\t'<<s.removedCount<<'\t'<<s.remaining<<'\t'<<integral(*s.residual)<<'\t'<<s.clipped<<'\n';
  std::cout<<"ch"<<s.ch<<": A="<<s.fit.scale<<" +/- "<<s.fit.error<<", chi2/ndf="<<s.fit.chi2<<'/'<<s.fit.ndf<<", local peaks template/raw="<<s.referencePeak<<'/'<<s.rawPeak<<", removed="<<s.removedCount<<", remaining Entries="<<s.remaining<<'\n';
 }
 if(o.plots){gStyle->SetOptStat(0);const auto draw=[&](Spectrum& s,int panel){
  gPad->SetMargin(.13,.04,.14,.13);gPad->SetGrid();auto& h=panel==0?*s.raw:panel==1?*s.selected:*s.residual;
  h.SetTitle(("Run "+named(raw,"run")+", ADC ch"+std::to_string(s.ch)+";Baseline sum - minimum sum [ADC counts];"+(panel==0?"Unselected events / bin":panel==1?"Selected events / bin":"Remaining counts / bin")).c_str());
  h.GetXaxis()->SetRangeUser(std::min(-100.,s.range.min),panel==0?100.:600.);h.SetMinimum(0);h.SetMaximum(-1111);h.SetLineColor(panel==2?kBlue+1:kBlack);double maximum=h.GetMaximum();
  if(panel!=2){s.model->GetXaxis()->SetRangeUser(std::min(-100.,s.range.min),panel==0?100.:600.);maximum=std::max(maximum,s.model->GetMaximum());}
  h.SetMaximum(std::max(1.,maximum*(panel==0?2.2:1.3)));h.Draw("E");if(panel!=2){s.model->SetLineColor(kRed+1);s.model->SetLineWidth(2);s.model->Draw("HIST SAME");}
 };
 for(auto& s:spectra){TCanvas canvas(("template_ch"+std::to_string(s.ch)).c_str(),"Empirical pedestal subtraction",2100,750);canvas.Divide(3,1);for(int panel=0;panel<3;++panel){canvas.cd(panel+1);draw(s,panel);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file("adc_pedestal_template_ch"+std::to_string(s.ch)+ext));}
 TCanvas canvas("adc_pedestal_template","Empirical pedestal subtraction",2100,600*spectra.size());canvas.Divide(3,spectra.size());unsigned pad=0;for(auto& s:spectra)for(int panel=0;panel<3;++panel){canvas.cd(++pad);draw(s,panel);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file(std::string("adc_pedestal_template")+ext));
 }
 table.close();output.Close();require(!output.TestBit(TFile::kWriteError),"cannot save ROOT output");directory.publish();
}
}
int main(int argc,char** argv){if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: subtract_adc_template PEDESTAL_BASELINE.root UNSELECTED_BASELINE.root SELECTED_BASELINE.root OUTPUT_DIR [--fit-range LOW HIGH] [--range CH LOW HIGH ...] [--no-plots]\nDefault fit range: template lower 0.5% quantile bin edge to 0 ADC. Only multiplier is fitted on unselected data; no Gaussian, shifting or smoothing.\n";return 0;}if(argc<5)return 1;try{gROOT->SetBatch(true);analyze(parse(argc,argv));return 0;}catch(const std::exception& e){std::cerr<<"subtract_adc_template: "<<e.what()<<'\n';return 1;}}
