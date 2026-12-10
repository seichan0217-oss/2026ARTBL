#include "AdcPeakFit.h"
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <filesystem>
#include <iostream>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
double probability(double x,double mean,double sigma){return .5*(std::erf((x+.5-mean)/(std::sqrt(2.)*sigma))-std::erf((x-.5-mean)/(std::sqrt(2.)*sigma)));}
void fixture(const fs::path& path,bool selected){
 TFile f(path.c_str(),"RECREATE");TNamed("run","1172").Write();TNamed("input_source",selected?"physics":"rayraw").Write();TParameter<int>("sum_points",5).Write();TParameter<double>("adc_sample_rate_mhz",75).Write();
 for(unsigned ch:{1,2,5,6}){
  TH1D h(("adc_baseline_subtracted_ch"+std::to_string(ch)).c_str(),"",401,-200.5,200.5);h.SetDirectory(nullptr);double total=0;
  for(int b=1;b<=h.GetNbinsX();++b){double x=h.GetBinCenter(b);double y=(selected?(ch==6?0:ch==2?3:1000):100000)*probability(x,4+ch/3.,10+ch)+(x>=50&&x<=100?100:0);
   if(selected&&ch==1&&x==-2)y=0;
   if(selected&&ch==6&&x==5)y=1; // Occupied bin below the unchanged template, with no negative-side entries.
   h.SetBinContent(b,y);h.SetBinError(b,std::sqrt(y));total+=y;}
  if(selected){h.SetBinContent(0,3);h.SetBinError(0,std::sqrt(3.));h.SetBinContent(402,7);h.SetBinError(402,std::sqrt(7.));total+=10;}
  h.SetEntries(total);h.Write();
 }
}
void calibration(const fs::path& path){TFile f(path.c_str(),"RECREATE");TNamed("run","1173").Write();TParameter<int>("sum_points",5).Write();TParameter<double>("adc_sample_rate_mhz",75).Write();
 for(unsigned ch:{1,2,5,6}){TH1D h("calibration","",401,-200.5,200.5);h.SetDirectory(nullptr);for(int b=1;b<=401;++b){double y=100000*probability(h.GetBinCenter(b),0,10+ch);h.SetBinContent(b,y);h.SetBinError(b,std::sqrt(y));}h.SetEntries(100000);auto fit=fitAdcComponent(h,{-60,60},false,"gaussian");require(fit.usable(),"calibration fixture fit failed");fit.result->SetName(("gaussian_fit_result_ch"+std::to_string(ch)).c_str());fit.result->Write();}}
int execute(const char* binary,const fs::path& dir,const std::string& out,std::vector<std::string> extras={}){
 auto pid=fork();require(pid>=0,"fork failed");if(!pid){std::vector<std::string> args{binary,(dir/"cal.root").string(),(dir/"raw.root").string(),(dir/"selected.root").string(),(dir/out).string(),"--no-plots"};args.insert(args.end(),extras.begin(),extras.end());std::vector<char*> raw;for(auto& s:args)raw.push_back(s.data());raw.push_back(nullptr);execv(binary,raw.data());_exit(127);}int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}

void check(const fs::path& dir,const std::string& out,bool manual){
 TFile f((dir/out/"adc_pedestal_subtract.root").c_str()),source((dir/"selected.root").c_str());require(!f.IsZombie(),"subtraction ROOT missing");
 require(f.Get<TNamed>("template_covariance")&&f.Get<TNamed>("uncertainty"),"missing uncertainty contract");
 require(f.Get<TParameter<double>>("template_scale_factor")->GetVal()==1,"template was rescaled");
 require(!f.Get("selected_pedestal_gaussian_ch1")&&!f.Get("control_entries_ch1"),"selected fit or count normalization remains");
 for(unsigned ch:{1,2,5,6}){auto suffix="_ch"+std::to_string(ch);auto* g=f.Get<TF1>(("pedestal_gaussian"+suffix).c_str());auto* fit=f.Get<TFitResult>(("pedestal_fit_result"+suffix).c_str());
  require(g&&fit&&fit->IsValid()&&fit->NFreeParameters()==2,"raw fit did not fix sigma");
  require(std::abs(g->GetParameter(2)-(10+ch))<.01&&std::abs(g->GetParameter(1)-(4+ch/3.))<.01,"raw pedestal shape not recovered");
  require(std::abs(g->GetParameter(0)-100000)<10,"raw amplitude was refitted/rescaled using selected events");
  auto* residual=f.Get<TH1D>(("signal_subtracted"+suffix).c_str());auto* pedestal=f.Get<TH1D>(("pedestal_template"+suffix).c_str());auto* removed=f.Get<TH1D>(("pedestal_removed"+suffix).c_str());auto* selected=f.Get<TH1D>(("selected"+suffix).c_str());auto* original=source.Get<TH1D>(("adc_baseline_subtracted"+suffix).c_str());
  require(residual&&pedestal&&removed&&selected,"missing output distributions");
  double totalRemoved=0;bool fullyRemoved=false,partiallyRemoved=false;
  for(int b=1;b<=selected->GetNbinsX();++b){const double y=original->GetBinContent(b),x=selected->GetBinCenter(b);
   require(selected->GetBinContent(b)==y,"selected input changed");
   const double model=g->GetParameter(0)*probability(x,g->GetParameter(1),g->GetParameter(2));
   require(std::abs(pedestal->GetBinContent(b)-model)<1e-8,"template differs from the unchanged raw Gaussian");
   const double expectedRemaining=std::max(0.,y-model),expectedRemoved=std::min(y,model);
   require(std::abs(residual->GetBinContent(b)-expectedRemaining)<1e-8,"zero-floor subtraction wrong");
   require(std::abs(removed->GetBinContent(b)-expectedRemoved)<1e-8,"removed counts exceed observed counts or differ from model");
   totalRemoved+=expectedRemoved;fullyRemoved|=y>0&&expectedRemaining==0;partiallyRemoved|=y>model&&model>0;
   const double dx=1e-4,p=probability(x,g->GetParameter(1),g->GetParameter(2));
   const double derivative=g->GetParameter(0)*(probability(x,g->GetParameter(1)+dx,g->GetParameter(2))-probability(x,g->GetParameter(1)-dx,g->GetParameter(2)))/(2*dx);
   const double modelVar=p*p*fit->CovMatrix(0,0)+derivative*derivative*fit->CovMatrix(1,1)+2*p*derivative*fit->CovMatrix(0,1);
   require(std::abs(std::pow(residual->GetBinError(b),2)-(expectedRemaining>0?y+modelVar:0))<1e-5*std::max(1.,std::abs(modelVar)),"raw covariance propagation wrong");
  }
  require(std::abs(pedestal->Integral()-100000)<10,"Gaussian not subtracted over full range");
  require(fullyRemoved&&partiallyRemoved,"test does not cover both fully and partially subtracted bins");
  require(residual->GetBinContent(residual->FindFixBin(5))==0,"oversubtracted bin did not stop at zero");
  require(std::abs(residual->GetEntries()-(original->GetEntries()-totalRemoved))<1e-7,"remaining Entries do not account for actual removed counts");
  require(std::abs(removed->GetEntries()-totalRemoved)<1e-7,"removed Entries wrong");
  require(residual->GetBinContent(0)==3&&residual->GetBinContent(402)==7,"under/overflow changed");
  require(!residual->GetListOfFunctions()->FindObject("artbl_signed_bin_difference"),"clipped nonnegative histogram still marked signed");
  require(g->GetParameter(1)>=0&&g->GetParameter(1)<=10,"Gaussian peak escaped [0,10]");
  if(ch==6)require(pedestal->Integral()>99990,"zero selected pedestal caused unwanted normalization");
  require(std::abs(residual->Integral()-(selected->Integral()-totalRemoved))<1e-7,"nonnegative integral inconsistent");
  if(manual)require(std::abs(g->GetXmin()-(ch==2?-35:-45))<1e-8,"manual/per-channel fit precedence wrong");
 }
}
int main(int argc,char** argv){if(argc!=2)return 1;std::string pattern="/tmp/artbl-adc-subtraction.XXXXXX";if(!mkdtemp(pattern.data()))return 1;const fs::path dir(pattern);
 try{
  TH1D displaced("displaced","",201,-100.5,100.5);displaced.SetDirectory(nullptr);
  for(int b=1;b<=201;++b){double n=1e6*probability(displaced.GetBinCenter(b),25,11);displaced.SetBinContent(b,n);displaced.SetBinError(b,std::sqrt(n));}displaced.SetEntries(1e6);
  auto bounded=fitAdcFixedSigma(displaced,{-40,0},11,25,"bounded_gaussian");
  require(bounded.usable()&&bounded.curve->GetParameter(1)>=0&&bounded.curve->GetParameter(1)<=10,"Gaussian peak constraint not enforced for displaced source");
  require(bounded.status=="mean_at_limit","boundary Gaussian fit not flagged");
  calibration(dir/"cal.root");fixture(dir/"raw.root",false);fixture(dir/"selected.root",true);auto modified=fs::last_write_time(dir/"selected.root");auto rawModified=fs::last_write_time(dir/"raw.root");
  require(execute(argv[1],dir,"default")==0,"direct subtraction failed");check(dir,"default",false);
  require(execute(argv[1],dir,"manual",{"--fit-range","-45","0","--range","2","-35","0"})==0,"manual subtraction failed");check(dir,"manual",true);
  require(execute(argv[1],dir,"invalid",{"--fit-range","10","-10"})!=0&&!fs::exists(dir/"invalid"),"inverted range accepted");
  require(execute(argv[1],dir,"no_selected_fit",{"--selected-fit-range","-30","10"})!=0,"selected fitting option accepted");
  require(fs::last_write_time(dir/"selected.root")==modified&&fs::last_write_time(dir/"raw.root")==rawModified,"source ROOT modified");
  fs::remove_all(dir);std::cout<<"Unchanged raw Gaussian amplitude across selected samples, fixed sigma, all-bin zero-floor subtraction, reduced Entries, peak constraint, covariance and immutable inputs passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}}
