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
void fixture(const fs::path& path,int source,double selectedGain=1){
 TFile f(path.c_str(),"RECREATE");TNamed("run",source==0?"1173":"1172").Write();TNamed("input_source",source==2?"physics":"rayraw").Write();TParameter<int>("sum_points",5).Write();TParameter<double>("adc_sample_rate_mhz",75).Write();
 for(unsigned ch:{1,2,5,6}){TH1D h(("adc_baseline_subtracted_ch"+std::to_string(ch)).c_str(),"",301,-100.5,200.5);h.SetDirectory(nullptr);double total=0;
  for(int b=1;b<=301;++b){const double x=h.GetBinCenter(b),shape=1000*(.8*std::exp(-std::abs(x-3)/9)+.2*std::exp(-std::abs(x-12)/23));
   const double n=source==0?shape:source==1?(.02+.01*ch)*shape+(x>=60&&x<=120?100:0):selectedGain*(.001*shape+(x>=60&&x<=120?100:0));
   h.SetBinContent(b,n);h.SetBinError(b,std::sqrt(n));total+=n;
  }h.SetBinContent(0,3);h.SetBinError(0,std::sqrt(3.));h.SetBinContent(302,7);h.SetBinError(302,std::sqrt(7.));h.SetEntries(total+10);h.Write();
 }
}
int execute(const char* binary,const fs::path& dir,const std::string& out,const std::vector<std::string>& extras={},const std::string& selected="selected.root"){
 auto pid=fork();require(pid>=0,"fork failed");if(!pid){std::vector<std::string> args{binary,(dir/"pedestal.root").string(),(dir/"raw.root").string(),(dir/selected).string(),(dir/out).string(),"--no-plots"};args.insert(args.end(),extras.begin(),extras.end());std::vector<char*> raw;for(auto& s:args)raw.push_back(s.data());raw.push_back(nullptr);execv(binary,raw.data());_exit(127);}int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
void check(const fs::path& dir,const std::string& out,bool manual){
 TFile f((dir/out/"adc_pedestal_template.root").c_str()),selectedFile((dir/"selected.root").c_str()),refFile((dir/"pedestal.root").c_str());require(!f.IsZombie(),"template output missing");
 require(std::string(f.Get<TNamed>("definition")->GetTitle()).find("no Gaussian")!=std::string::npos,"template still uses Gaussian");
 for(unsigned ch:{1,2,5,6}){const auto suffix="_ch"+std::to_string(ch);auto* scale=f.Get<TParameter<double>>(("scale"+suffix).c_str());auto* error=f.Get<TParameter<double>>(("scale_error"+suffix).c_str());
  require(scale&&error&&std::abs(scale->GetVal()-(.02+.01*ch))<1e-6,"wrong empirical scale");require(error->GetVal()>0,"scale error missing");
  auto* ref=f.Get<TH1D>(("pedestal_reference"+suffix).c_str());auto* model=f.Get<TH1D>(("pedestal_template"+suffix).c_str());auto* residual=f.Get<TH1D>(("signal_subtracted"+suffix).c_str());auto* removed=f.Get<TH1D>(("pedestal_removed"+suffix).c_str());
  auto* original=selectedFile.Get<TH1D>(("adc_baseline_subtracted"+suffix).c_str());auto* originalRef=refFile.Get<TH1D>(("adc_baseline_subtracted"+suffix).c_str());require(ref&&model&&residual&&removed,"missing empirical distributions");
  double totalRemoved=0;bool clipped=false,partial=false;
  for(int b=1;b<=301;++b){const double t=originalRef->GetBinContent(b),n=original->GetBinContent(b),m=scale->GetVal()*t;
   require(ref->GetBinContent(b)==t,"empirical shape changed, smoothed or shifted");require(std::abs(model->GetBinContent(b)-m)<1e-10,"scaled shape differs");
   require(std::abs(residual->GetBinContent(b)-std::max(0.,n-m))<1e-9,"clipped subtraction wrong");
   require(std::abs(removed->GetBinContent(b)-std::min(n,m))<1e-9,"removed counts wrong");totalRemoved+=std::min(n,m);clipped|=n>0&&m>=n;partial|=n>m&&m>0;
   const double variance=t*t*error->GetVal()*error->GetVal()+scale->GetVal()*scale->GetVal()*t;
   require(std::abs(std::pow(model->GetBinError(b),2)-variance)<1e-7,"template/normalization statistics not propagated");
  }
  require(clipped&&partial,"test lacks full and partial subtraction cases");require(std::abs(residual->GetEntries()-(original->GetEntries()-totalRemoved))<1e-8,"remaining Entries wrong");require(residual->GetBinContent(0)==3&&residual->GetBinContent(302)==7,"flow bins changed");
  require(f.Get<TParameter<double>>(("fit_chi2"+suffix).c_str())->GetVal()<1e-5,"exact scaled non-Gaussian shape does not fit");
  if(manual)require(f.Get<TParameter<double>>(("fit_min"+suffix).c_str())->GetVal()==(ch==2?-25:-40),"per-channel manual fit range precedence wrong");
 }
}
int main(int argc,char** argv){if(argc!=2)return 1;std::string pattern="/tmp/artbl-template-test.XXXXXX";if(!mkdtemp(pattern.data()))return 1;const fs::path dir(pattern);
 try{fixture(dir/"pedestal.root",0);fixture(dir/"raw.root",1);fixture(dir/"selected.root",2);fixture(dir/"selected_changed.root",2,4);
  std::vector<fs::file_time_type> modified;for(const auto* file:{"pedestal.root","raw.root","selected.root"})modified.push_back(fs::last_write_time(dir/file));
  require(execute(argv[1],dir,"default")==0,"template analysis failed");check(dir,"default",false);
  require(execute(argv[1],dir,"manual",{"--fit-range","-40","0","--range","2","-25","10"})==0,"manual template fit failed");check(dir,"manual",true);
  require(execute(argv[1],dir,"changed",{},"selected_changed.root")==0,"changed selected sample failed");
  {TFile a((dir/"default/adc_pedestal_template.root").c_str()),b((dir/"changed/adc_pedestal_template.root").c_str());for(auto ch:{1,2,5,6}){const auto key="scale_ch"+std::to_string(ch);require(a.Get<TParameter<double>>(key.c_str())->GetVal()==b.Get<TParameter<double>>(key.c_str())->GetVal(),"selected data affected template scale");}}
  require(execute(argv[1],dir,"invalid",{"--fit-range","10","-10"})!=0&&!fs::exists(dir/"invalid"),"invalid fit range accepted");
  unsigned i=0;for(const auto* file:{"pedestal.root","raw.root","selected.root"})require(fs::last_write_time(dir/file)==modified.at(i++),"source ROOT modified");
  TH1D a("a","",10,0,10),b("b","",10,1,11);bool rejected=false;try{fitAdcTemplate(a,b,{-10,0});}catch(...){rejected=true;}require(rejected,"incompatible binning accepted");
  TH1D sparseData("sparseData","",2,0,2),sparseReference("sparseReference","",2,0,2);
  sparseData.SetBinContent(2,4);sparseData.SetBinError(2,2);
  for(int bin=1;bin<=2;++bin){sparseReference.SetBinContent(bin,10);sparseReference.SetBinError(bin,std::sqrt(10.));}
  const auto sparse=fitAdcTemplate(sparseData,sparseReference,{0,2});
  require(sparse.status=="ok"&&sparse.usedBins==2&&std::abs(sparse.scale-(4+std::sqrt(296.))/70)<1e-5,"zero-data bin handled as zero uncertainty instead of expected Poisson variance");
  fs::remove_all(dir);std::cout<<"Non-Gaussian shape, amplitude recovery, immutable bin shape, finite-template errors, no selected fit, floor/Entries/flows and manual ranges passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}}
