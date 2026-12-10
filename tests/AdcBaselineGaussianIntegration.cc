#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TMath.h>
#include <TNamed.h>
#include <TParameter.h>
#include <filesystem>
#include <iostream>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void fixture(const fs::path& path){
 TFile f(path.c_str(),"RECREATE");TNamed("run","1173").Write();TNamed("input_source","rayraw").Write();TNamed("fit_method","none").Write();TParameter<int>("sum_points",5).Write();
 for(auto ch:{1,2,5,6}){
  TH1D h(("adc_baseline_subtracted_ch"+std::to_string(ch)).c_str(),"",401,-200.5,200.5);h.SetDirectory(nullptr);
  const double mean=ch-3,sigma=20+ch;
  for(int b=1;b<=h.GetNbinsX();++b){const double x=h.GetBinCenter(b),y=100000*.5*(TMath::Erf((x+.5-mean)/(std::sqrt(2.)*sigma))-TMath::Erf((x-.5-mean)/(std::sqrt(2.)*sigma)));h.SetBinContent(b,y);h.SetBinError(b,std::sqrt(y));}
  h.SetEntries(100000);h.Write();
 }
}
int execute(const char* binary,const fs::path& input,const fs::path& out,const std::vector<std::string>& extras={}){
 const auto pid=fork();require(pid>=0,"fork failed");if(!pid){std::vector<std::string> args{binary,input.string(),out.string(),"--no-plots"};args.insert(args.end(),extras.begin(),extras.end());std::vector<char*> raw;for(auto& s:args)raw.push_back(s.data());raw.push_back(nullptr);execv(binary,raw.data());_exit(127);}int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
void check(const fs::path& input,const fs::path& out,bool manual){
 TFile source(input.c_str()),f((out/"adc_baseline_gaussian.root").c_str());require(!f.IsZombie(),"fit ROOT absent");
 require(fs::equivalent(f.Get<TNamed>("source_baseline_root")->GetTitle(),input),"wrong source spectrum");
 require(std::string(f.Get<TNamed>("fit_method")->GetTitle()).find("chi-square")!=std::string::npos,"not chi-square fit");
 for(auto ch:{1,2,5,6}){
  const auto suffix="_ch"+std::to_string(ch);auto* h=f.Get<TH1D>(("adc_baseline_subtracted"+suffix).c_str());auto* original=source.Get<TH1D>(("adc_baseline_subtracted"+suffix).c_str());auto* g=f.Get<TF1>(("baseline_gaussian"+suffix).c_str());auto* fit=f.Get<TFitResult>(("gaussian_fit_result"+suffix).c_str());
  require(h&&g&&fit&&fit->IsValid()&&fit->Status()==0&&fit->CovMatrixStatus()>=2,"Gaussian result invalid");
  require(std::abs(g->GetParameter(1)-(ch-3))<.05&&std::abs(g->GetParameter(2)-(20+ch))<.05,"Gaussian parameters not recovered");
  require(h->GetEntries()==original->GetEntries(),"histogram entry count changed");
  for(int b=0;b<=h->GetNbinsX()+1;++b)require(h->GetBinContent(b)==original->GetBinContent(b),"saved signed histogram changed/clipped");
  if(manual)require(g->GetXmin()==(ch==2?-80:-40)&&g->GetXmax()==(ch==2?80:60),"manual common/channel range precedence wrong");
  else require(g->GetXmin()<ch-3&&g->GetXmax()>ch-3&&g->GetXmin()>-200&&g->GetXmax()<200,"automatic range invalid");
 }
}
int main(int argc,char** argv){if(argc!=2)return 1;std::string name="/tmp/artbl-baseline-gaussian.XXXXXX";if(!mkdtemp(name.data()))return 1;const fs::path dir(name);
 try{
  fixture(dir/"baseline.root");auto bytes=fs::file_size(dir/"baseline.root");auto modified=fs::last_write_time(dir/"baseline.root");
  require(execute(argv[1],dir/"baseline.root",dir/"auto")==0,"automatic baseline Gaussian fit failed");check(dir/"baseline.root",dir/"auto",false);
  require(execute(argv[1],dir/"baseline.root",dir/"manual",{"--fit-min","-40","--fit-max","60","--range","2","-80","80"})==0,"manual baseline Gaussian fit failed");check(dir/"baseline.root",dir/"manual",true);
  require(execute(argv[1],dir/"baseline.root",dir/"bad",{"--fit-min","30","--fit-max","-20"})!=0&&!fs::exists(dir/"bad"),"inverted fit range accepted");
  require(fs::file_size(dir/"baseline.root")==bytes&&fs::last_write_time(dir/"baseline.root")==modified,"source distribution modified");
  fs::remove_all(dir);std::cout<<"Saved baseline Gaussian: parameter recovery, signed histogram preservation, automatic/manual range precedence and immutable input passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}
}
