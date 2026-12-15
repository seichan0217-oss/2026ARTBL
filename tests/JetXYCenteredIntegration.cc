#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TTree.h>
#include <TParameter.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* text){if(!ok)throw std::runtime_error(text);}
int main(int argc,char** argv){if(argc!=3)return 1;std::string pattern="/tmp/artbl-jet-xy.XXXXXX";require(mkdtemp(pattern.data()),"mkdtemp");const fs::path dir(pattern);
try{
 nlohmann::ordered_json config;{std::ifstream in(argv[2]);in>>config;}{std::ofstream out(dir/"config.json");out<<config;}
 {TFile file((dir/"peaks.root").c_str(),"CREATE");TNamed("configuration_json",config.dump().c_str()).Write();
  for(unsigned s=0;s<2;++s){const std::string chamber=s?"downstream":"upstream";unsigned x=4008+s*16,y=5000+s*16;
   for(const auto& axis:std::vector<std::pair<std::string,unsigned>>{{"x",x},{"y",y}}){TH1D hist((chamber+"_"+axis.first+"_tdc_counts").c_str(),"Run 000001",2048,0,32768);for(unsigned i=0;i<10;++i)hist.Fill(axis.second);hist.Write();hist.SetDirectory(nullptr);}
   TTree tree(("rayraw"+std::to_string(s+1)+"_selected_records").c_str(),"");Long64_t entry=0,event=0;Bool_t over=false;std::vector<UInt_t> ch,tdc;tree.Branch("jet_entry",&entry);tree.Branch("event_number",&event);tree.Branch("overflow",&over);tree.Branch("tdc_lead_ch",&ch);tree.Branch("tdc_lead",&tdc);
   for(entry=0;entry<3;++entry){event=entry;over=entry==0;if(entry==0){ch={25,25,13,13};tdc={x,x+64,y,y+64};}if(entry==1){ch={25};tdc={x+256};}if(entry==2){ch={25,13};tdc={x-64,y+128};}tree.Fill();}tree.Write();tree.SetDirectory(nullptr);
  }
 }
 auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],(dir/"config.json").c_str(),(dir/"peaks.root").c_str(),(dir/"out").c_str(),nullptr);_exit(127);}int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"centered XY command failed");
 TFile out((dir/"out/jet_xy_centered.root").c_str());require(!out.IsZombie(),"missing centered ROOT");
 for(const std::string chamber:{"upstream","downstream"}){
  const auto& planes=config["planes"];double vx=0,vy=0;for(const auto& p:planes)if(p["chamber"]==chamber){if(p["coordinate"]=="x")vx=p["drift_velocity_mm_per_ns"];else vy=p["drift_velocity_mm_per_ns"];}
  auto* ns=out.Get<TH2D>((chamber+"_xy_centered_ns").c_str());auto* mm=out.Get<TH2D>((chamber+"_xy_centered_mm").c_str());require(ns&&mm&&ns->GetEntries()==5&&mm->Integral()==5,"wrong same-record combinations or lost overflow");
  const double tick=config["tdc"]["nominal_tick_ns"];const int sign=config["peak_centered_xy_plot"].value("coordinate_sign",1);require(std::abs(ns->GetMean(1)-sign*12.8*tick)<1e-9&&std::abs(ns->GetMean(2)-sign*51.2*tick)<1e-9,"peak subtraction wrong or hits paired across records");require(std::abs(mm->GetMean(1)-ns->GetMean(1)*vx)<1e-9&&std::abs(mm->GetMean(2)-ns->GetMean(2)*vy)<1e-9,"per-plane drift velocity conversion wrong");
  for(auto* h:{ns,mm}){const auto bin=h->FindBin(0,0);require(h->GetBinContent(bin)==1,"peak not centered on zero or multiple hits lost");require(std::abs(h->GetXaxis()->GetBinCenter(h->GetXaxis()->FindBin(0.)))<1e-9,"zero not at bin center");auto* events=dynamic_cast<TParameter<Long64_t>*>(h->GetListOfFunctions()->FindObject("artbl_event_count"));require(events&&events->GetVal()==2,"record count confused with pair count");}
  const std::string stream=chamber=="upstream"?"rayraw1":"rayraw2";auto* audit=out.Get<TTree>((stream+"_pair_counts").c_str());require(audit&&audit->GetEntries()==3,"record missing a plane dropped from audit");
  for(const auto* unit:{"ns","mm"})for(const auto* scale:{"","_logz"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"out"/(chamber+"_xy_centered_"+unit+scale+ext))>0,"individual plane plot missing");
 }
 for(const auto* unit:{"ns","mm"})for(const auto* scale:{"","_logz"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"out"/(std::string("jet_xy_centered_")+unit+scale+ext))>0,"overview missing");
 out.Close();fs::remove_all(dir);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"; fixture "<<dir<<'\n';return 1;}}
