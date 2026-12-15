#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int main(int argc,char** argv){if(argc!=3)return 1;std::string pattern="/tmp/artbl-jet-first.XXXXXX";require(mkdtemp(pattern.data()),"mkdtemp");const fs::path dir(pattern);
try{
 nlohmann::ordered_json cfg;{std::ifstream in(argv[2]);in>>cfg;}{std::ofstream out(dir/"config.json");out<<cfg;}
 {TFile file((dir/"original.root").c_str(),"CREATE");TNamed("configuration_json",cfg.dump().c_str()).Write();
  for(unsigned s=0;s<2;++s){const std::string chamber=s?"downstream":"upstream";const unsigned x=4008+s*16,y=5000+s*16;
   for(const auto& p:std::vector<std::pair<std::string,unsigned>>{{"x",x},{"y",y}}){TH1D h((chamber+"_"+p.first+"_tdc_counts").c_str(),"Run 000001",2048,0,32768);h.Fill(p.second);h.Write();h.SetDirectory(nullptr);}
   TTree t(("rayraw"+std::to_string(s+1)+"_selected_records").c_str(),"");Long64_t n=0,event=0;Bool_t over=false;std::vector<UInt_t> ch,tdc;t.Branch("jet_entry",&n);t.Branch("event_number",&event);t.Branch("overflow",&over);t.Branch("tdc_lead_ch",&ch);t.Branch("tdc_lead",&tdc);
   for(n=0;n<4;++n){event=n;over=n==0;if(n==0){ch={25,13,25,13,25,25};tdc={x,y,x+64,y+64,x+22,x+64};}if(n==1){ch={25};tdc={x+256};}if(n==2){ch={25,13};tdc={x-64,y+128};}if(n==3){ch={25,13,25};tdc={x+32,0,32767};}t.Fill();}t.Write();t.SetDirectory(nullptr);
  }
 }
 auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],(dir/"config.json").c_str(),(dir/"original.root").c_str(),(dir/"out").c_str(),nullptr);_exit(127);}int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"first-hit command failed");
 TFile file((dir/"out/jet_first_hit.root").c_str());require(!file.IsZombie(),"missing ROOT");auto* origins=file.Get<TNamed>("fixed_origins_json");require(origins,"missing origins");auto origin=nlohmann::json::parse(origins->GetTitle());const double tick=cfg["tdc"]["nominal_tick_ns"];const int sign=cfg["first_hit_plot"].value("coordinate_sign",1);
 for(unsigned s=0;s<2;++s){const std::string chamber=s?"downstream":"upstream";const double x=4008+s*16,y=5000+s*16;
  auto* xc=file.Get<TH1D>((chamber+"_x_first_tdc_counts").c_str());auto* yc=file.Get<TH1D>((chamber+"_y_first_tdc_counts").c_str());auto* xn=file.Get<TH1D>((chamber+"_x_first_tdc_ns").c_str());require(xc&&yc&&xn&&xc->Integral()==4&&yc->Integral()==3,"not one hit per valid record");require(xc->GetBinContent(xc->FindBin(32767.))==1&&yc->GetBinContent(yc->FindBin(0.))==1,"largest encoded value or valid zero lost");require(std::abs(xc->GetMean()-(3*x+256+32767)/4)<1e-8&&std::abs(yc->GetMean()-(2*y+192)/3)<1e-8,"wrong per-record maximum selection");require(std::abs(xn->GetMean()-xc->GetMean()*tick)<1e-8,"ns conversion wrong");
  auto* xy=file.Get<TH2D>((chamber+"_first_xy_ns").c_str());auto* mm=file.Get<TH2D>((chamber+"_first_xy_mm").c_str());require(xy&&mm&&xy->Integral()==3&&xy->GetEntries()==3,"not one pair per record with both planes");require(std::abs(xy->GetMean(1)-sign*(32767-x)/3*tick)<1e-8&&std::abs(xy->GetMean(2)-sign*(192-y)/3*tick)<1e-8,"XY used wrong maxima or recomputed original zero");require(origin[chamber+"_x"]["original_peak_count"]==x&&origin[chamber+"_y"]["original_peak_count"]==y,"fixed original zero changed");
  double vx=0,vy=0;for(const auto& p:cfg["planes"])if(p["chamber"]==chamber){if(p["coordinate"]=="x")vx=p["drift_velocity_mm_per_ns"];else vy=p["drift_velocity_mm_per_ns"];}
  require(std::abs(mm->GetMean(1)-xy->GetMean(1)*vx)<1e-7&&std::abs(mm->GetMean(2)-xy->GetMean(2)*vy)<1e-7,"per-plane velocity scaling wrong");
  const std::string stream=s?"rayraw2":"rayraw1";auto* audit=file.Get<TTree>((stream+"_first_hits").c_str());require(audit&&audit->GetEntries()==4,"missing-plane record dropped");TTreeReader r(audit);TTreeReaderArray<Bool_t> has(r,"has_hit");TTreeReaderArray<Int_t> value(r,"selected_tdc_count");TTreeReaderArray<Long64_t> index(r,"selected_vector_index");TTreeReaderArray<UInt_t> count(r,"input_hit_count");
  require(r.Next()&&value[0]==int(x+64)&&value[1]==int(y+64)&&index[0]==2&&index[1]==3&&count[0]==4&&count[1]==2,"unsorted hits or duplicate maximum selected incorrectly");require(r.Next()&&has[0]&&!has[1]&&value[1]==-1&&index[1]==-1,"missing plane sentinel wrong");require(r.Next()&&r.Next()&&has[1]&&value[1]==0&&value[0]==32767,"zero/wrapped encoded maximum not retained");
 }
 for(const auto* unit:{"ns","mm"})for(const auto* scale:{"","_logz"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"out"/(std::string("jet_first_xy_")+unit+scale+ext))>0,"XY plot missing");
 for(const auto* unit:{"ns","counts"})for(const auto* scale:{"","_logy"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"out"/(std::string("jet_first_tdc_")+unit+scale+ext))>0,"TDC overview missing");
 file.Close();
 {TFile input((dir/"original.root").c_str(),"UPDATE");TNamed("selection_mode","all_records").Write();}
 pid=fork();require(pid>=0,"centered fork");if(!pid){execl(argv[1],argv[1],(dir/"config.json").c_str(),(dir/"original.root").c_str(),(dir/"centered").c_str(),"--center-on-first-hit-peaks",nullptr);_exit(127);}waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"first-hit peak centering failed");
 TFile centered((dir/"centered/jet_first_hit.root").c_str());
 require(centered.Get<TNamed>("selection_mode")&&std::string(centered.Get<TNamed>("selection_mode")->GetTitle())=="all_records","all-record provenance lost");
 auto zero=nlohmann::json::parse(centered.Get<TNamed>("fixed_origins_json")->GetTitle());
 for(unsigned s=0;s<2;++s){const std::string chamber=s?"downstream":"upstream";const double x=4008+s*16,y=5000+s*16;
  auto* xc=centered.Get<TH1D>((chamber+"_x_first_tdc_counts").c_str());auto* yc=centered.Get<TH1D>((chamber+"_y_first_tdc_counts").c_str());auto* xy=centered.Get<TH2D>((chamber+"_first_xy_ns").c_str());
  const double zx=zero[chamber+"_x"]["xy_zero_count"],zy=zero[chamber+"_y"]["xy_zero_count"];
  require(zx==xc->GetBinCenter(xc->GetMaximumBin())&&zy==yc->GetBinCenter(yc->GetMaximumBin()),"zero is not the selected-hit histogram mode");
  require(zx!=x&&zy!=y&&zero[chamber+"_x"]["zero_source"]=="first_hit_peak","new mode retained original all-hit peak");
  require(xy->GetEntries()==3&&std::abs(xy->GetMean(1)-sign*((2*x+32767)/3-zx)*tick)<1e-8&&std::abs(xy->GetMean(2)-sign*((2*y+192)/3-zy)*tick)<1e-8,"centered XY or pair count wrong");
 }
 centered.Close();fs::remove_all(dir);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"; fixture "<<dir<<'\n';return 1;}}
