#include <TFile.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TTree.h>
#include <TParameter.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <cmath>
#include <iostream>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int main(int argc,char** argv){if(argc!=3)return 1;std::string pattern="/tmp/artbl-jet-finger.XXXXXX";require(mkdtemp(pattern.data()),"mkdtemp");const fs::path dir(pattern);
try{
 nlohmann::ordered_json config;{std::ifstream f(argv[2]);f>>config;}config["finger_timing_plot"]["stop_minus_l0_fixed_offset_ns"]=0;const double tick=config["tdc"]["nominal_tick_ns"];{std::ofstream f(dir/"config.json");f<<config;}
 {TFile f((dir/"events.root").c_str(),"CREATE");TTree t("events","");Long64_t n=0,lr[3]{},jet[2]{};Bool_t has=true,matched[2]{true,true};t.Branch("event_number",&n);t.Branch("lr_timestamp_ticks",lr,"lr_timestamp_ticks[3]/L");t.Branch("l0_has_hit",&has);t.Branch("jet_has_match",matched,"jet_has_match[2]/O");t.Branch("jet_entry",jet,"jet_entry[2]/L");for(n=0;n<4;++n){has=n!=2;lr[0]=900*1024;lr[1]=905*1024;lr[2]=has?(n==1?1050:1000)*1024:-1;jet[0]=jet[1]=n;t.Fill();}t.Write();t.SetDirectory(nullptr);}
 {TFile f((dir/"peaks.root").c_str(),"CREATE");TNamed("configuration_json",config.dump().c_str()).Write();TNamed("events_input",(dir/"events.root").c_str()).Write();
  for(unsigned s=0;s<2;++s){const std::string chamber=s?"downstream":"upstream";for(const std::string axis:{"x","y"}){TH1D h((chamber+"_"+axis+"_tdc_counts").c_str(),"Run 000001",2048,0,32768);h.Fill(1200);h.Write();h.SetDirectory(nullptr);}
   TTree t(("rayraw"+std::to_string(s+1)+"_selected_records").c_str(),"");Long64_t n=0,entry=0;Bool_t over=false;std::vector<UInt_t> ch,tdc;t.Branch("event_number",&n);t.Branch("jet_entry",&entry);t.Branch("overflow",&over);t.Branch("tdc_lead_ch",&ch);t.Branch("tdc_lead",&tdc);for(n=0;n<4;++n){entry=n;over=n==0;if(n==3){ch={29};tdc={123};}else{ch={25,13};unsigned x=(1200+(n==1?unsigned(std::llround(50.0/tick)):0))+s*120;tdc={x,x+240};}t.Fill();}t.Write();t.SetDirectory(nullptr);
  }
 }
 auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],(dir/"config.json").c_str(),(dir/"events.root").c_str(),(dir/"peaks.root").c_str(),(dir/"out").c_str(),nullptr);_exit(127);}int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"finger timing command failed");
 TFile f((dir/"out/jet_finger_timing.root").c_str());require(!f.IsZombie(),"missing ROOT");auto* missing=f.Get<TParameter<Long64_t>>("physics_events_missing_l0");require(missing&&missing->GetVal()==1,"missing L0 count wrong");
 for(unsigned s=0;s<2;++s){const std::string chamber=s?"downstream":"upstream";for(const std::string axis:{"x","y"}){const std::string plane=chamber+"_"+axis;const double expected=(1200+s*120+(axis=="y"?240:0))*tick-100;auto* raw=f.Get<TH1D>((plane+"_internal_tdc_ns").c_str());auto* first=f.Get<TH1D>((plane+"_finger1_minus_jet_l0_proxy_ns").c_str());auto* second=f.Get<TH1D>((plane+"_finger2_minus_jet_l0_proxy_ns").c_str());require(raw&&first&&second&&raw->Integral()==2&&first->GetEntries()==2&&second->Integral()==2,"wrong hit count or missing-L0 record included");require(std::abs(raw->GetStdDev()-25)<1e-7,"raw jitter lost");const double expectedRawPeak=(std::floor((1200+s*120+(axis=="y"?240:0))/16.)*16+8)*tick;require(std::abs(raw->GetBinCenter(raw->GetMaximumBin())-expectedRawPeak)<1e-8,"integer TDC bin boundary changed during ns conversion");require(std::abs(first->GetMean()-expected)<1e-8&&std::abs(second->GetMean()-expected-5)<1e-8,"common-stop correction sign or finger identity wrong");require(first->GetStdDev()<1e-4&&second->GetStdDev()<1e-4,"L0 timing jitter not removed");for(const auto* tag:{"internal_tdc","finger1_minus_jet_l0_proxy","finger2_minus_jet_l0_proxy"}){auto* h=f.Get<TH1D>((plane+"_"+tag+"_peak_centered_ns").c_str());require(h&&h->Integral()==2,"centered distribution lost hits");}}
  auto* audit=f.Get<TTree>(("rayraw"+std::to_string(s+1)+"_finger_timing").c_str());require(audit&&audit->GetEntries()==4,"audit dropped missing L0/hitless records");}
 for(unsigned i=1;i<=2;++i){auto* control=f.Get<TH1D>(("finger"+std::to_string(i)+"_minus_l0_ns").c_str());require(control&&control->GetEntries()==3,"reference control omitted L0 event");}
 for(const auto* centered:{"","_centered"})for(const auto* scale:{"","_logy"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"out"/(std::string("jet_finger_timing")+centered+scale+ext))>0,"comparison plot missing");
 f.Close();fs::remove_all(dir);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"; fixture "<<dir<<'\n';return 1;}}
