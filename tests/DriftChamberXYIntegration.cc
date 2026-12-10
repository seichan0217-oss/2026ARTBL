#include <TFile.h>
#include <TH2D.h>
#include <TTree.h>
#include <TParameter.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int main(int argc,char** argv){if(argc!=3)return 1;std::string name="/tmp/artbl-drift-xy.XXXXXX";require(mkdtemp(name.data()),"mkdtemp");const fs::path dir(name);
try{
 for(int stream:{1,2}){TFile f((dir/("rayraw"+std::to_string(stream)+".root")).c_str(),"CREATE");TTree t("tree","");std::vector<UInt_t> ch,tdc;Bool_t overflow=false;UInt_t number=0,stamp=0;t.Branch("tdc_lead_ch",&ch);t.Branch("tdc_lead",&tdc);t.Branch("overflow",&overflow);t.Branch("event_number",&number);t.Branch("stamp",&stamp);
 ch={25,25,13,13,13,10};tdc={100,102,200,202,204,50};overflow=true;t.Fill();
 ch={25};tdc={110};overflow=false;++number;++stamp;t.Fill();
 ch={25,13};tdc={120,220};++number;++stamp;t.Fill();t.Write();t.SetDirectory(nullptr);f.Close();}
 auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],argv[2],(dir/"rayraw1.root").c_str(),(dir/"rayraw2.root").c_str(),(dir/"output").c_str(),nullptr);_exit(127);}int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"DC plot command failed");
 TFile f((dir/"output/drift_chamber_xy.root").c_str());require(!f.IsZombie(),"output ROOT missing");const double tick=f.Get<TParameter<double>>("nominal_tdc_tick_ns")->GetVal();require(std::abs(tick-1000./75/16)<1e-12,"nominal tick");
 for(const std::string chamber:{"upstream","downstream"}){
 auto* h=f.Get<TH2D>((chamber+"_xy_tdc_counts").c_str());auto* ns=f.Get<TH2D>((chamber+"_xy_tdc_ns").c_str());require(h&&ns&&h->GetEntries()==7&&h->Integral()==7&&ns->GetEntries()==7,"same-record Cartesian pairing, empty-plane or overflow handling incorrect");
 require(std::abs(h->GetMean(1)-(100*3.+102*3.+120)/7)<1e-10,"wrong X channel or hit pairing");require(std::abs(h->GetMean(2)-(2.*(200+202+204)+220)/7)<1e-10,"wrong Y channel or hit pairing");require(std::abs(ns->GetMean(1)-h->GetMean(1)*tick)<1e-10&&std::abs(ns->GetMean(2)-h->GetMean(2)*tick)<1e-10,"ns conversion differs from nominal tick");
 require(f.Get<TParameter<Long64_t>>((chamber+"_records").c_str())->GetVal()==3&&f.Get<TParameter<Long64_t>>((chamber+"_records_with_both").c_str())->GetVal()==2,"records/pair counts confused");require(f.Get<TParameter<Long64_t>>((chamber+"_overflow_records_with_both").c_str())->GetVal()==1,"overflow cut unexpectedly applied");auto* audit=f.Get<TTree>((chamber+"_record_counts").c_str());require(audit&&audit->GetEntries()==3,"all record audit missing");
 for(const auto* unit:{"counts","ns"})for(const auto* z:{"","_logz"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"output"/(chamber+"_xy_tdc_"+unit+z+ext))>0,"plot missing");
 }
 f.Close();fs::remove_all(dir);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}}
