#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int main(int argc,char** argv){if(argc!=3)return 1;std::string pattern="/tmp/artbl-jet-peaks.XXXXXX";require(mkdtemp(pattern.data()),"mkdtemp");const fs::path dir(pattern);
try{
 nlohmann::ordered_json config;{std::ifstream f(argv[2]);f>>config;}{std::ofstream f(dir/"config.json");f<<config;}
 for(unsigned s=0;s<2;++s){TFile file((dir/("rayraw"+std::to_string(s+1)+"_run000001.root")).c_str(),"CREATE");TTree tree("tree","");UInt_t stamp=0;Bool_t has=true,over=false;std::vector<UInt_t> ch,tdc;tree.Branch("has_stamp",&has);tree.Branch("stamp",&stamp);tree.Branch("overflow",&over);tree.Branch("tdc_lead_ch",&ch);tree.Branch("tdc_lead",&tdc);
  for(unsigned i=0;i<4;++i){stamp=1000+i;over=i==1;if(i==0){ch={25,25,25,25,25,13,13,13,13,13};tdc.assign(10,100);}if(i==1){ch={25,25,13};tdc={4000+s*16,4001+s*16,5000+s*16};}if(i==2){ch={29};tdc={123};}if(i==3){ch={25,13,13,13};tdc={4002+s*16,5001+s*16,5002+s*16,32767};}tree.Fill();}tree.Write();tree.SetDirectory(nullptr);
 }
 {TFile file((dir/"events.root").c_str(),"CREATE");TTree tree("events","");Long64_t number=0,entries[2]{},times[2]{};Bool_t has[2]{};Double_t dt[2]{};tree.Branch("event_number",&number);tree.Branch("jet_has_match",has,"jet_has_match[2]/O");tree.Branch("jet_entry",entries,"jet_entry[2]/L");tree.Branch("jet_timestamp_ticks",times,"jet_timestamp_ticks[2]/L");tree.Branch("jet_corrected_dt_ns",dt,"jet_corrected_dt_ns[2]/D");
  for(number=0;number<4;++number){for(unsigned s=0;s<2;++s){has[s]=number!=2;entries[s]=number==0?1:number==1?2:number==2?-1:3;times[s]=has[s]?(1000+entries[s])*1024*1024:-1;dt[s]=has[s]?0:std::numeric_limits<double>::quiet_NaN();}tree.Fill();}tree.Write();tree.SetDirectory(nullptr);TNamed("jet_matching_configuration_json",config.dump().c_str()).Write();for(unsigned s=0;s<2;++s)TNamed(("jet"+std::to_string(s+1)+"_input").c_str(),(dir/("rayraw"+std::to_string(s+1)+"_run000001.root")).c_str()).Write();}
 auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],(dir/"config.json").c_str(),(dir/"events.root").c_str(),(dir/"output").c_str(),nullptr);_exit(127);}int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"peak command failed");
 TFile file((dir/"output/jet_tdc_peaks.root").c_str());require(!file.IsZombie(),"missing peak ROOT");auto* n=file.Get<TParameter<Long64_t>>("physics_events");require(n&&n->GetVal()==4,"physical events lost");
 for(unsigned s=0;s<2;++s){const std::string chamber=s?"downstream":"upstream";auto* audit=file.Get<TTree>(("rayraw"+std::to_string(s+1)+"_selected_records").c_str());require(audit&&audit->GetEntries()==3,"matched hitless record lost");
  for(const std::string axis:{"x","y"}){const std::string stem=chamber+"_"+axis+"_tdc";auto* count=file.Get<TH1D>((stem+"_counts").c_str());auto* ns=file.Get<TH1D>((stem+"_ns").c_str());require(count&&ns,"missing histogram");const auto expected=axis=="x"?3:4;require(count->GetEntries()==expected&&count->Integral()==expected&&ns->Integral()==expected,"lost hits, overflow, full-range tail, or unselected record included");require(std::abs(ns->GetMean()-count->GetMean()*(1000./75/16))<1e-9,"local TDC unit conversion incorrect");const double peak=axis=="x"?4008+s*16:5000+s*16;require(count->GetBinCenter(count->GetMaximumBin())==peak,"wrong peak or unselected record affected peak");auto* events=dynamic_cast<TParameter<Long64_t>*>(count->GetListOfFunctions()->FindObject("artbl_event_count"));require(events&&events->GetVal()==2,"event count confused with hit count");
   for(const auto* unit:{"_ns","_counts"})for(const auto* scale:{"","_logy"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"output"/(stem+unit+scale+ext))>0,"individual plot missing");}
 }
 for(const auto* unit:{"ns","counts"})for(const auto* scale:{"","_logy"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"output"/(std::string("jet_tdc_peaks_")+unit+scale+ext))>0,"overview missing");
 require(fs::file_size(dir/"output/peaks.tsv")>0,"peak table missing");file.Close();fs::remove_all(dir);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"; fixture "<<dir<<'\n';return 1;}}
