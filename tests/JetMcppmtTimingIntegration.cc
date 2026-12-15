#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int main(int argc,char** argv){if(argc!=3)return 1;std::string name="/tmp/artbl-jet-mcp.XXXXXX";require(mkdtemp(name.data()),"mkdtemp");const fs::path dir(name);
try{
 nlohmann::ordered_json cfg;{std::ifstream in(argv[2]);in>>cfg;}cfg["timestamp_diagnostic"]["search_half_width_ns"]=10000;{std::ofstream out(dir/"config.json");out<<cfg;}
 {TFile f((dir/"amaneq.root").c_str(),"CREATE");TTree t("tree","");UInt_t fem=0x0a0d,type=5,hbf=1;Bool_t has=true;std::vector<UInt_t> ch{8},tdc{0},tot{1},word{0x0b};t.Branch("fem_id",&fem);t.Branch("fem_type",&type);t.Branch("has_hbd1",&has);t.Branch("hbf",&hbf);t.Branch("channel",&ch);t.Branch("tdc",&tdc);t.Branch("tot",&tot);t.Branch("word_type",&word);for(unsigned i=0;i<10;++i){tdc[0]=((1000+i*20)*1024-1500-524288)*1024;t.Fill();}t.Write();t.SetDirectory(nullptr);f.Close();}
 for(int stream:{1,2}){TFile f((dir/("rayraw"+std::to_string(stream)+".root")).c_str(),"CREATE");TTree t("tree","");UInt_t number=0,stamp=1000;Bool_t has=true,over=false;std::vector<UInt_t> ch{25,13},tdc{3000,4000};t.Branch("event_number",&number);t.Branch("has_stamp",&has);t.Branch("stamp",&stamp);t.Branch("overflow",&over);t.Branch("tdc_lead_ch",&ch);t.Branch("tdc_lead",&tdc);for(number=0;number<11;++number){stamp=number==10?2000:1000+number*20+(stream==2?4:0);over=number==0;tdc[0]=3000+number*10;tdc[1]=4000+number*20;t.Fill();}t.Write();t.SetDirectory(nullptr);f.Close();}
 auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],(dir/"config.json").c_str(),(dir/"amaneq.root").c_str(),(dir/"rayraw1.root").c_str(),(dir/"rayraw2.root").c_str(),(dir/"output").c_str(),nullptr);_exit(127);}int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"timing command failed");
 TFile f((dir/"output/jet_mcppmt_timing.root").c_str());require(!f.IsZombie(),"missing ROOT");
 for(const std::string name:{"upstream","downstream"}){const double expected=name=="upstream"?1500:5596;auto* offset=f.Get<TParameter<double>>((name+"_offset_ns").c_str());require(offset&&offset->GetVal()==expected,"known timestamp offset not recovered");auto* raw=f.Get<TH1D>((name+"_stamp_minus_mcp_raw").c_str());auto* corrected=f.Get<TH1D>((name+"_stamp_minus_mcp_corrected").c_str());require(raw&&corrected&&raw->GetEntries()==10&&corrected->GetEntries()==10&&std::abs(raw->GetMean()-expected)<1e-9&&std::abs(corrected->GetMean())<1e-9,"timestamp pairs or offset subtraction incorrect");
 auto* audit=f.Get<TTree>((name+"_record_candidates").c_str());require(audit&&audit->GetEntries()==11,"unmatched record dropped");Bool_t has=false;Double_t residual=1;std::vector<UInt_t>* counts=nullptr;std::vector<Double_t>* ns=nullptr;audit->SetBranchAddress("has_candidate",&has);audit->SetBranchAddress("stamp_minus_mcp_corrected_ns",&residual);audit->SetBranchAddress("tdc_lead",&counts);audit->SetBranchAddress("tdc_encoded_common_stop_ns",&ns);for(Long64_t i=0;i<11;++i){audit->GetEntry(i);require(has==(i<10),"incorrect candidate flag");require(counts&&ns&&counts->size()==2&&ns->size()==2&&(*counts)[0]==3000+i*10,"local TDC modified or dropped");require(std::abs((*ns)[0]-(*counts)[0]*cfg["tdc"]["nominal_tick_ns"].get<double>())<1e-9,"local tick mixed with global stamp tick");if(has)require(residual==0,"nearest corrected candidate wrong");else require(std::isnan(residual),"missing candidate has fake residual");}audit->ResetBranchAddresses();
 for(const auto* axis:{"x","y"}){auto* h=f.Get<TH2D>((name+"_"+axis+"_tdc_vs_stamp_residual").c_str());require(h&&h->GetEntries()==10,"matched TDC diagnostic counts wrong");}
 for(const auto* stem:{"_stamp_minus_mcp_raw","_stamp_minus_mcp_corrected"})for(const auto* scale:{"","_logy"})for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"output"/(name+stem+scale+ext))>0,"timing plot missing");}
 f.Close();fs::remove_all(dir);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}}
