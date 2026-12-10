#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TGraph2DErrors.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
int run(const char* exe,std::vector<std::string> args){auto pid=fork();require(pid>=0,"fork");if(!pid){std::vector<char*> argv{const_cast<char*>(exe)};for(auto& a:args)argv.push_back(a.data());argv.push_back(nullptr);execv(exe,argv.data());_exit(127);}int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;}
void metadata(){TParameter<int>("sum_points",5).Write();TParameter<double>("adc_sample_rate_mhz",75).Write();for(unsigned ch:{1,2,5,6})for(const auto* name:{"sample_first_index_ch","sample_last_index_ch"})TParameter<Long64_t>((std::string(name)+std::to_string(ch)).c_str(),std::string(name).find("first")!=std::string::npos?18:29).Write();}
int main(int argc,char** argv){if(argc!=3)return 1;std::string tmp="/tmp/artbl-adc-threshold.XXXXXX";require(mkdtemp(tmp.data()),"mkdtemp");const fs::path dir(tmp);
try{
 {TFile f((dir/"reference.root").c_str(),"CREATE");metadata();TNamed("pedestal_run","001173").Write();TNamed("calibration_run","001172").Write();for(unsigned ch:{1,2,5,6})TParameter<double>(("pedestal_peak_ch"+std::to_string(ch)).c_str(),ch==1||ch==5?1:2).Write();for(const auto* tag:{"_ch1_ch2","_ch5_ch6"})TParameter<double>((std::string("scale_C")+tag).c_str(),2).Write();
  TTree t("adc_baseline_pair_values","");Int_t kind=1;UInt_t first=1,second=2;Long64_t entry=0,event=-1;Double_t q1=1,q2=2;
  t.Branch("input_kind",&kind);t.Branch("first_ch",&first);t.Branch("second_ch",&second);t.Branch("source_entry",&entry);t.Branch("physics_event_number",&event);t.Branch("Q1",&q1);t.Branch("Q2",&q2);
  for(int detector=0;detector<2;++detector){first=detector?5:1;second=detector?6:2;for(entry=0;entry<1001;++entry){q1=entry==1000?6:1+2*(entry%5);q2=entry==1000?2:2-entry%5;t.Fill();}}
  // No signal-fit or alpha objects are present: threshold analysis must not require them.
  t.Write();t.SetDirectory(nullptr);f.Close();}
 {TFile f((dir/"beam.root").c_str(),"CREATE");metadata();TNamed("run","001172").Write();TNamed("input_source","physics").Write();TParameter<Long64_t>("physics_events",10).Write();
  TTree t("adc_baseline_values","");Long64_t entry=0,event=0;UInt_t ch=1;Int_t q=0;t.Branch("source_entry",&entry);t.Branch("physics_event_number",&event);t.Branch("channel",&ch);t.Branch("baseline_minus_minimum_adc",&q);
  const int q1[]{1,3,4,1,20},q2[]{2,2,2,4,2};for(entry=0;entry<5;++entry){event=entry;for(unsigned channel:{1,2,5,6}){if(entry==4&&(channel==2||channel==6))continue;ch=channel;q=ch==1||ch==5?q1[entry]:q2[entry];t.Fill();}}t.Write();t.SetDirectory(nullptr);f.Close();}
 const auto analyze=[&](const std::string& name,std::vector<std::string> extra){std::vector<std::string> a{(dir/"reference.root").string(),(dir/"beam.root").string(),(dir/name).string()};a.insert(a.end(),extra.begin(),extra.end());return run(argv[1],a);};
 require(analyze("001172/adc_threshold_efficiency",{})==0,"threshold analysis failed");
 require(analyze("wide",{"--hist-bin-width","5","--no-plots"})==0,"display bin override failed");
 for(const auto& result:{dir/"001172/adc_threshold_efficiency",dir/"wide"}){TFile f((result/"adc_threshold_efficiency.root").c_str());for(const auto* tag:{"_ch1_ch2","_ch5_ch6"}){require(f.Get<TParameter<double>>((std::string("threshold_adc")+tag).c_str())->GetVal()==2,"threshold not first full-CDF crossing bin upper edge");require(f.Get<TParameter<Long64_t>>((std::string("signal_events")+tag).c_str())->GetVal()==2,"strict > threshold or paired charge scaling incorrect");require(f.Get<TParameter<Long64_t>>((std::string("valid_beam_pairs")+tag).c_str())->GetVal()==4,"unpaired sample adopted");require(f.Get<TParameter<double>>((std::string("efficiency_percent")+tag).c_str())->GetVal()==20,"ALL-event denominator not used");require(std::abs(f.Get<TParameter<double>>((std::string("stat_error_percent")+tag).c_str())->GetVal()-100*std::sqrt(.2*.8/10))<1e-12,"binomial error");require(f.Get<TH1D>((std::string("H_pedestal_threshold")+tag).c_str())->GetEntries()==1001,"paired pedestal correlation lost");}require(!f.Get("alpha_ch1_ch2"),"unexpected alpha fit");}
 for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"001172/adc_threshold_efficiency"/(std::string("adc_threshold_ch1_ch2")+ext))>0,"plot missing");
 {std::ofstream pos(dir/"positions.tsv");pos<<"run\tx\ty\tstatus\n1172\t5\t5\tuse\n1171\t5\t5\tuse\n";}
 fs::create_directories(dir/"001171");fs::copy(dir/"001172/adc_threshold_efficiency",dir/"001171/adc_threshold_efficiency",fs::copy_options::recursive);
 require(run(argv[2],{(dir/"positions.tsv").string(),"--input-dir",dir.string(),"--efficiency-subdir","adc_threshold_efficiency","--output-dir",(dir/"map").string(),"--stat-errors"})==0,"threshold map generation failed");
 {TFile f((dir/"map/efficiency_map.root").c_str());auto* g=f.Get<TGraph2DErrors>("efficiency_ac_1st");require(g&&g->GetN()==1&&g->GetZ()[0]==20,"repeated-coordinate numerator/denominator sum");require(std::abs(g->GetEZ()[0]-100*std::sqrt(.2*.8/20))<1e-12,"repeated-coordinate binomial error");}
 {TFile f((dir/"beam.root").c_str(),"UPDATE");TParameter<Long64_t>("sample_first_index_ch1",17).Write("sample_first_index_ch1",TObject::kOverwrite);}
 require(analyze("invalid",{"--no-plots"})!=0&&!fs::exists(dir/"invalid"),"incompatible sample window accepted");
 fs::remove_all(dir);return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}}
