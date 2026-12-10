#include <TFile.h>
#include <TTree.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TMath.h>
#include <filesystem>
#include <iostream>
#include <vector>
#include <cmath>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
double fixture(const fs::path& dir){
    TFile ref((dir/"reference.root").c_str(),"RECREATE");TH1D h("pedestal_sum_ch1","",100,950,1050);h.SetDirectory(nullptr);
    for(int b=1;b<=h.GetNbinsX();++b){double y=100000*TMath::Gaus(h.GetBinCenter(b),1000.3,5,true);h.SetBinContent(b,y);h.SetBinError(b,std::sqrt(y));}h.SetEntries(100000);
    TF1 g("pedestal_gaussian_ch1","gaus",970,1030);g.SetParameters(10000,1000,5);auto fit=h.Fit(&g,"QRSN0");require(fit.Get()&&fit->IsValid()&&fit->CovMatrixStatus()>=2,"fixture Gaussian fit failed");
    h.Write();g.Write();fit->Write("pedestal_fit_result_ch1");TNamed("pedestal_run","1173").Write();TNamed("target_run","1173").Write();TNamed("sample_selection","full reference waveform").Write();TParameter<int>("sum_points",5).Write();
    TH1D decoy("target_raw_sum_ch1","",1,0,1);decoy.Fill(.5);decoy.Write();ref.Close();
    TFile target((dir/"target.root").c_str(),"RECREATE");TTree tree("tree","");std::vector<UInt_t> ch,adc;tree.Branch("adc_ch",&ch);tree.Branch("adc",&adc);
    for(unsigned v:{180u,190u,200u,210u}){ch.assign(35,1);adc.assign(35,1023);adc[5]=0;adc[23]=v+1;adc[24]=v;adc[25]=v-2;adc[26]=v;adc[27]=v+1;tree.Fill();}tree.Write();return g.GetParameter(1);
}
void physicsFixture(const fs::path& dir,double rate=75,const std::string& source="/not-needed/rayraw0_run001172.tree.root"){
 TFile file((dir/"events.root").c_str(),"RECREATE");TTree events("events","");
 std::vector<UInt_t> ch,adc;Bool_t matched=true,l0=false;Long64_t number=100;
 events.Branch("adc_ch",&ch);events.Branch("adc",&adc);events.Branch("rayraw_has_match",&matched,"rayraw_has_match/O");events.Branch("l0_has_hit",&l0,"l0_has_hit/O");events.Branch("event_number",&number,"event_number/L");
 // Stored event multiplicity is retained; no L0 requirement or new coincidence selection.
 for(unsigned v:{180u,200u,210u,200u}){ch.assign(35,1);adc.assign(35,1023);adc[5]=0;adc[23]=v+1;adc[24]=v;adc[25]=v-2;adc[26]=v;adc[27]=v+1;events.Fill();number+=3;}
 // Minimum at window edge: incomplete 5-point neighborhood, must be rejected.
 adc.assign(35,1023);adc[19]=0;events.Fill();++number;
 ch.clear();adc.clear();events.Fill();++number; // Matched but no ADC waveform.
 matched=false;events.Fill();events.Write();
 TTree config("build_config","");std::string path=source;config.Branch("rayraw_input",&path);config.Branch("adc_sample_rate_mhz",&rate,"adc_sample_rate_mhz/D");config.Fill();config.Write();
}
int runPhysics(const char* binary,const fs::path& dir,const char* output){
 auto pid=fork();require(pid>=0,"fork failed");if(!pid){execl(binary,binary,(dir/"reference.root").c_str(),(dir/output).c_str(),"--target-events",(dir/"events.root").c_str(),"--target-run","1172","--rayraw-stream","rayraw0","--points","5","--adc-window-start-ns","250","--adc-window-end-ns","400","--adc-sample-rate-mhz","75","--fit-min","0","--fit-max","200","--ch","1,2","--skip-empty","--no-plots",nullptr);_exit(127);}int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
int run(const char* binary,const fs::path& dir,const char* points,const char* output){
 auto pid=fork();require(pid>=0,"fork failed");if(!pid){execl(binary,binary,(dir/"reference.root").c_str(),(dir/output).c_str(),"--target-rayraw",(dir/"target.root").c_str(),"--target-run","1172","--points",points,"--adc-window-start-ns","250","--adc-window-end-ns","400","--adc-sample-rate-mhz","75","--fit-min","0","--fit-max","200","--ch","1,2","--skip-empty","--no-plots",nullptr);_exit(127);}int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
int main(int argc,char** argv){
 if(argc!=2)return 1;
 std::string name="/tmp/artbl-fixed-pedestal.XXXXXX";if(!mkdtemp(name.data()))return 1;const fs::path dir(name);
 try{const double mean=fixture(dir);const auto bytes=fs::file_size(dir/"reference.root"),targetBytes=fs::file_size(dir/"target.root");const auto modified=fs::last_write_time(dir/"reference.root");
  require(run(argv[1],dir,"5","result")==0,"fixed pedestal analysis failed");TFile out((dir/"result/adc_signed_peaks.root").c_str());
  require(std::string(out.Get<TNamed>("target_run")->GetTitle())=="1172"&&std::string(out.Get<TNamed>("pedestal_run")->GetTitle())=="1173","target/pedestal run confused");
  require(fs::equivalent(out.Get<TNamed>("pedestal_reference_root")->GetTitle(),dir/"reference.root")&&fs::equivalent(out.Get<TNamed>("target_input")->GetTitle(),dir/"target.root"),"incorrect fixed/target sources");
  auto* raw=out.Get<TH1D>("target_raw_sum_ch1");auto* signedH=out.Get<TH1D>("adc_pedestal_subtracted_ch1");require(raw&&signedH&&raw->GetEntries()==4&&signedH->GetEntries()==4,"used reference ADC distribution instead of target");
  for(double sum:{900.,950.,1000.,1050.})require(raw->GetBinContent(raw->FindBin(sum))==1&&signedH->GetBinContent(signedH->FindBin(mean-sum))==1,"wrong bounded sum, Gaussian mean or reflection");
  require(out.Get<TF1>("pedestal_gaussian_ch1")->GetParameter(1)==mean,"fixed Gaussian was refitted");
  require(out.Get<TParameter<double>>("adc_window_end_ns")->GetVal()==400,"target window missing");
  require(std::string(out.Get<TNamed>("pedestal_reference_sample_selection")->GetTitle())=="full reference waveform","reference selection provenance missing");out.Close();
  require(run(argv[1],dir,"3","mismatch")!=0&&!fs::exists(dir/"mismatch"),"point mismatch must fail before output");
  require(fs::file_size(dir/"reference.root")==bytes&&fs::last_write_time(dir/"reference.root")==modified&&fs::file_size(dir/"target.root")==targetBytes,"source ROOT modified");
  physicsFixture(dir);const auto eventBytes=fs::file_size(dir/"events.root");const auto eventTime=fs::last_write_time(dir/"events.root").time_since_epoch().count();
  require(runPhysics(argv[1],dir,"physics")==0,"physics signed analysis failed");
  {TFile physics((dir/"physics/adc_signed_peaks.root").c_str());
   require(physics.Get<TParameter<Long64_t>>("physics_events")->GetVal()==7&&physics.Get<TParameter<Long64_t>>("rayraw_matched_events")->GetVal()==6,"physics input/match counts wrong");
   auto* h=physics.Get<TH1D>("target_raw_sum_ch1");auto* transformed=physics.Get<TH1D>("adc_pedestal_subtracted_ch1");
   require(h&&transformed&&h->GetEntries()==4&&transformed->GetEntries()==4,"physics valid count wrong");
   for(double sum:{900.,1000.,1050.})require(h->GetBinContent(h->FindBin(sum))==(sum==1000?2:1)&&transformed->GetBinContent(transformed->FindBin(mean-sum))==(sum==1000?2:1),"physics subset, multiplicity, window or negative retention wrong");
   require(h->GetBinContent(h->FindBin(950))==0,"decoded-only event entered physical spectrum");
   require(physics.Get<TF1>("pedestal_gaussian_ch1")->GetParameter(1)==mean,"physical mode refitted fixed Gaussian");
   require(physics.Get<TTree>("build_config")&&physics.Get<TTree>("adc_selection_counts")->GetEntries()==2,"physical provenance/selection counters missing");
   require(std::string(physics.Get<TNamed>("analysis_input_kind")->GetTitle())=="saved_physics_events_with_fixed_pedestal_root","wrong physical source provenance");
  }
  require(fs::file_size(dir/"events.root")==eventBytes&&fs::last_write_time(dir/"events.root").time_since_epoch().count()==eventTime,"event input modified");
  physicsFixture(dir,100);require(runPhysics(argv[1],dir,"bad_rate")!=0&&!fs::exists(dir/"bad_rate"),"saved rate mismatch not rejected");
  physicsFixture(dir,75,"/not-needed/rayraw1_run001172.tree.root");require(runPhysics(argv[1],dir,"bad_stream")!=0&&!fs::exists(dir/"bad_stream"),"wrong physical RAYRAW calibration accepted");
  fs::remove_all(dir);std::cout<<"Fixed pedestal: target identity, immutable Gaussian, time-window sums, signed counts and mismatch checks passed\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}return 0;
}
