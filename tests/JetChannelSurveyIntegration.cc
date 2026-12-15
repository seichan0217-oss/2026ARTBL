#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
using Json=nlohmann::ordered_json;
void check(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
int main(int argc,char** argv){
 if(argc!=3)return 1;
 std::string name="/tmp/artbl-channel-survey.XXXXXX";check(mkdtemp(name.data()),"mkdtemp failed");const fs::path dir(name);
 try{
  for(unsigned board=0;board<2;++board){
   TFile f((dir/("rayraw"+std::to_string(board+1)+"_run000001.root")).c_str(),"CREATE");TTree t("tree","");
   UInt_t event=0;Bool_t overflow=false,stamp=true;std::vector<UInt_t> ch,v,tc,tv;
   t.Branch("event_number",&event);t.Branch("overflow",&overflow);t.Branch("has_stamp",&stamp);t.Branch("tdc_lead_ch",&ch);t.Branch("tdc_lead",&v);t.Branch("tdc_trail_ch",&tc);t.Branch("tdc_trail",&tv);
   for(unsigned i=0;i<8-board;++i){
    event=100*board+i;overflow=i==2||i==3||i==6||i==7;stamp=i!=1;ch.clear();v.clear();tc.clear();tv.clear();
    if(i==0){ch={25,25,13,21,10,42};v={100,200,300,210,310,0};}
    if(i==1){ch={13,21};v={400,410};tc={25};tv={500};}
    if(i==2){ch={25,10};v={500,510};}
    if(i==3){ch={21,10};v={600,610};}
    if(i==4){tc={25};tv={700};}
    if(i==6){ch={25,13};v={32767,0};for(unsigned j=0;j<16;++j){ch.push_back(21);v.push_back(900+j);}}
    if(i==7){ch={42,21};v={0,700};}
    t.Fill();
   }
   t.Write();t.SetDirectory(nullptr);
  }
  auto pid=fork();check(pid>=0,"fork failed");if(!pid){execl(argv[1],argv[1],argv[2],(dir/"rayraw1_run000001.root").c_str(),(dir/"rayraw2_run000001.root").c_str(),(dir/"out").c_str(),"--no-plots",nullptr);_exit(127);}int status;waitpid(pid,&status,0);check(WIFEXITED(status)&&WEXITSTATUS(status)==0,"survey command failed");
  Json report;{std::ifstream f(dir/"out/summary.json");f>>report;}
  const auto up=report["streams"]["rayraw1"],down=report["streams"]["rayraw2"];
  check(up["records"]==8&&down["records"]==7,"unequal streams were skipped or truncated");
  check(up["groups"]["xy_present"]["records"]==2&&up["groups"]["x_missing_only"]["records"]==1&&up["groups"]["y_missing_only"]["records"]==1&&up["groups"]["xy_missing"]["records"]==4,"XY category classification wrong");
  check(up["groups"]["x_missing_any"]["records"]==5&&up["groups"]["y_missing_any"]["records"]==5,"inclusive missing groups wrong");
  check(up["groups"]["xy_missing"]["no_leading_any_channel"]==2&&up["groups"]["xy_missing"]["no_tdc_any_channel"]==1,"leading-only versus all-edge absence confused");
  check(up["groups"]["x_missing_any"]["other_x_candidates_have_leading"]==3&&up["groups"]["y_missing_any"]["other_y_candidates_have_leading"]==2,"alternate-candidate presence wrong");
  check(down["groups"]["all"]["other_x_candidates_have_leading"].is_null(),"unverified downstream candidate groups assumed");
  const auto channel=up["channels"][21];check(channel["leading_records"]==5&&channel["leading_hits"]==20&&channel["at_least_16_leading_records"]==1,"multiplicity/at-capacity stats wrong");
  check(channel["references"][0]["paired_records"]==2&&std::abs(channel["references"][0]["mean_tdc_difference_ns"].get<double>()+15921*.625)<1e-9,"not maximum-to-maximum same-record pairing");
  check(up["channels"][42]["leading_records"]==2,"high channel or valid zero TDC lost");
  TFile result((dir/"out/jet_channel_survey.root").c_str());auto* h=result.Get<TH1D>("rayraw1_ch21_maximum_counts");check(h&&h->GetEntries()==5&&h->GetBinContent(h->FindBin(915.))==1,"wrong maximum selection or histogram entries");
  auto* ns=result.Get<TH1D>("rayraw1_ch21_maximum_ns");check(ns&&std::abs(ns->GetMean()-h->GetMean()*.625)<1e-9,"wrong TDC unit");
  auto* audit=result.Get<TTree>("rayraw1_record_audit");check(audit&&audit->GetEntries()==8,"missing/stampless record dropped");TTreeReader reader(audit);TTreeReaderArray<Int_t> max(reader,"maximum_tdc_count"),index(reader,"maximum_vector_index");check(reader.Next()&&max[25]==200&&index[25]==1&&max[42]==0,"original max index or zero lost");check(reader.Next()&&max[25]==-1&&max[13]==400,"missing sentinel wrong");
  auto* presence=result.Get<TH2D>("rayraw1_conditional_leading_percent");check(presence&&std::abs(presence->GetBinContent(22,6)-60)<1e-9,"conditional denominator wrong");
  auto* mult=result.Get<TH2D>("rayraw1_leading_multiplicity");check(mult&&mult->GetBinContent(22,1)==3&&mult->GetBinContent(22,2)==4&&mult->GetBinContent(22,17)==1,"zero multiplicity or capacity bin wrong");
  check(fs::file_size(dir/"out/conditional_presence.tsv")>0&&fs::file_size(dir/"out/correlations.tsv")>0,"missing tables");
  result.Close();fs::remove_all(dir);std::cout<<"All channels, independent streams, maximum selection, missing groups, trailing-only records, stamp absence, capacity and same-record correlations passed\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixture "<<dir<<'\n';return 1;}
 return 0;
}
