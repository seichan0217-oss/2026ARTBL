#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TParameter.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include <cmath>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void fixture(const fs::path& dir){
    TFile file((dir/"run000007.root").c_str(),"RECREATE");TTree tree("tree","");
    UInt_t fem=0,type=0,hbf=0;Bool_t valid=true;std::vector<UInt_t> ch,tdc,tot,word;
    tree.Branch("fem_id",&fem);tree.Branch("fem_type",&type);tree.Branch("hbf",&hbf);tree.Branch("has_hbd1",&valid);
    tree.Branch("channel",&ch);tree.Branch("tdc",&tdc);tree.Branch("tot",&tot);tree.Branch("word_type",&word);
    for(unsigned e=0;e<4;++e){unsigned t=(100+20*e)*1024;
        fem=0xa0d;type=5;ch={8};tdc={t*1024+256};tot={1024};word={0xb};tree.Fill();
        fem=0xa0b;type=6;ch={0,1};tdc={t-68,t-63};tot={1,1};word={0xb,0xb};
        if(e==2){ch.push_back(0);tdc.push_back(t-2);tot.push_back(1);word.push_back(0xb);}tree.Fill();
    }tree.Write();file.Close();
    TFile ray((dir/"rayraw_run000007.tree.root").c_str(),"RECREATE");TTree rt("tree","");UInt_t event=0,stamp=0;Bool_t has=true;
    rt.Branch("event_number",&event);rt.Branch("stamp",&stamp);rt.Branch("has_stamp",&has);
    for(event=0;event<4;++event){stamp=100+20*event;rt.Fill();}rt.Write();
}
int main(int argc,char** argv){
 if(argc!=2)return 1;
 std::string tmp="/tmp/artbl-lr-offset-test.XXXXXX";if(!mkdtemp(tmp.data()))return 1;const fs::path dir(tmp);
 try{fixture(dir);auto pid=fork();require(pid>=0,"fork failed");
  if(!pid){execl(argv[1],argv[1],(dir/"run000007.root").c_str(),(dir/"result").c_str(),"--ref-ch","8","--lr-offset-correction","--cross-window-ns","20","--x-min","-100","--x-max","100",nullptr);_exit(127);}
  int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&!WEXITSTATUS(status),"offset plot command failed");
  TFile hr((dir/"result/hr_lr_ch_diff.root").c_str()),ray((dir/"result/rayraw_lr_ch_diff.root").c_str());
  auto* h=hr.Get<TH1D>("hr_ref8_minus_lr_ch0");auto* r=ray.Get<TH1D>("rayraw_minus_lr_ch0");auto* h1=hr.Get<TH1D>("hr_ref8_minus_lr_ch1");
  require(h&&r&&h1&&h->GetEntries()==4&&r->GetEntries()==4&&h1->GetEntries()==4,"corrected matching lost events");
  // The decoy is nearer in raw time but farther after calibration; it must never be selected.
  require(std::abs(h->GetMean()-16.5)<1e-10&&std::abs(h1->GetMean())<1e-10,"corrected nearest-hit choice or correction sign is wrong");
  require(std::abs(r->GetMean()-16.25)<1e-10,"RAYRAW-LR must retain its physical offset and share the HR calibration");
  require(std::abs(hr.Get<TParameter<double>>("lr_ch0_timestamp_shift_ns")->GetVal()-51.75)<1e-10,"incorrect calibration window/mean");
  require(std::abs(ray.Get<TParameter<double>>("lr_ch0_timestamp_shift_ns")->GetVal()-51.75)<1e-10,"RAYRAW calibration must match HR");
  for(const auto* name:{"hr_lr_ch_diff_offsets.txt","rayraw_lr_ch_diff_offsets.txt","hr_lr_ch_diff_summary.tsv","rayraw_lr_ch_diff_summary.tsv"})require(fs::file_size(dir/"result"/name)>0,"missing offset audit table");
  // Empty unrelated channels must not break summaries; every row must have the header's field count.
  for(const auto* name:{"summary.tsv","hr_lr_ch_diff_summary.tsv","rayraw_lr_ch_diff_summary.tsv"}){std::ifstream in(dir/"result"/name);std::string line;std::getline(in,line);auto count=[](const std::string& s){unsigned n=1;for(char c:s)n+=c=='\t';return n;};const auto fields=count(line);while(std::getline(in,line))require(count(line)==fields,"invalid summary column count");}
  fs::remove_all(dir);std::cout<<"LR offset plots: corrected selection, sign, shared RAYRAW calibration, empty channels, and audit tables passed\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}return 0;
}
