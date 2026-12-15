#include "LandauMipFixture.h"
#include <TFile.h>
#include <TTree.h>
#include <TH2D.h>
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TParameter.h>
#include <TNamed.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <filesystem>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void fixture(const fs::path& path){
    TFile file(path.c_str(),"RECREATE");TTree tree("tree","");UInt_t fem=0xa0d,type=5,hbf=0;Bool_t hbd=true;
    std::vector<UInt_t> channel,tdc,tot,word;
    tree.Branch("fem_id",&fem);tree.Branch("fem_type",&type);tree.Branch("hbf",&hbf);tree.Branch("has_hbd1",&hbd);
    tree.Branch("channel",&channel);tree.Branch("tdc",&tdc);tree.Branch("tot",&tot);tree.Branch("word_type",&word);
    // No MCP TDC, TOF TDC, LR or RAYRAW at all. Separate entries and frames
    // must not create a false event boundary; only absolute hit times pair.
    for(unsigned e=0;e<5;++e){
        hbf=e;
        for(unsigned ch:{9,10,11,12,13,14,16,17,18}){
            if(ch==10&&e==3)continue;
            channel={ch};tdc={(10000+ch+(ch==17&&e==4?100u:0u))*1024};tot={(ch==10&&e==2)?0u:(100+ch+e)*1024};word={0x0b};tree.Fill();
            // Trailing edges must not create extra samples.
            word={0x0d};tdc[0]+=100;tree.Fill();
        }
    }
    tree.Write();
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::string tmp="/tmp/artbl-pmt-raw.XXXXXX";if(!mkdtemp(tmp.data()))return 1;const fs::path dir(tmp);
    try{
        fixture(dir/"raw.root");const auto time=fs::last_write_time(dir/"raw.root");const auto bytes=fs::file_size(dir/"raw.root");
        const auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],(dir/"raw.root").c_str(),(dir/"output").c_str(),"--calibration-window-ns","20","--no-plots",nullptr);_exit(127);}int status=0;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"unselected QTC command failed");
        TFile file((dir/"output/qtc_qtc_pmts.root").c_str());require(!file.IsZombie(),"missing output ROOT");
        require(std::string(file.Get<TNamed>("analysis_input_kind")->GetTitle())=="unselected_decoded_amaneq","incorrect raw provenance");
        require(!file.Get("events")&&!fs::exists(dir/"output/events"),"raw diagnostic created physical events");
        std::map<std::pair<unsigned,unsigned>,unsigned> seen;
        TTreeReader r("qtc_pairs",&file);TTreeReaderValue<UInt_t> x(r,"x_hr_channel"),y(r,"y_hr_channel"),xh(r,"x_hit"),yh(r,"y_hit");
        TTreeReaderValue<Long64_t> xe(r,"x_entry"),ye(r,"y_entry");TTreeReaderValue<double> qx(r,"x_qtc_ns"),qy(r,"y_qtc_ns"),dt(r,"corrected_dt_ns");
        while(r.Next()){
            require(*xh==0&&*yh==0&&*xe!=*ye,"trailing edge selected or raw entry treated as event");
            require(*qx>0&&*qy>0&&std::abs(*dt)<1e-9,"QTC zero or wrong offset sign");
            // Each channel's width differs by its channel number; no scale applied.
            require(*qx-*x==*qy-*y,"raw widths were scaled or matched across frames");++seen[{*x,*y}];
        }
        require(seen.size()==24,"missing PMT groups");
        for(const auto& item:seen){const auto x=item.first.first,y=item.first.second;const unsigned wanted=(x==10||y==10?3:5)-(x==17||y==17?1:0);
            require(item.second==wanted,"wrong raw coincidence/positive-QTC count");const auto key="qtc_qtc_ch"+std::to_string(x)+"_ch"+std::to_string(y);const auto* h=file.Get<TH2D>(key.c_str());require(h&&h->GetEntries()==wanted&&h->Integral()==wanted,"raw histogram count/overflow mismatch");}
        require(fs::last_write_time(dir/"raw.root")==time&&fs::file_size(dir/"raw.root")==bytes,"input mutated");
        file.Close();
        calibrationFixture(dir/"landau.root");
        const auto cutPid=fork();require(cutPid>=0,"fork MIP");
        if(!cutPid){execl(argv[1],argv[1],(dir/"raw.root").c_str(),(dir/"mip_output").c_str(),"--calibration-window-ns","20","--mip-fit-root",(dir/"landau.root").c_str(),"--max-mip","1.6","--no-plots",nullptr);_exit(127);}
        waitpid(cutPid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"MIP QTC cut failed");
        {TFile cut((dir/"mip_output/qtc_qtc_pmts.root").c_str());
            require(cut.Get<TParameter<double>>("qtc_upper_ch9")->GetVal()==112,"incorrect 1.6 MIP threshold");
            require(!cut.Get("qtc_upper_ch18"),"MCP got an upper cut");
            TTreeReader reader("qtc_pairs",&cut);TTreeReaderValue<UInt_t> a(reader,"x_hr_channel"),b(reader,"y_hr_channel");TTreeReaderValue<double> qa(reader,"x_qtc_ns");
            std::map<std::pair<unsigned,unsigned>,unsigned> got;
            while(reader.Next()){if(*a==9)require(*qa<112,"equality or above threshold survived");++got[{*a,*b}];}
            for(const auto& item:seen){const auto a=item.first.first,b=item.first.second;const unsigned expected=a==9?(b==10?2:3):item.second;
                require(got[item.first]==expected,"MIP cut affected unrelated channel, MCP or exact boundary");}
            require(got[{9,18}]==3&&got[{11,18}]==5,"MCP upper-QTC exemption lost");
        }
        fs::remove_all(dir);std::cout<<"Unselected PMT QTC: no trigger/finger/physics dependencies, separate entries, offset correction, zero/missing hits timing window, 1.6 MIP boundary, pair-local cuts and MCP exemption passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixture "<<dir<<'\n';return 1;}return 0;
}
