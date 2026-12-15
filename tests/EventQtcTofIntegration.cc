#include "LandauMipFixture.h"
#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <vector>
#include <map>
#include <set>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool value,const char* text){if(!value)throw std::runtime_error(text);}
const std::array<std::string,5> names{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm","mcppmt"};
// Deliberately remapped from the real wiring; analysis must resolve names.
const std::array<std::array<unsigned,2>,5> qtcChannels{{{17,9},{14,10},{12,16},{11,13},{18,18}}};
struct Event{Long64_t id;std::array<Bool_t,19> has{};std::array<Double_t,19> time{},qtc{};};
std::vector<Event> fixture(const fs::path& directory){
    std::vector<Event> expected;TFile file((directory/"events.root").c_str(),"RECREATE");
    TTree map("channel_map","");std::string source="hr",detector;UInt_t channel=0;map.Branch("source",&source);map.Branch("detector",&detector);map.Branch("channel",&channel);
    for(unsigned d=0;d<5;++d)for(unsigned side=0;side<(d==4?1u:2u);++side){const auto name=names[d]+(d==4?"":"_"+std::to_string(side+1));detector=name;channel=d==4?8:2*d+side;map.Fill();detector="qt_"+name;channel=qtcChannels[d][side];map.Fill();}
    map.Write();
    TTree config("build_config","");std::string selection="mcppmt_unique";Double_t veto=100;config.Branch("event_selection",&selection);config.Branch("mcppmt_veto_ns",&veto);config.Fill();config.Write();
    TTree tree("events","");Event row{};tree.Branch("event_number",&row.id,"event_number/L");tree.Branch("hr_has_hit",row.has.data(),"hr_has_hit[19]/O");tree.Branch("hr_dt_ns",row.time.data(),"hr_dt_ns[19]/D");tree.Branch("hr_qtc_ns",row.qtc.data(),"hr_qtc_ns[19]/D");
    for(unsigned e=0;e<6;++e){row={};row.id=e/2;row.has.fill(true);row.has[15]=false;
        for(unsigned d=0;d<4;++d){const double time=d+1+(e==5&&d==1?30:0);row.time[2*d]=time-.25;row.time[2*d+1]=time+.25;row.qtc[qtcChannels[d][0]]=100+10*d+e;row.qtc[qtcChannels[d][1]]=50+e;}
        row.time[8]=0;row.qtc[18]=280+e;
        if(e==1)row.has[9]=false;
        if(e==2)row.has[7]=false;
        if(e==3)row.has[18]=false;
        if(e==4){row.qtc[9]=0;row.qtc[18]=0;}
        tree.Fill();expected.push_back(row);
    }tree.Write();
    std::ofstream scales(directory/"scales.tsv");scales<<"reference_ch\tpartner_ch\tstatus\treference_scale\tpartner_scale\tsource_run\tdetector\tcalibration_model\n";
    for(unsigned d=0;d<4;++d)scales<<qtcChannels[d][0]<<'\t'<<qtcChannels[d][1]<<"\tok\t1\t"<<d+2<<"\t1172\t"<<names[d]<<"\tlandau\n";
    return expected;
}
int run(const char* binary,const fs::path& directory){const auto pid=fork();require(pid>=0,"fork failed");if(!pid){execl(binary,binary,(directory/"events.root").c_str(),(directory/"output").c_str(),"--qtc-scales",(directory/"scales.tsv").c_str(),"--no-plots",nullptr);_exit(127);}int status=0;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;}
bool hasTime(const Event& e,unsigned d){return d==4?e.has[8]:e.has[2*d]&&e.has[2*d+1];}
double time(const Event& e,unsigned d){return d==4?e.time[8]:(e.time[2*d]+e.time[2*d+1])/2;}
bool hasQtc(const Event& e,unsigned d){return e.has[qtcChannels[d][0]]&&e.qtc[qtcChannels[d][0]]>0&&(d==4||(e.has[qtcChannels[d][1]]&&e.qtc[qtcChannels[d][1]]>0));}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::string temporary="/tmp/artbl-event-qtc-tof.XXXXXX";if(!mkdtemp(temporary.data()))return 1;const fs::path directory(temporary);
    try{
        const auto expected=fixture(directory);const auto modified=fs::last_write_time(directory/"events.root");const auto bytes=fs::file_size(directory/"events.root");
        require(run(argv[1],directory)==0,"event QTC TOF failed");
        for(unsigned a=0;a<5;++a)for(unsigned b=a+1;b<5;++b)for(unsigned side=0;side<2;++side){const unsigned d=side?b:a;const auto filePath=directory/"output"/(names[a]+"__"+names[b])/("qtc_"+names[d])/"tof_qtc.root";TFile file(filePath.c_str());require(!file.IsZombie(),"missing detector pair file");
            const auto* input=file.Get<TNamed>("events_input");require(input&&fs::equivalent(input->GetTitle(),directory/"events.root"),"incorrect event source");require(std::string(file.Get<TNamed>("analysis_input_kind")->GetTitle())=="saved_physics_events"&&file.Get<TParameter<Long64_t>>("physics_events")->GetVal()==6,"missing physics-event provenance");require(file.Get<TParameter<int>>("qtc_positive_required")->GetVal()==1,"positive QTC policy not recorded");
            require(file.Get<TTree>("channel_map")&&file.Get<TTree>("build_config"),"lost build metadata");
            TTreeReader reader("events",&file);TTreeReaderValue<Long64_t> entry(reader,"event_entry"),event(reader,"event_number");TTreeReaderValue<double> tof(reader,"tof_ns"),sum(reader,"corrected_qtc_ns"),first(reader,"reference_qtc_ns"),second(reader,"partner_qtc_ns"),scale(reader,"partner_scale");
            unsigned count=0;std::set<Long64_t> seen;while(reader.Next()){
                require(*entry>=0&&*entry<6&&seen.insert(*entry).second,"bad/duplicate event identity");const auto& e=expected[*entry];require(*event==e.id&&hasTime(e,a)&&hasTime(e,b)&&hasQtc(e,d),"wrong physical event selected");const double gain=d==4?1:d+2;const double q=e.qtc[qtcChannels[d][0]]+(d==4?0:gain*e.qtc[qtcChannels[d][1]]);
                require(*scale==gain&&std::abs(*sum-q)<1e-10&&std::abs(*tof-(time(e,b)-time(e,a)))<1e-10,"incorrect scaled QTC or mean TOF");require(*first==e.qtc[qtcChannels[d][0]]&&(d==4?std::isnan(*second):*second==e.qtc[qtcChannels[d][1]]),"incorrect PMT mapping or doubled MCP");++count;
            }
            unsigned wanted=0;for(const auto& e:expected)wanted+=hasTime(e,a)&&hasTime(e,b)&&hasQtc(e,d);require(count==wanted,"valid physical events lost / extra events selected");
            const auto* h=file.Get<TH2D>("tof_qtc");const auto* profile=file.Get<TProfile>("tof_qtc_profile");require(h&&profile&&h->GetEntries()==wanted&&profile->GetEntries()==wanted,"plot/profile counts differ from physical event rows");require(h->GetYaxis()->GetXmin()==-10&&h->GetYaxis()->GetXmax()==10,"wrong vertical axis");
            if(a==0&&b==1){require(h->Integral()==wanted-1,"TOF overflow event not retained");if(!side)require(seen.count(2)&&seen.count(3)&&!seen.count(4),"unrelated hits vetoed or zero partner was retained");else require(seen.count(4),"unrelated zero QTC vetoed a valid plot");}
        }
        for(unsigned a=0;a<5;++a)for(unsigned b=a+1;b<5;++b){
            const auto name=names[a]+"__"+names[b];TFile file((directory/"output/qtc_qtc"/(name+"__qtc_qtc.root")).c_str());
            auto* h=file.Get<TH2D>("qtc_qtc");auto* tree=file.Get<TTree>("events");require(h&&tree,"missing QTC-QTC pair");
            require(file.Get<TTree>("build_config")&&file.Get<TTree>("channel_map")&&file.Get<TParameter<int>>("qtc_scale_source_run")->GetVal()==1172,"QTC-QTC lost provenance/scales");
            TTreeReader reader(tree);TTreeReaderValue<Long64_t> entry(reader,"event_entry"),event(reader,"event_number");
            TTreeReaderValue<double> qa(reader,"start_qtc_ns"),qb(reader,"stop_qtc_ns"),tof(reader,"tof_ns");std::set<Long64_t> seen;
            while(reader.Next()){
                require(*entry>=0&&*entry<6&&seen.insert(*entry).second,"QTC-QTC duplicate/wrong identity");const auto& e=expected[*entry];
                require(*event==e.id&&hasTime(e,a)&&hasTime(e,b)&&hasQtc(e,a)&&hasQtc(e,b),"QTC-QTC wrong event join or zero retained");
                const auto charge=[&](unsigned d){return e.qtc[qtcChannels[d][0]]+(d==4?0:(d+2)*e.qtc[qtcChannels[d][1]]);};
                require(std::abs(*qa-charge(a))<1e-10&&std::abs(*qb-charge(b))<1e-10&&std::abs(*tof-(time(e,b)-time(e,a)))<1e-10,"QTC-QTC event values/scales mismatched");
            }
            std::set<Long64_t> wanted;for(unsigned e=0;e<expected.size();++e)if(hasTime(expected[e],a)&&hasTime(expected[e],b)&&hasQtc(expected[e],a)&&hasQtc(expected[e],b))wanted.insert(e);
            require(seen==wanted&&h->GetEntries()==wanted.size()&&h->Integral()==wanted.size(),"QTC-QTC lost/extra events or histogram overflow");
        }
        {TFile pmts((directory/"output/qtc_qtc_pmts/qtc_qtc_pmts.root").c_str());
            require(!pmts.IsZombie()&&pmts.Get<TParameter<int>>("scale_applied")->GetVal()==0,"PMT QTC must be unscaled");
            require(pmts.Get<TParameter<Long64_t>>("physics_events")->GetVal()==6,"PMT physics count wrong");
            std::map<std::pair<unsigned,unsigned>,std::set<Long64_t>> seen;
            TTreeReader r("pmt_qtc_pairs",&pmts);TTreeReaderValue<Long64_t> entry(r,"event_entry"),event(r,"event_number");
            TTreeReaderValue<UInt_t> x(r,"x_hr_channel"),y(r,"y_hr_channel");TTreeReaderValue<double> qx(r,"x_qtc_ns"),qy(r,"y_qtc_ns");
            while(r.Next()){
                require(*entry>=0&&*entry<6,"invalid PMT event entry");const auto& e=expected[*entry];
                require(seen[{*x,*y}].insert(*entry).second&&*event==e.id,"PMT event identity lost");
                require(e.has[*x]&&e.has[*y]&&e.qtc[*x]>0&&e.qtc[*y]>0&&*qx==e.qtc[*x]&&*qy==e.qtc[*y],"PMT QTC incorrect or scaled");
            }
            unsigned checked=0;
            const auto check=[&](unsigned x,unsigned y){
                std::set<Long64_t> wanted;for(unsigned i=0;i<expected.size();++i){const auto& e=expected[i];if(e.has[x]&&e.has[y]&&e.qtc[x]>0&&e.qtc[y]>0)wanted.insert(i);}
                require(seen[{x,y}]==wanted,"PMT cut used unrelated hits/TDC or lost repeated event number");
                const auto name="qtc_qtc_ch"+std::to_string(x)+"_ch"+std::to_string(y);auto* h=pmts.Get<TH2D>(name.c_str());
                require(h&&h->GetEntries()==wanted.size()&&h->Integral()==wanted.size(),"PMT histogram count mismatch");++checked;
            };
            for(unsigned a=0;a<4;++a){check(qtcChannels[a][0],qtcChannels[a][1]);for(unsigned p=0;p<2;++p){check(qtcChannels[a][p],18);for(unsigned b=a+1;b<4;++b)check(qtcChannels[a][p],qtcChannels[b][p]);}}
            require(checked==24&&seen.size()==24,"expected 24 PMT pairs");
        }
        {TFile tail((directory/"output/tail_split_check/tail_split_check.root").c_str());
            require(tail.Get<TH2D>("tail_0")->GetEntries()==4,"tail check must use same joint events");
            require(tail.Get<TH2D>("tail_3")->GetEntries()==4,"tail rows use different events");
            require(tail.Get<TH2D>("tail_1")->GetEntries()==0,"tail Q50 gate incorrect");
            require(tail.Get<TH2D>("tail_2")->GetEntries()==0,"tail Q50 high gate incorrect");
        }
        TFile summary((directory/"output/summaries/detector_qtc_tof.root").c_str());require(summary.Get<TNamed>("events_input")&&summary.Get<TTree>("build_config")&&summary.Get<TParameter<Long64_t>>("physics_events")->GetVal()==6,"summary lost physics source");
        require(summary.Get<TH2D>("tof_1st_40mm__mcppmt__mcppmt"),"missing combined panel data");
        require(fs::last_write_time(directory/"events.root")==modified&&fs::file_size(directory/"events.root")==bytes,"event ROOT changed");summary.Close();
        require(run(argv[1],directory)==0,"reanalysis cannot overwrite previous results");
        calibrationFixture(directory/"landau.root",17,65);
        const auto cutPid=fork();require(cutPid>=0,"fork physics MIP");
        if(!cutPid){execl(argv[1],argv[1],(directory/"events.root").c_str(),(directory/"mip_output").c_str(),"--pmt-qtc-only","--mip-fit-root",(directory/"landau.root").c_str(),"--max-mip","1.6","--bin-width","2","--no-plots",nullptr);_exit(127);}
        int cutStatus=0;waitpid(cutPid,&cutStatus,0);require(WIFEXITED(cutStatus)&&WEXITSTATUS(cutStatus)==0,"physics MIP QTC command failed");
        {TFile cut((directory/"mip_output/qtc_qtc_pmts/qtc_qtc_pmts.root").c_str());
            require(cut.Get<TParameter<Long64_t>>("physics_events")->GetVal()==6&&cut.Get<TParameter<double>>("qtc_upper_ch17")->GetVal()==104&&!cut.Get("qtc_upper_ch18"),"wrong physics count, remapped MIP threshold or MCP exemption");
            TTreeReader r("pmt_qtc_pairs",&cut);TTreeReaderValue<Long64_t> entry(r,"event_entry"),event(r,"event_number");TTreeReaderValue<UInt_t> a(r,"x_hr_channel"),b(r,"y_hr_channel");TTreeReaderValue<double> qa(r,"x_qtc_ns"),qb(r,"y_qtc_ns");
            std::map<std::pair<unsigned,unsigned>,std::set<Long64_t>> seen;
            while(r.Next()){
                require(*entry>=0&&*entry<6&&seen[{*a,*b}].insert(*entry).second,"MIP physics event identity lost");const auto& e=expected[*entry];
                require(*event==e.id&&*qa==e.qtc[*a]&&*qb==e.qtc[*b],"MIP changed event values or scaled QTC");
                if(*a==17||*b==17)require(e.qtc[17]<104,"exact MIP boundary survived");
            }
            require(seen.size()==24,"MIP removed unrelated PMT pairs");
            for(const auto& pair:seen){const auto a=pair.first.first,b=pair.first.second;std::set<Long64_t> wanted;
                for(unsigned i=0;i<expected.size();++i){const auto& e=expected[i];if(e.has[a]&&e.has[b]&&e.qtc[a]>0&&e.qtc[b]>0&&((a!=17&&b!=17)||i<4))wanted.insert(i);}
                require(pair.second==wanted,"MIP cut gated unplotted channel, MCP or TDC");
                const auto key="qtc_qtc_ch"+std::to_string(a)+"_ch"+std::to_string(b);const auto* h=cut.Get<TH2D>(key.c_str());require(h&&h->GetEntries()==wanted.size()&&h->Integral()==wanted.size()&&h->GetXaxis()->GetBinWidth(1)==2&&h->GetYaxis()->GetBinWidth(1)==2,"physics MIP histogram counts/bin widths wrong");
            }
            require(seen[{17,18}].count(0)&&seen[{17,18}].count(1)&&seen[{11,18}].count(5),"MCP incorrectly required a MIP fit or upper limit");
        }
        require(!fs::exists(directory/"mip_output/summaries")&&fs::last_write_time(directory/"events.root")==modified,"PMT-only mode ran other plots or changed input events");
        const auto logic=directory/"detector_mip_logic";fs::create_directories(logic);fixture(logic);
        {TFile f((logic/"events.root").c_str(),"UPDATE");auto* t=f.Get<TTree>("events");Event e{};t->Reset();t->SetBranchAddress("event_number",&e.id);t->SetBranchAddress("hr_has_hit",e.has.data());t->SetBranchAddress("hr_dt_ns",e.time.data());t->SetBranchAddress("hr_qtc_ns",e.qtc.data());
            for(unsigned i=0;i<8;++i){e={};e.id=i/2;e.has.fill(true);e.has[15]=false;
                for(unsigned d=0;d<4;++d){e.time[2*d]=e.time[2*d+1]=d+1;e.qtc[qtcChannels[d][0]]=e.qtc[qtcChannels[d][1]]=100;}
                e.qtc[18]=1000;
                if(i==1||i==3||i==4){const double value=i==1?160:(i==3?200:300);for(unsigned d=0;d<2;++d)for(auto ch:qtcChannels[d])e.qtc[ch]=value;}
                if(i==2){for(auto ch:qtcChannels[0])e.qtc[ch]=200;e.qtc[qtcChannels[1][0]]=700;e.qtc[qtcChannels[1][1]]=100;}
                if(i==5)e.has[qtcChannels[0][1]]=false;
                if(i==6){e.has[0]=false;for(unsigned d=0;d<2;++d)for(auto ch:qtcChannels[d])e.qtc[ch]=400;}
                if(i==7)e.has[18]=false;
                require(t->Fill()>0,"fill MIP logic fixture");
            }t->Write("",TObject::kOverwrite);}
        calibrationFixture(logic/"landau.root",17,100,100);
        for(const std::string basis:{"both_ends","sum"})for(const double threshold:{1.6,2.,3.}){
            const auto out=logic/("cut_"+basis+std::to_string(threshold));const auto child=fork();require(child>=0,"fork detector MIP");
            if(!child){execl(argv[1],argv[1],(logic/"events.root").c_str(),out.c_str(),"--qtc-scales",(logic/"scales.tsv").c_str(),"--mip-fit-root",(logic/"landau.root").c_str(),"--max-mip",std::to_string(threshold).c_str(),"--detector-mip-policy","reject_both_high","--detector-mip-basis",basis.c_str(),"--no-plots",nullptr);_exit(127);}
            int status=0;waitpid(child,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"detector MIP scan failed");
            for(unsigned a=0;a<5;++a)for(unsigned b=a+1;b<5;++b)for(unsigned side=0;side<2;++side){
                const auto d=side?b:a;const auto path=out/(names[a]+"__"+names[b])/("qtc_"+names[d])/"tof_qtc.root";TFile f(path.c_str());
                require(f.Get<TParameter<Long64_t>>("physics_events")->GetVal()==8,"MIP denominator wrong");
                require(std::string(f.Get<TNamed>("detector_mip_basis")->GetTitle())==basis,"MIP basis not recorded");
                TTreeReader r("events",&f);TTreeReaderValue<Long64_t> entry(r,"event_entry"),event(r,"event_number");std::set<Long64_t> got;
                while(r.Next()){require(got.insert(*entry).second&&*event==*entry/2,"MIP duplicate event entry or discarded repeated event number");}
                std::set<Long64_t> wanted;
                for(unsigned i=0;i<8;++i){if(i==6&&(a==0||b==0))continue;
                    if(b<4){if(i==5&&(a==0||b==0))continue;if(a==0&&b==1&&((i==1&&threshold<=1.6)||(i==3&&threshold<=2)||(i==4&&threshold<=3)||(basis=="sum"&&i==2&&threshold<=2)))continue;}
                    if(i==5&&d==0)continue;
                    if(i==7&&d==4)continue;
                    wanted.insert(i);
                }
                require(got==wanted,"AND logic, inclusive threshold, mixed-end case, missing charge, unrelated detector or MCP exemption failed");
                require(f.Get<TH2D>("tof_qtc")->GetEntries()==wanted.size(),"MIP selected rows/histogram disagree");
                if(a==0&&b==1&&basis=="both_ends")require(got.count(2),"mixed-end high sum was incorrectly treated as both-end high");
            }
        }
        fs::remove_all(directory);std::cout<<"Event QTC TOF: all pairs, remapped channels, event identity, zeros, missing hits, means, overflow and input provenance passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<directory<<'\n';return 1;}return 0;
}
