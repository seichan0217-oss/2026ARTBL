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
        fs::remove_all(directory);std::cout<<"Event QTC TOF: all pairs, remapped channels, event identity, zeros, missing hits, means, overflow and input provenance passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<directory<<'\n';return 1;}return 0;
}
