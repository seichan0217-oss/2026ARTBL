#include <TFile.h>
#include <TTree.h>
#include <TH2I.h>
#include <TNamed.h>
#include <TParameter.h>
#include <filesystem>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <sys/wait.h>
#include <fcntl.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool value,const char* reason){if(!value)throw std::runtime_error(reason);}
int execute(const std::string& binary,const fs::path& input,const fs::path& output,const std::vector<std::string>& extra={},const fs::path& errorLog={}){
    const auto pid=fork();require(pid>=0,"fork failed");if(pid==0){if(!errorLog.empty()){int fd=open(errorLog.c_str(),O_WRONLY|O_CREAT|O_TRUNC,0600);if(fd<0||dup2(fd,STDERR_FILENO)<0)_exit(126);close(fd);}std::vector<std::string> args{binary,input.string(),output.string(),"--no-plots"};args.insert(args.end(),extra.begin(),extra.end());std::vector<char*> raw;for(auto& s:args)raw.push_back(s.data());raw.push_back(nullptr);execv(binary.c_str(),raw.data());_exit(127);}int status=0;require(waitpid(pid,&status,0)==pid,"wait failed");return WIFEXITED(status)?WEXITSTATUS(status):128;
}
void fixture(const fs::path& path,bool mismatch=false,bool originalIndex=false,bool empty=false){
    TFile file(path.c_str(),"RECREATE");TTree map("channel_map","");std::string source="rayraw",detector;UInt_t channel=0;map.Branch("source",&source);map.Branch("channel",&channel);map.Branch("detector",&detector);for(unsigned ch:{2,5}){channel=ch;detector="ac_"+std::to_string(ch);map.Fill();}map.Write();
    TTree config("build_config","");Double_t rate=75;UInt_t l0Channel=2;config.Branch("adc_sample_rate_mhz",&rate);config.Branch("l0_channel",&l0Channel);config.Fill();config.Write();
    TTree events("events","");Bool_t ray=false,l0=false;Long64_t timestamp=0;std::vector<UInt_t> ch,adc,indices;std::vector<Double_t> time,sample;events.Branch("rayraw_has_match",&ray,"rayraw_has_match/O");events.Branch("l0_has_hit",&l0,"l0_has_hit/O");events.Branch("timestamp_ticks",&timestamp,"timestamp_ticks/L");events.Branch("adc_ch",&ch);events.Branch("adc",&adc);events.Branch("adc_time_l0_ns",&time);events.Branch("adc_sample_time_ns",&sample);if(originalIndex)events.Branch("adc_sample_index",&indices);
    if(empty){events.Write();return;}
    const Long64_t origin=50000000000000000LL;timestamp=origin;ray=l0=true;ch={2,5,2,5};adc={0,500,1023,510};time={-30,-30,-10,-10};sample={0,0,1000./75,1000./75};indices={19,19,20,20};if(originalIndex)sample={19*(1000./75),19*(1000./75),20*(1000./75),20*(1000./75)};if(mismatch)time.pop_back();events.Fill();
    timestamp=origin+1024000000000LL;ch={2,5};adc={600,700};time={0,0};sample={0,0};indices={19,19};if(originalIndex)sample={19*(1000./75),19*(1000./75)};events.Fill();
    timestamp=origin+2048000000000LL;ray=true;l0=false;ch={2,5};adc={650,750};time={std::nan(""),std::nan("")};sample={0,0};indices={19,19};if(originalIndex)sample={19*(1000./75),19*(1000./75)};events.Fill();
    timestamp=origin+3072000000000LL;ray=false;l0=true;ch.clear();adc.clear();time.clear();sample.clear();indices.clear();events.Fill();events.Write();
}
void rayrawFixture(const fs::path& path,bool mismatch=false,bool noSamples=false){
    TFile file(path.c_str(),"RECREATE");TTree tree("tree","decoded RAYRAW");
    std::vector<UInt_t> channels,adc,coarse;
    tree.Branch("adc_ch",&channels);tree.Branch("adc",&adc);tree.Branch("adc_coarse",&coarse);
    if(noSamples){tree.Fill();tree.Fill();tree.Write();return;}
    channels={2,5,2,5};adc={0,500,1023,510};coarse={100,3,1,90};tree.Fill();
    channels={2,5};adc={600,700};coarse={70,20};if(mismatch)adc.pop_back();tree.Fill();
    channels.clear();adc.clear();coarse.clear();tree.Fill();tree.Write();
}
void check(const fs::path& root,unsigned channel,double integral,std::vector<std::pair<double,double>> expected){
    TFile file(root.c_str());auto* h=file.Get<TH2I>(("adc_time_ch"+std::to_string(channel)).c_str());require(h&&h->Integral()==integral&&h->GetEntries()==integral,"wrong histogram sample counts");require(h->Integral(0,h->GetNbinsX()+1,0,h->GetNbinsY()+1)==integral,"samples in under/overflow");
    auto* copy=static_cast<TH2I*>(h->Clone("audit"));copy->SetDirectory(nullptr);copy->Reset();for(auto [x,y]:expected)copy->Fill(x,y);for(int bin=0;bin<h->GetNcells();++bin)require(copy->GetBinContent(bin)==h->GetBinContent(bin),"wrong time/ADC bin");delete copy;require(file.Get<TNamed>("events_input")&&file.Get<TTree>("build_config")&&file.Get<TParameter<Long64_t>>("physics_events")->GetVal()==4,"missing metadata");
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::string pattern="/tmp/artbl-adc-time-test.XXXXXX";if(!mkdtemp(pattern.data()))return 1;const fs::path dir(pattern);
    try{
        fixture(dir/"empty.root",false,false,true);
        require(execute(argv[1],dir/"empty.root",dir/"empty",{},dir/"empty.log")!=0&&!fs::exists(dir/"empty"),"empty physics events published a plot");
        {std::ifstream log(dir/"empty.log");std::string message{std::istreambuf_iterator<char>(log),{}};
            require(message.find("no saved physics events (0 entries)")!=std::string::npos,"empty event error did not explain the missing physics events");}
        fixture(dir/"events.root");const auto bytes=fs::file_size(dir/"events.root");const auto modified=fs::last_write_time(dir/"events.root");
        require(execute(argv[1],dir/"events.root",dir/"l0",{"--time-bin-width","10"})==0,"L0 time histogram failed");check(dir/"l0/adc_time.root",2,3,{{-30,0},{-10,1023},{0,600}});check(dir/"l0/adc_time.root",5,3,{{-30,500},{-10,510},{0,700}});
        require(execute(argv[1],dir/"events.root",dir/"sample",{"--time-axis","sample","--time-bin-width","10"})==0,"sample time histogram failed");check(dir/"sample/adc_time.root",2,4,{{0,0},{1000./75,1023},{0,600},{0,650}});
        require(execute(argv[1],dir/"events.root",dir/"index",{"--time-axis","index"})==0,"sample index histogram failed");
        check(dir/"index/adc_time.root",2,4,{{0,0},{1,1023},{0,600},{0,650}});
        check(dir/"index/adc_time.root",5,4,{{0,500},{1,510},{0,700},{0,750}});
        {TFile file((dir/"index/adc_time.root").c_str());auto* h=file.Get<TH2I>("adc_time_ch2");require(h->GetNbinsX()==2&&h->GetXaxis()->GetXmin()==-.5&&h->GetXaxis()->GetXmax()==1.5&&h->GetXaxis()->GetBinCenter(1)==0,"indices not centered on integers");}
        require(execute(argv[1],dir/"events.root",dir/"fractional",{"--time-axis","index","--time-bin-width","0.5"})!=0&&!fs::exists(dir/"fractional"),"fractional sample bin width accepted");
        require(execute(argv[1],dir/"events.root",dir/"run",{"--time-axis","run","--time-bin-width","1","--ch","5"})==0,"run time histogram failed");check(dir/"run/adc_time.root",5,4,{{0,500},{0,510},{1,700},{2,750}});
        {TFile file((dir/"run/adc_time.root").c_str());require(!file.Get("adc_time_ch2"),"channel selection ignored");}
        require(execute(argv[1],dir/"events.root",dir/"unmapped",{"--ch","31"})!=0&&!fs::exists(dir/"unmapped"),"unmapped channel accepted");
        fixture(dir/"bad.root",true);require(execute(argv[1],dir/"bad.root",dir/"bad")!=0&&!fs::exists(dir/"bad"),"inconsistent vectors published");
        require(execute(argv[1],dir/"bad.root",dir/"index_no_time",{"--time-axis","index"})==0,"sample index depends on saved time vectors");
        check(dir/"index_no_time/adc_time.root",2,4,{{0,0},{1,1023},{0,600},{0,650}});
        fixture(dir/"cropped.root",false,true);
        require(execute(argv[1],dir/"cropped.root",dir/"original_index",{"--time-axis","index"})==0,"cropped original index plot failed");
        check(dir/"original_index/adc_time.root",2,4,{{19,0},{20,1023},{19,600},{19,650}});
        require(execute(argv[1],dir/"cropped.root",dir/"cropped_sample",{"--time-axis","sample"})==0,"cropped sample time plot failed");
        check(dir/"cropped_sample/adc_time.root",2,4,{{19*(1000./75),0},{20*(1000./75),1023},{19*(1000./75),600},{19*(1000./75),650}});
        {TFile file((dir/"cropped_sample/adc_time.root").c_str());auto* h=file.Get<TH2I>("adc_time_ch2");require(h->GetNbinsX()==2&&std::abs(h->GetXaxis()->GetBinCenter(1)-19*(1000./75))<1e-9&&h->Integral(1,1,1,1024)==3&&h->Integral(2,2,1,1024)==1,"cropped sample-time bin edges split samples");}
        rayrawFixture(dir/"rayraw.root");
        require(execute(argv[1],dir/"rayraw.root",dir/"rayraw_sample",{"--input-source","rayraw","--ch","2,5"})==0,"pedestal RAYRAW sample plot required physics events");
        const auto auditRayraw=[&](const fs::path& path,double nextSample){
            TFile file(path.c_str());auto* h=file.Get<TH2I>("adc_time_ch2");
            require(h&&h->Integral()==3&&h->GetEntries()==3,"RAYRAW samples lost or duplicated");
            require(h->GetBinContent(h->FindBin(0,0))==1&&h->GetBinContent(h->FindBin(nextSample,1023))==1&&h->GetBinContent(h->FindBin(0,600))==1,"RAYRAW time/index not per-channel ordinal");
            require(file.Get<TParameter<Long64_t>>("physics_events")->GetVal()==0&&file.Get<TParameter<Long64_t>>("rayraw_entries")->GetVal()==3,"RAYRAW entries mislabeled as physics events");
            require(std::string(file.Get<TNamed>("input_source")->GetTitle())=="rayraw"&&file.Get<TNamed>("rayraw_input")&&!file.Get("events_input")&&!file.Get("build_config"),"misleading RAYRAW provenance");
        };
        auditRayraw(dir/"rayraw_sample/adc_time.root",1000./75);
        require(execute(argv[1],dir/"rayraw.root",dir/"rayraw_index",{"--input-source","rayraw","--time-axis","index","--ch","2,5"})==0,"RAYRAW sample-index plot failed");
        auditRayraw(dir/"rayraw_index/adc_time.root",1);
        require(execute(argv[1],dir/"rayraw.root",dir/"rayraw_100mhz",{"--input-source","rayraw","--adc-sample-rate-mhz","100","--ch","2,5"})==0,"RAYRAW sampling rate override failed");
        auditRayraw(dir/"rayraw_100mhz/adc_time.root",10);
        require(execute(argv[1],dir/"rayraw.root",dir/"rayraw_l0",{"--input-source","rayraw","--time-axis","l0"})!=0&&!fs::exists(dir/"rayraw_l0"),"RAYRAW produced a fake L0 time axis");
        rayrawFixture(dir/"rayraw_bad.root",true);
        require(execute(argv[1],dir/"rayraw_bad.root",dir/"rayraw_bad",{"--input-source","rayraw"})!=0&&!fs::exists(dir/"rayraw_bad"),"inconsistent RAYRAW sample vectors published");
        rayrawFixture(dir/"rayraw_empty.root",false,true);
        require(execute(argv[1],dir/"rayraw_empty.root",dir/"rayraw_empty_strict",{"--input-source","rayraw"})!=0&&!fs::exists(dir/"rayraw_empty_strict"),"empty RAYRAW input silently accepted without skip-empty");
        require(execute(argv[1],dir/"rayraw_empty.root",dir/"rayraw_empty",{"--input-source","rayraw","--skip-empty"})==0,"empty RAYRAW stream stopped batch");
        {TFile file((dir/"rayraw_empty/adc_time.root").c_str());require(std::string(file.Get<TNamed>("status")->GetTitle())=="no_adc_samples"&&file.Get<TParameter<Long64_t>>("rayraw_entries")->GetVal()==2&&file.Get<TH2I>("adc_time_ch2")->Integral()==0&&!fs::exists(dir/"rayraw_empty/adc_time_all.png"),"empty RAYRAW status/counts incorrect");}
        {std::ifstream table(dir/"rayraw_empty/adc_time.tsv");std::string contents{std::istreambuf_iterator<char>(table),{}};require(contents.find("no_adc_samples")!=std::string::npos,"empty-stream TSV status missing");}
        require(fs::file_size(dir/"events.root")==bytes&&fs::last_write_time(dir/"events.root")==modified,"source modified");fs::remove_all(dir);std::cout<<"ADC time: all four axes, all bins, missing L0, endpoints, selection and provenance passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}
}
