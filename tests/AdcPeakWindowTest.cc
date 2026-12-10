#include "RayrawAdcExtrema.h"
#include <TTree.h>
#include <filesystem>
#include <iostream>
#include <unistd.h>
#include <sys/wait.h>
void require(bool b,const char* why){if(!b)throw std::runtime_error(why);}
int main(int argc,char** argv){
    std::string path="/tmp/artbl-adc-peak-window-"+std::to_string(getpid())+".root";
    try{
        std::vector<UInt_t> channels,adc;for(unsigned i=0;i<60;++i)for(unsigned c:{1,2,5}){channels.push_back(c);UInt_t value=100;if(i==2)value=0;if(i==21||i==23)value=15;if(i==20||i==24)value=20;if(i==22)value=10;if(c==2&&i==19)value=1;if(c==5&&(i==19||i==22))value=1;adc.push_back(value);}
        {TFile file(path.c_str(),"RECREATE");TTree tree("tree","");tree.Branch("adc_ch",&channels);tree.Branch("adc",&adc);tree.Fill();tree.Write();}
        RootInput input(path,{"adc_ch","adc"});const auto before=adc;const auto originalChannels=channels;AdcSampleWindow window(75,250,410,true);
        RayrawPeakSums five(5,window),three(3,window),unbounded(5);const auto a=five.read(input,channels,adc);require(a[1]==80,"five point sum not centered on in-window minimum");require(a[2]==RayrawAdcExtrema::missing&&a[5]==RayrawAdcExtrema::missing,"outside neighbors or later equal minimum used");require(three.read(input,channels,adc)[1]==40,"arbitrary point count ignored");require(unbounded.read(input,channels,adc)[1]!=80,"fixture did not distinguish global minimum");
        auto extrema=RayrawAdcExtrema(input,channels,adc,window);require(extrema.minima[1]==10&&extrema.maxima[1]==100,"extrema not windowed");require(adc==before&&channels==originalChannels,"source vectors cropped/changed");
        AdcPeakWindowOptions options;options.consume("--adc-window-start-ns","250");bool rejected=false;try{options.validate();}catch(const std::runtime_error&){rejected=true;}require(rejected,"half window accepted");options.consume("--adc-window-end-ns","410");options.validate();require(options.selection()->first()==19&&options.selection()->last()==30,"window units incorrect");
        if(argc!=2)throw std::runtime_error("missing physical ADC analysis binary");
        const auto physical=path+".events.root",output=path+".output";
        {TFile file(physical.c_str(),"RECREATE");TTree events("events","");Long64_t number=17;events.Branch("event_number",&number);events.Branch("adc_ch",&channels);events.Branch("adc",&adc);events.Fill();number=18;std::vector<UInt_t> savedCh=channels,savedAdc=adc;channels.clear();adc.clear();events.Fill();events.Write();channels=savedCh;adc=savedAdc;
         TTree mapping("channel_map","");std::string source="rayraw",detector="ac";UInt_t ch=0;mapping.Branch("source",&source);mapping.Branch("channel",&ch);mapping.Branch("detector",&detector);for(unsigned c:{1,2,5}){ch=c;mapping.Fill();}mapping.Write();}
        const auto size=std::filesystem::file_size(physical);const auto date=std::filesystem::last_write_time(physical);
        const auto pid=fork();require(pid>=0,"fork failed");if(pid==0){execl(argv[1],argv[1],physical.c_str(),output.c_str(),"--points","5","--adc-window-start-ns","250","--adc-window-end-ns","410","--no-plots",nullptr);_exit(127);}int status=0;require(waitpid(pid,&status,0)==pid&&WIFEXITED(status)&&WEXITSTATUS(status)==0,"physical-event ADC analysis failed");
        {TFile file((output+"/adc_peak_sums.root").c_str());auto* sums=file.Get<TTree>("adc_peak_sums");require(sums&&sums->GetEntries()==1,"invalid physics-event edge sums included");UInt_t ch=0,value=0;Long64_t event=0,entry=0;sums->SetBranchAddress("channel",&ch);sums->SetBranchAddress("raw_sum_adc",&value);sums->SetBranchAddress("event_number",&event);sums->SetBranchAddress("event_entry",&entry);require(sums->GetEntry(0)>0&&ch==1&&value==80&&event==17&&entry==0,"wrong physical event identity/sum");require(file.Get<TParameter<Long64_t>>("adc_window_first_index")->GetVal()==19,"missing analysis window provenance");sums->ResetBranchAddresses();}
        require(std::filesystem::file_size(physical)==size&&std::filesystem::last_write_time(physical)==date,"physical event ROOT modified");std::filesystem::remove(physical);std::filesystem::remove_all(output);
        std::filesystem::remove(path);std::cout<<"ADC peak window: restricted minimum, all neighbors inside, arbitrary N, tie/edge rules, interleaved channels and unmodified waveforms passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
