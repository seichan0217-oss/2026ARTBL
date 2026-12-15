#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void amaneq(const fs::path& path){
    TFile file(path.c_str(),"RECREATE");TTree tree("tree","");
    UInt_t fem=0,type=0,hbf=0;Bool_t hbd=true;
    std::vector<UInt_t> channel,tdc,tot,word;
    tree.Branch("fem_id",&fem);tree.Branch("fem_type",&type);tree.Branch("has_hbd1",&hbd);tree.Branch("hbf",&hbf);
    tree.Branch("channel",&channel);tree.Branch("tdc",&tdc);tree.Branch("tot",&tot);tree.Branch("word_type",&word);
    const auto add=[&](unsigned ch,unsigned ns){channel.push_back(ch);tdc.push_back(type==5?ns*1024:ns);tot.push_back(100);word.push_back(0x0b);};
    fem=0xa0d;type=5;for(unsigned ns:{1000,1050,2000,3000,4000,5000,6000})add(8,ns);tree.Fill();
    channel.clear();tdc.clear();tot.clear();word.clear();fem=0xa0b;type=6;
    for(unsigned ns:{1000,1050,2000,2999,3001,4000,4999,5001,6000})add(0,ns);
    for(unsigned ns:{1000,1050,2000,3000,3999,4001,4999,5001,6000})add(1,ns);
    tree.Fill();tree.Write();
}
void rayraw(const fs::path& path){
    TFile file(path.c_str(),"RECREATE");TTree tree("tree","");
    UInt_t event=0,stamp=0;Bool_t has=true;std::vector<UInt_t> values;
    tree.Branch("event_number",&event);tree.Branch("has_stamp",&has);tree.Branch("stamp",&stamp);
    tree.Branch("adc_ch",&values);tree.Branch("adc_coarse",&values);tree.Branch("adc",&values);
    tree.Fill();tree.Write();
}
int run(const char* binary,const fs::path& dir,const std::string& tag,std::vector<std::string> options={}){
    const auto child=fork();require(child>=0,"fork");
    if(!child){
        std::vector<std::string> args{binary,(dir/"amaneq.root").string(),(dir/"rayraw.root").string(),(dir/tag).string()};
        args.insert(args.end(),options.begin(),options.end());std::vector<char*> argv;
        for(auto& arg:args)argv.push_back(arg.data());
        argv.push_back(nullptr);execv(binary,argv.data());_exit(127);
    }
    int status=0;waitpid(child,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
void check(const fs::path& dir,const std::string& tag,Long64_t expected,const char* mcp,const char* finger){
    TFile file((dir/tag/"events.root").c_str());require(!file.IsZombie(),"missing event ROOT");
    auto* events=file.Get<TTree>("events");require(events&&events->GetEntries()==expected,"wrong selected count");
    TTreeReader config(file.Get<TTree>("build_config"));
    TTreeReaderValue<std::string> mcpPolicy(config,"mcppmt_veto_policy"),fingerPolicy(config,"finger_hit_policy");
    require(config.Next()&&*mcpPolicy==mcp&&*fingerPolicy==finger,"saved policies disagree with actual selection");
    TTreeReader summary(file.Get<TTree>("event_selection_summary"));
    TTreeReaderValue<ULong64_t> total(summary,"mcppmt_hits"),close(summary,"rejected_mcppmt_close"),veto(summary,"rejected_accepted_veto"),multi(summary,"rejected_finger_multiple"),missing(summary,"missing_finger"),accepted(summary,"accepted");
    require(summary.Next()&&*total==7&&*accepted==static_cast<ULong64_t>(expected),"summary population wrong");
    require(*total==*close+*veto+*multi+*missing+*accepted,"rejection categories do not partition raw MCP hits");
    if(tag=="strict"){
        require(*close==2&&*multi==3&&*missing==0,"strict cut-flow wrong");
        TTreeReader reader(events);TTreeReaderValue<Long64_t> time(reader,"timestamp_ticks");
        require(reader.Next()&&*time==2000*1024&&reader.Next()&&*time==6000*1024,"close or ambiguous candidate entered output");
    }
    require(fs::file_size(dir/tag/"selection_summary.tsv")>0,"missing selection TSV");
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::string pattern="/tmp/artbl-pileup.XXXXXX";
    if(!mkdtemp(pattern.data()))return 1;
    const fs::path dir(pattern);
    try{
        amaneq(dir/"amaneq.root");rayraw(dir/"rayraw.root");
        require(run(argv[1],dir,"strict")==0,"new default builder failed");check(dir,"strict",2,"reject_all","single");
        require(run(argv[1],dir,"old",{"--mcppmt-veto-policy","keep_first","--finger-hit-policy","nearest"})==0,"old control failed");check(dir,"old",6,"keep_first","nearest");
        require(run(argv[1],dir,"mcp_only",{"--finger-hit-policy","nearest"})==0,"MCP-only failed");check(dir,"mcp_only",5,"reject_all","nearest");
        require(run(argv[1],dir,"finger_only",{"--mcppmt-veto-policy","keep_first"})==0,"finger-only failed");check(dir,"finger_only",3,"keep_first","single");
        require(run(argv[1],dir,"invalid",{"--finger-hit-policy","unknown"})!=0&&!fs::exists(dir/"invalid"),"invalid policy published results");
        require(run(argv[1],dir,"legacy_invalid",{"--event-selection","coincidence_span","--finger-hit-policy","single"})!=0&&!fs::exists(dir/"legacy_invalid"),"legacy mode silently ignored new hit policy");
        fs::remove_all(dir);std::cout<<"Actual builder: strict 2 / old 6, independent cut controls, policy metadata and exclusive cut-flow verified\n";return 0;
    }catch(const std::exception& error){std::cerr<<error.what()<<"; fixtures "<<dir<<'\n';return 1;}
}
