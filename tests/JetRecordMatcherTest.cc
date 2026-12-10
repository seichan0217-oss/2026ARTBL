#include "JetRecordMatcher.h"
#include <TFile.h>
#include <TTree.h>
#include <unistd.h>
#include <iostream>
namespace fs=std::filesystem;
void check(bool ok, const char* msg) { if(!ok) throw std::runtime_error(msg); }
int main(){
    std::string pattern="/tmp/artbl-jet-selector.XXXXXX";
    check(mkdtemp(pattern.data()),"mkdtemp"); const fs::path dir(pattern);
    try {
        std::array<fs::path,2> paths{dir/"jet1.root",dir/"jet2.root"};
        for(unsigned i=0;i<2;++i){
            TFile file(paths[i].c_str(),"CREATE"); TTree tree("tree","");
            UInt_t event=0,stamp=0; Bool_t has=true;
            tree.Branch("event_number",&event);tree.Branch("has_stamp",&has);tree.Branch("stamp",&stamp);
            for(event=0;event<5;++event){has=event!=4;stamp=1000+event*20+i*3;tree.Fill();}
            tree.Write();tree.SetDirectory(nullptr);
        }
        JetRecordMatcher::Json cfg={{"timestamp_match",{{"half_width_ns",2000},{"offset_subtracted_ns",{{"rayraw1",3000.125},{"rayraw2",6072.125}}}}}};
        const auto config=dir/"config.json"; {std::ofstream out(config);out<<cfg;}
        JetRecordMatcher matcher(config,paths,0);
        const auto reference=[](int stamp,double residual){return Time(std::llround((stamp*1024.-3000.125-residual)*ticksPerNs));};
        const auto first=reference(1000,-2000);
        auto matched=matcher.match(first);
        check(matched[0]&&matched[1]&&matched[0]->entry==0&&matched[1]->entry==0,"negative endpoint excluded or wrong stamp shift");
        matched=matcher.match(first);check(!matched[0]&&!matched[1],"Jet record reused");
        matched=matcher.match(reference(1020,2000));check(matched[0]&&matched[1]&&matched[0]->entry==1,"positive endpoint excluded");
        matched=matcher.match(reference(1040,-2000)-0+1);check(!matched[0]&&!matched[1],"one tick outside negative window accepted");
        const auto next=reference(1060,2000);
        matched=matcher.match(next-1);check(!matched[0]&&!matched[1],"one tick outside positive window accepted");
        matched=matcher.match(next);check(matched[0]&&matched[1]&&matched[0]->entry==3,"failed lookup consumed record");
        bool threw=false;try{matcher.match(first);}catch(const std::runtime_error&){threw=true;}check(threw,"out-of-order matching allowed");
        fs::remove_all(dir);std::cout<<"Jet matching endpoints, fractional offset, missing stamp, chronology and uniqueness passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixture "<<dir<<'\n';return 1;}
}
