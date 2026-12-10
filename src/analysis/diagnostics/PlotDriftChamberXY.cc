#include "../common/HistogramLegend.h"
#include "OutputDirectory.h"
#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <nlohmann/json.hpp>
#include <fstream>
#include <iostream>
#include <memory>

namespace {
namespace fs=std::filesystem;
using Json=nlohmann::ordered_json;
void require(bool ok,const std::string& msg){if(!ok)throw std::runtime_error(msg);}
void write(const TObject& object){require(object.Write()>0,"cannot save "+std::string(object.GetName()));}
struct Chamber {std::string name,stream;unsigned x=0,y=0;bool hasX=false,hasY=false;};
void draw(TH2D& hist,const std::string& stem,const OutputDirectory& directory){
    for(bool log:{false,true}){
        TCanvas canvas((stem+(log?"_logz":"_linearz")).c_str(),"DC raw TDC correlation",1100,950);
        canvas.SetMargin(.14,.20,.13,.08);canvas.SetLogz(log);hist.GetZaxis()->SetTitleOffset(1.5);hist.GetZaxis()->SetLabelSize(.03);hist.SetMinimum(log?.5:0);hist.Draw("COLZ");
        for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,directory.file(stem+(log?"_logz":"")+ext));
    }
}
void process(const Chamber& c,const fs::path& path,double tick,unsigned modulus,int bins,
             TFile& output,OutputDirectory& directory,std::ofstream& summary){
    TFile input(path.c_str(),"READ");require(!input.IsZombie(),"cannot open "+path.string());
    auto* tree=input.Get<TTree>("tree");require(tree,"missing decoded RAYRAW tree");
    auto counts=std::make_unique<TH2D>((c.name+"_xy_tdc_counts").c_str(),(";X plane ch"+std::to_string(c.x)+" leading TDC [count];Y plane ch"+std::to_string(c.y)+" leading TDC [count];Leading-hit pairs / bin").c_str(),bins,0,modulus,bins,0,modulus);
    auto times=std::make_unique<TH2D>((c.name+"_xy_tdc_ns").c_str(),(";X plane ch"+std::to_string(c.x)+" nominal TDC time [ns];Y plane ch"+std::to_string(c.y)+" nominal TDC time [ns];Leading-hit pairs / bin").c_str(),bins,0,modulus*tick,bins,0,modulus*tick);
    for(auto* h:{counts.get(),times.get()}){h->SetDirectory(nullptr);h->SetStats(false);h->Sumw2();}
    TTreeReader reader(tree);TTreeReaderValue<std::vector<UInt_t>> ch(reader,"tdc_lead_ch"),tdc(reader,"tdc_lead");TTreeReaderValue<Bool_t> overflow(reader,"overflow");
    TTreeReaderValue<UInt_t> number(reader,"event_number"),stamp(reader,"stamp");
    output.cd();TTree audit((c.name+"_record_counts").c_str(),"All decoded records; hit pairs are Cartesian X/Y leading hits within one record");
    Long64_t entry=0,pairs=0;UInt_t nx=0,ny=0,eventNumber=0,eventStamp=0;Bool_t over=false;
    audit.Branch("source_entry",&entry);audit.Branch("x_hits",&nx);audit.Branch("y_hits",&ny);audit.Branch("hit_pairs",&pairs);audit.Branch("overflow",&over);audit.Branch("event_number",&eventNumber);audit.Branch("stamp",&eventStamp);
    Long64_t records=0,both=0,single=0,multiple=0,pairCount=0,overflowRecords=0,overflowBoth=0,xCount=0,yCount=0;
    std::vector<UInt_t> xs,ys;
    while(reader.Next()){
        require(ch->size()==tdc->size(),"TDC channel/value length mismatch");xs.clear();ys.clear();
        for(std::size_t i=0;i<ch->size();++i){require((*tdc)[i]<modulus,"TDC count outside configured modulus");if((*ch)[i]==c.x)xs.push_back((*tdc)[i]);if((*ch)[i]==c.y)ys.push_back((*tdc)[i]);}
        nx=xs.size();ny=ys.size();pairs=Long64_t(nx)*ny;entry=records;over=*overflow;eventNumber=*number;eventStamp=*stamp;
        overflowRecords+=over;xCount+=nx;yCount+=ny;
        if(pairs){++both;single+=nx==1&&ny==1;multiple+=nx>1||ny>1;overflowBoth+=over;}
        for(auto x:xs)for(auto y:ys){counts->Fill(x,y);times->Fill(x*tick,y*tick);}
        pairCount+=pairs;require(audit.Fill()>0,"cannot save DC record audit");++records;
    }
    require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd&&records==tree->GetEntries(),"cannot read all RAYRAW records");
    require(counts->GetEntries()==pairCount&&times->GetEntries()==pairCount&&counts->Integral()==pairCount&&times->Integral()==pairCount,"lost TDC pairs");
    for(auto* h:{counts.get(),times.get()})artbl::plot::setHistogramEventCount(*h,both);
    output.cd();write(*counts);write(*times);write(audit);audit.SetDirectory(nullptr);
    write(TNamed((c.name+"_source_root").c_str(),fs::canonical(path).c_str()));
    for(auto [key,value]:std::vector<std::pair<std::string,Long64_t>>{{"records",records},{"records_with_both",both},{"single_hit_records",single},{"multiple_hit_records",multiple},{"hit_pairs",pairCount},{"overflow_records",overflowRecords},{"overflow_records_with_both",overflowBoth},{"x_channel",c.x},{"y_channel",c.y}})write(TParameter<Long64_t>((c.name+"_"+key).c_str(),value));
    summary<<c.name<<'\t'<<c.stream<<'\t'<<c.x<<'\t'<<c.y<<'\t'<<records<<'\t'<<both<<'\t'<<single<<'\t'<<multiple<<'\t'<<pairCount<<'\t'<<overflowRecords<<'\t'<<overflowBoth<<'\t'<<xCount<<'\t'<<yCount<<'\n';
    draw(*counts,c.name+"_xy_tdc_counts",directory);draw(*times,c.name+"_xy_tdc_ns",directory);
    std::cout<<c.name<<": all records="<<records<<", with X/Y="<<both<<", leading-hit pairs="<<pairCount<<", overflow kept="<<overflowRecords<<'\n';
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){std::cout<<"Usage: plot_drift_chamber_xy CONFIG.json RAYRAW1.root RAYRAW2.root OUT_DIR [--bins 512]\nAll same-record X/Y leading-hit combinations; all overflow records retained; no physical-event cuts or T0 calibration.\n";return 0;}
    try{
        require(argc>=5,"need CONFIG.json RAYRAW1.root RAYRAW2.root OUT_DIR; see --help");Json config;std::ifstream file(argv[1]);require(bool(file),"cannot open DC configuration");file>>config;
        int bins=config.value("raw_xy_plot",Json::object()).value("bins",512);
        for(int i=5;i<argc;++i){require(std::string(argv[i])=="--bins"&&i+1<argc,"expected --bins N");const std::string value=argv[++i];std::size_t used=0;bins=std::stoi(value,&used);require(used==value.size(),"invalid bins");}
        require(bins>0&&bins<=4096,"bins must be in 1..4096");
        const double tick=config.at("tdc").at("nominal_tick_ns");const unsigned modulus=config.at("tdc").at("count_modulus");require(std::isfinite(tick)&&tick>0&&modulus>0,"invalid TDC tick/modulus");
        std::map<std::string,Chamber> chambers;
        for(const auto& plane:config.at("planes")){
            const auto name=plane.at("chamber").get<std::string>(),stream=plane.at("stream").get<std::string>(),axis=plane.at("coordinate").get<std::string>();const unsigned channel=plane.at("channel");require(channel<128,"invalid TDC channel");auto& c=chambers[name];
            require(c.stream.empty()||c.stream==stream,"X/Y must be on the same RAYRAW");c.name=name;c.stream=stream;
            if(axis=="x"){require(!c.hasX,"duplicate X plane");c.x=channel;c.hasX=true;}else if(axis=="y"){require(!c.hasY,"duplicate Y plane");c.y=channel;c.hasY=true;}else throw std::runtime_error("invalid plane coordinate");
        }
        require(chambers.size()==2,"need two chamber X/Y definitions");
        for(const auto& [name,c]:chambers){(void)name;require(c.hasX&&c.hasY&&c.x!=c.y&&(c.stream=="rayraw1"||c.stream=="rayraw2"),"invalid chamber X/Y definition");}
        gROOT->SetBatch(true);gStyle->SetPalette(kViridis);OutputDirectory directory(argv[4],true);TFile output(directory.file("drift_chamber_xy.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create DC ROOT");
        write(TNamed("configuration_json",config.dump(2).c_str()));write(TNamed("configuration_path",fs::canonical(argv[1]).c_str()));write(TParameter<double>("nominal_tdc_tick_ns",tick));write(TParameter<int>("tdc_count_modulus",static_cast<int>(modulus)));write(TParameter<int>("plot_bins",bins));
        write(TNamed("definition","Unselected decoded RAYRAW records; fill all Cartesian combinations of X/Y leading hits within each record; include overflow and all 15-bit encoded values. No cross-stream join, physical coincidence cut, T0, drift-velocity conversion or modulo unwrapping. Entries=count of hit pairs; Events=records with both planes present. ns uses nominal firmware tick, deployed bitstream identity unverified."));
        std::ofstream summary(directory.file("summary.tsv"));summary.exceptions(std::ios::failbit|std::ios::badbit);summary<<"chamber\tstream\tx_channel\ty_channel\trecords\trecords_with_both\tsingle_hit_records\tmultiple_hit_records\thit_pairs\toverflow_records\toverflow_records_with_both\tx_leading_hits\ty_leading_hits\n";
        for(const auto& [name,c]:chambers){(void)name;process(c,argv[c.stream=="rayraw1"?2:3],tick,modulus,bins,output,directory,summary);}
        summary.close();output.Close();require(!output.TestBit(TFile::kWriteError),"cannot save DC ROOT");directory.publish();
    }catch(const std::exception& e){std::cerr<<"plot_drift_chamber_xy: "<<e.what()<<'\n';return 1;}return 0;
}
