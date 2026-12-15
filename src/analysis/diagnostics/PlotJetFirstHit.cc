#include "../common/HistogramLegend.h"
#include "OutputDirectory.h"
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <nlohmann/json.hpp>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
namespace {
namespace fs=std::filesystem;
using Json=nlohmann::ordered_json;
void require(bool ok,const std::string& text){if(!ok)throw std::runtime_error(text);}
void write(const TObject& value){require(value.Write()>0,"cannot save "+std::string(value.GetName()));}
std::array<double,2> range(const Json& j){require(j.is_array()&&j.size()==2,"invalid range");std::array<double,2> r{j[0],j[1]};require(std::isfinite(r[0])&&std::isfinite(r[1])&&r[0]<r[1],"invalid range");return r;}
void scaleAxes(TH1& h,double sx,double sy=1){
    Double_t stats[7]{};h.GetStats(stats);auto* x=h.GetXaxis();x->Set(x->GetNbins(),x->GetXmin()*sx,x->GetXmax()*sx);stats[2]*=sx;stats[3]*=sx*sx;
    if(h.GetDimension()==2){auto* y=h.GetYaxis();y->Set(y->GetNbins(),y->GetXmin()*sy,y->GetXmax()*sy);stats[4]*=sy;stats[5]*=sy*sy;stats[6]*=sx*sy;}
    h.PutStats(stats);
}
struct Plane {
    std::string name,stream,coordinate;unsigned channel=0;double zero=0,velocity=0;
    Long64_t records=0,inputHits=0,maxAt32767=0;
    std::unique_ptr<TH1D> counts,ns;
};
struct Chamber {
    std::string name,stream;int x=-1,y=-1;Long64_t records=0,both=0,overflow=0;
    std::unique_ptr<TH2D> ns,mm;
};
void draw1D(TH1D& h,bool log,const std::array<double,2>& view){
    gPad->SetMargin(.13,.04,.13,.08);gPad->SetLogy(log);h.GetXaxis()->SetRangeUser(view[0],view[1]);h.SetLineColor(kBlue+1);h.SetLineWidth(2);h.SetMinimum(log?.5:0);h.SetMaximum(std::max(1.,h.GetBinContent(h.GetMaximumBin()))*(log?4:1.3));h.Draw("HIST");
}
void draw2D(TH2D& h,bool log,const std::array<double,2>& view){
    gPad->SetMargin(.13,.21,.13,.08);gPad->SetLogz(log);h.GetXaxis()->SetRangeUser(view[0],view[1]);h.GetYaxis()->SetRangeUser(view[0],view[1]);
    for(auto* a:{h.GetXaxis(),h.GetYaxis(),h.GetZaxis()}){a->SetTitleSize(.032);a->SetLabelSize(.027);}h.GetXaxis()->SetTitleOffset(1.2);h.GetYaxis()->SetTitleOffset(1.5);h.GetZaxis()->SetTitleOffset(1.8);h.SetMinimum(log?.5:0);h.Draw("COLZ");
    TLine vertical(0,view[0],0,view[1]),horizontal(view[0],0,view[1],0);for(auto* l:{&vertical,&horizontal}){l->SetLineColor(kRed+1);l->SetLineStyle(2);l->DrawClone();}
}
void analyze(const fs::path& configuration,const fs::path& sourcePath,const fs::path& destination,bool centerOnFirstHit=false){
    Json config;{std::ifstream in(configuration);require(bool(in),"cannot open configuration");in>>config;}
    if(centerOnFirstHit)config["first_hit_plot"]["origin_mode"]="first_hit_peak";
    const auto settings=config.at("first_hit_plot");
    const std::string originMode=settings.value("origin_mode",std::string("original_all_hit_peak"));
    require(originMode=="original_all_hit_peak"||originMode=="first_hit_peak","invalid first_hit_plot.origin_mode");
    centerOnFirstHit=originMode=="first_hit_peak";
    const int sign=settings.value("coordinate_sign",1);
    require(sign==1||sign==-1,"first_hit_plot.coordinate_sign must be +1 or -1");
    const std::string deltaLabel=sign<0?"peak - first TDC":"first TDC - peak";
    const unsigned modulus=config.at("tdc").at("count_modulus"),width=settings.at("tdc_bin_width_counts"),xyWidth=settings.at("xy_bin_width_counts");const double tick=config.at("tdc").at("nominal_tick_ns");
    require(modulus==32768&&std::isfinite(tick)&&tick>0&&width>0&&width<=modulus&&modulus%width==0&&xyWidth>=16&&xyWidth<=modulus&&modulus%xyWidth==0,"invalid TDC units/bin widths");
    const auto zoom=range(settings.at("tdc_zoom_range_ns")),xyNs=range(settings.at("xy_display_range_ns")),xyMm=range(settings.at("xy_display_range_mm"));
    require(zoom[0]>=0&&zoom[1]<=modulus*tick,"TDC zoom outside encoded range");
    TFile source(sourcePath.c_str(),"READ");require(!source.IsZombie(),"cannot open original TDC peak ROOT");auto* meta=source.Get<TNamed>("configuration_json");require(meta,"missing source configuration");const auto saved=Json::parse(meta->GetTitle());require(saved.at("tdc")==config.at("tdc")&&saved.at("planes")==config.at("planes"),"plane mapping or TDC unit differs from source");
    const auto* selection=source.Get<TNamed>("selection_mode");
    const std::string selectionMode=selection?selection->GetTitle():"matched_physics_events";
    const bool allRecords=selectionMode=="all_records";
    std::vector<Plane> planes;std::map<std::string,Chamber> chambers;Json origins=Json::object();std::string title;
    for(const auto& p:config.at("planes")){
        Plane plane;plane.name=p.at("name");plane.stream=p.at("stream");plane.coordinate=p.at("coordinate");plane.channel=p.at("channel");plane.velocity=p.at("drift_velocity_mm_per_ns");
        auto* old=source.Get<TH1D>((plane.name+"_tdc_counts").c_str());require(old&&old->GetEntries()>0,"missing original plane histogram");plane.zero=old->GetBinCenter(old->GetMaximumBin());title=old->GetTitle();require(plane.channel<128&&std::isfinite(plane.velocity)&&plane.velocity>0,"invalid plane");
        plane.counts=std::make_unique<TH1D>((plane.name+"_first_tdc_counts").c_str(),(title+";Largest leading TDC per record [count];Selected hits / bin").c_str(),modulus/width,0,modulus);
        plane.ns=std::make_unique<TH1D>((plane.name+"_first_tdc_ns").c_str(),(title+";Largest leading TDC per record [ns];Selected hits / bin").c_str(),modulus/width,0,modulus);
        for(auto* h:{plane.counts.get(),plane.ns.get()}){h->SetDirectory(nullptr);h->SetStats(false);h->Sumw2();}
        const std::string chamber=p.at("chamber");auto& c=chambers[chamber];require(c.stream.empty()||c.stream==plane.stream,"mixed streams in chamber");c.name=chamber;c.stream=plane.stream;
        if(plane.coordinate=="x"){require(c.x<0,"duplicate X");c.x=planes.size();}else if(plane.coordinate=="y"){require(c.y<0,"duplicate Y");c.y=planes.size();}else throw std::runtime_error("invalid coordinate");
        origins[plane.name]={{"original_peak_count",plane.zero},{"original_peak_ns",plane.zero*tick},{"velocity_mm_per_ns",plane.velocity},{"provisional_sign",sign}};planes.push_back(std::move(plane));
    }
    require(planes.size()==4&&chambers.size()==2,"need four planes in two chambers");
    // Determine each zero from the same independent maximum-per-record selection
    // used below, before filling centered XY. Include records with just one plane.
    if(centerOnFirstHit)for(auto& [name,c]:chambers){
        require(c.x>=0&&c.y>=0,"missing X/Y plane");
        auto& px=planes[c.x];auto& py=planes[c.y];
        TH1D mx((name+"_origin_x").c_str(),"",modulus/width,0,modulus);
        TH1D my((name+"_origin_y").c_str(),"",modulus/width,0,modulus);
        mx.SetDirectory(nullptr);my.SetDirectory(nullptr);
        auto* records=source.Get<TTree>((c.stream+"_selected_records").c_str());require(records,"missing record audit for centering");
        TTreeReader reader(records);TTreeReaderValue<std::vector<UInt_t>> ch(reader,"tdc_lead_ch"),values(reader,"tdc_lead");
        while(reader.Next()){
            require(ch->size()==values->size(),"malformed TDC vectors");int maxima[2]{-1,-1};
            for(std::size_t i=0;i<ch->size();++i){require((*values)[i]<modulus,"invalid TDC count");
                if((*ch)[i]==px.channel)maxima[0]=std::max(maxima[0],int((*values)[i]));
                if((*ch)[i]==py.channel)maxima[1]=std::max(maxima[1],int((*values)[i]));
            }
            if(maxima[0]>=0)mx.Fill(maxima[0]);
            if(maxima[1]>=0)my.Fill(maxima[1]);
        }
        require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd&&mx.GetEntries()>0&&my.GetEntries()>0,"incomplete or empty first-hit origin sample");
        px.zero=mx.GetBinCenter(mx.GetMaximumBin());py.zero=my.GetBinCenter(my.GetMaximumBin());
    }
    for(const auto& p:planes){origins[p.name]["xy_zero_count"]=p.zero;origins[p.name]["xy_zero_ns"]=p.zero*tick;origins[p.name]["zero_source"]=originMode;}
    OutputDirectory out(destination,true);TFile output(out.file("jet_first_hit.root").c_str(),"CREATE");require(!output.IsZombie(),"cannot create first-hit ROOT");
    write(TNamed("configuration_json",config.dump(2).c_str()));write(TNamed("selected_records_source",fs::canonical(sourcePath).c_str()));write(TNamed("fixed_origins_json",origins.dump(2).c_str()));
    if(auto* eventSource=source.Get<TNamed>("events_input"))write(TNamed("events_input",eventSource->GetTitle()));
    write(TNamed("selection_mode",selectionMode.c_str()));write(TNamed("origin_mode",originMode.c_str()));
    const std::string definition=std::string(allRecords?"All input Jet records without physical-event selection or stamp coincidence. ":"Same saved physical events and stamp-matched Jet records as original all-hit TDC analysis. ")+
        "For each record and plane independently, select the largest raw encoded leading TDC; equal maxima prefer the first original vector index. A missing plane stays missing and zero is valid. Keep overflow, no modulo unwrap or extra hit cut. One XY pair per record containing both planes. Zero source: "+originMode+"; each zero is a full-range maximum-bin center, without fitting. XY uses configured coordinate_sign*(TDC-peak); mm conversion has provisional laboratory orientation; no absolute timing calibration.";
    write(TNamed("definition",definition.c_str()));

    std::ofstream summary(out.file("summary.tsv")),peakTable(out.file("first_hit_peaks.tsv"));summary.exceptions(std::ios::badbit|std::ios::failbit);peakTable.exceptions(std::ios::badbit|std::ios::failbit);
    summary<<"chamber\tstream\t"<<(allRecords?"total_records":"matched_records")<<"\trecords_with_xy\tselected_xy_pairs\tx_selected_hits\ty_selected_hits\toverflow_records\tx_fixed_zero_count\ty_fixed_zero_count\n";
    peakTable<<std::setprecision(17)<<"plane\tselected_records\tselected_hits\tinput_leading_hits\tselected_at_count32767\tselected_peak_count\tselected_peak_ns\tstddev_ns\tfixed_xy_zero_count\n";
    const int xyBins=2*modulus/xyWidth+1;const double extent=modulus+.5*xyWidth;
    for(auto& [name,c]:chambers){
        require(c.x>=0&&c.y>=0&&(c.stream=="rayraw1"||c.stream=="rayraw2"),"invalid chamber");auto& px=planes[c.x];auto& py=planes[c.y];
        c.ns=std::make_unique<TH2D>((name+"_first_xy_ns").c_str(),(title+";X: ("+deltaLabel+") [ns];Y: ("+deltaLabel+") [ns];Selected events / bin").c_str(),xyBins,-extent,extent,xyBins,-extent,extent);
        c.mm=std::make_unique<TH2D>((name+"_first_xy_mm").c_str(),(title+";X: v_{x}("+deltaLabel+") [mm];Y: v_{y}("+deltaLabel+") [mm];Selected events / bin").c_str(),xyBins,-extent,extent,xyBins,-extent,extent);
        for(auto* h:{c.ns.get(),c.mm.get()}){h->SetDirectory(nullptr);h->SetStats(false);h->Sumw2();}
        auto* records=source.Get<TTree>((c.stream+"_selected_records").c_str());require(records,"missing selected-record audit");TTreeReader reader(records);TTreeReaderValue<Long64_t> entry(reader,"jet_entry"),event(reader,"event_number");TTreeReaderValue<Bool_t> over(reader,"overflow");TTreeReaderValue<std::vector<UInt_t>> channels(reader,"tdc_lead_ch"),values(reader,"tdc_lead");
        output.cd();TTree audit((c.stream+"_first_hits").c_str(),"One row per input record, independent maximum TDC selection for X/Y; all missing records retained");
        Long64_t index=-1,number=-1,chosenIndex[2]{-1,-1};Int_t chosen[2]{-1,-1};Bool_t has[2]{},overflow=false;UInt_t multiplicity[2]{};Double_t chosenNs[2]{},centeredNs[2]{};
        audit.Branch("jet_entry",&index);audit.Branch("event_number",&number);audit.Branch("overflow",&overflow);audit.Branch("has_hit",has,"has_hit[2]/O");audit.Branch("input_hit_count",multiplicity,"input_hit_count[2]/i");audit.Branch("selected_vector_index",chosenIndex,"selected_vector_index[2]/L");audit.Branch("selected_tdc_count",chosen,"selected_tdc_count[2]/I");audit.Branch("selected_tdc_ns",chosenNs,"selected_tdc_ns[2]/D");audit.Branch("fixed_peak_relative_ns",centeredNs,"fixed_peak_relative_ns[2]/D");
        std::set<Long64_t> seen;
        while(reader.Next()){
            require(seen.insert(*entry).second&&channels->size()==values->size(),"reused or malformed record");index=*entry;number=*event;overflow=*over;++c.records;c.overflow+=overflow;
            for(unsigned a=0;a<2;++a){has[a]=false;multiplicity[a]=0;chosen[a]=-1;chosenIndex[a]=-1;chosenNs[a]=centeredNs[a]=std::numeric_limits<double>::quiet_NaN();}
            for(std::size_t i=0;i<channels->size();++i){require((*values)[i]<modulus,"invalid TDC count");for(unsigned a=0;a<2;++a)if((*channels)[i]==(a?py.channel:px.channel)){++multiplicity[a];if(!has[a]||int((*values)[i])>chosen[a]){has[a]=true;chosen[a]=(*values)[i];chosenIndex[a]=i;}}}
            for(unsigned a=0;a<2;++a){auto& p=a?py:px;p.inputHits+=multiplicity[a];if(has[a]){++p.records;p.maxAt32767+=chosen[a]==32767;p.counts->Fill(chosen[a]);p.ns->Fill(chosen[a]);chosenNs[a]=chosen[a]*tick;centeredNs[a]=sign*(chosen[a]-p.zero)*tick;}}
            if(has[0]&&has[1]){++c.both;const double dx=sign*(chosen[0]-px.zero),dy=sign*(chosen[1]-py.zero);c.ns->Fill(dx,dy);c.mm->Fill(dx,dy);}
            require(audit.Fill()>0,"cannot save selected hit audit");
        }
        require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd&&c.records==records->GetEntries(),"incomplete selected records");output.cd();write(audit);audit.SetDirectory(nullptr);
        scaleAxes(*c.ns,tick,tick);scaleAxes(*c.mm,tick*px.velocity,tick*py.velocity);
        for(auto* h:{c.ns.get(),c.mm.get()}){require(h->GetEntries()==c.both&&h->Integral()==c.both,"lost first-hit XY pairs");artbl::plot::setHistogramEventCount(*h,c.both);std::ostringstream note;note<<name<<" ("<<c.stream<<")\nLargest TDC per plane"<<(allRecords?"\nTotal records = ":"\nMatched = ")<<c.records<<"\nOverflow kept = "<<c.overflow<<"\nFixed X zero = "<<px.zero<<"\nFixed Y zero = "<<py.zero;artbl::plot::setHistogramFitSummary(*h,note.str());write(*h);}
        summary<<name<<'\t'<<c.stream<<'\t'<<c.records<<'\t'<<c.both<<'\t'<<c.both<<'\t'<<px.records<<'\t'<<py.records<<'\t'<<c.overflow<<'\t'<<px.zero<<'\t'<<py.zero<<'\n';
        std::cout<<name<<(allRecords?": total records=":": matched=")<<c.records<<", first-hit XY pairs="<<c.both<<", X/Y selected="<<px.records<<'/'<<py.records<<'\n';
        for(bool mm:{false,true})for(bool log:{false,true}){const auto stem=name+"_first_xy_"+(mm?"mm":"ns")+(log?"_logz":"");TCanvas canvas(stem.c_str(),"First-hit Jet XY",1200,1000);draw2D(mm?*c.mm:*c.ns,log,mm?xyMm:xyNs);for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    }
    for(auto& p:planes){
        scaleAxes(*p.ns,tick);require(p.counts->GetEntries()==p.records&&p.ns->Integral()==p.records,"first hit is not one entry per valid record");const double mode=p.counts->GetBinCenter(p.counts->GetMaximumBin());
        for(auto* h:{p.counts.get(),p.ns.get()}){artbl::plot::setHistogramEventCount(*h,p.records);std::ostringstream note;note<<p.name<<"\nLargest TDC per record\nInput hits = "<<p.inputHits<<"\nMax count32767 = "<<p.maxAt32767;artbl::plot::setHistogramFitSummary(*h,note.str());output.cd();write(*h);}
        peakTable<<p.name<<'\t'<<p.records<<'\t'<<p.records<<'\t'<<p.inputHits<<'\t'<<p.maxAt32767<<'\t'<<mode<<'\t'<<mode*tick<<'\t'<<p.ns->GetStdDev()<<'\t'<<p.zero<<'\n';
        for(bool ns:{false,true})for(bool log:{false,true}){const auto stem=p.name+"_first_tdc_"+(ns?"ns":"counts")+(log?"_logy":"");TCanvas canvas(stem.c_str(),"First-hit Jet TDC",1200,800);draw1D(ns?*p.ns:*p.counts,log,{0.,modulus*(ns?tick:1.)});for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    }
    for(bool ns:{false,true})for(bool log:{false,true}){const auto stem=std::string("jet_first_tdc_")+(ns?"ns":"counts")+(log?"_logy":"");TCanvas canvas(stem.c_str(),"First-hit Jet TDC",1800,1200);canvas.Divide(2,2);for(std::size_t i=0;i<planes.size();++i){canvas.cd(i+1);draw1D(ns?*planes[i].ns:*planes[i].counts,log,{0.,modulus*(ns?tick:1.)});}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    for(bool log:{false,true}){const auto stem=std::string("jet_first_tdc_ns_zoom")+(log?"_logy":"");TCanvas canvas(stem.c_str(),"First-hit Jet TDC zoom",1800,1200);canvas.Divide(2,2);for(std::size_t i=0;i<planes.size();++i){canvas.cd(i+1);draw1D(*planes[i].ns,log,zoom);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    for(bool mm:{false,true})for(bool log:{false,true}){const auto stem=std::string("jet_first_xy_")+(mm?"mm":"ns")+(log?"_logz":"");TCanvas canvas(stem.c_str(),"First-hit Jet XY",2200,1050);canvas.Divide(2,1);int i=0;for(const auto* name:{"upstream","downstream"}){auto& c=chambers.at(name);canvas.cd(++i);draw2D(mm?*c.mm:*c.ns,log,mm?xyMm:xyNs);}for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
    summary.close();peakTable.close();output.Close();require(!output.TestBit(TFile::kWriteError),"cannot close first-hit ROOT");out.publish();
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string(argv[1])=="--help"){
        std::cout<<"Usage: plot_jet_first_hit DRIFT_CONFIG.json ORIGINAL_TDC_PEAKS.root OUT_DIR [--center-on-first-hit-peaks]\n"
                    "Largest encoded leading TDC per plane, same source records; no modulo unwrap.\n"
                    "Default origins: original all-hit peaks. The optional flag centers on maximum-per-record hit peaks.\n";
        return 0;
    }
    try{
        require(argc==4||(argc==5&&std::string_view(argv[4])=="--center-on-first-hit-peaks"),"need CONFIG ORIGINAL_TDC_PEAKS.root OUT_DIR [--center-on-first-hit-peaks]; see --help");
        gROOT->SetBatch(true);gStyle->SetPalette(kViridis);analyze(argv[1],argv[2],argv[3],argc==5);
    }catch(const std::exception& e){std::cerr<<"plot_jet_first_hit: "<<e.what()<<'\n';return 1;}
    return 0;
}
