#pragma once
#include "HistogramLegend.h"
#include "LandauMipCut.h"
#include <TLine.h>
#include <iomanip>
#include "RootInput.h"
#include "OutputDirectory.h"
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TParameter.h>
#include <TH2D.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <array>
#include <fstream>
#include <map>
#include <memory>
#include <set>

namespace artbl::pmt_qtc {
struct Readout {std::string detector;unsigned pmt,channel;};
struct Row {Long64_t entry,event;Double_t x,y;};
struct Pair {std::string group,stem;Readout x,y;std::vector<Row> rows;std::unique_ptr<TH2D> histogram;Long64_t before=0;double highX=1,highY=1;};
inline void write(const TObject& object){if(object.Write()<=0)throw std::runtime_error("cannot save PMT QTC object");}
inline std::string side(const Readout& r){return r.detector+(r.pmt?"_pmt"+std::to_string(r.pmt):"");}
inline void analyze(RootInput& input,const std::filesystem::path& source,const std::filesystem::path& destination,int bins,bool plots,const std::filesystem::path& mipFit={},std::optional<double> maxMip={},std::optional<double> binWidth={}){
    auto* sourceFile=input.tree()->GetCurrentFile();auto* mapping=sourceFile->Get<TTree>("channel_map");
    if(!mapping)input.fail("missing channel_map");
    std::map<std::string,unsigned> channels;std::set<unsigned> used;
    {TTreeReader r(mapping);TTreeReaderValue<std::string> board(r,"source"),name(r,"detector");TTreeReaderValue<UInt_t> channel(r,"channel");
     while(r.Next()) {
         if(*board=="hr" && (*channel>=19 || !used.insert(*channel).second || !channels.emplace(*name,*channel).second))
             input.fail("invalid/duplicate PMT channel mapping");
     }
     input.checkEnd(r);
    }
    const auto resolve=[&](const std::string& name){auto hit=channels.find(name);if(hit==channels.end())input.fail("missing PMT QTC mapping: "+name);return hit->second;};
    const std::array<std::string,4> detectors{{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm"}};
    std::array<std::array<Readout,2>,4> tof;
    for(unsigned d=0;d<4;++d)for(unsigned p=0;p<2;++p)tof[d][p]={detectors[d],p+1,resolve("qt_"+detectors[d]+"_"+std::to_string(p+1))};
    const Readout mcp{"mcppmt",0,resolve("qt_mcppmt")};
    std::vector<unsigned> qtcChannels;for(const auto& ends:tof)for(const auto& r:ends)qtcChannels.push_back(r.channel);qtcChannels.push_back(mcp.channel);
    const LandauMipCut cut(mipFit,maxMip,qtcChannels,mcp.channel);
    std::vector<Pair> pairs;
    const auto add=[&](const std::string& group,const Readout& x,const Readout& y){pairs.push_back({group,side(x)+"__"+side(y)+"__qtc_qtc",x,y,{},nullptr});};
    for(unsigned d=0;d<4;++d)add("within_tof",tof[d][0],tof[d][1]);
    for(unsigned a=0;a<4;++a)for(unsigned b=a+1;b<4;++b)for(unsigned p=0;p<2;++p)add("between_tof_same_pmt",tof[a][p],tof[b][p]);
    for(unsigned d=0;d<4;++d)for(unsigned p=0;p<2;++p)add("pmt_mcppmt",tof[d][p],mcp);
    if(pairs.size()!=24)input.fail("expected 24 PMT QTC pairs");
    Long64_t total=0;
    {TTreeReader r(input.tree());TTreeReaderValue<Long64_t> event(r,"event_number");TTreeReaderArray<Bool_t> has(r,"hr_has_hit");TTreeReaderArray<Double_t> qtc(r,"hr_qtc_ns");
     while(r.Next()){
        ++total;if(has.GetSize()!=19||qtc.GetSize()!=19)input.fail("expected 19 HR elements");
        for(auto& pair:pairs){const auto a=pair.x.channel,b=pair.y.channel;if(!has[a]||!has[b])continue;
            const auto x=qtc[a],y=qtc[b];if(!std::isfinite(x)||!std::isfinite(y)||x<0||y<0)input.fail("invalid present PMT QTC");
            if(x>0&&y>0){
                ++pair.before;pair.highX=std::max(pair.highX,x*1.05);pair.highY=std::max(pair.highY,y*1.05);
                if(cut.accepts(a,x)&&cut.accepts(b,y))pair.rows.push_back({r.GetCurrentEntry(),*event,x,y});
            }
        }
     }input.checkEnd(r);}
    OutputDirectory output(destination,true);TFile file(output.file("qtc_qtc_pmts.root").c_str(),"CREATE");
    if(file.IsZombie())throw std::runtime_error("cannot create PMT QTC ROOT");
    write(TNamed("events_input",std::filesystem::absolute(source).c_str()));write(TNamed("analysis_input_kind","saved_physics_events"));
    write(TNamed("selection_definition","Same event_entry; require the two plotted QTC hits finite and strictly positive; no additional TDC, other-PMT, TOF or ADC cut"));
    write(TNamed("qtc_definition","Individual unscaled hr_qtc_ns, no PMT sum, gain scaling or pedestal subtraction; channels resolved by channel_map"));
    write(TParameter<Long64_t>("physics_events",total));write(TParameter<int>("qtc_positive_required",1));write(TParameter<int>("scale_applied",0));
    write(TParameter<int>("mip_cut_enabled",maxMip?1:0));
    if(maxMip){
        write(TNamed("mip_fit_root",std::filesystem::absolute(mipFit).c_str()));write(TNamed("mip_fit_events_input",cut.fitInput.c_str()));write(TNamed("mip_fit_definition",cut.fitDefinition.c_str()));
        write(TNamed("mip_cut_definition","Same saved physical event; for each plotted TOF PMT require 0 < QTC < max_mip * Landau physical MPV; equality and above rejected; MCP exempt; no cut on unplotted channels; no additional time matching"));write(TParameter<double>("max_mip",*maxMip));
        std::ofstream limits(output.file("mip_cuts.tsv"));limits.exceptions(std::ios::badbit|std::ios::failbit);limits<<std::setprecision(17)<<"hr_channel\tdetector\tmpv_ns\tupper_exclusive_ns\tmax_mip\n";
        for(const auto& ends:tof)for(const auto& r:ends){const auto ch=r.channel;limits<<ch<<'\t'<<side(r)<<'\t'<<cut.mpvs.at(ch)<<'\t'<<cut.limits.at(ch)<<'\t'<<*maxMip<<'\n';write(TParameter<double>(("mip_mpv_ch"+std::to_string(ch)).c_str(),cut.mpvs.at(ch)));write(TParameter<double>(("qtc_upper_ch"+std::to_string(ch)).c_str(),cut.limits.at(ch)));}
    }
    if(binWidth)write(TParameter<double>("bin_width_ns",*binWidth));
    for(const auto* key:{"channel_map","build_config"})if(auto* tree=sourceFile->Get<TTree>(key)){file.cd();auto* copy=tree->CloneTree();write(*copy);delete copy;}
    TTree audit("pmt_qtc_pairs","Compared unscaled readout values and saved physical event identities");Row row{};UInt_t first=0,second=0;
    audit.Branch("event_entry",&row.entry,"event_entry/L");audit.Branch("event_number",&row.event,"event_number/L");audit.Branch("x_hr_channel",&first,"x_hr_channel/i");audit.Branch("y_hr_channel",&second,"y_hr_channel/i");audit.Branch("x_qtc_ns",&row.x,"x_qtc_ns/D");audit.Branch("y_qtc_ns",&row.y,"y_qtc_ns/D");
    std::ofstream summary(output.file("summary.tsv"));summary.exceptions(std::ios::badbit|std::ios::failbit);
    summary<<"group\tpair\tx_detector\tx_pmt\tx_hr_channel\ty_detector\ty_pmt\ty_hr_channel\tphysics_events\tmatched_events\tpositive_qtc_before_cut\tmip_cut_rejected\n";
    gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetPalette(kBird);
    const auto draw=[&](Pair& pair,bool log){auto& h=*pair.histogram;gPad->SetMargin(.14,.17,.14,.08);gPad->SetLogz(log);h.SetMinimum(log?.5:0);h.Draw("COLZ");
        if(maxMip){TLine line;line.SetLineColor(kRed+1);line.SetLineStyle(2);line.SetLineWidth(2);
            if(cut.limits.count(pair.x.channel)){const auto q=cut.limits.at(pair.x.channel);if(q<h.GetXaxis()->GetXmax())line.DrawLine(q,0,q,h.GetYaxis()->GetXmax());}
            if(cut.limits.count(pair.y.channel)){const auto q=cut.limits.at(pair.y.channel);if(q<h.GetYaxis()->GetXmax())line.DrawLine(0,q,h.GetXaxis()->GetXmax(),q);}
        }
    };
    for(auto& pair:pairs){
        double highX=pair.highX,highY=pair.highY;int nx=bins,ny=bins;
        if(binWidth){const double countX=std::floor(highX/(*binWidth))+1,countY=std::floor(highY/(*binWidth))+1;
            if(!std::isfinite(countX)||!std::isfinite(countY)||(countX+2)*(countY+2)>4000000)input.fail("PMT QTC histogram too large; increase bin width");
            nx=int(countX);ny=int(countY);highX=countX*(*binWidth);highY=countY*(*binWidth);}

        if(static_cast<long long>(nx+2)*(ny+2)>4000000)input.fail("PMT QTC histogram exceeds four million cells; increase bin width");
        const auto title=";"+side(pair.x)+" QTC [ns];"+side(pair.y)+" QTC [ns];Physical events / bin";
        pair.histogram=std::make_unique<TH2D>(("qtc_qtc_ch"+std::to_string(pair.x.channel)+"_ch"+std::to_string(pair.y.channel)).c_str(),title.c_str(),nx,0,highX,ny,0,highY);pair.histogram->SetDirectory(nullptr);
        first=pair.x.channel;second=pair.y.channel;for(const auto& value:pair.rows){row=value;pair.histogram->Fill(row.x,row.y);if(audit.Fill()<0)throw std::runtime_error("cannot save PMT QTC identity");}
        file.cd();write(*pair.histogram);summary<<pair.group<<'\t'<<pair.stem<<'\t'<<pair.x.detector<<'\t'<<pair.x.pmt<<'\t'<<first<<'\t'<<pair.y.detector<<'\t'<<pair.y.pmt<<'\t'<<second<<'\t'<<total<<'\t'<<pair.rows.size()<<'\t'<<pair.before<<'\t'<<(pair.before-pair.rows.size())<<'\n';
        if(plots){TCanvas canvas("pmt_qtc","PMT QTC-QTC",1000,850);for(bool log:{false,true}){draw(pair,log);const auto stem=pair.stem+(log?"_logz":"");saveHistogramCanvas(canvas,output.file(stem+".png"));saveHistogramCanvas(canvas,output.file(stem+".pdf"));}}
    }
    file.cd();write(audit);audit.SetDirectory(nullptr);
    if(plots)for(const auto* group:{"within_tof","between_tof_same_pmt","pmt_mcppmt"}){
        std::vector<Pair*> selected;for(auto& p:pairs)if(p.group==group)selected.push_back(&p);
        const unsigned columns=selected.size()>8?3:2,rows=(selected.size()+columns-1)/columns;
        TCanvas canvas((std::string(group)+"_all").c_str(),group,1000*columns,800*rows);canvas.Divide(columns,rows);
        for(bool log:{false,true}){for(unsigned i=0;i<selected.size();++i){canvas.cd(i+1);draw(*selected[i],log);}const auto stem=std::string(group)+"_all"+(log?"_logz":"");saveHistogramCanvas(canvas,output.file(stem+".png"));saveHistogramCanvas(canvas,output.file(stem+".pdf"));}file.cd();write(canvas);
    }
    summary.close();file.Close();if(file.TestBit(TFile::kWriteError))throw std::runtime_error("PMT QTC ROOT write failed");output.publish();
}
} // namespace artbl::pmt_qtc
