#include "HistogramLegend.h"
#include "LandauMipCut.h"
#include "OutputDirectory.h"
#include "TimestampTools.h"
#include "DetectorMapping.h"
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TLine.h>
#include <map>
#include <sstream>
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTree.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs=std::filesystem;
namespace {
struct Readout {std::string name;unsigned channel;};
struct Pair {std::string group,stem;Readout x,y;std::unique_ptr<TH2D> hist;std::unique_ptr<TH1D> timing;};
struct Options {double window=10,calibration=1000,width=2;bool plots=true;fs::path mipFit;std::optional<double> maxMip;};
double positive(const char* s){std::size_t n=0;const std::string value(s);const double x=std::stod(value,&n);if(n!=value.size()||!std::isfinite(x)||x<=0||x>1e6)throw std::runtime_error("expected positive finite number <= 1e6");return x;}
void write(const TObject& o){if(o.Write()<=0)throw std::runtime_error("ROOT write failed");}
void analyze(const fs::path& source,const fs::path& destination,const Options& o){
    std::array<std::array<Readout,2>,4> tof;
    const std::array<std::string,4> names{{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm"}};
    const auto resolve=[](const std::string& name){for(unsigned ch=0;ch<artbl::hrNames.size();++ch)if(name==artbl::hrNames[ch])return ch;throw std::runtime_error("unknown detector QTC mapping: "+name);};
    std::vector<unsigned> wanted;
    for(unsigned d=0;d<4;++d)for(unsigned p=0;p<2;++p){const auto key=names[d]+"_"+std::to_string(p+1);tof[d][p]={names[d]+"_pmt"+std::to_string(p+1),resolve("qt_"+key)};wanted.push_back(tof[d][p].channel);}
    const Readout mcp{"mcppmt",resolve("qt_mcppmt")};wanted.push_back(mcp.channel);
    const LandauMipCut mipCut(o.mipFit,o.maxMip,wanted,mcp.channel);
    const auto& mpvs=mipCut.mpvs;const auto& limits=mipCut.limits;
    const auto& fitInput=mipCut.fitInput;const auto& fitDefinition=mipCut.fitDefinition;
    AmaneqChannelSelection selection;selection[hr]=AmaneqBoardChannels{0x0a0d,wanted};
    const auto data=readAmaneqChannels(source,selection,true);
    std::vector<Pair> pairs;
    const auto add=[&](const char* group,const Readout& x,const Readout& y){pairs.push_back({group,x.name+"__"+y.name+"__qtc_qtc",x,y,nullptr,nullptr});};
    for(unsigned a=0;a<4;++a){add("within_tof",tof[a][0],tof[a][1]);for(unsigned b=a+1;b<4;++b)for(unsigned p=0;p<2;++p)add("between_tof_same_pmt",tof[a][p],tof[b][p]);for(unsigned p=0;p<2;++p)add("pmt_mcppmt",tof[a][p],mcp);}
    OutputDirectory output(destination,true);TFile root(output.file("qtc_qtc_pmts.root").c_str(),"CREATE");
    if(root.IsZombie())throw std::runtime_error("cannot create ROOT output");
    write(TNamed("amaneq_input",fs::absolute(source).c_str()));write(TNamed("analysis_input_kind","unselected_decoded_amaneq"));
    write(TNamed("selection_definition","No physical event selection, LR/finger requirement, MCP-TDC trigger, isolation or ADC cut. Each plotted x QTC leading hit independently finds nearest y QTC leading hit after pairwise mean offset correction; inclusive +/-window. Partner reuse allowed (diagnostic matching). Both packed QTC widths must be positive."));
    write(TNamed("qtc_definition","Unscaled HR packed TOT / 1024 ns; no gain scaling, pedestal subtraction, fit or requirement on other readouts"));
    write(TParameter<double>("match_window_ns",o.window));write(TParameter<double>("calibration_window_ns",o.calibration));write(TParameter<double>("bin_width_ns",o.width));
    write(TParameter<int>("mip_cut_enabled",o.maxMip?1:0));
    if(o.maxMip){
        write(TNamed("mip_fit_root",fs::absolute(o.mipFit).c_str()));write(TNamed("mip_fit_events_input",fitInput.c_str()));write(TNamed("mip_fit_definition",fitDefinition.c_str()));
        write(TNamed("mip_cut_definition","Require 0 < QTC < max_mip * Landau physical MPV for each plotted TOF PMT only; reject equality and above; MCP-PMT exempt; no cut on unplotted channels; timing offsets estimated from all raw hits before the QTC cut"));
        write(TParameter<double>("max_mip",*o.maxMip));
        std::ofstream cuts(output.file("mip_cuts.tsv"));cuts.exceptions(std::ios::failbit|std::ios::badbit);cuts<<std::setprecision(17)<<"hr_channel\tdetector\tmpv_ns\tupper_exclusive_ns\tmax_mip\n";
        for(const auto& [ch,mpv]:mpvs){cuts<<ch<<'\t'<<artbl::hrNames[ch]<<'\t'<<mpv<<'\t'<<limits.at(ch)<<'\t'<<*o.maxMip<<'\n';write(TParameter<double>(("mip_mpv_ch"+std::to_string(ch)).c_str(),mpv));write(TParameter<double>(("qtc_upper_ch"+std::to_string(ch)).c_str(),limits.at(ch)));}
    }
    TTree mapping("channel_map","");std::string detector;UInt_t channel=0;mapping.Branch("detector",&detector);mapping.Branch("channel",&channel);
    for(auto ch:wanted){channel=ch;detector=artbl::hrNames[ch];mapping.Fill();}write(mapping);mapping.SetDirectory(nullptr);
    TTree audit("qtc_pairs","Independent pair matches in decoded data; not physical events");
    UInt_t xch=0,ych=0,xhit=0,yhit=0;Long64_t xentry=0,yentry=0;Double_t xq=0,yq=0,dt=0;
    audit.Branch("x_hr_channel",&xch);audit.Branch("y_hr_channel",&ych);audit.Branch("x_entry",&xentry);audit.Branch("y_entry",&yentry);audit.Branch("x_hit",&xhit);audit.Branch("y_hit",&yhit);audit.Branch("x_qtc_ns",&xq);audit.Branch("y_qtc_ns",&yq);audit.Branch("corrected_dt_ns",&dt);
    std::ofstream table(output.file("summary.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17);
    table<<"group\tpair\tx_hr_channel\ty_hr_channel\tx_leading_hits\ty_leading_hits\tcalibration_pairs\ty_offset_ns\tmatched_in_window\tpositive_qtc_pairs\treused_y_matches\tmip_cut_rejected\taccepted_qtc_pairs\n";
    gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetPalette(kBird);
    const auto bins=[&](const std::vector<Timestamp>& hits){double high=0;for(const auto& h:hits)high=std::max(high,double(h.tot)/ticksPerNs);return std::max(1.,std::floor(high/o.width)+1);};
    const auto draw=[&](Pair& p,bool log){gPad->SetMargin(.14,.17,.14,.08);gPad->SetLogz(log);p.hist->SetMinimum(log?.5:0);p.hist->Draw("COLZ");
        if(o.maxMip){TLine line;line.SetLineColor(kRed+1);line.SetLineStyle(2);line.SetLineWidth(2);
            if(limits.count(p.x.channel)){const auto q=limits.at(p.x.channel);if(q<p.hist->GetXaxis()->GetXmax())line.DrawLine(q,0,q,p.hist->GetYaxis()->GetXmax());}
            if(limits.count(p.y.channel)){const auto q=limits.at(p.y.channel);if(q<p.hist->GetYaxis()->GetXmax())line.DrawLine(0,q,p.hist->GetXaxis()->GetXmax(),q);}
        }
    };
    for(auto& p:pairs){
        const auto& xs=data.samples[hr].at(p.x.channel);const auto& ys=data.samples[hr].at(p.y.channel);
        const auto offset=measureHrOffset(ys,xs,Time(std::llround(o.calibration*ticksPerNs)));
        const double nx=bins(xs),ny=bins(ys);if((nx+2)*(ny+2)>4000000)throw std::runtime_error("QTC histogram exceeds four million cells; increase --bin-width");
        const auto title=";"+p.x.name+" QTC (HR ch"+std::to_string(p.x.channel)+") [ns];"+p.y.name+" QTC (HR ch"+std::to_string(p.y.channel)+") [ns];Matched hit pairs / bin";
        p.hist=std::make_unique<TH2D>(("qtc_qtc_ch"+std::to_string(p.x.channel)+"_ch"+std::to_string(p.y.channel)).c_str(),title.c_str(),int(nx),0,nx*o.width,int(ny),0,ny*o.width);p.hist->SetDirectory(nullptr);
        p.timing=std::make_unique<TH1D>(("dt_ch"+std::to_string(p.x.channel)+"_ch"+std::to_string(p.y.channel)).c_str(),";Corrected y time - x time [ns];Matched hit pairs / bin",200,-o.window*1.01,o.window*1.01);p.timing->SetDirectory(nullptr);
        Long64_t matched=0,reused=0,positivePairs=0,rejectedMip=0;std::set<std::pair<Long64_t,unsigned>> used;
        xch=p.x.channel;ych=p.y.channel;
        if(offset.pairs)for(const auto& x:xs){
            const auto* y=closestCorrectedHit(ys,x.time,offset.meanNs*ticksPerNs,Time(std::llround(o.window*ticksPerNs)));if(!y)continue;++matched;
            if(!x.tot||!y->tot)continue;
            xentry=x.entry;yentry=y->entry;xhit=x.hit;yhit=y->hit;xq=double(x.tot)/ticksPerNs;yq=double(y->tot)/ticksPerNs;dt=double((y->time-x.time)/static_cast<long double>(ticksPerNs)+offset.meanNs);
            ++positivePairs;
            if((limits.count(xch)&&xq>=limits.at(xch))||(limits.count(ych)&&yq>=limits.at(ych))){++rejectedMip;continue;}
            if(!used.emplace(yentry,yhit).second)++reused;
            p.hist->Fill(xq,yq);p.timing->Fill(dt);if(audit.Fill()<0)throw std::runtime_error("cannot save pair identity");
        }
        root.cd();write(*p.hist);write(*p.timing);
        table<<p.group<<'\t'<<p.stem<<'\t'<<xch<<'\t'<<ych<<'\t'<<xs.size()<<'\t'<<ys.size()<<'\t'<<offset.pairs<<'\t'<<double(offset.meanNs)<<'\t'<<matched<<'\t'<<positivePairs<<'\t'<<reused<<'\t'<<rejectedMip<<'\t'<<Long64_t(p.hist->GetEntries())<<'\n';
        if(o.plots){TCanvas c("pmt_qtc_pair","",1000,850);for(bool log:{false,true}){draw(p,log);const auto stem=p.stem+(log?"_logz":"");saveHistogramCanvas(c,output.file(stem+".png"));saveHistogramCanvas(c,output.file(stem+".pdf"));}}
    }
    root.cd();write(audit);audit.SetDirectory(nullptr);
    if(o.plots)for(const auto* group:{"within_tof","between_tof_same_pmt","pmt_mcppmt"}){
        std::vector<Pair*> selected;for(auto& p:pairs)if(p.group==group)selected.push_back(&p);
        const unsigned columns=selected.size()>8?3:2,rows=(selected.size()+columns-1)/columns;
        TCanvas c((std::string(group)+"_all").c_str(),"",900*columns,750*rows);c.Divide(columns,rows);
        for(bool log:{false,true}){for(unsigned i=0;i<selected.size();++i){c.cd(i+1);draw(*selected[i],log);}const auto stem=std::string(group)+"_all"+(log?"_logz":"");saveHistogramCanvas(c,output.file(stem+".png"));saveHistogramCanvas(c,output.file(stem+".pdf"));}
    }
    table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("ROOT write failed");output.publish();
    std::cout<<"Unselected decoded QTC: 24 independent pairs; "<<fs::absolute(destination)<<'\n';
}
}
int main(int argc,char** argv){
    if(argc<3){std::cout<<"Usage: plot_pmt_qtc_qtc AMANEQ.root OUTPUT_DIR [--window-ns 10 --calibration-window-ns 1000 --bin-width 2 --no-plots] [--mip-fit-root qtc_landau.root --max-mip 1.6]\n";return argc==2&&std::string(argv[1])=="--help"?0:1;}
    try{Options o;for(int i=3;i<argc;++i){const std::string a=argv[i];if(a=="--no-plots"){o.plots=false;continue;}if(++i==argc)throw std::runtime_error("missing option value");if(a=="--mip-fit-root"){o.mipFit=argv[i];continue;}const double v=positive(argv[i]);if(a=="--window-ns")o.window=v;else if(a=="--calibration-window-ns")o.calibration=v;else if(a=="--bin-width")o.width=v;else if(a=="--max-mip")o.maxMip=v;else throw std::runtime_error("unknown option "+a);}if(o.maxMip.has_value()!=!o.mipFit.empty())throw std::runtime_error("--mip-fit-root and --max-mip must be supplied together");if(o.calibration<o.window)throw std::runtime_error("calibration window must cover matching window");analyze(argv[1],argv[2],o);return 0;}catch(const std::exception& e){std::cerr<<"plot_pmt_qtc_qtc: "<<e.what()<<'\n';return 1;}
}
