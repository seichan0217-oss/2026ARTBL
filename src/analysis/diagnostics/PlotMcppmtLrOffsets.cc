#include "../common/HistogramLegend.h"
#include "TimestampTools.h"
#include "TdcBoard.h"
#include "RootInput.h"
#include "OutputDirectory.h"
#include <TCanvas.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
namespace fs=std::filesystem;
namespace {
struct Stats {
    Long64_t n=0,in10=0;long double mean=0,m2=0;
    void add(double value){++n;in10+=std::abs(value)<=10;const auto d=value-mean;mean+=d/n;m2+=d*(value-mean);}
    double sd()const{return n?std::sqrt(std::max(0.L,m2/n)):0;}
};
struct Row {Long64_t entry,event;std::array<double,2> raw{},corrected{};};
void write(const TObject& object){if(object.Write()<=0)throw std::runtime_error("cannot write LR offset artifact");}
void analyze(const fs::path& decoded,const fs::path& source,const fs::path& destination,bool plots){
    RootInput input(source,{"event_number","lr_timestamp_ticks","hr_timestamp_ticks"},"events");
    auto* config=input.tree()->GetCurrentFile()->Get<TTree>("build_config");if(!config)input.fail("missing build_config");
    HbfEpoch epoch = HbfEpoch::recorded;
    {TTreeReader reader(config);
        std::unique_ptr<TTreeReaderValue<std::string>> hbfEpoch;
        if(config->GetBranch("amaneq_hbf_epoch")) hbfEpoch=std::make_unique<TTreeReaderValue<std::string>>(reader,"amaneq_hbf_epoch");
        TTreeReaderValue<std::string> mode(reader,"event_selection"),reference(reader,"event_time_reference"),amaneq(reader,"amaneq_input");
        if(!reader.Next()||*mode!="mcppmt_unique"||*reference!="HR ch8")input.fail("diagnostic requires MCP-centered mcppmt_unique saved events");
        if(!fs::equivalent(*amaneq,decoded))input.fail("decoded input differs from events' amaneq_input");
        if(hbfEpoch){if(**hbfEpoch!="unwrap_per_board_24bit")input.fail("unsupported AMANEQ HBF epoch");epoch=HbfEpoch::unwrap;}}
    AmaneqChannelSelection selection;
    selection[lr]=AmaneqBoardChannels{TdcBoard::parse("lr").fem,{0,1}};
    selection[hr]=AmaneqBoardChannels{TdcBoard::parse("hr").fem,{8}};
    const auto data=readAmaneqChannels(decoded,selection,true,epoch);
    const auto& refs=data.samples[hr].at(8);
    std::array<HrOffset,2> shifts;
    for(unsigned ch=0;ch<2;++ch){shifts[ch]=measureHrOffset(data.samples[lr].at(ch),refs,1000*ticksPerNs);if(!shifts[ch].pairs)throw std::runtime_error("no LR calibration pairs");}
    std::vector<Row> rows;std::array<Stats,2> before,after;Long64_t both=0;
    TTreeReader reader(input.tree());TTreeReaderValue<Long64_t> event(reader,"event_number");TTreeReaderArray<Long64_t> lrTimes(reader,"lr_timestamp_ticks"),hrTimes(reader,"hr_timestamp_ticks");
    while(reader.Next()){
        if(lrTimes.GetSize()<3||hrTimes.GetSize()!=19)input.fail("invalid timestamp array lengths");
        Row row{};row.entry=reader.GetCurrentEntry();row.event=*event;
        for(unsigned ch=0;ch<2;++ch){row.raw[ch]=static_cast<double>(lrTimes[ch]-hrTimes[8])/ticksPerNs;row.corrected[ch]=row.raw[ch]+shifts[ch].meanNs;before[ch].add(row.raw[ch]);after[ch].add(row.corrected[ch]);}
        both+=std::abs(row.corrected[0])<=10&&std::abs(row.corrected[1])<=10;rows.push_back(row);
    }input.checkEnd(reader);
    // Source data and selection are unchanged; the 10 ns window is only evaluated here.
    OutputDirectory output(destination,true);TFile root(output.file("mcppmt_lr_offsets.root").c_str(),"CREATE");if(root.IsZombie())throw std::runtime_error("cannot create diagnostic ROOT");
    std::array<std::unique_ptr<TH1D>,2> rawHist,correctedHist,calRaw,calCorrected;
    std::array<Stats,2> calStats;
    for(unsigned ch=0;ch<2;++ch){const auto tag="lr_ch"+std::to_string(ch);
        rawHist[ch]=std::make_unique<TH1D>((tag+"_raw").c_str(),"",800,-100,100);
        correctedHist[ch]=std::make_unique<TH1D>((tag+"_corrected").c_str(),"",400,-20,20);
        calRaw[ch]=std::make_unique<TH1D>((tag+"_calibration_raw").c_str(),"",1000,-1000,1000);
        calCorrected[ch]=std::make_unique<TH1D>((tag+"_calibration_corrected").c_str(),"",1000,-1000,1000);
        for(auto* h:{rawHist[ch].get(),correctedHist[ch].get(),calRaw[ch].get(),calCorrected[ch].get()}){h->SetDirectory(nullptr);h->SetStats(false);}
        for(const auto& ref:refs)if(const auto* hit=closestTimestamp(data.samples[lr].at(ch),ref.time,1000*ticksPerNs)){
            const double dt=static_cast<double>(hit->time-ref.time)/ticksPerNs;calRaw[ch]->Fill(dt);calCorrected[ch]->Fill(dt+shifts[ch].meanNs);calStats[ch].add(dt+shifts[ch].meanNs);}
        for(const auto& row:rows){rawHist[ch]->Fill(row.raw[ch]);correctedHist[ch]->Fill(row.corrected[ch]);}
        write(*rawHist[ch]);write(*correctedHist[ch]);write(*calRaw[ch]);write(*calCorrected[ch]);
        std::cout<<std::setprecision(12)<<"LR ch"<<ch<<": add offset "<<shifts[ch].meanNs<<" ns; calibration pairs "<<shifts[ch].pairs<<"; saved-event corrected mean "<<after[ch].mean<<" ns, SD "<<after[ch].sd()<<" ns; within +/-10 ns "<<after[ch].in10<<'/'<<rows.size()<<'\n';
    }
    TTree events("events","Same saved events before and after constant LR offset correction; no new event cut");Row row;
    events.Branch("event_entry",&row.entry,"event_entry/L");events.Branch("event_number",&row.event,"event_number/L");events.Branch("lr_raw_dt_ns",row.raw.data(),"lr_raw_dt_ns[2]/D");events.Branch("lr_corrected_dt_ns",row.corrected.data(),"lr_corrected_dt_ns[2]/D");
    for(const auto& r:rows){row=r;if(events.Fill()<0)throw std::runtime_error("cannot fill diagnostic events");}write(events);events.SetDirectory(nullptr);
    write(TNamed("events_input",fs::absolute(source).c_str()));write(TNamed("amaneq_input",fs::absolute(decoded).c_str()));
    write(TNamed("offset_definition","shift = mean(MCP HR8 timestamp - nearest LR timestamp within +/-1000 ns), over all decoded leading MCP hits; same estimator as HR synchronization; no LR0/LR1 coincidence requirement for calibration; hits may be reused for calibration"));
    write(TNamed("selection_definition","Main plot uses all saved mcppmt_unique events, preserves their LR hits and veto; shifts measured from decoded hits, not fitted on selected event histogram; +/-10 ns is a diagnostic count, not a new build"));
    write(TParameter<Long64_t>("physics_events",rows.size()));write(TParameter<Long64_t>("both_lr_within_10_ns",both));
    for(unsigned ch=0;ch<2;++ch){write(TParameter<double>(("lr_ch"+std::to_string(ch)+"_shift_ns").c_str(),shifts[ch].meanNs));write(TParameter<Long64_t>(("lr_ch"+std::to_string(ch)+"_calibration_pairs").c_str(),shifts[ch].pairs));}
    root.cd();auto* copy=config->CloneTree();write(*copy);delete copy;
    std::ofstream table(output.file("offsets.tsv"));table.exceptions(std::ios::badbit|std::ios::failbit);
    table<<std::setprecision(17)<<"channel\tadded_offset_ns\tcalibration_pairs\tcalibration_corrected_mean_ns\tcalibration_corrected_sd_ns\tcalibration_within_10_ns\tsaved_events\traw_mean_ns\traw_sd_ns\tcorrected_mean_ns\tcorrected_sd_ns\twithin_10_ns\tboth_lr_within_10_ns\n";
    for(unsigned ch=0;ch<2;++ch)table<<ch<<'\t'<<static_cast<double>(shifts[ch].meanNs)<<'\t'<<shifts[ch].pairs<<'\t'<<static_cast<double>(calStats[ch].mean)<<'\t'<<calStats[ch].sd()<<'\t'<<calStats[ch].in10<<'\t'<<rows.size()<<'\t'<<static_cast<double>(before[ch].mean)<<'\t'<<before[ch].sd()<<'\t'<<static_cast<double>(after[ch].mean)<<'\t'<<after[ch].sd()<<'\t'<<after[ch].in10<<'\t'<<both<<'\n';
    table.close();
    if(plots){gROOT->SetBatch(true);
        const auto draw=[&](bool calibration){TCanvas canvas(calibration?"lr_calibration":"mcppmt_lr_offsets","LR timestamps relative to MCP-PMT",1500,950);canvas.Divide(2,2);
            for(unsigned ch=0;ch<2;++ch)for(unsigned corrected=0;corrected<2;++corrected){auto* pad=canvas.cd(2*ch+corrected+1);pad->SetMargin(.12,.04,.13,.16);pad->SetLogy();
                TH1D& h=calibration?(corrected?*calCorrected[ch]:*calRaw[ch]):(corrected?*correctedHist[ch]:*rawHist[ch]);
                std::ostringstream title;title<<"LR ch"<<ch<<(corrected?": after offset correction":": before offset correction")<<";"<<(corrected?"t_{LR} + offset - t_{MCP} [ns]":"t_{LR} - t_{MCP} [ns]")<<";"<<(calibration?"Nearest pairs / bin":"Saved physical events / bin");h.SetTitle(title.str().c_str());h.SetLineColor(kBlue+1);h.SetLineWidth(2);h.SetMinimum(.5);h.SetMaximum(std::max(1.,h.GetMaximum())*8);h.Draw("HIST");
                TLatex text;text.SetNDC();text.SetTextFont(42);text.SetTextSize(.032);std::ostringstream label;
                label<<(calibration?"All MCP hits; nearest LR within #pm1000 ns":"Saved events; original selection retained");text.DrawLatex(.13,.91,label.str().c_str());
                if(corrected){const auto& stats=calibration?calStats[ch]:after[ch];label.str("");label<<std::fixed<<std::setprecision(3)<<"Added offset = +"<<static_cast<double>(shifts[ch].meanNs)<<" ns; within #pm10 ns: "<<stats.in10<<"/"<<stats.n;text.DrawLatex(.15,.78,label.str().c_str());
                    label.str("");label<<std::fixed<<std::setprecision(3)<<"Mean = "<<stats.mean<<" ns (all entries)";text.DrawLatex(.15,.72,label.str().c_str());
                    TLine left(-10,.5,-10,h.GetMaximum()),right(10,.5,10,h.GetMaximum());left.SetLineColor(kRed+1);right.SetLineColor(kRed+1);left.SetLineStyle(2);right.SetLineStyle(2);left.DrawClone();right.DrawClone();
                }
            }
            const auto stem=calibration?"mcppmt_lr_calibration":"mcppmt_lr_offsets";saveHistogramCanvas(canvas, output.file(std::string(stem)+".png").c_str());saveHistogramCanvas(canvas, output.file(std::string(stem)+".pdf").c_str());root.cd();write(canvas);
        };draw(false);draw(true);
    }
    root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("diagnostic ROOT write failed");output.publish();
    std::cout<<"Both LR channels within +/-10 ns: "<<both<<'/'<<rows.size()<<"\nOutput: "<<fs::absolute(destination)<<'\n';
}
}
int main(int argc,char** argv){
    if(argc<4||argc>5||(argc==5&&std::string(argv[4])!="--no-plots")){std::cerr<<"Usage: plot_mcppmt_lr_offsets AMANEQ.root SAVED_PHYSICS_EVENTS.root OUTPUT_DIR [--no-plots]\n";return 1;}
    try{analyze(argv[1],argv[2],argv[3],argc==4);return 0;}catch(const std::exception& e){std::cerr<<"plot_mcppmt_lr_offsets: "<<e.what()<<'\n';return 1;}
}
