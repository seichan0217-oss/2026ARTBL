#pragma once
#include "HistogramLegend.h"
#include "DetectorQtcPanels.h"
#include "FixedPairScales.h"
#include <memory>

struct EventQtcPairRow {
    Long64_t entry=0,event=0;
    double startQtc=0,stopQtc=0,tof=0;
};

inline void writeEventQtcCorrelations(const std::vector<EventQtcPairRow>& rows,
    const std::string& start,const std::string& stop,const std::filesystem::path& directory,
    const std::filesystem::path& source,TFile& sourceFile,const FixedPairScales& scales,
    Long64_t total,int bins,bool plots)
{
    const std::string name=start+"__"+stop;
    OutputDirectory output(directory/"qtc_qtc",true);
    TFile root(output.file(name+"__qtc_qtc.root").c_str(),"CREATE");
    if(root.IsZombie())throw std::runtime_error("cannot write QTC-QTC ROOT");
    double xmax=1,ymax=1;
    for(const auto& row:rows){xmax=std::max(xmax,row.startQtc*1.05);ymax=std::max(ymax,row.stopQtc*1.05);}
    const std::string axes=";"+start+" corrected QTC [ns];"+stop+" corrected QTC [ns];Physical events / bin";
    TH2D h("qtc_qtc",axes.c_str(),bins,0,xmax,bins,0,ymax);h.SetDirectory(nullptr);h.SetStats(false);
    TTree events("events","Same saved physics event; both detectors' constituent QTCs strictly positive");EventQtcPairRow row;
    events.Branch("event_entry",&row.entry,"event_entry/L");events.Branch("event_number",&row.event,"event_number/L");
    events.Branch("start_qtc_ns",&row.startQtc,"start_qtc_ns/D");events.Branch("stop_qtc_ns",&row.stopQtc,"stop_qtc_ns/D");events.Branch("tof_ns",&row.tof,"tof_ns/D");
    for(const auto& value:rows){row=value;h.Fill(row.startQtc,row.stopQtc);if(events.Fill()<0)throw std::runtime_error("cannot fill QTC-QTC event");}
    detectorQtcWrite(h);detectorQtcWrite(events);events.SetDirectory(nullptr);
    detectorQtcWrite(TNamed("analysis_input_kind","saved_physics_events"));detectorQtcWrite(TNamed("events_input",std::filesystem::absolute(source).c_str()));
    detectorQtcWrite(TNamed("start_detector",start.c_str()));detectorQtcWrite(TNamed("stop_detector",stop.c_str()));
    detectorQtcWrite(TParameter<Long64_t>("physics_events",total));detectorQtcWrite(TParameter<Long64_t>("matched_events",rows.size()));
    detectorQtcWrite(TParameter<int>("qtc_positive_required",1));detectorQtcWrite(TParameter<int>("qtc_scale_source_run",scales.sourceRun));
    detectorQtcWrite(TNamed("qtc_fixed_scales_tsv",scales.text.c_str()));
    detectorQtcWrite(TNamed("selection_definition","Both detectors' TDCs and all constituent QTCs present within the same event_entry; each QTC > 0; no additional QTC/TOF/ADC cuts; unrelated detector does not veto"));
    detectorQtcWrite(TNamed("qtc_definition","TOF: PMT1 + fixed reference scale * PMT2; MCP-PMT: one unscaled QTC"));
    for(const auto* key:{"channel_map","build_config"})if(auto* tree=sourceFile.Get<TTree>(key)){root.cd();auto* copy=tree->CloneTree();detectorQtcWrite(*copy);delete copy;}
    if(plots){
        gStyle->SetPalette(kBird);TCanvas canvas("event_qtc_qtc","Event QTC-QTC",1000,850);canvas.SetMargin(.14,.17,.13,.10);canvas.SetLogz();
        h.SetTitle((name+"   N="+std::to_string(rows.size())).c_str());h.SetMinimum(.5);h.Draw("COLZ");
        saveHistogramCanvas(canvas, output.file(name+"__qtc_qtc.png").c_str());saveHistogramCanvas(canvas, output.file(name+"__qtc_qtc.pdf").c_str());
        root.cd();detectorQtcWrite(canvas);
    }
    root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("QTC-QTC ROOT write failed");output.publish();

    // The diagnostic gates reproduce the original tail check; they never change the event selection.
    if(start!="tof_1st_40mm"||stop!="tof_1st_50mm")return;
    OutputDirectory tail(directory/"tail_split_check",true);
    TFile tailRoot(tail.file("tail_split_check.root").c_str(),"CREATE");if(tailRoot.IsZombie())throw std::runtime_error("cannot write tail check ROOT");
    std::array<std::unique_ptr<TH2D>,6> hist;
    const std::array<std::string,6> labels{{"All common events","300 <= Q50 < 500 ns","650 <= Q50 < 950 ns","All common events","350 <= Q40 < 650 ns","900 <= Q40 < 1400 ns"}};
    for(unsigned i=0;i<6;++i){const bool upper=i<3;const std::string title=labels[i]+";"+(upper?"40 mm":"50 mm")+" corrected QTC [ns];TOF = t50 - t40 [ns];Physical events / bin";
        hist[i]=std::make_unique<TH2D>(("tail_"+std::to_string(i)).c_str(),title.c_str(),150,upper?300:250,upper?1550:1050,180,-1.3,1.3);hist[i]->SetDirectory(nullptr);hist[i]->SetStats(false);}
    for(const auto& r:rows){hist[0]->Fill(r.startQtc,r.tof);hist[3]->Fill(r.stopQtc,r.tof);
        if(r.stopQtc>=300&&r.stopQtc<500)hist[1]->Fill(r.startQtc,r.tof);
        if(r.stopQtc>=650&&r.stopQtc<950)hist[2]->Fill(r.startQtc,r.tof);
        if(r.startQtc>=350&&r.startQtc<650)hist[4]->Fill(r.stopQtc,r.tof);
        if(r.startQtc>=900&&r.startQtc<1400)hist[5]->Fill(r.stopQtc,r.tof);
    }
    for(const auto& h:hist)detectorQtcWrite(*h);
    detectorQtcWrite(TNamed("events_input",std::filesystem::absolute(source).c_str()));detectorQtcWrite(TParameter<Long64_t>("matched_events",rows.size()));
    detectorQtcWrite(TNamed("selection_definition","Same pair events as qtc_qtc ROOT; half-open diagnostic gates in panel titles; TOF axis zoom only; no slewing correction"));
    if(plots){TCanvas canvas("tail_split_by_other_qtc","Tail split by opposite detector QTC",1800,1050);canvas.Divide(3,2);
        for(unsigned i=0;i<6;++i){auto* pad=canvas.cd(i+1);pad->SetMargin(.14,.17,.14,.12);pad->SetLogz();hist[i]->SetMinimum(.5);hist[i]->SetMaximum(std::max(1.,hist[i<3?0:3]->GetMaximum()));hist[i]->Draw("COLZ");}
        saveHistogramCanvas(canvas, tail.file("tail_split_by_other_qtc.png").c_str());saveHistogramCanvas(canvas, tail.file("tail_split_by_other_qtc.pdf").c_str());tailRoot.cd();detectorQtcWrite(canvas);
    }
    tailRoot.Close();if(tailRoot.TestBit(TFile::kWriteError))throw std::runtime_error("tail check ROOT write failed");tail.publish();
}
