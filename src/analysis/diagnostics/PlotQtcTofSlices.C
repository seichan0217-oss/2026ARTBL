#include "../common/HistogramLegend.h"
#include "../../io/RootInput.h"
#include "../../io/OutputDirectory.h"
#include <TTreeReaderValue.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TH2D.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <vector>
#include <memory>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <stdexcept>

// Read saved common physical-event rows: no event rebuilding, refitting or new MIP cut.
void PlotQtcTofSlices(const char* pairRoot,const char* outDir,double sliceWidthNs=100){
    if(!std::isfinite(sliceWidthNs)||sliceWidthNs<=0||sliceWidthNs!=std::floor(sliceWidthNs))throw std::runtime_error("slice width must be positive integer ns");
    RootInput source(pairRoot,{"event_entry","event_number","start_qtc_ns","stop_qtc_ns","tof_ns"},"events");
    auto* input=source.tree()->GetCurrentFile();
    const auto title=[&](const char* key){auto* value=input->Get<TNamed>(key);if(!value)source.fail(std::string("missing ")+key);return std::string(value->GetTitle());};
    const std::array<std::string,2> names{{title("start_detector"),title("stop_detector")}};
    struct Row {Long64_t entry,event;std::array<double,2> qtc;double tof;};std::vector<Row> rows;
    {TTreeReader r(source.tree());TTreeReaderValue<Long64_t> entry(r,"event_entry"),event(r,"event_number");TTreeReaderValue<double> x(r,"start_qtc_ns"),y(r,"stop_qtc_ns"),tof(r,"tof_ns");
        while(r.Next()){if(!std::isfinite(*x)||!std::isfinite(*y)||!std::isfinite(*tof)||*x<=0||*y<=0)source.fail("common pair rows require finite positive QTC and finite TOF");rows.push_back({*entry,*event,{*x,*y},*tof});}source.checkEnd(r);}
    OutputDirectory output(outDir,true);TFile root(output.file("qtc_tof_slices.root").c_str(),"CREATE");if(root.IsZombie())throw std::runtime_error("cannot write slices ROOT");
    TNamed("pair_root",std::filesystem::absolute(pairRoot).c_str()).Write();TParameter<double>("slice_width_ns",sliceWidthNs).Write();TParameter<Long64_t>("common_events",rows.size()).Write();
    TNamed("selection_definition","Use the saved common pair events unchanged; both detector QTCs are measurable and positive; view 0 gates stop QTC, view 1 gates start QTC; lower <= opposite QTC < upper; intervals start at zero; no MIP cut, additional TOF cut, fit or slewing correction").Write();
    TNamed("tof_definition","stop mean corrected TDC minus start mean corrected TDC; same saved tof_ns; zoom is display only").Write();
    for(const auto* key:{"events_input","analysis_input_kind","qtc_definition","qtc_fixed_scales_tsv","qtc_scale_source_run","physics_events","build_config","channel_map"})if(auto* object=input->Get(key)){
        root.cd();if(auto* tree=dynamic_cast<TTree*>(object)){auto* clone=tree->CloneTree();clone->Write();delete clone;}else object->Write();}
    std::array<std::unique_ptr<TH2D>,2> baseline;
    std::array<std::vector<std::unique_ptr<TH2D>>,2> hist;
    for(unsigned view=0;view<2;++view){double low=INFINITY,high=0,gateMax=0;for(const auto& row:rows){low=std::min(low,row.qtc[view]);high=std::max(high,row.qtc[view]);gateMax=std::max(gateMax,row.qtc[1-view]);}
        if(rows.empty()){low=0;high=1;}const double pad=high>low?.05*(high-low):.5;low=std::max(0.,low-pad);high+=pad;
        const auto n=static_cast<unsigned>(std::floor(gateMax/sliceWidthNs))+1;if(n>200)throw std::runtime_error("more than 200 slices; increase slice width");
        const auto axes=";"+names[view]+" corrected QTC [ns];TOF = t("+names[1]+") - t("+names[0]+") [ns];Physical events / bin";
        baseline[view]=std::make_unique<TH2D>(("all_view"+std::to_string(view)).c_str(),axes.c_str(),200,low,high,1000,-10,10);baseline[view]->SetDirectory(nullptr);
        for(unsigned k=0;k<n;++k){auto h=std::make_unique<TH2D>(("view"+std::to_string(view)+"_slice"+std::to_string(k)).c_str(),axes.c_str(),200,low,high,1000,-10,10);h->SetDirectory(nullptr);hist[view].push_back(std::move(h));}
    }
    TTree members("slice_members","Exact physical event identities and gate values");Row member{};UInt_t view=0,slice=0;double plotted=0,gated=0;
    members.Branch("event_entry",&member.entry);members.Branch("event_number",&member.event);members.Branch("view",&view);members.Branch("slice",&slice);members.Branch("plotted_qtc_ns",&plotted);members.Branch("gate_qtc_ns",&gated);members.Branch("tof_ns",&member.tof);
    for(const auto& row:rows)for(view=0;view<2;++view){member=row;plotted=row.qtc[view];gated=row.qtc[1-view];slice=static_cast<unsigned>(std::floor(gated/sliceWidthNs));baseline[view]->Fill(plotted,row.tof);hist[view].at(slice)->Fill(plotted,row.tof);if(members.Fill()<0)throw std::runtime_error("cannot write slice identities");}
    std::ofstream table(output.file("summary.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17)<<"view\tplotted_detector\tgate_detector\tslice\tlower_inclusive_ns\tupper_exclusive_ns\tevents\n";
    root.cd();members.Write();members.SetDirectory(nullptr);
    for(unsigned v=0;v<2;++v){baseline[v]->Write();Long64_t sum=0;for(unsigned k=0;k<hist[v].size();++k){auto& h=*hist[v][k];h.Write();sum+=Long64_t(h.GetEntries());table<<v<<'\t'<<names[v]<<'\t'<<names[1-v]<<'\t'<<k<<'\t'<<k*sliceWidthNs<<'\t'<<(k+1)*sliceWidthNs<<'\t'<<Long64_t(h.GetEntries())<<'\n';}if(sum!=Long64_t(rows.size()))throw std::runtime_error("slice partition lost or duplicated an event");}
    gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetPalette(kBird);
    const auto caption=[&](unsigned v,int k){if(k<0)return std::string("All common events");return names[1-v]+": "+std::to_string(static_cast<long long>(k*sliceWidthNs))+" <= QTC < "+std::to_string(static_cast<long long>((k+1)*sliceWidthNs))+" ns";};
    const auto draw=[&](TH2D& h,unsigned v,int k,bool log,bool zoom){gPad->SetMargin(.16,.18,.15,.10);gPad->SetLogz(log);h.SetTitle(caption(v,k).c_str());h.GetYaxis()->SetRange(0,0);if(zoom)h.GetYaxis()->SetRangeUser(-2,2);h.SetMinimum(log?.5:0);h.Draw("COLZ");};
    for(unsigned v=0;v<2;++v){const auto stem=names[v]+"_gated_by_"+names[1-v];const unsigned pages=(hist[v].size()+4)/5;
        for(bool zoom:{false,true})for(bool log:{false,true}){const auto pdf=output.file(stem+(zoom?"_zoom":"_full")+(log?"_logz":"")+".pdf");
            for(unsigned page=0;page<pages;++page){TCanvas canvas("qtc_slice_overview","",2000,1200);canvas.Divide(3,2);canvas.cd(1);draw(*baseline[v],v,-1,log,zoom);
                for(unsigned j=0;j<5;++j){const auto k=page*5+j;if(k>=hist[v].size())break;canvas.cd(j+2);draw(*hist[v][k],v,int(k),log,zoom);}
                const auto pageStem=stem+(zoom?"_zoom":"_full")+(log?"_logz":"")+"_page"+std::to_string(page+1);
                saveHistogramCanvas(canvas,output.file(pageStem+".png"));saveHistogramCanvas(canvas,output.file(pageStem+".pdf"));
                const auto pagePdf=pdf.string()+(pages==1?"":page==0?"(":page+1==pages?")":"");canvas.Print(pagePdf.c_str());
            }
        }
        for(unsigned k=0;k<hist[v].size();++k)for(bool log:{false,true}){TCanvas canvas("qtc_slice","",1000,850);draw(*hist[v][k],v,int(k),log,true);const auto name=stem+"_slice"+std::to_string(k)+(log?"_logz":"");saveHistogramCanvas(canvas,output.file(name+".png"));saveHistogramCanvas(canvas,output.file(name+".pdf"));}
    }
    table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("slice ROOT write failed");output.publish();
    std::cout<<"Common events: "<<rows.size()<<"; width "<<sliceWidthNs<<" ns; QTC gates in both directions; output "<<outDir<<std::endl;
}
