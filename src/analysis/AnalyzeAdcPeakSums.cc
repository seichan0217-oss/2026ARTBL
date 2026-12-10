#include "common/HistogramLegend.h"
#include "RayrawAdcExtrema.h"
#include "OutputDirectory.h"
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <TH1D.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TParameter.h>
#include <map>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <memory>
namespace fs=std::filesystem;
struct Spectrum{std::string name;Long64_t available=0,valid=0;std::unique_ptr<TH1D> histogram;};
int main(int argc,char** argv){try{
    if(argc<3)throw std::runtime_error("usage: analyze_adc_peak_sums EVENTS.root OUTPUT_DIR [--points N] [--adc-window-start-ns NS --adc-window-end-ns NS --adc-sample-rate-mhz MHz] [--no-plots]");
    unsigned points=5;bool plots=true;AdcPeakWindowOptions window;
    for(int i=3;i<argc;++i){std::string flag(argv[i]);if(flag=="--no-plots"){plots=false;continue;}if(++i==argc)throw std::runtime_error("missing value");if(window.consume(flag,argv[i]))continue;if(flag=="--points"){points=RayrawPeakSums::parsePoints(argv[i]);if(points>255)throw std::runtime_error("points must be <=255");}else throw std::runtime_error("unknown option");}window.validate();
    RootInput input(argv[1],{"event_number","adc_ch","adc"},"events");auto* source=input.tree()->GetCurrentFile();auto* mapping=source->Get<TTree>("channel_map");if(!mapping)input.fail("missing channel_map");std::map<unsigned,Spectrum> spectra;
    {TTreeReader r(mapping);TTreeReaderValue<std::string> board(r,"source"),detector(r,"detector");TTreeReaderValue<UInt_t> ch(r,"channel");while(r.Next())if(*board=="rayraw"){if(*ch>=32||spectra.count(*ch))input.fail("invalid/duplicate ADC map");spectra[*ch].name=*detector;}input.checkEnd(r);}
    if(spectra.empty())input.fail("no ADC channel map");
    OutputDirectory directory(argv[2],true);TFile output(directory.file("adc_peak_sums.root").c_str(),"CREATE");if(output.IsZombie())throw std::runtime_error("cannot create output");
    TNamed("events_input",fs::absolute(argv[1]).c_str()).Write();TNamed("definition","Physical-event ADC distribution; minimum and all N neighbors are selected within analysis window; no pedestal subtraction, absolute value, or additional event cut; original event ROOT/full waveforms are unchanged").Write();window.writeMetadata();TParameter<int>("sum_points",points).Write();
    for(auto& [ch,s]:spectra){s.histogram=std::make_unique<TH1D>(("adc_peak_sum_ch"+std::to_string(ch)).c_str(),(s.name+";Raw "+std::to_string(points)+"-sample ADC sum [counts];Physics events / bin").c_str(),points*1023+1,-.5,points*1023+.5);s.histogram->SetDirectory(nullptr);s.histogram->SetStats(false);}
    Long64_t entry=0,eventNumber=0;UInt_t channel=0,value=0;TTree rows("adc_peak_sums","Per-event/channel minimum-centered ADC sample sum");rows.Branch("event_entry",&entry,"event_entry/L");rows.Branch("event_number",&eventNumber,"event_number/L");rows.Branch("channel",&channel,"channel/i");rows.Branch("raw_sum_adc",&value,"raw_sum_adc/i");
    TTreeReader reader(input.tree());TTreeReaderValue<Long64_t> event(reader,"event_number");TTreeReaderValue<std::vector<UInt_t>> channels(reader,"adc_ch"),adc(reader,"adc");RayrawPeakSums sums(points,window.selection());Long64_t events=0;
    while(reader.Next()){
        if(channels->size()!=adc->size())input.fail("inconsistent ADC vectors");
        std::array<bool,32> present{};for(std::size_t i=0;i<adc->size();++i){if((*channels)[i]>=32||(*adc)[i]>1023)input.fail("invalid ADC channel/value");present[(*channels)[i]]=true;}
        const auto selected=sums.read(input,*channels,*adc);entry=reader.GetCurrentEntry();eventNumber=*event;++events;
        for(auto& [ch,s]:spectra){s.available+=present[ch];if(selected[ch]==RayrawAdcExtrema::missing)continue;channel=ch;value=selected[ch];++s.valid;s.histogram->Fill(value);if(rows.Fill()<0)throw std::runtime_error("cannot fill output");}
    }input.checkEnd(reader);
    output.cd();TParameter<Long64_t>("physics_events",events).Write();for(const auto* key:{"channel_map","build_config"})if(auto* tree=source->Get<TTree>(key)){auto* copy=tree->CloneTree();copy->Write();delete copy;}
    std::ofstream table(directory.file("adc_peak_sums.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<"channel\tdetector\tphysics_events\twith_waveform\tvalid_sums\tincomplete_or_outside\tpoints\n";gROOT->SetBatch(true);gStyle->SetOptStat(0);
    auto draw=[&](unsigned ch,Spectrum& s){gPad->SetMargin(.15,.04,.14,.12);auto& h=*s.histogram;h.SetLineColor(kBlue+1);h.SetMaximum(std::max(1.,1.4*h.GetBinContent(h.GetMaximumBin())));h.GetXaxis()->SetRangeUser(std::max(-.5,h.GetBinCenter(h.FindFirstBinAbove())-20),std::min(points*1023+.5,h.GetBinCenter(h.FindLastBinAbove())+20));h.Draw("HIST");TLatex label;label.SetNDC();label.SetTextSize(.032);label.DrawLatex(.14,.84,Form("ADC ch%u; %u points",ch,points));};
    for(auto& [ch,s]:spectra){output.cd();if(s.histogram->Integral()!=s.valid)throw std::runtime_error("sum histogram lost entries");s.histogram->Write();table<<ch<<'\t'<<s.name<<'\t'<<events<<'\t'<<s.available<<'\t'<<s.valid<<'\t'<<s.available-s.valid<<'\t'<<points<<'\n';if(plots){TCanvas canvas("channel","",1000,700);draw(ch,s);saveHistogramCanvas(canvas, directory.file("adc_peak_sum_ch"+std::to_string(ch)+".png").c_str());saveHistogramCanvas(canvas, directory.file("adc_peak_sum_ch"+std::to_string(ch)+".pdf").c_str());}}
    if(plots){TCanvas canvas("overview","",1500,430*((spectra.size()+2)/3));canvas.Divide(3,(spectra.size()+2)/3);unsigned i=0;for(auto& [ch,s]:spectra){canvas.cd(++i);draw(ch,s);}saveHistogramCanvas(canvas, directory.file("adc_peak_sums_all.png").c_str());saveHistogramCanvas(canvas, directory.file("adc_peak_sums_all.pdf").c_str());}
    output.cd();rows.Write();rows.SetDirectory(nullptr);table.close();output.Close();if(output.TestBit(TFile::kWriteError))throw std::runtime_error("ROOT write failed");directory.publish();std::cout<<events<<" physical events; N="<<points<<"; ADC analysis-only sums saved\n";return 0;
}catch(const std::exception& error){std::cerr<<"analyze_adc_peak_sums: "<<error.what()<<'\n';return 1;}}
