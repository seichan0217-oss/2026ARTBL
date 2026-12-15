#include "RootInput.h"
#include "DetailedPlot.h"
#include "FixedPairScales.h"
#include <TFitResult.h>
#include <TH2D.h>
#include <TF1.h>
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
#include <map>
#include <memory>
#include <set>
namespace fs=std::filesystem;
struct Side {
    unsigned channel; double peak,peakError,chi2Ndf;
    TH1D* calibration=nullptr;std::unique_ptr<TH1D> audit;
};
struct Pair {
    std::string name;std::array<Side,2> sides;double scale;
    Long64_t referenceOnly=0,partnerOnly=0,neither=0;
    std::array<std::vector<double>,4> values; // reference, original partner, scaled partner, sum
    std::array<std::unique_ptr<TH1D>,4> histograms;
    std::unique_ptr<TH2D> pmtCorrelation;
};
void write(const TObject& object){if(object.Write()<=0)throw std::runtime_error("cannot write ROOT object");}
std::unique_ptr<TH1D> histogram(const std::string& name,double high,double width,const std::vector<double>& values){
    const double bins=std::max(1.,std::floor(high/width)+1);
    if(!std::isfinite(bins)||bins>1000000)throw std::runtime_error("QTC sum histogram too large; increase bin width");
    auto h=std::make_unique<TH1D>(name.c_str(),";Scaled QTC [ns in PMT1 units];Paired physical events / bin",int(bins),0,bins*width);h->SetDirectory(nullptr);h->SetStats(false);for(double value:values)h->Fill(value);return h;
}
// Use the same positive-QTC pair population as the sum, but plot both raw
// measurements without scaling, pedestal subtraction or an extra TDC cut.
std::unique_ptr<TH2D> pmtCorrelation(const Pair& pair,double width){
    const auto bins=[&](unsigned side){
        const auto& values=pair.values[side];
        return std::max(1.,std::floor((values.empty()?0:*std::max_element(values.begin(),values.end()))/width)+1);
    };
    const double nx=bins(0),ny=bins(1);
    if(!std::isfinite(nx)||!std::isfinite(ny)||(nx+2)*(ny+2)>4000000)
        throw std::runtime_error("PMT QTC-QTC histogram exceeds four million cells; increase --bin-width");
    const auto a=std::to_string(pair.sides[0].channel),b=std::to_string(pair.sides[1].channel);
    const auto title=pair.name+";PMT1 QTC (HR ch"+a+") [ns];PMT2 QTC (HR ch"+b+") [ns];Events / bin";
    auto result=std::make_unique<TH2D>((pair.name+"__pmt_qtc_qtc").c_str(),title.c_str(),int(nx),0,nx*width,int(ny),0,ny*width);
    result->SetDirectory(nullptr);result->SetStats(false);
    for(std::size_t i=0;i<pair.values[0].size();++i)result->Fill(pair.values[0][i],pair.values[1][i]);
    return result;
}
void drawPmtCorrelation(TH2D& histogram,bool log){
    gPad->SetMargin(.14,.17,.15,.10);gPad->SetGrid();gPad->SetLogz(log);
    histogram.SetMinimum(log?.5:0);histogram.Draw("COLZ");
    detailAxes(*histogram.GetXaxis(),*histogram.GetYaxis());
}
int main(int argc,char** argv){
    try{
        if(argc<4)throw std::runtime_error("usage: analyze_qtc_pair_sums EVENTS.root QTC_LANDAU.root OUTPUT_DIR [--bin-width NS] [--fixed-scales TABLE.tsv] [--no-plots] (use - for QTC_LANDAU.root with fixed scales)");
        double binWidth=2;bool plots=true;fs::path fixedPath;
        for(int i=4;i<argc;++i){const std::string arg(argv[i]);if(arg=="--no-plots")plots=false;else if(arg=="--fixed-scales"&&i+1<argc)fixedPath=argv[++i];else if(arg=="--bin-width"&&i+1<argc){const std::string s(argv[++i]);std::size_t end=0;binWidth=std::stod(s,&end);if(end!=s.size()||!std::isfinite(binWidth)||binWidth<=0)throw std::runtime_error("invalid bin width");}else throw std::runtime_error("unknown/incomplete option");}
        RootInput input(argv[1],{"event_number","hr_has_hit","hr_qtc_ns"},"events");
        std::unique_ptr<FixedPairScales> fixed;std::unique_ptr<TFile> calibration;
        if(!fixedPath.empty())fixed=std::make_unique<FixedPairScales>(fixedPath);
        else {
            calibration=std::make_unique<TFile>(argv[2],"READ");
            if(calibration->IsZombie())throw std::runtime_error("cannot open Landau calibration");
            const auto* provenance=calibration->Get<TNamed>("events_input");
            if(!provenance||!fs::equivalent(argv[1],provenance->GetTitle()))throw std::runtime_error("Landau fit belongs to a different events ROOT");
        }
        auto* mapping=input.tree()->GetCurrentFile()->Get<TTree>("channel_map");if(!mapping)input.fail("missing channel_map");
        std::map<std::string,unsigned> channels;std::set<unsigned> used;
        {TTreeReader reader(mapping);TTreeReaderValue<std::string> board(reader,"source"),detector(reader,"detector");TTreeReaderValue<UInt_t> channel(reader,"channel");
            while(reader.Next())if(*board=="hr")if(*channel>=19||!used.insert(*channel).second||!channels.emplace(*detector,*channel).second)input.fail("invalid/duplicate HR mapping");
            input.checkEnd(reader);}
        std::vector<Pair> pairs;
        for(const auto* detector:{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm"}){
            Pair pair{};pair.name=detector;
            for(unsigned side=0;side<2;++side){
                const auto name=pair.name+"_"+std::to_string(side+1);const auto found=channels.find("qt_"+name);
                if(found==channels.end()||!channels.count(name))input.fail("missing TDC/QTC mapping for "+name);
                auto& s=pair.sides[side];s.channel=found->second;const auto ch=std::to_string(s.channel);
                if(fixed)continue;
                const auto* curve=calibration->Get<TF1>(("landau_ch"+ch).c_str());const auto* fit=calibration->Get<TFitResult>(("fit_result_ch"+ch).c_str());s.calibration=calibration->Get<TH1D>(("qtc_ch"+ch).c_str());
                if(!curve||!fit||!s.calibration||curve->GetNpar()!=3||!fit->IsValid()||fit->Status()!=0||fit->CovMatrixStatus()<2)throw std::runtime_error("missing/unusable single-Landau calibration for ch"+ch);
                s.peak=fit->Parameter(1);s.peakError=fit->ParError(1);s.chi2Ndf=fit->Ndf()?fit->Chi2()/fit->Ndf():0;
                if(!std::isfinite(s.peak)||s.peak<=0||!std::isfinite(s.peakError)||s.peakError<0||std::abs(curve->GetParameter(1)-s.peak)>1e-10)throw std::runtime_error("invalid/nonpositive Landau peak");
                for(unsigned j=0;j<3;++j){double low=0,high=0;curve->GetParLimits(j,low,high);const double v=fit->Parameter(j),tol=std::max(1e-6,std::abs(v)*1e-5);if(high>low&&(v<=low+tol||v>=high-tol))throw std::runtime_error("Landau fit parameter at boundary");}
                s.audit.reset(static_cast<TH1D*>(s.calibration->Clone(("audit_ch"+ch).c_str())));s.audit->SetDirectory(nullptr);s.audit->Reset();
            }
            if(fixed){
                const auto& row=fixed->at(pair.sides[0].channel,pair.sides[1].channel);
                if(row.at("detector")!=pair.name||row.at("calibration_model")!="landau")throw std::runtime_error("fixed QTC scale detector/mapping mismatch");
                pair.scale=FixedPairScales::value(row,"partner_scale");
                pair.sides[0].peak=FixedPairScales::value(row,"reference_mpv_ns");pair.sides[1].peak=FixedPairScales::value(row,"partner_mpv_ns");
                if(pair.sides[0].peak<=0||pair.sides[1].peak<=0)throw std::runtime_error("nonpositive fixed reference QTC peaks");
                pair.sides[0].chi2Ndf=FixedPairScales::value(row,"reference_fit_chi2_ndf");pair.sides[1].chi2Ndf=FixedPairScales::value(row,"partner_fit_chi2_ndf");
            }else pair.scale=pair.sides[0].peak/pair.sides[1].peak;
            if(!std::isfinite(pair.scale)||pair.scale<=0)throw std::runtime_error("invalid scale");
            pairs.push_back(std::move(pair));
        }
        // Prepare a temporary result; publish only after all calibration checks pass.
        const fs::path destination(argv[3]);const auto rootDestination=destination/"qtc_pair_sums.root";
        if(fs::exists(rootDestination)&&(fs::equivalent(rootDestination,argv[1])||(calibration&&fs::equivalent(rootDestination,argv[2]))))throw std::runtime_error("output would replace input");
        OutputDirectory output(destination,true);TFile root(output.file("qtc_pair_sums.root").c_str(),"CREATE");if(root.IsZombie())throw std::runtime_error("cannot create ROOT output");
        Long64_t eventNumber=0,eventEntry=0;UInt_t referenceCh=0,partnerCh=0;double reference=0,partner=0,scaled=0,sum=0,scale=0;
        TTree rows("qtc_pair_sums","Peak-aligned QTC sums for two ends of each scintillator, same saved physics event");
        rows.Branch("event_number",&eventNumber,"event_number/L");rows.Branch("event_entry",&eventEntry,"event_entry/L");rows.Branch("reference_ch",&referenceCh,"reference_ch/i");rows.Branch("partner_ch",&partnerCh,"partner_ch/i");rows.Branch("reference_qtc_ns",&reference,"reference_qtc_ns/D");rows.Branch("partner_qtc_ns",&partner,"partner_qtc_ns/D");rows.Branch("partner_scale",&scale,"partner_scale/D");rows.Branch("partner_scaled_qtc_ns",&scaled,"partner_scaled_qtc_ns/D");rows.Branch("sum_qtc_ns",&sum,"sum_qtc_ns/D");
        TTreeReader reader(input.tree());TTreeReaderValue<Long64_t> event(reader,"event_number");TTreeReaderArray<Bool_t> has(reader,"hr_has_hit");TTreeReaderArray<Double_t> qtc(reader,"hr_qtc_ns");Long64_t total=0;
        while(reader.Next()){
            if(has.GetSize()!=19||qtc.GetSize()!=19)input.fail("expected 19 HR channels");
            eventNumber=*event;eventEntry=total++;
            for(auto& p:pairs){std::array<bool,2> valid{};for(unsigned side=0;side<2;++side){auto& s=p.sides[side];const bool recorded=has[s.channel]&&std::isfinite(qtc[s.channel])&&qtc[s.channel]>=0;
                if(recorded&&s.audit)s.audit->Fill(qtc[s.channel]);
                valid[side]=recorded&&qtc[s.channel]>0;}
                if(!valid[0]||!valid[1]){p.referenceOnly+=valid[0];p.partnerOnly+=valid[1];p.neither+=!valid[0]&&!valid[1];continue;}
                referenceCh=p.sides[0].channel;partnerCh=p.sides[1].channel;scale=p.scale;reference=qtc[referenceCh];partner=qtc[partnerCh];scaled=scale*partner;sum=reference+scaled;if(!std::isfinite(sum))throw std::runtime_error("nonfinite sum");
                p.values[0].push_back(reference);p.values[1].push_back(partner);p.values[2].push_back(scaled);p.values[3].push_back(sum);if(rows.Fill()<0)throw std::runtime_error("cannot fill pair tree");
            }
        }input.checkEnd(reader);
        if(!fixed)for(const auto& p:pairs)for(const auto& s:p.sides){if(s.audit->GetEntries()!=s.calibration->GetEntries())throw std::runtime_error("stale Landau calibration entries");for(int b=0;b<=s.audit->GetNbinsX()+1;++b)if(s.audit->GetBinContent(b)!=s.calibration->GetBinContent(b))throw std::runtime_error("stale Landau calibration histogram");}
        root.cd();write(TNamed("events_input",fs::absolute(argv[1]).c_str()));if(fixed){write(TNamed("fixed_scales_path",fs::absolute(fixedPath).c_str()));write(TNamed("fixed_scales_tsv",fixed->text.c_str()));write(TParameter<int>("scale_source_run",fixed->sourceRun));}else write(TNamed("landau_calibration_input",fs::absolute(argv[2]).c_str()));write(TNamed("scale_mode",fixed?"fixed_reference":"per_run_fit"));write(TParameter<int>("qtc_positive_required",1));write(TNamed("definition","Qsum=QTC_PMT1+(Landau_MPV_PMT1/Landau_MPV_PMT2)*QTC_PMT2; no pedestal subtraction or absolute value; same physics event; both finite strictly positive QTC hits required; zero QTC in either end rejects the pair; no extra paired-TDC, TOF, ADC or fit-range event cut"));write(TNamed("uncertainty_definition","Scale factors treated as fixed point estimates; calibration errors and poor-fit model uncertainty are not propagated; fitted MPVs do not guarantee the sum histogram peaks at twice the reference MPV"));
        for(const auto* key:{"channel_map","build_config"})if(auto* tree=input.tree()->GetCurrentFile()->Get<TTree>(key)){auto* copy=tree->CloneTree();write(*copy);delete copy;}
        write(TParameter<Long64_t>("physics_events",total));
        std::ofstream table(output.file("qtc_pair_sums.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17)<<"detector\treference_ch\tpartner_ch\tstatus\treference_mpv_ns\tpartner_mpv_ns\treference_scale\tpartner_scale\taligned_partner_peak_ns\tpaired_events\treference_only\tpartner_only\tneither\treference_fit_chi2_ndf\tpartner_fit_chi2_ndf\tscale_mode\tscale_source_run\n";
        write(TNamed("pmt_qtc_qtc_definition","Same scintillator, same saved physical event entry; x=raw PMT1 QTC, y=raw PMT2 QTC in ns; require both compared hits and finite strictly positive QTC; no scaling, fit, additional paired-TDC/TOF/ADC cut; bin width follows --bin-width"));
        std::ofstream correlationTable(output.file("pmt_qtc_qtc_summary.tsv"));correlationTable.exceptions(std::ios::failbit|std::ios::badbit);
        correlationTable<<std::setprecision(17)<<"detector\tx_hr_ch\ty_hr_ch\tphysics_events\tpaired_events\tbin_width_ns\tpearson_r\n";
        gROOT->SetBatch(true);
        for(auto& p:pairs){
            const auto a=p.sides[0].channel,b=p.sides[1].channel;table<<p.name<<'\t'<<a<<'\t'<<b<<'\t'<<(p.values[3].empty()?"no_paired_events":"ok")<<'\t'<<p.sides[0].peak<<'\t'<<p.sides[1].peak<<"\t1\t"<<p.scale<<'\t'<<p.scale*p.sides[1].peak<<'\t'<<p.values[3].size()<<'\t'<<p.referenceOnly<<'\t'<<p.partnerOnly<<'\t'<<p.neither<<'\t'<<p.sides[0].chi2Ndf<<'\t'<<p.sides[1].chi2Ndf<<'\t'<<(fixed?"fixed_reference":"per_run_fit")<<'\t'<<(fixed?std::to_string(fixed->sourceRun):"current")<<'\n';
            root.cd();write(TParameter<double>((p.name+"__partner_scale").c_str(),p.scale));
            if(calibration)for(const auto& s:p.sides){const auto ch=std::to_string(s.channel);write(*calibration->Get<TF1>(("landau_ch"+ch).c_str()));write(*calibration->Get<TFitResult>(("fit_result_ch"+ch).c_str()));write(*s.calibration);}
            const double sideHigh=std::max({p.values[0].empty()?0:*std::max_element(p.values[0].begin(),p.values[0].end()),p.values[1].empty()?0:*std::max_element(p.values[1].begin(),p.values[1].end()),p.values[2].empty()?0:*std::max_element(p.values[2].begin(),p.values[2].end())});
            const std::array<std::string,4> names{"reference_qtc","partner_qtc","partner_scaled_qtc","qtc_pair_sum"};
            for(unsigned i=0;i<4;++i){const double high=i<3?sideHigh:(p.values[3].empty()?0:*std::max_element(p.values[3].begin(),p.values[3].end()));p.histograms[i]=histogram(p.name+"__"+names[i],high,binWidth,p.values[i]);root.cd();write(*p.histograms[i]);}
            p.pmtCorrelation=pmtCorrelation(p,binWidth);root.cd();write(*p.pmtCorrelation);
            correlationTable<<p.name<<'\t'<<a<<'\t'<<b<<'\t'<<total<<'\t'<<p.values[0].size()<<'\t'<<binWidth<<'\t'<<p.pmtCorrelation->GetCorrelationFactor()<<'\n';
            if(plots){
                TCanvas correlationCanvas("pmt_correlation","",1100,850);
                for(bool log:{false,true}){drawPmtCorrelation(*p.pmtCorrelation,log);saveDetail(correlationCanvas,output,p.name+"__pmt_qtc_qtc"+(log?"_logz":""));}
                p.pmtCorrelation->SetMinimum(0);
            }
            if(plots){
                const auto notes=detailLines({"Same saved physical event; PMT1 (HR ch"+std::to_string(a)+") scale=1; PMT2 (HR ch"+std::to_string(b)+") scale="+std::to_string(p.scale),(fixed?"Run "+std::to_string(fixed->sourceRun)+" Landau MPVs: ":"Landau MPVs: ")+std::to_string(p.sides[0].peak)+" and "+std::to_string(p.sides[1].peak)+" ns; paired events="+std::to_string(p.values[3].size()),"Both QTCs > 0 required; no extra TOF, ADC or fit-range cut; scales treated as fixed; inspect original fit quality"});
                TCanvas canvas("pair","",1100,800);detailCanvas(canvas,notes.size());auto& h=*p.histograms[3];h.SetTitle((p.name+" peak-aligned sum;QTC_{1} + scale #times QTC_{2} [ns in PMT1 units];Paired physical events / bin").c_str());histogramHeadroom(h);h.Draw("HIST");detailAxes(*h.GetXaxis(),*h.GetYaxis());detailNotes(notes);saveDetail(canvas,output,p.name+"__qtc_pair_sum");canvas.SetLogy();h.SetMinimum(.5);saveDetail(canvas,output,p.name+"__qtc_pair_sum_log");h.SetMinimum(0);canvas.Clear();canvas.SetLogy(false);
                auto& h1=*p.histograms[0];auto& h2=*p.histograms[1];auto& hs=*p.histograms[2];h1.SetMaximum(std::max({h1.GetMaximum(),h2.GetMaximum(),hs.GetMaximum()})*1.2);h1.SetTitle((p.name+" peak alignment;QTC [ns in PMT1 units after scaling];Paired physical events / bin").c_str());h1.SetLineColor(kBlue+1);h2.SetLineColor(kGray+2);hs.SetLineColor(kRed+1);h1.Draw("HIST");h2.Draw("HIST SAME");hs.Draw("HIST SAME");detailAxes(*h1.GetXaxis(),*h1.GetYaxis());TLegend legend(.14,.86,.95,.93);legend.SetNColumns(3);legend.SetBorderSize(0);legend.SetFillStyle(0);legend.AddEntry(&h1,"PMT1 reference","l");legend.AddEntry(&h2,"PMT2 original","l");legend.AddEntry(&hs,"PMT2 scaled","l");legend.Draw();detailNotes(notes);saveDetail(canvas,output,p.name+"__qtc_pair_alignment");canvas.Clear();
            }
            std::cout<<p.name<<" ch"<<a<<" + "<<p.scale<<" * ch"<<b<<"; paired events="<<p.values[3].size()<<'\n';
        }
        if(plots){TCanvas overview("overview","",1400,950);overview.Divide(2,2);for(unsigned i=0;i<pairs.size();++i){overview.cd(i+1);auto& h=*pairs[i].histograms[3];histogramHeadroom(h);h.Draw("HIST");TLatex note;note.SetNDC();note.SetTextSize(.03);note.DrawLatex(.14,.85,Form("ch%u + %.5g #times ch%u; N=%zu",pairs[i].sides[0].channel,pairs[i].scale,pairs[i].sides[1].channel,pairs[i].values[3].size()));}saveDetail(overview,output,"qtc_pair_sums_all");}
        if(plots){
            TCanvas overview("pmt_qtc_qtc_overview","",1500,1100);overview.Divide(2,2);
            for(bool log:{false,true}){
                for(unsigned i=0;i<pairs.size();++i){overview.cd(i+1);drawPmtCorrelation(*pairs[i].pmtCorrelation,log);}
                saveDetail(overview,output,std::string("pmt_qtc_qtc_all")+(log?"_logz":""));
            }
        }
        correlationTable.close();
        root.cd();write(rows);rows.SetDirectory(nullptr);table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("ROOT write failed");output.publish();return 0;
    }catch(const std::exception& e){std::cerr<<"analyze_qtc_pair_sums: "<<e.what()<<'\n';return 1;}
}
