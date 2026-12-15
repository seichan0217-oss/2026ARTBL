#pragma once
#include "DetailedPlot.h"
#include "QtcTofFit.h"
#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TPad.h>
#include <TStyle.h>
#include <TList.h>
#include <TTree.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <map>

inline void detectorQtcWrite(const TObject& object,const char* name=nullptr)
{
    if(object.Write(name)<=0)throw std::runtime_error("cannot write detector QTC fit artifact");
}
inline void writeDetectorQtcFit(const TProfile& profile,const QtcFit& fit,const QtcFitSettings& settings)
{
    detectorQtcWrite(profile);detectorQtcWrite(*fit.points);
    if(fit.curve)detectorQtcWrite(*fit.curve);
    if(fit.result)detectorQtcWrite(*fit.result,"tof_qtc__fit_result");
    detectorQtcWrite(TNamed("fit_status",fit.status.c_str()));
    detectorQtcWrite(TNamed("fit_function","a + b / sqrt(corrected QTC - pedestal)"));
    detectorQtcWrite(TNamed("fit_method","QTC-bin TOF means; SEM errors; full TOF range including display overflow for accepted events; weighted least squares; fit range does not impose an event cut"));
    detectorQtcWrite(TParameter<int>("fit_pedestal_fixed",settings.fixedPedestal));
    detectorQtcWrite(TParameter<int>("fit_min_bin_entries",settings.minEntries));
    detectorQtcWrite(TParameter<int>("fit_min_points",settings.minPoints));
    detectorQtcWrite(TParameter<double>("fit_min_qtc_ns",fit.min));
    detectorQtcWrite(TParameter<double>("fit_max_qtc_ns",fit.max));
    detectorQtcWrite(TParameter<double>("fit_pedestal_min_ns",fit.pedestalMin));
    detectorQtcWrite(TParameter<double>("fit_pedestal_max_ns",fit.pedestalMax));
}
struct DetectorQtcPanelInput {std::string start,stop,detector;std::filesystem::path root;};

inline void writeDetectorQtcPanels(const std::vector<DetectorQtcPanelInput>& inputs,const std::filesystem::path& directory,bool plots)
{
    std::map<std::string,std::vector<const DetectorQtcPanelInput*>> pairs;
    for(const auto& input:inputs)pairs[input.start+"__"+input.stop].push_back(&input);
    OutputDirectory output(directory,true);
    TFile root(output.file("detector_qtc_tof.root").c_str(),"CREATE");
    if(root.IsZombie())throw std::runtime_error("cannot create detector QTC panels ROOT");
    std::ofstream table(output.file("fit_results.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);
    table<<std::setprecision(17)<<"pair\tdetector\tstatus\tpoints\tpedestal_fixed\ta_ns\ta_error_ns\tb_ns_sqrt_ns\tb_error_ns_sqrt_ns\tpedestal_ns\tpedestal_error_ns\tchi2\tndf\tprobability\troot_status\tcovariance_status\tfit_min_qtc_ns\tfit_max_qtc_ns\tmatched_entries\tprofile_entries\n";
    for(const auto& [name,rows]:pairs) {
        if(rows.size()!=2||rows[0]->detector!=rows[0]->start||rows[1]->detector!=rows[1]->stop)throw std::runtime_error("detector QTC panel row order mismatch");
        std::array<std::unique_ptr<TFile>,2> files;
        std::array<TH2D*,2> histograms{};std::array<TGraphErrors*,2> points{};std::array<TF1*,2> curves{};std::array<TFitResult*,2> fits{};
        for(unsigned side=0;side<2;++side) {
            files[side]=std::make_unique<TFile>(rows[side]->root.c_str(),"READ");auto& file=*files[side];
            auto* h=file.Get<TH2D>("tof_qtc");auto* profile=file.Get<TProfile>("tof_qtc_profile");auto* status=file.Get<TNamed>("fit_status");auto* fixed=file.Get<TParameter<int>>("fit_pedestal_fixed");
            points[side]=file.Get<TGraphErrors>("tof_qtc__fit_points");curves[side]=file.Get<TF1>("tof_qtc__fit");fits[side]=file.Get<TFitResult>("tof_qtc__fit_result");
            if(file.IsZombie()||!h||!profile||!status||!fixed||!points[side])throw std::runtime_error("missing detector QTC fit output");
            histograms[side]=h;
            // Discard the palette serialized with the standalone plot's pad geometry.
            if(auto* palette=h->GetListOfFunctions()->FindObject("palette")){h->GetListOfFunctions()->Remove(palette);delete palette;}
            if(side==0&&name==pairs.begin()->first){
                root.cd();
                for(const auto* field:{"analysis_input_kind","events_input","physics_events","qtc_positive_required","qtc_validity_definition","build_config","channel_map","detector_mip_policy","detector_mip_basis","max_mip","mip_cut_definition","summed_mip_definition","mip_fit_root","mip_fit_events_input","high_mip_definition"})if(auto* object=file.Get(field)) {
                    if(auto* tree=dynamic_cast<TTree*>(object)){auto* copy=tree->CloneTree();detectorQtcWrite(*copy);delete copy;}
                    else detectorQtcWrite(*object);
                }
            }
            const auto key=name+"__"+rows[side]->detector;
            root.cd();detectorQtcWrite(*h,key.c_str());detectorQtcWrite(*profile,(key+"__profile").c_str());detectorQtcWrite(*points[side],(key+"__fit_points").c_str());
            if(curves[side])detectorQtcWrite(*curves[side],(key+"__fit").c_str());
            if(fits[side])detectorQtcWrite(*fits[side],(key+"__fit_result").c_str());
            detectorQtcWrite(*status,(key+"__fit_status").c_str());detectorQtcWrite(TNamed((key+"__input").c_str(),std::filesystem::absolute(rows[side]->root).c_str()));
            if(auto* definition=file.Get<TNamed>("qtc_definition"))detectorQtcWrite(*definition,(key+"__qtc_definition").c_str());
            for(const auto* field:{"qtc_partner_scale","qtc_scale_source_run","qtc_fixed_scales_tsv","events_input","analysis_input_kind","physics_events","tdc_events","qtc_positive_required","qtc_validity_definition"})if(auto* object=file.Get(field))detectorQtcWrite(*object,(key+"__"+field).c_str());
            table<<name<<'\t'<<rows[side]->detector<<'\t'<<status->GetTitle()<<'\t'<<points[side]->GetN()<<'\t'<<fixed->GetVal();
            if(auto* fit=fits[side]){
                for(unsigned i=0;i<3;++i)table<<'\t'<<fit->Parameter(i)<<'\t'<<fit->ParError(i);
                table<<'\t'<<fit->Chi2()<<'\t'<<fit->Ndf()<<'\t'<<fit->Prob()<<'\t'<<fit->Status()<<'\t'<<fit->CovMatrixStatus();
            }else for(unsigned i=0;i<11;++i)table<<"\tNA";
            table<<'\t'<<file.Get<TParameter<double>>("fit_min_qtc_ns")->GetVal()<<'\t'<<file.Get<TParameter<double>>("fit_max_qtc_ns")->GetVal()<<'\t'<<h->GetEntries()<<'\t'<<profile->GetEntries()<<'\n';
        }
        if(plots) {
            gStyle->SetPalette(kBird);
            TCanvas canvas("detector_qtc_panels","Detector QTC versus TOF: before fit / fit overlay",1500,860);
            TLatex title;title.SetNDC();title.SetTextFont(42);title.SetTextSize(.020);
            title.DrawLatex(.02,.974,(rows[0]->start+" -> "+rows[0]->stop+"   [Before fit / Fit overlay]").c_str())->SetName(artbl::plot::plotTitleName);
            title.SetTextSize(.015);
            const bool physics=files[0]->Get<TNamed>("events_input")!=nullptr;
            const auto* positive=files[0]->Get<TParameter<int>>("qtc_positive_required");
            const auto* mipPolicy=files[0]->Get<TNamed>("detector_mip_policy");
            const std::string selection=mipPolicy&&std::string(mipPolicy->GetTitle())!="none"?"QTC > 0; detector MIP selection: "+std::string(mipPolicy->GetTitle()):(positive&&positive->GetVal()?"QTC > 0; no further QTC/TOF cuts":"No extra QTC/TOF cuts");
            title.DrawLatex(.02,.948,(std::string(physics?"Saved physics events   ":"Decoded ROOT diagnostic   ")+"TOF = stop mean TDC - start mean TDC   Fit: a+b/sqrt(corrected QTC-pedestal)   "+selection).c_str());
            TPad panels("detector_qtc_pads","",0,0,1,.935);panels.Draw();panels.Divide(2,2);
            for(unsigned side=0;side<2;++side)for(unsigned after=0;after<2;++after) {
                auto* pad=panels.cd(2*side+after+1);pad->SetMargin(.13,.15,.16,.13);
                auto& h=*histograms[side];h.SetStats(false);h.SetMinimum(0);h.SetMaximum(std::max(1.,h.GetMaximum()));
                h.SetTitle((rows[side]->detector+(after?": fit overlay":": before fit")+" (N="+std::to_string(static_cast<Long64_t>(h.GetEntries()))+")").c_str());
                h.GetXaxis()->SetTitle("corrected QTC [ns]");h.GetZaxis()->SetTitle("Matches / bin");
                detailAxes(*h.GetXaxis(),*h.GetYaxis());h.DrawCopy("COLZ");
                if(after) {
                    if(points[side]->GetN()){points[side]->SetMarkerStyle(20);points[side]->SetMarkerSize(.35);points[side]->SetLineColor(kBlack);points[side]->Draw("P SAME");}
                    const auto* status=files[side]->Get<TNamed>("fit_status");const auto* fit=fits[side];
                    if(fit&&fit->IsValid()&&fit->Status()==0&&curves[side]){curves[side]->SetLineColor(std::string(status->GetTitle())=="ok"?kMagenta+1:kOrange+7);curves[side]->SetLineWidth(2);curves[side]->Draw("SAME");}
                    TLatex info;info.SetNDC();info.SetTextFont(42);info.SetTextSize(.034);std::ostringstream line;
                    line<<"fit: "<<status->GetTitle();info.DrawLatex(.15,.80,line.str().c_str());

                }
            }
            saveDetail(canvas,output,name+"__qtc_tof");
            // Save a portable canvas, including the left/right arrangement.
            root.cd();detectorQtcWrite(canvas,(name+"__canvas").c_str());
        }
    }
    root.cd();detectorQtcWrite(TNamed("fit_function","a + b / sqrt(corrected QTC - pedestal)"));
    detectorQtcWrite(TNamed("panel_definition","Rows: start detector then stop detector (MCP-PMT below TOF); columns: before fit then fit overlay; QTC acceptance recorded in input metadata; TOF display range is not a fit/event cut"));
    table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("detector QTC panel ROOT write failed");output.publish();
}
