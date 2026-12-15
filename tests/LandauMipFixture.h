#pragma once
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TNamed.h>
#include <filesystem>
#include <cmath>
#include <stdexcept>
inline void calibrationFixture(const std::filesystem::path& path,unsigned specialChannel=9,double specialMpv=70,double otherMpv=150){
    TFile file(path.c_str(),"RECREATE");TNamed("fit_definition","Bin-integrated Landau; synthetic calibration fixture").Write();
    // The MCP intentionally has no fit: it must never need a MIP calibration.
    for(unsigned ch:{9,10,11,12,13,14,16,17}){
        const double mpv=ch==specialChannel?specialMpv:otherMpv;const auto tag=std::to_string(ch);
        TH1D h(("calibration_"+tag).c_str(),"",300,0,300);
        TF1 curve(("landau_ch"+tag).c_str(),"[0]*TMath::Landau(x,[1]+0.22278298*[2],[2],false)",20,280);
        curve.SetParameters(10000,mpv,5);curve.FixParameter(1,mpv);
        for(int bin=1;bin<=h.GetNbinsX();++bin){const double value=curve.Eval(h.GetBinCenter(bin));h.SetBinContent(bin,value);h.SetBinError(bin,std::sqrt(std::max(1.,value)));}
        auto result=h.Fit(&curve,"SQ0N");if(!result.Get()||!result->IsValid()||result->CovMatrixStatus()<2)throw std::runtime_error("synthetic Landau calibration failed");
        file.cd();curve.Write();result->Write(("fit_result_ch"+tag).c_str());
    }
}
