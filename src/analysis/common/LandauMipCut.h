#pragma once
#include <TFile.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TNamed.h>
#include <cmath>
#include <filesystem>
#include <map>
#include <optional>
#include <stdexcept>
#include <vector>
// A cut is read from an existing single-Landau calibration, without refitting.
// Channels are supplied by each input's detector map; the MCP is exempt.
struct LandauMipCut {
    std::map<unsigned,double> mpvs,limits;
    std::string fitInput,fitDefinition;
    LandauMipCut(const std::filesystem::path& fit,const std::optional<double>& maximum,
                 const std::vector<unsigned>& channels,unsigned mcp){
        if(maximum.has_value()!=!fit.empty())throw std::runtime_error("--mip-fit-root and --max-mip must be supplied together");
        if(!maximum)return;
        if(!std::isfinite(*maximum)||*maximum<=0)throw std::runtime_error("invalid maximum MIP");
        TFile calibration(fit.c_str(),"READ");
        if(calibration.IsZombie())throw std::runtime_error("cannot open MIP Landau calibration ROOT");
        auto* definition=calibration.Get<TNamed>("fit_definition");
        if(!definition||std::string(definition->GetTitle()).find("Bin-integrated Landau")==std::string::npos)
            throw std::runtime_error("MIP calibration must contain single-Landau fits");
        fitDefinition=definition->GetTitle();
        if(auto* origin=calibration.Get<TNamed>("events_input"))fitInput=origin->GetTitle();
        for(auto ch:channels){
            if(ch==mcp)continue;
            const auto tag=std::to_string(ch);auto* curve=calibration.Get<TF1>(("landau_ch"+tag).c_str());
            auto* result=calibration.Get<TFitResult>(("fit_result_ch"+tag).c_str());
            if(!curve||curve->GetNpar()!=3||!result||!result->IsValid()||result->Status()!=0||result->CovMatrixStatus()<2)
                throw std::runtime_error("missing/unusable single-Landau MPV for HR ch"+tag);
            const double mpv=result->Parameter(1);
            if(!std::isfinite(mpv)||mpv<=0||std::abs(curve->GetParameter(1)-mpv)>1e-10||!std::isfinite(mpv*(*maximum)))
                throw std::runtime_error("invalid MIP MPV for HR ch"+tag);
            mpvs[ch]=mpv;limits[ch]=mpv*(*maximum);
        }
    }
    bool accepts(unsigned ch,double qtc) const {const auto hit=limits.find(ch);return hit==limits.end()||qtc<hit->second;}
};
