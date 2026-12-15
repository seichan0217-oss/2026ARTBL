#pragma once
#include "HistogramOutput.h"
#include <TCanvas.h>
#include <TF1.h>
#include <TH1.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TList.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TPaveText.h>
#include <TText.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace artbl::plot {
inline constexpr const char* legendName="artbl_histogram_summary";
inline constexpr const char* plotTitleName="artbl_plot_title";
inline constexpr UInt_t likelihoodFitId=0x41524c4c;
inline void markLikelihoodFit(TF1& function){function.SetUniqueID(likelihoodFitId);}
// Waveform overlays have one histogram entry per sample; record their event count separately.
inline void setHistogramEventCount(TH1& histogram,Long64_t events){
    auto* functions=histogram.GetListOfFunctions();
    if(auto* value=dynamic_cast<TParameter<Long64_t>*>(functions->FindObject("artbl_event_count")))value->SetVal(events);
    else functions->Add(new TParameter<Long64_t>("artbl_event_count",events));
}
// Signed bin differences are not probability distributions and have no physical StdDev.
inline void markSignedBinDifference(TH1& histogram){
    if(!histogram.GetListOfFunctions()->FindObject("artbl_signed_bin_difference"))
        histogram.GetListOfFunctions()->Add(new TParameter<int>("artbl_signed_bin_difference",1));
}
// Portable legend rows for fits represented by histograms rather than TF1 curves.
inline void setHistogramFitSummary(TH1& histogram,const std::string& summary){
    if(auto* item=dynamic_cast<TNamed*>(histogram.GetListOfFunctions()->FindObject("artbl_fit_summary")))item->SetTitle(summary.c_str());
    else histogram.GetListOfFunctions()->Add(new TNamed("artbl_fit_summary",summary.c_str()));
}
// Optional complete row order for diagnostics with a specified summary layout.
// Histograms without this metadata retain the shared automatic statistics rows.
inline void setHistogramSummaryRows(TH1& histogram,const std::string& rows){
    if(auto* item=dynamic_cast<TNamed*>(histogram.GetListOfFunctions()->FindObject("artbl_summary_rows")))item->SetTitle(rows.c_str());
    else histogram.GetListOfFunctions()->Add(new TNamed("artbl_summary_rows",rows.c_str()));
}
inline std::string number(double value) {
    if(!std::isfinite(value))return "n/a";
    std::ostringstream text;text<<std::setprecision(4)<<value;return text.str();
}
inline std::string parameterName(const char* name) {
    const std::map<std::string,std::string> names{
        {"normalization_events","Normalization"},{"gaussian_events","Normalization"},
        {"gaussian_mean_adc","Mean"},{"mean_sum_adc","Mean"},
        {"gaussian_sigma_adc","Sigma (fit)"},{"sigma_sum_adc","Sigma (fit)"},{"Sigma","Sigma (fit)"},
        {"physical_MPV_adc","MPV"},{"landau_width_adc","Landau width"},
        {"poisson_lambda","Poisson #lambda"},{"gain_adc_per_count","Gain"},
        {"single_response_MPV_ns","Single MPV"},{"single_response_width_ns","Single width"},
        {"single_response_gamma_shape","Gamma shape"},{"gamma_shape_k","Gamma shape"},{"gamma_scale_adc","Gamma scale"}
    };
    const auto found=names.find(name);if(found!=names.end())return found->second;
    std::string result(name);std::replace(result.begin(),result.end(),'_',' ');return result;
}
inline std::string fitName(const TF1& function) {
    const std::string name=function.GetName();
    if(name.find("poisson_gaussian")!=std::string::npos)return "Poisson-Gaussian fit";
    if(name.find("poisson_gamma")!=std::string::npos)return "Poisson-Gamma fit";
    if(name.find("poisson_landau")!=std::string::npos)return "Poisson-Landau fit";
    if(name.find("gaus")!=std::string::npos)return "Gaussian fit";
    if(name.find("landau")!=std::string::npos)return "Landau fit";
    if(name.find("gamma")!=std::string::npos)return "Gamma fit";
    return "Fit";
}
// ROOT moments must refer to the complete distribution, regardless of the plot zoom.
// Restore every axis range, including the distinction between no range and an explicit range.
inline std::vector<double> fullStdDev(TH1& histogram) {
    struct Range {TAxis* axis;int first,last;bool active;};
    std::vector<Range> ranges;
    for(auto* axis:{histogram.GetXaxis(),histogram.GetYaxis(),histogram.GetZaxis()}){
        ranges.push_back({axis,axis->GetFirst(),axis->GetLast(),axis->TestBit(TAxis::kAxisRange)});axis->SetRange(0,0);
    }
    std::vector<double> result;
    for(int axis=1;axis<=histogram.GetDimension();++axis)result.push_back(histogram.GetStdDev(axis));
    for(const auto& range:ranges){if(range.active)range.axis->SetRange(range.first,range.last);else range.axis->SetRange(0,0);}
    return result;
}
// Export titles and in-frame annotations, without explanatory text in the top margin.
// Inspect updated pad coordinates so ordinary and logarithmic user coordinates agree.
inline bool removeHistogramHeaderNotes(TVirtualPad& pad) {
    auto* primitives=pad.GetListOfPrimitives();if(!primitives)return false;
    bool hasHistogram=false;
    std::vector<TObject*> notes;
    TIter next(primitives);
    while(auto* object=next()){
        if(auto* child=dynamic_cast<TVirtualPad*>(object)){
            hasHistogram=removeHistogramHeaderNotes(*child)||hasHistogram;
        }else if(dynamic_cast<TH1*>(object))hasHistogram=true;
        else {
            const std::string name=object->GetName();
            if(name==plotTitleName||name=="title"||name=="stats")continue;
            const double top=1-pad.GetTopMargin();
            if(auto* text=dynamic_cast<TText*>(object)){
                const double height=pad.GetY2()-pad.GetY1();
                const double y=text->TestBit(TText::kTextNDC)?text->GetY():
                    (height>0?(pad.YtoPad(text->GetY())-pad.GetY1())/height:-1);
                if(y>=top-1e-9)notes.push_back(object);
            }else if(auto* text=dynamic_cast<TPaveText*>(object)){
                if(text->GetY1NDC()>=top-1e-9)notes.push_back(object);
            }
        }
    }
    if(hasHistogram)for(auto* note:notes){
        primitives->Remove(note);
        // Draw/DrawClone owns copies, while Draw() may reference a caller's stack object.
        if(note->TestBit(TObject::kCanDelete))delete note;
    }
    if(hasHistogram&&!notes.empty())pad.Modified();
    return hasHistogram;
}
inline void formatHistogramLegends(TVirtualPad& pad) {
    auto* primitives=pad.GetListOfPrimitives();if(!primitives)return;
    std::vector<TVirtualPad*> children;
    std::vector<TH1*> histograms;
    std::vector<TF1*> fits;
    std::vector<TLegend*> oldLegends;
    std::set<const TObject*> seen;
    std::map<const TObject*,std::string> labels;
    struct Entry {TObject* object;std::string label,option;};
    std::vector<Entry> extra;
    TIter iterator(primitives);
    while(auto* object=iterator()){
        if(auto* child=dynamic_cast<TVirtualPad*>(object))children.push_back(child);
        else if(auto* histogram=dynamic_cast<TH1*>(object)){
            if(std::string(histogram->GetName())!="hframe"&&seen.insert(object).second)histograms.push_back(histogram);
        }else if(auto* fit=dynamic_cast<TF1*>(object)){
            if(seen.insert(object).second)fits.push_back(fit);
        }else if(auto* legend=dynamic_cast<TLegend*>(object))oldLegends.push_back(legend);
    }
    for(auto* child:children)formatHistogramLegends(*child);
    if(histograms.empty())return;
    for(auto* histogram:histograms){
        histogram->SetStats(false);
        if(auto* functions=histogram->GetListOfFunctions()){
            TIter next(functions);while(auto* object=next())if(auto* fit=dynamic_cast<TF1*>(object))if(seen.insert(object).second)fits.push_back(fit);
        }
    }
    // Preserve swatches and labels of overlaid distributions/markers while replacing old legend layouts.
    for(auto* legend:oldLegends){
        TIter next(legend->GetListOfPrimitives());
        while(auto* object=next())if(auto* entry=dynamic_cast<TLegendEntry*>(object)){
            auto* target=entry->GetObject();if(!target)continue;labels.emplace(target,entry->GetLabel());
            if(!dynamic_cast<TH1*>(target)&&!dynamic_cast<TF1*>(target)&&seen.insert(target).second)extra.push_back({target,entry->GetLabel(),entry->GetOption()});
        }
        primitives->Remove(legend);
        if(legend->TestBit(TObject::kCanDelete))delete legend;
    }
    // A drawn function may also be attached to TH1 as a separate ROOT clone.
    std::set<std::string> fitSignatures;
    fits.erase(std::remove_if(fits.begin(),fits.end(),[&](const auto* fit){
        std::ostringstream key;key<<std::setprecision(17)<<fit->GetName()<<'|'<<fit->GetXmin()<<'|'<<fit->GetXmax()<<'|'<<fit->GetChisquare()<<'|'<<fit->GetNDF();
        for(int i=0;i<fit->GetNpar();++i)key<<'|'<<fit->GetParameter(i)<<'|'<<fit->GetParError(i);
        return !fitSignatures.insert(key.str()).second;
    }),fits.end());
    std::vector<Entry> rows;
    const auto text=[&](const std::string& value){rows.push_back({nullptr,value,""});};
    for(auto* histogram:histograms){
        if(histograms.size()>1){auto label=labels.count(histogram)?labels.at(histogram):histogram->GetName();if(label.size()>42)label=label.substr(0,39)+"...";rows.push_back({histogram,label,"l"});}
        if(auto* summary=dynamic_cast<TNamed*>(histogram->GetListOfFunctions()->FindObject("artbl_summary_rows"))){
            std::istringstream lines(summary->GetTitle());std::string line;while(std::getline(lines,line))if(!line.empty())text(line);
            continue;
        }
        if(auto* events=dynamic_cast<TParameter<Long64_t>*>(histogram->GetListOfFunctions()->FindObject("artbl_event_count")))text("Events = "+std::to_string(events->GetVal()));
        std::ostringstream entries;entries<<std::setprecision(12)<<histogram->GetEntries();text("Entries = "+entries.str());
        if(histogram->GetListOfFunctions()->FindObject("artbl_signed_bin_difference"))text("StdDev = n/a (signed)");
        else {
            const auto sd=fullStdDev(*histogram);
            for(std::size_t i=0;i<sd.size();++i)text(std::string("StdDev")+(sd.size()>1?(i==0?" X":i==1?" Y":" Z"):"")+" = "+number(sd[i]));
        }
        if(auto* summary=dynamic_cast<TNamed*>(histogram->GetListOfFunctions()->FindObject("artbl_fit_summary"))){
            std::istringstream lines(summary->GetTitle());std::string line;while(std::getline(lines,line))if(!line.empty())text(line);
        }
    }
    for(auto* fit:fits){
        rows.push_back({fit,fitName(*fit),"l"});
        text("Fit range = ["+number(fit->GetXmin())+", "+number(fit->GetXmax())+"]");
        for(int parameter=0;parameter<fit->GetNpar();++parameter){
            double low=0,high=0;fit->GetParLimits(parameter,low,high);
            const bool fixed=low==high&&low!=0;
            text(parameterName(fit->GetParName(parameter))+" = "+number(fit->GetParameter(parameter))+(fixed?" (fixed)":" #pm "+number(fit->GetParError(parameter))));
        }
        const auto ndf=fit->GetNDF();
        text(std::string(fit->GetUniqueID()==likelihoodFitId?"Deviance/NDF = ":"#chi^{2}/NDF = ")+number(fit->GetChisquare())+" / "+std::to_string(ndf)+" = "+(ndf>0?number(fit->GetChisquare()/ndf):"n/a"));
    }
    rows.insert(rows.end(),extra.begin(),extra.end());
    const auto count=static_cast<int>(rows.size());
    const double font=std::min(.025,.68/(std::max(1,count)*1.30));
    const double right=1-pad.GetRightMargin()-.02,top=1-pad.GetTopMargin()-.02;
    const double width=fits.empty()?.30:.36;
    const double left=std::max(pad.GetLeftMargin()+.02,right-width);
    const double bottom=std::max(pad.GetBottomMargin()+.02,top-count*font*1.30);
    // Explicit NDC construction disables ROOT's automatic legend placement.
    TLegend legend(left,bottom,right,top);
    legend.SetName(legendName);legend.SetBorderSize(1);legend.SetFillColor(kWhite);legend.SetFillStyle(1001);legend.SetTextFont(42);legend.SetMargin(.10);legend.SetTextSize(font);
    for(const auto& row:rows)legend.AddEntry(row.object,row.label.c_str(),row.option.c_str());
    // Reserve vertical headroom for fitted 1D spectra so the legend does not cover their peak.
    if(!fits.empty()&&!pad.GetLogy()){
        const double frame=1-pad.GetTopMargin()-pad.GetBottomMargin();
        const double room=std::max(.2,(bottom-pad.GetBottomMargin()-.03)/frame);
        for(auto* histogram:histograms)if(histogram->GetDimension()==1){
            const double peak=histogram->GetBinContent(histogram->GetMaximumBin());
            histogram->SetMaximum(std::max(histogram->GetMaximum(),peak/room));
        }
    }
    TVirtualPad::TContext context(&pad);
    auto* copy=legend.DrawClone();copy->SetBit(TObject::kCanDelete);
    pad.Modified();
}
} // namespace artbl::plot

inline void saveHistogramCanvas(TCanvas& canvas,const std::filesystem::path& destination) {
    const auto path=destination.string();
    // '[' and ']' are ROOT's PDF open/close commands, not actual pages.
    if(path.empty()||(path.back()!='['&&path.back()!=']')){
        canvas.Modified();canvas.Update();
        artbl::plot::removeHistogramHeaderNotes(canvas);
        artbl::plot::formatHistogramLegends(canvas);
    }
    const auto& settings=artbl::plot::histogramOptions();
    if(settings.enabled()&&!path.empty()&&path.back()!='['&&path.back()!=']'){
        TVirtualPad::TContext padContext;
        // Apply formatting to an independent canvas so later fits and saved calibration inputs are unchanged.
        auto output=std::unique_ptr<TCanvas>(static_cast<TCanvas*>(canvas.Clone((std::string(canvas.GetName())+"__histogram_output").c_str())));
        artbl::plot::applyHistogramOutput(*output,settings,path);
        artbl::plot::formatHistogramLegends(*output);
        artbl::plot::applyHistogramOutputRanges(*output,settings,path);
        output->Modified();output->Update();output->Print(path.c_str());
        artbl::plot::writeHistogramOutput(*output,destination,settings);
    }else{canvas.Modified();canvas.Update();canvas.Print(path.c_str());}
}
