#pragma once
#include "HistogramOptions.h"
#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TF1.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TNamed.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <fnmatch.h>
#include <filesystem>
#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>

namespace artbl::plot {
inline bool matchesHistogram(const HistogramOptions& options,const TH1& histogram,const std::string& path){
    return options.match.empty()||fnmatch(options.match.c_str(),histogram.GetName(),0)==0||fnmatch(options.match.c_str(),path.c_str(),0)==0;
}
inline int outputBinGroup(const TAxis& axis,const std::optional<double>& width,const TH1& h,const char* direction){
    if(!width)return 1;
    const double original=axis.GetBinWidth(1),multiple=*width/original;
    if(!std::isfinite(multiple)||multiple<1-1e-9||multiple>std::numeric_limits<int>::max()||std::abs(multiple-std::round(multiple))>1e-8*std::max(1.,multiple))
        throw std::runtime_error(std::string(h.GetName())+": output "+direction+" bin width "+std::to_string(*width)+" must be an integer multiple of stored width "+std::to_string(original)+"; use --hist-match to select compatible histograms");
    for(int b=1;b<=axis.GetNbins();++b)if(std::abs(axis.GetBinWidth(b)-original)>1e-8*std::abs(original))
        throw std::runtime_error(std::string(h.GetName())+": output rebinning requires uniform source bins");
    return static_cast<int>(std::round(multiple));
}
inline bool categoricalHistogram(const TH1& h){
    for(int b=1;b<=h.GetNbinsX();++b)if(*h.GetXaxis()->GetBinLabel(b))return true;
    const std::string name=h.GetName(),axis=h.GetXaxis()->GetTitle();
    return name.find("efficiency")!=std::string::npos||name.find("matched_events")!=std::string::npos||name.find("_rate_mean")!=std::string::npos||axis.find("Physical channel")!=std::string::npos;
}
// Rebin only complete existing bins: no interpolation and no fractional event assignment.
// A final short source group gets a full-width, zero-padded output bin; original flow stays flow.
inline std::unique_ptr<TH1> rebinnedOutputHistogram(const TH1& source,const HistogramOptions& options){
    auto h=std::unique_ptr<TH1>(static_cast<TH1*>(source.Clone()));h->SetDirectory(nullptr);
    if(auto* palette=h->GetListOfFunctions()->FindObject("palette")){h->GetListOfFunctions()->Remove(palette);delete palette;}
    const bool category=categoricalHistogram(source);
    const int gx=category?1:outputBinGroup(*source.GetXaxis(),options.binWidth,source,"X");
    const int gy=source.GetDimension()>1&&!category?outputBinGroup(*source.GetYaxis(),options.yBinWidth,source,"Y"):1;
    if(category&&(options.binWidth||options.yBinWidth)){
        static std::set<std::string> reported;
        if(reported.insert(source.GetName()).second)std::cerr<<"Histogram output: keep category/channel bins for "<<source.GetName()<<'\n';
    }
    if(gx==1&&gy==1)return h;
    if(dynamic_cast<const TProfile2D*>(&source)||dynamic_cast<const TProfile3D*>(&source))
        throw std::runtime_error(std::string(source.GetName())+": multidimensional profiles need an analysis-specific rebinning setting");
    if(auto* profile=dynamic_cast<TProfile*>(h.get())){
        // ROOT pools per-bin sums, weights and errors, rather than summing means.
        if(profile->GetNbinsX()%gx)throw std::runtime_error(std::string(source.GetName())+": profile X bin count must be divisible by the rebin group");
        profile->Rebin(gx);return h;
    }
    const int dim=source.GetDimension(),nx=(source.GetNbinsX()-1)/gx+1,ny=dim>1?(source.GetNbinsY()-1)/gy+1:1,nz=dim>2?source.GetNbinsZ():1;
    const double low=source.GetXaxis()->GetXmin(),high=low+double(nx)*gx*source.GetXaxis()->GetBinWidth(1);
    const double yl=source.GetYaxis()->GetXmin(),yh=yl+double(ny)*gy*source.GetYaxis()->GetBinWidth(1);
    const bool zoomX=source.GetXaxis()->TestBit(TAxis::kAxisRange),zoomY=source.GetYaxis()->TestBit(TAxis::kAxisRange);
    const double zoomLow=source.GetXaxis()->GetBinLowEdge(source.GetXaxis()->GetFirst()),zoomHigh=source.GetXaxis()->GetBinUpEdge(source.GetXaxis()->GetLast());
    const double zoomYLow=source.GetYaxis()->GetBinLowEdge(source.GetYaxis()->GetFirst()),zoomYHigh=source.GetYaxis()->GetBinUpEdge(source.GetYaxis()->GetLast());
    for(auto* axis:{h->GetXaxis(),h->GetYaxis(),h->GetZaxis()})axis->SetRange(0,0);
    double stats[13]{};h->GetStats(stats);
    const auto xTitle=std::string(source.GetXaxis()->GetTitle()),yTitle=std::string(source.GetYaxis()->GetTitle()),zTitle=std::string(source.GetZaxis()->GetTitle());
    if(dim==1)h->SetBins(nx,low,high);
    else if(dim==2)h->SetBins(nx,low,high,ny,yl,yh);
    else h->SetBins(nx,low,high,ny,yl,yh,nz,source.GetZaxis()->GetXmin(),source.GetZaxis()->GetXmax());
    h->Reset("ICES");if(!h->GetSumw2N())h->Sumw2();
    std::vector<double> contents(h->GetNcells(),0),variances(h->GetNcells(),0),weights(h->GetNcells(),0);
    const auto grouped=[](int b,int count,int group,int output){return b==0?0:b==count+1?output+1:(b-1)/group+1;};
    const std::string name=source.GetName();const bool rate=dim==1&&name.find("_rate_time_ch")!=std::string::npos;
    for(int bin=0;bin<source.GetNcells();++bin){
        int x=0,y=0,z=0;source.GetBinXYZ(bin,x,y,z);
        const int target=h->GetBin(grouped(x,source.GetNbinsX(),gx,nx),dim>1?grouped(y,source.GetNbinsY(),gy,ny):0,dim>2?z:0);
        contents[target]+=source.GetBinContent(bin);variances[target]+=std::pow(source.GetBinError(bin),2);weights[target]+=1;
    }
    for(int bin=0;bin<h->GetNcells();++bin){const double divisor=rate?std::max(1.,weights[bin]):1;h->SetBinContent(bin,contents[bin]/divisor);h->SetBinError(bin,std::sqrt(variances[bin])/divisor);}
    h->PutStats(stats);h->SetEntries(source.GetEntries());
    h->GetXaxis()->SetTitle(xTitle.c_str());h->GetYaxis()->SetTitle(yTitle.c_str());h->GetZaxis()->SetTitle(zTitle.c_str());
    if(zoomX)h->GetXaxis()->SetRangeUser(zoomLow,zoomHigh);
    if(dim>1&&zoomY)h->GetYaxis()->SetRangeUser(zoomYLow,zoomYHigh);
    // Reset a previously imposed Y maximum: count/bin rises with the new width.
    h->SetMaximum(-1111);
    return h;
}
inline void outputDisplayRange(TH1& h,const HistogramOptions& options){
    if(options.xRange)h.GetXaxis()->SetRangeUser(options.xRange->min,options.xRange->max);
    if(options.yRange){
        if(h.GetDimension()>1)h.GetYaxis()->SetRangeUser(options.yRange->min,options.yRange->max);
        else{h.SetMinimum(options.yRange->min);h.SetMaximum(options.yRange->max);}
    }
}
struct RetiredHistogramOutput {
    std::set<TH1*> histograms;std::set<TF1*> standaloneFits;
    ~RetiredHistogramOutput(){for(auto* f:standaloneFits)delete f;for(auto* h:histograms)delete h;}
};
inline void applyHistogramOutput(TVirtualPad& pad,const HistogramOptions& options,const std::string& path,RetiredHistogramOutput* deferred=nullptr){
    RetiredHistogramOutput local;if(!deferred)deferred=&local;
    auto* list=pad.GetListOfPrimitives();if(!list)return;
    std::vector<TVirtualPad*> children;std::vector<TH1*> spectra;std::vector<TF1*> functions;
    TIter next(list);while(auto* object=next()){
        if(auto* child=dynamic_cast<TVirtualPad*>(object))children.push_back(child);
        else if(auto* h=dynamic_cast<TH1*>(object))spectra.push_back(h);
        else if(auto* f=dynamic_cast<TF1*>(object))functions.push_back(f);
    }
    for(auto* child:children)applyHistogramOutput(*child,options,path,deferred);
    double countFactor=1;bool hasCountFactor=false;
    std::map<TObject*,TObject*> replacements;
    for(auto* old:spectra){
        if(!matchesHistogram(options,*old,path))continue;
        if(std::string(old->GetName())=="hframe"){outputDisplayRange(*old,options);continue;}
        auto output=rebinnedOutputHistogram(*old,options);
        auto* replacement=output.release();replacement->SetBit(TObject::kCanDelete);
        replacements[old]=replacement;
        TIter oldFunctions(old->GetListOfFunctions());while(auto* object=oldFunctions())if(auto* fit=dynamic_cast<TF1*>(object)){
            if(auto* copied=replacement->GetFunction(fit->GetName()))replacements[fit]=copied;
        }
        const double factor=replacement->GetXaxis()->GetBinWidth(1)/old->GetXaxis()->GetBinWidth(1);
        if(old->GetDimension()==1&&!dynamic_cast<TProfile*>(old)&&factor!=1){
            if(hasCountFactor&&std::abs(factor-countFactor)>1e-9)throw std::runtime_error("Overlaid histograms must share the same original bin width when displaying fits");
            countFactor=factor;hasCountFactor=true;
            // Preserve fit metadata/parameters, but draw bin-count curves with the new scale.
            TIter fit(replacement->GetListOfFunctions());while(auto* object=fit())if(auto* f=dynamic_cast<TF1*>(object)){f->SetBit(TF1::kNotDraw);functions.push_back(f);}
        }
        outputDisplayRange(*replacement,options);
        if(replacement->GetDimension()==1&&factor!=1&&!dynamic_cast<TProfile*>(replacement))
            replacement->SetMaximum(std::max(1.,replacement->GetMaximum()*(pad.GetLogy()?2.:1.2)));
        for(auto* link=list->FirstLink();link;link=link->Next())if(link->GetObject()==old){link->SetObject(replacement);break;}
    }
    // A ROOT fit may be both attached to a histogram and drawn as a pad primitive.
    // Move all aliases to the replacement before destroying the copied source histogram.
    for(auto* link=list->FirstLink();link;link=link->Next())if(replacements.count(link->GetObject()))link->SetObject(replacements.at(link->GetObject()));
    for(auto*& function:functions)if(replacements.count(function))function=static_cast<TF1*>(replacements.at(function));
    // Repair legend pointers before old copied histograms are destroyed.
    TIter item(list);while(auto* object=item())if(auto* legend=dynamic_cast<TLegend*>(object)){
        TIter entry(legend->GetListOfPrimitives());while(auto* row=entry())if(auto* e=dynamic_cast<TLegendEntry*>(row))if(replacements.count(e->GetObject()))e->SetObject(replacements.at(e->GetObject()));
    }
    if(hasCountFactor){
        TH1* anchor=nullptr;
        for(auto* old:spectra)if(replacements.count(old)){auto* h=static_cast<TH1*>(replacements.at(old));if(h->GetDimension()==1&&!dynamic_cast<TProfile*>(h)){anchor=h;break;}}
        std::set<TF1*> done;double curvePeak=0;
        std::vector<TF1*> detached;
        for(auto* f:functions)if(done.insert(f).second){
            // 1D spectrum models return counts per original bin; parameters and fit statistics stay original.
            f->SetBit(TF1::kNotDraw);
            // TF1::kNotDraw only suppresses attached functions, not direct pad primitives.
            // Keep a non-drawn metadata copy on the histogram for the legend/ROOT file.
            if(list->FindObject(f)){
                list->Remove(f);
                bool attached=false;
                for(auto* old:spectra)if(replacements.count(old))if(static_cast<TH1*>(replacements.at(old))->GetListOfFunctions()->FindObject(f)==f)attached=true;
                if(anchor&&!attached){
                    auto* metadata=static_cast<TF1*>(f->Clone());metadata->SetBit(TF1::kNotDraw);metadata->ResetBit(TObject::kCanDelete);
                    anchor->GetListOfFunctions()->Add(metadata);replacements[f]=metadata;detached.push_back(f);
                }
            }
            auto* graph=new TGraph;graph->SetName((std::string(f->GetName())+"__output_curve").c_str());graph->SetBit(TObject::kCanDelete);
            graph->SetLineColor(f->GetLineColor());graph->SetLineWidth(f->GetLineWidth());graph->SetLineStyle(f->GetLineStyle());
            const int n=std::max(1000,f->GetNpx());
            for(int i=0;i<=n;++i){const double x=f->GetXmin()+(f->GetXmax()-f->GetXmin())*i/n;const double y=countFactor*f->Eval(x);if(std::isfinite(y)){graph->SetPoint(graph->GetN(),x,y);curvePeak=std::max(curvePeak,y);}}
            list->Add(graph,"L SAME");
        }
        if(anchor)anchor->SetMaximum(std::max(anchor->GetMaximum(),curvePeak*1.8));
        TIter legends(list);while(auto* object=legends())if(auto* legend=dynamic_cast<TLegend*>(object)){
            TIter entry(legend->GetListOfPrimitives());while(auto* row=entry())if(auto* e=dynamic_cast<TLegendEntry*>(row))if(replacements.count(e->GetObject()))e->SetObject(replacements.at(e->GetObject()));
        }
        for(auto* f:detached)if(f->TestBit(TObject::kCanDelete))deferred->standaloneFits.insert(f);
    }
    for(auto* old:spectra)if(replacements.count(old)&&old->TestBit(TObject::kCanDelete))deferred->histograms.insert(old);
    pad.Modified();
}
inline void applyHistogramOutputRanges(TVirtualPad& pad,const HistogramOptions& options,const std::string& path){
    TIter next(pad.GetListOfPrimitives());while(auto* object=next()){
        if(auto* child=dynamic_cast<TVirtualPad*>(object))applyHistogramOutputRanges(*child,options,path);
        else if(auto* h=dynamic_cast<TH1*>(object))if(matchesHistogram(options,*h,path))outputDisplayRange(*h,options);
    }
}
inline void writeOutputHistograms(TDirectory& directory,TVirtualPad& pad){
    TIter it(pad.GetListOfPrimitives());int index=0;
    while(auto* object=it()){
        if(auto* child=dynamic_cast<TVirtualPad*>(object)){const auto name="pad_"+std::to_string(++index);auto* sub=directory.GetDirectory(name.c_str());if(!sub)sub=directory.mkdir(name.c_str());if(!sub)throw std::runtime_error("Cannot create output ROOT pad directory");writeOutputHistograms(*sub,*child);}
        else if(auto* h=dynamic_cast<TH1*>(object)){TDirectory::TContext context(&directory);if(h->Write()<=0)throw std::runtime_error("Cannot save output histogram");}
    }
}
inline void writeHistogramOutput(TCanvas& canvas,std::filesystem::path destination,const HistogramOptions& options){
    if(destination.extension()==".root")return; // The requested ROOT canvas already contains these histograms.
    destination.replace_extension(".hist.root");
    static std::set<std::string> exported;
    const bool append=exported.count(destination.string())&&std::filesystem::exists(destination);
    TDirectory::TContext context;TFile root(destination.c_str(),append?"UPDATE":"RECREATE");
    if(root.IsZombie())throw std::runtime_error("Cannot create histogram output ROOT: "+destination.string());
    auto* histograms=root.GetDirectory("histograms");if(!histograms)histograms=root.mkdir("histograms");writeOutputHistograms(*histograms,canvas);root.cd();
    if(canvas.Write("canvas")<=0)throw std::runtime_error("Cannot save output canvas");
    TNamed definition("histogram_output_definition","Display-only rebin: sum complete source bins/variances; preserve entries, source moments and flow bins; zero-pad final group; profiles pool weights; rates average; category bins retained; original fit parameters/results unchanged; 1D count curves scaled by bin-width ratio");definition.Write();
    std::ostringstream arguments;for(const auto& arg:options.arguments())arguments<<arg<<' ';TNamed settings("histogram_output_arguments",arguments.str().c_str());settings.Write();
    root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("Cannot write histogram output ROOT");
    exported.insert(destination.string());
}
} // namespace artbl::plot
