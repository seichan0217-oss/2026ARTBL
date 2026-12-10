#include "HistogramLegend.h"
#include <TH1D.h>
#include <TH2D.h>
#include <TROOT.h>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <unistd.h>
using namespace artbl::plot;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
bool near(double a,double b){return std::abs(a-b)<1e-9*std::max({1.,std::abs(a),std::abs(b)});}
template<class F>void rejects(F f){bool failed=false;try{f();}catch(const std::exception&){failed=true;}require(failed,"invalid histogram option accepted");}
double total(const TH1& h){double result=0;for(int b=0;b<h.GetNcells();++b)result+=h.GetBinContent(b);return result;}
double variance(const TH1& h){double result=0;for(int b=0;b<h.GetNcells();++b)result+=std::pow(h.GetBinError(b),2);return result;}
int main(){
    gROOT->SetBatch(true);std::string pattern="/tmp/artbl-histogram-output.XXXXXX";require(mkdtemp(pattern.data()),"mkdtemp");const std::filesystem::path dir(pattern);
    try{
        std::vector<std::string> args{"1172","--hist-x-range=-10","40","--analysis","adc_baseline","--hist-bin-width","5","--hist-match","*ch1*"};
        const auto parsed=extractHistogramOptions(args);
        require(args==std::vector<std::string>({"1172","--analysis","adc_baseline"}),"common argument filter changed analysis arguments");
        require(parsed.xRange->min==-10&&parsed.xRange->max==40&&*parsed.binWidth==5&&parsed.match=="*ch1*","argument values changed");
        for(const auto& bad:std::vector<std::vector<std::string>>{{"--hist-bin-width","0"},{"--hist-bin-width","nan"},{"--hist-x-range","2","1"},{"--hist-x-range","1"},{"--hist-y-bin-width","-1"}})rejects([&]{auto values=bad;extractHistogramOptions(values);});
        TH1D data("data_ch1","Run 001172;ADC;Events / bin",7,-.5,6.5);data.SetDirectory(nullptr);data.Sumw2();
        for(int i=0;i<7;++i){data.Fill(i,i+1);}
        data.Fill(-100,2);data.Fill(100,3);
        data.GetXaxis()->SetRangeUser(.5,4.5);const auto originalSd=fullStdDev(data)[0];
        HistogramOptions options;options.binWidth=2;
        auto output=rebinnedOutputHistogram(data,options);
        require(output->GetNbinsX()==4&&near(output->GetBinWidth(1),2)&&near(output->GetXaxis()->GetXmax(),7.5),"final incomplete group not padded");
        require(near(output->GetBinContent(1),3)&&near(output->GetBinContent(2),7)&&near(output->GetBinContent(3),11)&&near(output->GetBinContent(4),7),"rebin lost counts");
        require(near(output->GetBinContent(0),2)&&near(output->GetBinContent(5),3)&&near(total(*output),total(data))&&near(variance(*output),variance(data)),"flow or variance lost");
        require(output->GetEntries()==data.GetEntries()&&near(fullStdDev(*output)[0],originalSd),"entries or full moments changed");
        require(data.GetNbinsX()==7&&data.GetXaxis()->GetFirst()==2,"input histogram changed");
        options.binWidth=1.5;rejects([&]{rebinnedOutputHistogram(data,options);});options.binWidth=.5;rejects([&]{rebinnedOutputHistogram(data,options);});
        TH2D plane("plane_ch2",";Time;ADC",5,0,5,3,0,3);plane.SetDirectory(nullptr);plane.Sumw2();
        for(int x=-1;x<7;++x)for(int y=-1;y<5;++y)plane.Fill(x+.1,y+.1,1+x*x+y*y);
        options.binWidth=2;options.yBinWidth=2;auto two=rebinnedOutputHistogram(plane,options);
        require(two->GetNbinsX()==3&&two->GetNbinsY()==2&&near(total(*two),total(plane))&&near(variance(*two),variance(plane))&&two->GetEntries()==plane.GetEntries(),"2D grouping lost counts/errors/entries");
        TH1D categories("hr_efficiency","",4,0,4);categories.SetDirectory(nullptr);categories.GetXaxis()->SetBinLabel(1,"ch0");categories.SetBinContent(1,93);
        auto categorical=rebinnedOutputHistogram(categories,options);require(categorical->GetNbinsX()==4&&categorical->GetBinContent(1)==93,"efficiencies added across channels");
        TProfile profile("profile","",4,0,4);profile.SetDirectory(nullptr);profile.Fill(.1,2);profile.Fill(.2,4);profile.Fill(1.1,9);
        options.yBinWidth.reset();auto profiled=rebinnedOutputHistogram(profile,options);require(dynamic_cast<TProfile*>(profiled.get())&&near(profiled->GetBinContent(1),5)&&profiled->GetEntries()==3,"profile means were added instead of pooled");
        TH1D rate("hr_rate_time_ch0",";Time;Rate [Hz]",4,0,4);rate.SetDirectory(nullptr);for(int i=1;i<=4;++i){rate.SetBinContent(i,i*10);rate.SetBinError(i,1);}
        auto rates=rebinnedOutputHistogram(rate,options);require(near(rates->GetBinContent(1),15)&&near(rates->GetBinContent(2),35)&&near(rates->GetBinError(1),std::sqrt(.5)),"rates were summed rather than averaged");
        TCanvas canvas("output_test","",900,650);data.Draw("E");TF1 gaussian("gaussian_test","gaus",-.5,6.5);gaussian.SetParameters(10,3,1);gaussian.SetChisquare(4);gaussian.SetNDF(2);gaussian.Draw("SAME");
        TLegend legend(.2,.7,.4,.9);legend.AddEntry(&data,"Selected events","l");legend.Draw();
        histogramOptions().binWidth=2;histogramOptions().xRange=HistogramRange{0,6};
        const auto beforeTotal=total(data),beforeVariance=variance(data),entries=data.GetEntries();
        saveHistogramCanvas(canvas,dir/"output.png");saveHistogramCanvas(canvas,dir/"output.pdf");
        require(data.GetNbinsX()==7&&total(data)==beforeTotal&&variance(data)==beforeVariance&&data.GetEntries()==entries&&gaussian.GetParameter(0)==10,"export changed fit/input histogram");
        require(std::filesystem::file_size(dir/"output.png")>0&&std::filesystem::file_size(dir/"output.pdf")>0,"image missing");
        {TFile file((dir/"output.hist.root").c_str());auto* saved=file.Get<TH1D>("histograms/data_ch1");auto* scene=file.Get<TCanvas>("canvas");
            require(saved&&scene&&saved->GetBinWidth(1)==2&&saved->GetEntries()==entries&&near(total(*saved),beforeTotal),"output ROOT differs from image binning");
            auto* curve=dynamic_cast<TGraph*>(scene->GetListOfPrimitives()->FindObject("gaussian_test__output_curve"));require(curve&&curve->GetN()>100,"rebinned fit curve missing");
            require(!scene->GetListOfPrimitives()->FindObject("gaussian_test"),"unscaled TF1 still drawn over scaled curve");
            for(int i=0;i<curve->GetN();i+=79){double x=0,y=0;curve->GetPoint(i,x,y);require(near(y,2*gaussian.Eval(x)),"fit curve count/bin scale wrong");}
        }
        auto* attached=new TF1("gaussian_attached","gaus",-.5,6.5);attached->SetParameters(8,3,1);data.GetListOfFunctions()->Add(attached);attached->Draw("SAME");
        saveHistogramCanvas(canvas,dir/"attached.root");
        {TFile file((dir/"attached.root").c_str());auto* scene=file.Get<TCanvas>("output_test");require(scene,"attached-fit ROOT canvas missing");auto* h=dynamic_cast<TH1*>(scene->GetListOfPrimitives()->FindObject("data_ch1"));require(h&&h->GetFunction("gaussian_attached")&&h->GetFunction("gaussian_attached")->GetParameter(0)==8,"attached fit metadata changed");}
        TCanvas grid("output_grid","",1000,500);grid.Divide(2,1);grid.cd(1);data.Draw("E");grid.cd(2);data.Draw("E");
        histogramOptions().yRange=HistogramRange{0,100};auto* current=gPad;
        saveHistogramCanvas(grid,dir/"grid.png");saveHistogramCanvas(grid,dir/"grid.pdf");require(gPad==current,"export changed active pad");
        {TFile file((dir/"grid.hist.root").c_str());for(const auto* key:{"histograms/pad_1/data_ch1","histograms/pad_2/data_ch1"}){auto* h=file.Get<TH1D>(key);require(h&&h->GetBinWidth(1)==2&&h->GetEntries()==entries&&h->GetMaximum()==100,"shared histogram/nested repeated export or Y range broken");}}
        histogramOptions()={};saveHistogramCanvas(canvas,dir/"default.png");require(!std::filesystem::exists(dir/"default.hist.root"),"default output changed");
        require(matchesHistogram(parsed,data,"output.pdf")&&!matchesHistogram(parsed,plane,"output.pdf"),"histogram name filter failed");
        std::filesystem::remove_all(dir);std::cout<<"Histogram options: parsing, weighted counts/errors/flow, moments, profiles, categories, rates, fit curve scaling, input preservation and image/ROOT output passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}
}
