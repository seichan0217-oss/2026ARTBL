#include "HistogramLegend.h"
#include <TH2D.h>
#include <TFile.h>
#include <TROOT.h>
#include <TLatex.h>
#include <TPaveText.h>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <unistd.h>
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
std::vector<std::string> labels(TVirtualPad& pad){
 auto* legend=dynamic_cast<TLegend*>(pad.GetListOfPrimitives()->FindObject(artbl::plot::legendName));require(legend,"summary legend missing");std::vector<std::string> result;TIter it(legend->GetListOfPrimitives());while(auto* object=it())if(auto* entry=dynamic_cast<TLegendEntry*>(object))result.push_back(entry->GetLabel());return result;
}
bool has(const std::vector<std::string>& lines,const std::string& text){return std::any_of(lines.begin(),lines.end(),[&](const auto& line){return line.find(text)!=std::string::npos;});}
int main(){gROOT->SetBatch(true);std::string name="/tmp/artbl-histogram-legend.XXXXXX";if(!mkdtemp(name.data()))return 1;const std::filesystem::path dir(name);
 try{
  TCanvas canvas("legend_test","",1200,600);canvas.Divide(2,1);
  TH1D data("data_ch1","",5,-.5,4.5);data.SetDirectory(nullptr);for(int i=0;i<5;++i)data.Fill(i);data.Fill(-10);data.Fill(10);
  const auto full=std::sqrt(2.);data.GetXaxis()->SetRangeUser(.5,1.5);const auto first=data.GetXaxis()->GetFirst(),last=data.GetXaxis()->GetLast();
  canvas.cd(1);data.Draw("E");TF1 gaussian("gaussian_ch1","gaus",-.5,4.5);gaussian.SetParameters(100,0,2);gaussian.FixParameter(1,0);gaussian.SetParError(0,1);gaussian.SetParError(2,.2);gaussian.SetChisquare(12);gaussian.SetNDF(3);gaussian.Draw("SAME");
  TLegend old(.2,.7,.5,.9);old.AddEntry(&data,"Source channel","l");old.Draw();
  canvas.cd(2);TH2D two("data_ch2","",10,0,10,10,0,10);two.SetDirectory(nullptr);two.Fill(1,1);two.Fill(3,5);artbl::plot::setHistogramEventCount(two,1);two.Draw("COLZ");two.GetXaxis()->SetRangeUser(0,2);
  auto* previous=gPad;artbl::plot::formatHistogramLegends(canvas);require(gPad==previous,"formatting changed active pad");
  auto one=labels(*canvas.GetPad(1)),both=labels(*canvas.GetPad(2));
  require(has(one,"Entries = 7")&&has(one,"StdDev = 1.414"),"entries/stddev use zoomed bins or lost overflow entries");
  require(has(one,"Gaussian fit")&&has(one,"Constant = 100")&&has(one,"Mean = 0 (fixed)")&&has(one,"Sigma (fit) = 2 #pm 0.2")&&has(one,"#chi^{2}/NDF = 12 / 3 = 4"),"fit parameters/errors/fixed value or chi2 ratio missing");
  require(has(both,"Events = 1")&&has(both,"Entries = 2")&&has(both,"StdDev X = 1")&&has(both,"StdDev Y = 2"),"2D moments wrong");
  require(data.GetXaxis()->TestBit(TAxis::kAxisRange)&&data.GetXaxis()->GetFirst()==first&&data.GetXaxis()->GetLast()==last,"axis zoom changed");
  require(data.GetEntries()==7&&std::abs(artbl::plot::fullStdDev(data)[0]-full)<1e-12,"histogram statistics changed");
  artbl::plot::formatHistogramLegends(canvas);
  int count=0;TIter it(canvas.GetPad(1)->GetListOfPrimitives());while(auto* object=it())if(std::string(object->GetName())==artbl::plot::legendName)++count;require(count==1,"repeated saves duplicate the legend");
  canvas.Modified();canvas.Update();
  auto* legend=dynamic_cast<TLegend*>(canvas.GetPad(1)->GetListOfPrimitives()->FindObject(artbl::plot::legendName));require(legend->GetX1NDC()>.5&&legend->GetY2NDC()>.7,"legend not in upper-right corner");
  require(std::string(legend->GetOption()).find("NDC")!=std::string::npos,"legend relies on ROOT automatic placement");
  saveHistogramCanvas(canvas,dir/"legend.png");saveHistogramCanvas(canvas,dir/"legend.pdf");saveHistogramCanvas(canvas,dir/"legend.root");
  require(std::filesystem::file_size(dir/"legend.png")>0&&std::filesystem::file_size(dir/"legend.pdf")>0,"export empty");
  {TFile f((dir/"legend.root").c_str());auto* saved=f.Get<TCanvas>("legend_test");require(saved&&has(labels(*saved->GetPad(1)),"#chi^{2}/NDF = 12 / 3 = 4"),"ROOT canvas lost legend");}
  canvas.cd(1);artbl::plot::markSignedBinDifference(data);artbl::plot::formatHistogramLegends(canvas);
  require(has(labels(*canvas.GetPad(1)),"StdDev = n/a (signed)"),"signed bin difference has misleading probability-distribution StdDev");
  artbl::plot::setHistogramFitSummary(two,"Empirical template fit\nScale = 0.03 #pm 0.001\n#chi^{2}/NDF = 20 / 10 = 2");
  artbl::plot::formatHistogramLegends(canvas);auto empirical=labels(*canvas.GetPad(2));
  require(has(empirical,"Empirical template fit")&&has(empirical,"Scale = 0.03")&&has(empirical,"20 / 10 = 2"),"histogram-template fit summary missing");
  artbl::plot::formatHistogramLegends(canvas);require(has(labels(*canvas.GetPad(2)),"Empirical template fit"),"template summary lost on repeated save");
  // All saved histograms omit top-margin notes, preserving titles, axes and statistics.
  TCanvas headers("header_test","",1000,700);headers.Divide(1,1);
  headers.cd();TLatex header;header.SetNDC();
  header.DrawLatex(.12,.97,"Run 001172")->SetName(artbl::plot::plotTitleName);
  header.DrawLatex(.12,.93,"Physics events; sample range")->SetName("parent_note");
  auto* panel=headers.cd(1);panel->SetTopMargin(.18);panel->SetLogy();
  TH1D spectrum("header_spectrum","Run 001172, ADC ch1;ADC;Entries",10,0,10);
  spectrum.SetDirectory(nullptr);spectrum.Fill(2);spectrum.Fill(3);spectrum.SetMinimum(.1);spectrum.SetMaximum(100);spectrum.Draw("E");
  TLatex note;note.SetNDC();note.DrawLatex(.14,.92,"Physics events; samples [18, 28]")->SetName("ndc_note");
  note.DrawLatex(.14,.70,"in-frame annotation")->SetName("inside_note");
  // A non-owned, stack-allocated pave must only be detached from the pad.
  TPaveText pave(.14,.85,.65,.89,"NDC");pave.SetName("pave_note");pave.AddText("baseline first five samples");pave.Draw();
  headers.Modified();headers.Update();
  TLatex user;user.DrawLatex(1,panel->PadtoY(panel->GetY1()+.90*(panel->GetY2()-panel->GetY1())) ,"user-coordinate margin note")->SetName("user_note");
  const double entriesBefore=spectrum.GetEntries(),integralBefore=spectrum.Integral();
  saveHistogramCanvas(headers,dir/"headers.root");saveHistogramCanvas(headers,dir/"headers.png");saveHistogramCanvas(headers,dir/"headers.pdf");
  require(!headers.GetListOfPrimitives()->FindObject("parent_note"),"canvas-wide supplemental text retained");
  require(headers.GetListOfPrimitives()->FindObject(artbl::plot::plotTitleName),"Run heading removed");
  for(const auto* name:{"ndc_note","user_note","pave_note"})require(!panel->GetListOfPrimitives()->FindObject(name),"top-margin note retained");
  require(panel->GetListOfPrimitives()->FindObject("inside_note")&&panel->GetListOfPrimitives()->FindObject("title"),"in-frame annotation or ROOT title removed");
  require(std::string(pave.GetName())=="pave_note","non-owned text was destroyed");
  require(spectrum.GetEntries()==entriesBefore&&spectrum.Integral()==integralBefore,"removing notes changed histogram data");
  require(has(labels(*panel),"Entries = 2"),"statistics legend removed with margin notes");
  {TFile f((dir/"headers.root").c_str());auto* saved=f.Get<TCanvas>("header_test");require(saved&&saved->GetListOfPrimitives()->FindObject(artbl::plot::plotTitleName)&&!saved->GetPad(1)->GetListOfPrimitives()->FindObject("ndc_note"),"exported ROOT canvas has wrong header");}
  TCanvas empty("empty_header_test","",600,400);TLatex emptyText;emptyText.SetNDC();emptyText.DrawLatex(.1,.95,"No valid events")->SetName("empty_message");
  empty.Update();artbl::plot::removeHistogramHeaderNotes(empty);
  require(empty.GetListOfPrimitives()->FindObject("empty_message"),"empty-plot message removed");
  std::filesystem::remove_all(dir);std::cout<<"Histogram legend: full moments, zoom preservation, all fit parameters, fixed zero, chi2/NDF, nested pads, header cleanup, title/annotation preservation, ownership, idempotence and ROOT/PNG/PDF exports passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}
}
