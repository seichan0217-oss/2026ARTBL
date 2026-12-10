#include <TFile.h>
#include <TGraph2D.h>
#include <TGraph2DErrors.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include "../src/analysis/diagnostics/EfficiencyMapStatistics.h"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include <cmath>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
int main(int argc,char** argv){if(argc!=2)return 1;std::string name="/tmp/artbl-pair-map-test.XXXXXX";if(!mkdtemp(name.data()))return 1;const fs::path dir(name);
 try{
  {std::ofstream pos(dir/"positions.tsv");pos<<"run\tx\ty\tstatus\n1052\t-25\t30\tuse\n1053\t-25\t30\tuse\n1172\t0\t0\tuse\n";}
  const int runs[]{1052,1053,1172},denominators[]{20,10,10};const double first[]{10.25,5.5,9.25},second[]{8.75,1.5,7.25};
  for(int i=0;i<3;++i){std::ostringstream rid;rid<<std::setw(6)<<std::setfill('0')<<runs[i];const auto path=dir/rid.str()/"adc_baseline_pair_sums";fs::create_directories(path);std::ofstream data(path/"efficiency.tsv");data<<"board\tchannel\tmatched_events\treference_events\tefficiency_percent\n"<<std::setprecision(17);data<<"ac\t1\t"<<first[i]<<'\t'<<denominators[i]<<'\t'<<100*first[i]/denominators[i]<<'\n';data<<"ac\t2\t"<<second[i]<<'\t'<<denominators[i]<<'\t'<<100*second[i]/denominators[i]<<'\n';}
  // Analytic fixtures: the same finite-statistics pedestal is reused across runs.
  const int activeFirst[]{12,6,10},activeSecond[]{10,2,8};
  const double alphaError[]{.02,.03,0};
  for(int i=0;i<3;++i) {
    std::ostringstream rid;rid<<std::setw(6)<<std::setfill('0')<<runs[i];
    TFile root((dir/rid.str()/"adc_baseline_pair_sums/adc_baseline_pair_sums.root").c_str(),"CREATE");
    TParameter<Long64_t>("physics_events",denominators[i]).Write();
    TNamed("pedestal_root","same-frozen-pedestal.root").Write();
    for(unsigned ch:{1,2,5,6})TParameter<double>(("pedestal_peak_ch"+std::to_string(ch)).c_str(),0).Write();
    for(int detector=0;detector<2;++detector) {
      const std::string tag=detector==0?"_ch1_ch2":"_ch5_ch6";
      const int active=detector==0?activeFirst[i]:activeSecond[i];
      const double remaining=detector==0?first[i]:second[i],alpha=(active-remaining)/7;
      TParameter<double>(("alpha"+tag).c_str(),alpha).Write();
      TParameter<double>(("alpha_error"+tag).c_str(),alphaError[i]).Write();
      TParameter<double>(("scale_C"+tag).c_str(),1).Write();
      TH1D beam(("H_beam"+tag).c_str(),"",2,0,4),ped(("H_ped"+tag).c_str(),"",2,0,4),clipped(("H_signal_clipped"+tag).c_str(),"",2,0,4);
      beam.Sumw2();ped.Sumw2();
      for(int n=0;n<active;++n)beam.Fill(1);
      for(int n=0;n<7;++n)ped.Fill(1);
      for(int n=0;n<20;++n)ped.Fill(3);
      clipped.SetBinContent(1,remaining);clipped.SetEntries(remaining);
      beam.Write();ped.Write();clipped.Write();
    }
    root.Close();
  }
  const auto pid=fork();require(pid>=0,"fork");if(!pid){execl(argv[1],argv[1],(dir/"positions.tsv").c_str(),"--input-dir",dir.c_str(),"--efficiency-subdir","adc_baseline_pair_sums","--output-dir",(dir/"map").c_str(),"--series","ac:1","--series","ac:2",nullptr);_exit(127);}int status;waitpid(pid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"fractional-entry map generation failed");
  std::ifstream table(dir/"map/efficiency_map.tsv");std::string line;std::getline(table,line);int rows=0;
  while(std::getline(table,line)){std::istringstream fields(line);double x,y,numerator,percent;std::string board,runlist;int channel,denominator;fields>>x>>y>>board>>channel>>numerator>>denominator>>percent>>runlist;require(bool(fields),"invalid map table");if(x==-25&&y==30){require(denominator==30&&runlist=="1052,1053","repeated-position denominators not summed");require(std::abs(numerator-(channel==1?15.75:10.25))<1e-12,"fractional entries truncated");require(std::abs(percent-100*numerator/30)<1e-10,"efficiency is average of percentages instead of ratio of sums");}++rows;}
  require(rows==4,"map did not contain both AC detectors and both positions");TFile root((dir/"map/efficiency_map.root").c_str());for(const auto* detector:{"ac_1st","ac_2nd"}){auto* graph=root.Get<TGraph2D>((std::string("efficiency_")+detector).c_str());require(graph&&graph->GetN()==2,"ROOT map missing positions");require(fs::file_size(dir/"map"/(std::string("efficiency_")+detector+".pdf"))>0,"map PDF missing");}root.Close();
  efficiency_map::Statistics binomial;binomial.activeBeam=7;
  require(std::abs(binomial.percentError(7,10)-100*std::sqrt(.7*.3/10))<1e-12,"no-subtraction case is not binomial");
  const auto statPid=fork();require(statPid>=0,"stat fork");
  if(!statPid){execl(argv[1],argv[1],(dir/"positions.tsv").c_str(),"--input-dir",dir.c_str(),"--efficiency-subdir","adc_baseline_pair_sums","--output-dir",(dir/"map_errors").c_str(),"--series","ac:1","--series","ac:2","--stat-errors","--hist-x-range","-4","4","--hist-y-range","-4","4",nullptr);_exit(127);}
  waitpid(statPid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)==0,"statistical map generation failed");
  TFile statistical((dir/"map_errors/efficiency_map.root").c_str());
  require(statistical.Get<TNamed>("statistical_error_definition"),"statistical model metadata missing");
  for(int detector=0;detector<2;++detector) {
    const std::string stem=detector==0?"efficiency_ac_1st":"efficiency_ac_2nd";
    auto* graph=statistical.Get<TGraph2DErrors>(stem.c_str());require(graph&&graph->GetN()==2,"missing ROOT efficiency errors");
    for(const auto* axis:{"x","y"})for(const auto* bound:{"min","max"}) {
      auto* range=statistical.Get<TParameter<double>>((stem+"_"+axis+"_"+bound+"_cm").c_str());
      require(range&&range->GetVal()==(std::string(bound)=="min"?-4:4),"fixed map axes were expanded");
    }
    for(int point=0;point<graph->GetN();++point) {
      const bool combined=graph->GetX()[point]==-25;
      const double remaining=combined?(detector==0?15.75:10.25):(detector==0?9.25:7.25);
      const double active=combined?(detector==0?18:12):(detector==0?10:8);
      const double denominator=combined?30:10,p=remaining/denominator;
      const double alphaSum=(active-remaining)/7;
      const double pedestalVariance=7*alphaSum*alphaSum; // Includes shared-template covariance.
      const double normalizationVariance=combined?49*(.02*.02+.03*.03):0;
      const double expected=100*std::sqrt(active*std::pow(1-p,2)+(denominator-active)*p*p+pedestalVariance+normalizationVariance)/denominator;
      require(std::abs(graph->GetEZ()[point]-expected)<1e-10,"statistical error differs from analytic covariance propagation");
    }
  }
  statistical.Close();
  std::ifstream errorTable(dir/"map_errors/statistical_errors.tsv");std::getline(errorTable,line);int errorRows=0;while(std::getline(errorTable,line))++errorRows;require(errorRows==4,"error table rows missing");
  fs::rename(dir/"001052/adc_baseline_pair_sums/adc_baseline_pair_sums.root",dir/"missing.root");
  const auto badPid=fork();require(badPid>=0,"bad fork");
  if(!badPid){execl(argv[1],argv[1],(dir/"positions.tsv").c_str(),"--input-dir",dir.c_str(),"--efficiency-subdir","adc_baseline_pair_sums","--output-dir",(dir/"missing_errors").c_str(),"--stat-errors",nullptr);_exit(127);}
  waitpid(badPid,&status,0);require(WIFEXITED(status)&&WEXITSTATUS(status)!=0,"missing statistical ROOT silently accepted");
  fs::remove_all(dir);std::cout<<"Fractional residual Entries, complete physical denominators, duplicate-position aggregation both AC maps, shared-template statistical errors and fixed axes passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}
}
