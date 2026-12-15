#include <TFile.h>
#include <TF1.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs=std::filesystem;
namespace {
void require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
template<class T>T get(TFile& file,const std::string& key){auto* value=file.Get<TParameter<T>>(key.c_str());require(value,"missing "+key);return value->GetVal();}
std::string named(TFile& file,const char* key){auto* value=file.Get<TNamed>(key);require(value,std::string("missing ")+key);return value->GetTitle();}
bool near(double a,double b){return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<1e-7;}
std::string runId(unsigned run){std::ostringstream out;out<<std::setw(6)<<std::setfill('0')<<run;return out.str();}
struct Position{unsigned run;double x,y;};
std::vector<Position> positions(const fs::path& path){std::ifstream input(path);require(bool(input),"missing positions");std::vector<Position> result;std::set<unsigned> seen;std::string line;while(std::getline(input,line)){if(line.empty()||line.front()=='#'||line.rfind("run\t",0)==0)continue;Position p{};std::string status;std::istringstream row(line);row>>p.run>>p.x>>p.y>>status;require(bool(row)&&status=="use"&&seen.insert(p.run).second,"bad/duplicate scan position");result.push_back(p);}require(!result.empty(),"empty scan");return result;}
struct Reference{
 TFile file;std::array<unsigned,4> channels{1,2,5,6};std::array<std::string,2> tags{"_ch1_ch2","_ch5_ch6"};std::array<double,4> pedestal{};std::array<double,2> scale{};std::array<std::vector<double>,2> sums;
 explicit Reference(const fs::path& path):file(path.c_str(),"READ"){
  require(!file.IsZombie(),"cannot open fixed reference");
  for(unsigned i=0;i<4;++i)pedestal[i]=get<double>(file,"pedestal_peak_ch"+std::to_string(channels[i]));
  for(unsigned i=0;i<2;++i)scale[i]=get<double>(file,"scale_C"+tags[i]);
  auto* tree=file.Get<TTree>("adc_baseline_pair_values");require(tree,"missing fixed pedestal audit values");TTreeReader reader(tree);TTreeReaderValue<Int_t> kind(reader,"input_kind");TTreeReaderValue<UInt_t> first(reader,"first_ch"),second(reader,"second_ch");TTreeReaderValue<Double_t> q1(reader,"Q1"),q2(reader,"Q2");
  while(reader.Next())if(*kind==1){unsigned pair=*first==1&&*second==2?0:*first==5&&*second==6?1:2;require(pair<2,"unexpected fixed AC pair");sums[pair].push_back((*q1-pedestal[2*pair])+scale[pair]*(*q2-pedestal[2*pair+1]));}
  require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd&&!sums[0].empty()&&!sums[1].empty(),"cannot read fixed pedestal values");
 }
};
struct Counts{double remaining=0,alpha=0,paired=0;};
std::array<Counts,2> audit(const fs::path& scan,const Position& p,Reference& reference,Long64_t& denominator){
 const auto dir=scan/runId(p.run);TFile events((dir/"events/physics/events.root").c_str(),"READ"),baseline((dir/"adc_baseline/adc_baseline.root").c_str(),"READ"),result((dir/"adc_baseline_pair_sums/adc_baseline_pair_sums.root").c_str(),"READ");
 require(!events.IsZombie()&&!baseline.IsZombie()&&!result.IsZombie(),"missing run input/output ROOT");auto* eventTree=events.Get<TTree>("events");auto* config=events.Get<TTree>("build_config");require(eventTree&&config,"missing physical events/config");
 {TTreeReader reader(config);TTreeReaderValue<std::string> mode(reader,"event_selection");TTreeReaderValue<Long64_t> window(reader,"coincidence_window_ns"),veto(reader,"mcppmt_veto_ns");TTreeReaderValue<Bool_t> corrected(reader,"lr_offset_correction");require(reader.Next(),"cannot read event definition");require(*mode=="mcppmt_unique"&&*window==10&&*veto==100&&*corrected,"event definition is not corrected +/-10ns/MCP unique/veto100ns");}
 {
  TTreeReader reader(eventTree);TTreeReaderValue<Long64_t> time(reader,"timestamp_ticks");TTreeReaderArray<Double_t> dt(reader,"lr_dt_ns");TTreeReaderArray<Long64_t> lrEntry(reader,"lr_entry"),hrEntry(reader,"hr_entry");TTreeReaderArray<UInt_t> lrHit(reader,"lr_hit_index"),hrHit(reader,"hr_hit_index");TTreeReaderArray<Bool_t> hasHr(reader,"hr_has_hit");
  std::array<std::set<std::pair<Long64_t,UInt_t>>,3> identities;Long64_t last=0,count=0;
  while(reader.Next()){
   require(dt.GetSize()>=3&&lrEntry.GetSize()==dt.GetSize()&&lrHit.GetSize()==dt.GetSize()&&hasHr.GetSize()==19&&hrEntry.GetSize()==19&&hrHit.GetSize()==19,"bad physical-event arrays");
   require(hasHr[8]&&lrEntry[0]>=0&&lrEntry[1]>=0&&std::abs(dt[0])<=10.002&&std::abs(dt[1])<=10.002,"event lacks corrected +/-10ns LR0/LR1/MCP coincidence");
   require(!count||*time-last>100*1024,"MCP veto/ordering violated");last=*time;++count;
   require(identities[0].insert({lrEntry[0],lrHit[0]}).second&&identities[1].insert({lrEntry[1],lrHit[1]}).second&&identities[2].insert({hrEntry[8],hrHit[8]}).second,"physical event reuses an LR or MCP hit");
  }
  require(reader.GetEntryStatus()==TTreeReader::kEntryBeyondEnd&&count==eventTree->GetEntries(),"could not verify all physical events");
 }
 denominator=eventTree->GetEntries();require(denominator>0&&get<Long64_t>(baseline,"physics_events")==denominator&&get<Long64_t>(result,"physics_events")==denominator,"denominator is not all physical events");
 require(named(result,"calibration_mode")=="fixed_reference"&&named(result,"calibration_run")=="1172"&&named(result,"pedestal_run")=="1173","reference runs/mode changed");require(get<double>(result,"pair_bin_width")==2,"pair bin width changed");
 for(auto ch:reference.channels){const auto suffix="_ch"+std::to_string(ch);for(const auto* field:{"pedestal_peak","signal_peak","delta"})require(get<double>(result,std::string(field)+suffix)==get<double>(reference.file,std::string(field)+suffix),"P/signal peak/delta changed");for(const auto* field:{"sample_first_index_ch","sample_last_index_ch"})require(get<Long64_t>(baseline,std::string(field)+std::to_string(ch))==get<Long64_t>(reference.file,std::string(field)+std::to_string(ch)),"sample window changed");auto* shape=result.Get<TH1D>(("pedestal_unit_area"+suffix).c_str());auto* frozen=reference.file.Get<TH1D>(("pedestal_unit_area"+suffix).c_str());require(shape&&frozen&&shape->GetNcells()==frozen->GetNcells(),"missing pedestal shape");for(int bin=0;bin<shape->GetNcells();++bin)require(shape->GetBinContent(bin)==frozen->GetBinContent(bin),"per-channel pedestal shape changed");auto* curve=result.Get<TF1>(("physical_poisson_gamma"+suffix).c_str());auto* fit=reference.file.Get<TF1>(("physical_poisson_gamma"+suffix).c_str());require(curve&&fit&&curve->GetNpar()==fit->GetNpar(),"missing reference fit parameters");for(int param=0;param<curve->GetNpar();++param)require(curve->GetParameter(param)==fit->GetParameter(param),"Poisson-Gamma fit was changed");}
 std::array<Counts,2> counts;
 for(unsigned i=0;i<2;++i){const auto& tag=reference.tags[i];require(get<double>(result,"scale_C"+tag)==reference.scale[i],"scale C changed");auto* beam=result.Get<TH1D>(("H_beam"+tag).c_str());auto* ped=result.Get<TH1D>(("H_ped"+tag).c_str());auto* clipped=result.Get<TH1D>(("H_signal_clipped"+tag).c_str());require(beam&&ped&&clipped&&beam->GetNbinsX()==ped->GetNbinsX()&&beam->GetNbinsX()==clipped->GetNbinsX(),"missing/mismatched pair histograms");require(beam->GetEntries()<=denominator&&ped->GetEntries()==static_cast<double>(reference.sums[i].size()),"physical pair/pedestal event count mismatch");
  std::vector<Long64_t> expected(ped->GetNcells(),0);for(double x:reference.sums[i])++expected.at(ped->FindFixBin(x));
  counts[i].alpha=get<double>(result,"alpha"+tag);counts[i].paired=beam->GetEntries();require(std::isfinite(counts[i].alpha)&&counts[i].alpha>=0,"invalid alpha");double removed=0;
  for(int bin=0;bin<ped->GetNcells();++bin){require(ped->GetBinContent(bin)==expected[bin],"pair pedestal template differs from frozen original events");const double model=counts[i].alpha*ped->GetBinContent(bin),n=beam->GetBinContent(bin);removed+=std::min(n,model);require(near(clipped->GetBinContent(bin),std::max(0.,n-model)),"clipped subtraction formula differs");}
  counts[i].remaining=std::max(0.,beam->GetEntries()-removed);require(near(clipped->GetEntries(),counts[i].remaining)&&near(clipped->Integral(0,clipped->GetNbinsX()+1),counts[i].remaining),"remaining Entries differs from actual clipped subtraction");require(near(get<double>(result,"efficiency_percent"+tag),100*counts[i].remaining/denominator),"wrong efficiency denominator or numerator");
 }
 std::ifstream table(dir/"adc_baseline_pair_sums/efficiency.tsv");std::string line;std::getline(table,line);unsigned rows=0;while(std::getline(table,line)){std::istringstream values(line);std::string board;unsigned channel=0;double matched=0,percent=0;Long64_t total=0;values>>board>>channel>>matched>>total>>percent;require(bool(values)&&board=="ac"&&channel>=1&&channel<=2,"bad map efficiency row");require(total==denominator&&near(matched,counts[channel-1].remaining)&&near(percent,100*matched/total),"map TSV lost precision or uses wrong denominator");++rows;}require(rows==2,"missing AC efficiency rows");return counts;
}
}
int main(int argc,char** argv){try{require(argc==2||(argc==3&&std::string(argv[2])=="--available"),"Usage: audit_adc_pair_efficiency_scan SCAN_DIR [--available]");const fs::path scan=fs::absolute(argv[1]);const bool partial=argc==3;Reference reference(scan/"reference/calibration_pairs_1172.root");const auto points=positions(scan/"config/positions.tsv");const auto stem=partial?"run_results_partial.tsv":"run_results.tsv";std::ofstream out(scan/"audit"/stem);out.exceptions(std::ios::failbit|std::ios::badbit);out<<std::setprecision(17)<<"run\tx_mm\ty_mm\tphysics_events\tac1_valid_pairs\tac1_remaining_entries\tac1_efficiency_percent\tac1_alpha\tac2_valid_pairs\tac2_remaining_entries\tac2_efficiency_percent\tac2_alpha\tstatus\n";unsigned done=0,failed=0;for(const auto& point:points){if(partial&&!fs::exists(scan/"status"/(runId(point.run)+".done")))continue;try{Long64_t total=0;const auto c=audit(scan,point,reference,total);out<<point.run<<'\t'<<point.x<<'\t'<<point.y<<'\t'<<total;for(auto count:c)out<<'\t'<<count.paired<<'\t'<<count.remaining<<'\t'<<100*count.remaining/total<<'\t'<<count.alpha;out<<"\tok\n";++done;}catch(const std::exception& e){out<<point.run<<'\t'<<point.x<<'\t'<<point.y<<"\t\t\t\t\t\t\t\t\t\tFAILED: "<<e.what()<<'\n';std::cerr<<"Run "<<point.run<<": "<<e.what()<<'\n';++failed;}}out.close();std::cout<<"Audited "<<done<<" / "<<points.size()<<" runs; failed="<<failed<<". P/C, fitted reference parameters, channel/pair pedestal shapes, event definition, ALL-event denominator, clipped Entries and fractional map TSV verified.\n";require(failed==0&&(partial||done==points.size()),"scan audit failed/incomplete");return 0;}catch(const std::exception& e){std::cerr<<"audit_adc_pair_efficiency_scan: "<<e.what()<<'\n';return 1;}}
