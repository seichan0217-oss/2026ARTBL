#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <random>
#include <memory>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
using Values=std::array<int,2>;
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void fixture(const fs::path& path,const std::vector<Values>& values,bool physics,bool unmatched=false){
 TFile f(path.c_str(),"RECREATE");TNamed("run",physics?"1172":"1173").Write();TNamed("input_source",physics?"physics":"rayraw").Write();TParameter<int>("sum_points",5).Write();TParameter<double>("adc_sample_rate_mhz",75).Write();
 TH1D h1("adc_baseline_subtracted_ch1","",10231,-5115.5,5115.5),h2("adc_baseline_subtracted_ch2","",10231,-5115.5,5115.5);h1.SetDirectory(nullptr);h2.SetDirectory(nullptr);
 TTree tree("adc_baseline_values","");Long64_t entry=0,event=-1;UInt_t channel=0;Int_t q=0;
 tree.Branch("source_entry",&entry,"source_entry/L");tree.Branch("physics_event_number",&event,"physics_event_number/L");tree.Branch("channel",&channel,"channel/i");tree.Branch("baseline_minus_minimum_adc",&q,"baseline_minus_minimum_adc/I");
 for(const auto& row:values){event=physics?1000+7*entry:-1;channel=1;q=row[0];tree.Fill();h1.Fill(q);channel=2;q=row[1];tree.Fill();h2.Fill(q);++entry;}
 if(unmatched){event=1000+7*entry;channel=1;q=50;tree.Fill();h1.Fill(q);}
 tree.Write();h1.Write();h2.Write();if(physics)TParameter<Long64_t>("physics_events",values.size()+(unmatched?1:0)).Write();for(int ch:{1,2}){TParameter<Long64_t>(("sample_first_index_ch"+std::to_string(ch)).c_str(),ch==1?18:19).Write();TParameter<Long64_t>(("sample_last_index_ch"+std::to_string(ch)).c_str(),ch==1?28:29).Write();}
}
int execute(const char* binary,const fs::path& dir,const std::string& output,const std::vector<std::string>& extra={},bool plots=false){
 auto pid=fork();require(pid>=0,"fork failed");if(!pid){std::vector<std::string> args{binary,(dir/"pedestal.root").string(),(dir/"selected.root").string(),(dir/"selected.root").string(),(dir/"unselected.root").string(),(dir/output).string(),"--pair","1","2","--signal-fit-range","50","600","--normalization-fit-range","-80","0"};if(!plots)args.push_back("--no-plots");args.insert(args.end(),extra.begin(),extra.end());std::vector<char*> raw;for(auto& arg:args)raw.push_back(arg.data());raw.push_back(nullptr);execv(binary,raw.data());_exit(127);}int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
int main(int argc,char** argv){if(argc!=2)return 1;std::string pattern="/tmp/artbl-baseline-pairs-test.XXXXXX";if(!mkdtemp(pattern.data()))return 1;fs::path dir(pattern);
 try{
  std::mt19937 rng(4827);std::normal_distribution<double> noise1(3,7),noise2(7,10);std::poisson_distribution<int> poisson(3);
  std::vector<Values> ped,signal;for(int i=0;i<10000;++i)ped.push_back({static_cast<int>(std::round(noise1(rng))),static_cast<int>(std::round(noise2(rng)))});
  while(signal.size()<20000){int n=poisson(rng);if(!n)continue;const double amplitude=std::gamma_distribution<double>(3*n,20)(rng);if(amplitude<40)continue;signal.push_back({static_cast<int>(std::round(3+amplitude)),static_cast<int>(std::round(7+.65*amplitude))});}
  auto selected=signal;selected.insert(selected.end(),ped.begin(),ped.begin()+300);auto unselected=signal;unselected.insert(unselected.end(),ped.begin(),ped.end());
  fixture(dir/"pedestal.root",ped,false);fixture(dir/"selected.root",selected,true,true);fixture(dir/"unselected.root",unselected,false);
  // The unselected input belongs to the same beam run as selected events.
  {TFile f((dir/"unselected.root").c_str(),"UPDATE");TNamed("run","1172").Write("run",TObject::kOverwrite);}
  std::vector<fs::file_time_type> modified;for(const auto* path:{"pedestal.root","selected.root","unselected.root"})modified.push_back(fs::last_write_time(dir/path));
  require(execute(argv[1],dir,"result")==0,"pair analysis failed");TFile f((dir/"result/adc_baseline_pair_sums.root").c_str()),pedestal((dir/"pedestal.root").c_str());require(!f.IsZombie(),"missing output");
  const auto value=[&](const std::string& name){auto* p=f.Get<TParameter<double>>(name.c_str());require(p,"missing parameter");return p->GetVal();};
  const double p1=value("pedestal_peak_ch1"),p2=value("pedestal_peak_ch2"),c=value("scale_C_ch1_ch2"),alpha=value("alpha_ch1_ch2"),alphaError=value("alpha_error_ch1_ch2");
  for(int ch:{1,2}){auto* h=pedestal.Get<TH1D>(("adc_baseline_subtracted_ch"+std::to_string(ch)).c_str());require(value("pedestal_peak_ch"+std::to_string(ch))==h->GetBinCenter(h->GetMaximumBin()),"pedestal peak was fitted or shifted");require(std::abs(value("signal_peak_ch"+std::to_string(ch))-value("pedestal_peak_ch"+std::to_string(ch))-value("delta_ch"+std::to_string(ch)))<1e-10,"S-P convention wrong");}
  require(std::abs(c-value("delta_ch1")/value("delta_ch2"))<1e-12&&std::abs(c-1/.65)<.2,"scale does not align fitted peaks");
  require(std::abs(alpha-1)<1e-5&&alphaError>0,"alpha used selected normalization instead of unselected template");
  auto* beam=f.Get<TH1D>("H_beam_ch1_ch2");auto* reference=f.Get<TH1D>("H_ped_ch1_ch2");auto* raw=f.Get<TH1D>("H_unselected_ch1_ch2");auto* residual=f.Get<TH1D>("H_signal_ch1_ch2");auto* clipped=f.Get<TH1D>("H_signal_clipped_ch1_ch2");auto* model=f.Get<TH1D>("alpha_H_ped_ch1_ch2");require(beam&&reference&&raw&&residual&&clipped&&model,"missing pair histograms");
  require(beam->GetEntries()==20300&&reference->GetEntries()==10000&&raw->GetEntries()==30000,"unpaired channels were combined across entries");
  double removed=0;bool negative=false;for(int b=0;b<=beam->GetNbinsX()+1;++b){const double n=beam->GetBinContent(b),t=reference->GetBinContent(b),expected=n-alpha*t;require(std::abs(residual->GetBinContent(b)-expected)<1e-9,"signed subtraction differs from formula");require(std::abs(clipped->GetBinContent(b)-std::max(0.,expected))<1e-9,"clipped residual incorrect");require(std::abs(model->GetBinContent(b)-alpha*t)<1e-9,"same alpha not applied");const double variance=alpha*alpha*std::pow(reference->GetBinError(b),2)+t*t*alphaError*alphaError;require(std::abs(std::pow(model->GetBinError(b),2)-variance)<1e-7,"template errors lost");removed+=std::min(n,alpha*t);negative|=expected<0;}
  require(negative&&std::abs(clipped->GetEntries()-(beam->GetEntries()-removed))<1e-8,"negative-bin distinction or clipped Entries wrong");
  auto* rows=f.Get<TTree>("adc_baseline_pair_values");require(rows&&rows->GetEntries()==60300,"pair audit count wrong");Int_t kind;Double_t q1,q2,sum;rows->SetBranchAddress("input_kind",&kind);rows->SetBranchAddress("Q1",&q1);rows->SetBranchAddress("Q2",&q2);rows->SetBranchAddress("Q_sum",&sum);
  std::array<std::vector<double>,3> counts;for(auto& v:counts)v.resize(beam->GetNbinsX()+2);
  for(Long64_t row=0;row<rows->GetEntries();++row){require(rows->GetEntry(row)>0,"cannot read pair audit");require(std::abs(sum-((q1-p1)+c*(q2-p2)))<1e-10,"event sum differs from formula");counts.at(kind).at(beam->FindFixBin(sum))++;}
  for(int b=0;b<=beam->GetNbinsX()+1;++b){require(counts[0][b]==beam->GetBinContent(b)&&counts[1][b]==reference->GetBinContent(b)&&counts[2][b]==raw->GetBinContent(b),"histograms differ from paired-event audit");}
  rows->ResetBranchAddresses();
  const auto checkAlignment=[&](const fs::path& path){
   TFile alignment(path.c_str());require(!alignment.IsZombie(),"missing alignment ROOT");
   auto* ref=alignment.Get<TH1D>("reference_ch1_ch2");auto* before=alignment.Get<TH1D>("partner_before_ch1_ch2");auto* after=alignment.Get<TH1D>("partner_scaled_ch1_ch2");
   require(ref&&before&&after,"three scaling comparison histograms missing");
   for(auto* h:{ref,before,after})require(h->GetEntries()==20300&&h->Integral()==20300,"alignment used raw/pedestal/unpaired entries or lost events");
   require(std::abs(after->GetMean()-c*before->GetMean())<1e-9&&std::abs(after->GetStdDev()-c*before->GetStdDev())<1e-9,"scaling transformation of moments is wrong");
   std::array<std::unique_ptr<TH1D>,3> expected;
   unsigned i=0;for(auto* h:{ref,before,after}){expected[i].reset(static_cast<TH1D*>(h->Clone()));expected[i]->SetDirectory(nullptr);expected[i]->Reset();++i;}
   rows->SetBranchAddress("input_kind",&kind);rows->SetBranchAddress("Q1",&q1);rows->SetBranchAddress("Q2",&q2);
   for(Long64_t row=0;row<rows->GetEntries();++row){require(rows->GetEntry(row)>0,"cannot read alignment source rows");if(kind!=0)continue;expected[0]->Fill(q1-p1);expected[1]->Fill(q2-p2);expected[2]->Fill(c*(q2-p2));}
   i=0;for(auto* h:{ref,before,after}){for(int b=0;b<=h->GetNbinsX()+1;++b)require(h->GetBinContent(b)==expected[i]->GetBinContent(b),"alignment differs from same-event Q-P values");++i;}rows->ResetBranchAddresses();
  };
  checkAlignment(dir/"result/adc_pair_alignment.root");
  const auto sourceTime=fs::last_write_time(dir/"result/adc_baseline_pair_sums.root");
  auto child=fork();require(child>=0,"fork failed");if(!child){execl(argv[1],argv[1],"--alignment-only",(dir/"result/adc_baseline_pair_sums.root").c_str(),(dir/"alignment_only").c_str(),nullptr);_exit(127);}int childStatus;waitpid(child,&childStatus,0);
  require(WIFEXITED(childStatus)&&WEXITSTATUS(childStatus)==0,"saved alignment-only export failed");checkAlignment(dir/"alignment_only/adc_pair_alignment.root");
  require(fs::file_size(dir/"alignment_only/adc_pair_alignment_ch1_ch2.png")>0&&fs::file_size(dir/"alignment_only/adc_pair_alignment_ch1_ch2.pdf")>0,"alignment plots missing");
  child=fork();require(child>=0,"fork failed");if(!child){execl(argv[1],argv[1],"--alignment-only",(dir/"result/adc_baseline_pair_sums.root").c_str(),(dir/"alignment_bin5").c_str(),"--hist-bin-width","5","--hist-x-range","-20","900",nullptr);_exit(127);}waitpid(child,&childStatus,0);
  require(WIFEXITED(childStatus)&&WEXITSTATUS(childStatus)==0,"alignment arbitrary output bin width failed");checkAlignment(dir/"alignment_bin5/adc_pair_alignment.root");
  {TFile changed((dir/"alignment_bin5/adc_pair_alignment.root").c_str());auto* h=changed.Get<TH1D>("partner_scaled_ch1_ch2");require(h&&std::abs(h->GetBinWidth(1)-5)<1e-9,"alignment did not refill original events with bin width 5");}
  require(fs::last_write_time(dir/"result/adc_baseline_pair_sums.root")==sourceTime,"alignment export modified existing result");
  require(execute(argv[1],dir,"fixed_bin2",{"--fixed-calibration",(dir/"result/adc_baseline_pair_sums.root").string(),"--bin-width","5","--hist-bin-width","2","--signal-fit-range","0","1"},true)==0,"fixed calibration / bin override failed");
  {TFile fixed((dir/"fixed_bin2/adc_baseline_pair_sums.root").c_str());
   auto* mode=fixed.Get<TNamed>("calibration_mode");require(mode&&std::string(mode->GetTitle())=="fixed_reference","reference mode not saved");
   for(const auto* key:{"pedestal_peak_ch1","pedestal_peak_ch2","delta_ch1","delta_ch2","scale_C_ch1_ch2"}){auto* v=fixed.Get<TParameter<double>>(key);require(v&&v->GetVal()==value(key),"fixed calibration changed P/delta/C");}
   for(const auto* key:{"H_beam_ch1_ch2","H_ped_ch1_ch2","H_unselected_ch1_ch2","H_signal_clipped_ch1_ch2"}){auto* h=fixed.Get<TH1D>(key);require(h&&h->GetBinWidth(1)==2,"global bin width did not override native width 5");}
   auto* denominator=fixed.Get<TParameter<Long64_t>>("physics_events");auto* remaining=fixed.Get<TH1D>("H_signal_clipped_ch1_ch2");auto* percent=fixed.Get<TParameter<double>>("efficiency_percent_ch1_ch2");
   require(denominator&&denominator->GetVal()==20301&&percent&&std::abs(percent->GetVal()-100*remaining->GetEntries()/20301)<1e-12,"denominator excludes unmatched ADC/invalid pairs or efficiency truncates fractional entries");
   require(fs::file_size(dir/"fixed_bin2/efficiency.tsv")>0,"efficiency TSV missing");
   require(fs::file_size(dir/"fixed_bin2/normalization_ch1_ch2.pdf")>0&&fs::file_size(dir/"fixed_bin2/normalization_ch1_ch2.hist.root")>0,"full pair plot export failed after bin override");
  }
  const auto immutablePair=dir/"fixed_bin2/adc_baseline_pair_sums.root";
  const auto immutableTable=dir/"fixed_bin2/efficiency.tsv";
  const auto savedTime=fs::last_write_time(immutablePair),savedTableTime=fs::last_write_time(immutableTable);
  child=fork();require(child>=0,"plots-only fork failed");
  if(!child){execl(argv[1],argv[1],"--plots-only",immutablePair.c_str(),(dir/"saved_plots").c_str(),nullptr);_exit(127);}
  waitpid(child,&childStatus,0);require(WIFEXITED(childStatus)&&WEXITSTATUS(childStatus)==0,"saved plots-only rendering failed");
  for(const auto* stem:{"calibration_ch1","calibration_ch2","adc_baseline_pair_sum_ch1_ch2","normalization_ch1_ch2","adc_pair_alignment_ch1_ch2"})
   for(const auto* ext:{".png",".pdf"})require(fs::file_size(dir/"saved_plots"/(std::string(stem)+ext))>0,"saved pair figure missing");
  {TFile plot((dir/"saved_plots/adc_pair_alignment.root").c_str()),original((dir/"fixed_bin2/adc_pair_alignment.root").c_str());
   for(const auto* key:{"reference_ch1_ch2","partner_before_ch1_ch2","partner_scaled_ch1_ch2"}){
    auto* a=plot.Get<TH1D>(key);auto* b=original.Get<TH1D>(key);require(a&&b&&a->GetEntries()==b->GetEntries()&&a->GetNbinsX()==b->GetNbinsX(),"saved alignment changed counts/bins");
    for(int bin=0;bin<a->GetNcells();++bin)require(a->GetBinContent(bin)==b->GetBinContent(bin),"saved alignment values differ");
   }
  }
  const auto alignmentTime=fs::last_write_time(dir/"fixed_bin2/adc_pair_alignment.root");
  child=fork();require(child>=0,"in-place plots-only fork failed");
  if(!child){execl(argv[1],argv[1],"--plots-only",immutablePair.c_str(),(dir/"fixed_bin2").c_str(),nullptr);_exit(127);}
  waitpid(child,&childStatus,0);require(WIFEXITED(childStatus)&&WEXITSTATUS(childStatus)==0,"in-place saved plotting failed");
  require(fs::last_write_time(immutablePair)==savedTime&&fs::last_write_time(immutableTable)==savedTableTime&&fs::last_write_time(dir/"fixed_bin2/adc_pair_alignment.root")==alignmentTime,"plots-only modified scientific ROOT/TSV inputs");
  require(execute(argv[1],dir,"bad-bin",{"--bin-width","0"})!=0&&!fs::exists(dir/"bad-bin"),"invalid bin width accepted");
  {TFile bad((dir/"pedestal.root").c_str(),"UPDATE");TParameter<Long64_t>("sample_first_index_ch1",0).Write("sample_first_index_ch1",TObject::kOverwrite);}
  require(execute(argv[1],dir,"bad-window")!=0&&!fs::exists(dir/"bad-window"),"inconsistent ADC window accepted");
  unsigned i=1;for(const auto* path:{"selected.root","unselected.root"})require(fs::last_write_time(dir/path)==modified[i++],"beam input changed");
  f.Close();pedestal.Close();fs::remove_all(dir);std::cout<<"Empirical pedestal peak, Poisson-Gamma scaling, identical-entry pairing, unselected alpha, signed/clipped subtraction, errors and immutable input passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}}
