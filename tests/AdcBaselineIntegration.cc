#include "Driver.h"
#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <array>
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool ok,const std::string& text){if(!ok)throw std::runtime_error(text);}
constexpr std::array<unsigned,4> channels{1,2,5,6},centers{23,23,27,23},first{19,21,24,20},last{26,26,30,26};
void fixture(const fs::path& path,bool physics,bool badAdc=false,double rate=75,bool cropped=false){
 TFile f(path.c_str(),"RECREATE");TTree t(physics?"events":"tree","");
 std::vector<UInt_t> ch,adc,indices;Bool_t matched=true,l0=false;Long64_t event=0;
 t.Branch("adc_ch",&ch);t.Branch("adc",&adc);
 if(physics){t.Branch("event_number",&event,"event_number/L");t.Branch("rayraw_has_match",&matched,"rayraw_has_match/O");t.Branch("l0_has_hit",&l0,"l0_has_hit/O");}
 if(cropped)t.Branch("adc_sample_index",&indices);
 for(unsigned entry=0;entry<(physics?9u:10u);++entry){
  std::array<std::vector<UInt_t>,4> waves;
  for(unsigned c=0;c<4;++c){
   const unsigned b=100*(c+1);auto& wave=waves[c];wave.assign(60,b+50);
   for(unsigned i=0;i<5;++i)wave[i]=b+i;
   wave[centers[c]-2]=b+1;wave[centers[c]-1]=b+2;wave[centers[c]]=b-6;wave[centers[c]+1]=b+2;wave[centers[c]+2]=b+1;
   if(entry==1)for(unsigned i=0;i<5;++i)wave[i]+=2;
   if(entry==2)for(unsigned i=0;i<5;++i)wave[i]=b-10;
   if(entry==3)wave[first[c]]=b-6; // First equal minimum at window edge wins and is rejected.
   if(entry==4)wave[last[c]]=b-20;
   if(entry==5)wave[10]=0; // Smaller global minimum must not change the chosen pulse.
   if(entry==6)wave.resize(3);
   if(entry==7)wave.resize(10);
   if(entry==8)wave.clear();
   if(entry==9)for(unsigned i=0;i<5;++i)wave[i]+=4;
  }
  ch.clear();adc.clear();indices.clear();
  // Interleaved ADC channels exercise per-channel sample indexing.
  for(unsigned i=0;i<60;++i)for(unsigned c=0;c<4;++c)if(i<waves[c].size()){ch.push_back(channels[c]);adc.push_back(waves[c][i]);indices.push_back(i+(cropped?1:0));}
  if(badAdc&&entry==0)adc[0]=1024;
  event=5000+7*entry;matched=entry!=8;t.Fill();
 }
 t.Write();
 if(physics){TTree config("build_config","");config.Branch("adc_sample_rate_mhz",&rate,"adc_sample_rate_mhz/D");config.Fill();config.Write();}
}
int invoke(const char* binary,const fs::path& input,const fs::path& output,const char* source,const std::vector<std::string>& options){
 auto pid=fork();require(pid>=0,"fork failed");if(!pid){
  std::vector<std::string> args{binary,input.string(),output.string(),"--input-source",source,"--run","1172","--no-plots"};args.insert(args.end(),options.begin(),options.end());
  std::vector<char*> values;for(auto& arg:args)values.push_back(arg.data());values.push_back(nullptr);execv(binary,values.data());_exit(127);
 }int status;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
int execute(const char* binary,const fs::path& input,const fs::path& output,const char* source,bool legacy=false,double rate=75){
 std::vector<std::string> options{"--adc-sample-rate-mhz",std::to_string(rate)};
 if(legacy)options.insert(options.end(),{"--window","1","250","350","--window","2","280","350","--window","5","320","400","--window","6","260","350"});
 else for(unsigned c=0;c<channels.size();++c)options.insert(options.end(),{"--sample-window",std::to_string(channels[c]),std::to_string(first[c]),std::to_string(last[c])});
 return invoke(binary,input,output,source,options);
}
std::vector<std::map<std::string,std::string>> table(const fs::path& file){
 std::ifstream in(file);require(bool(in),"missing table");std::string line;std::getline(in,line);
 const auto split=[](const std::string& text){std::vector<std::string> fields;std::istringstream s(text);for(std::string field;std::getline(s,field,'\t');)fields.push_back(field);return fields;};
 const auto header=split(line);std::vector<std::map<std::string,std::string>> rows;
 while(std::getline(in,line)){auto cells=split(line);require(cells.size()==header.size(),"bad table width");std::map<std::string,std::string> row;for(unsigned i=0;i<cells.size();++i)row[header[i]]=cells[i];rows.push_back(row);}return rows;
}
void checkOutput(const fs::path& path,bool physics){
 TFile f((path/"adc_baseline.root").c_str());require(!f.IsZombie(),"missing output ROOT");
 require(std::string(f.Get<TNamed>("fit_method")->GetTitle())=="none","fit unexpectedly applied");
 auto rows=table(path/"adc_baseline.tsv");require(rows.size()==4,"missing AC channels");
 for(unsigned c=0;c<4;++c){
  auto* h=f.Get<TH1D>(("adc_baseline_subtracted_ch"+std::to_string(channels[c])).c_str());require(h&&h->GetEntries()==(physics?4:5),"wrong number of baseline differences");
  require(h->GetBinContent(h->FindBin(10))==2&&h->GetBinContent(h->FindBin(20))==1&&h->GetBinContent(h->FindBin(-50))==1,"wrong baseline, sample window, sum or sign");
  require(h->GetBinContent(h->FindBin(30))==(physics?0:1),"raw-only row leaked into physics spectrum");
  require(h->GetListOfFunctions()->GetSize()==0,"histogram was fitted");
  require(f.Get<TParameter<Long64_t>>(("sample_first_index_ch"+std::to_string(channels[c])).c_str())->GetVal()==first[c]&&f.Get<TParameter<Long64_t>>(("sample_last_index_ch"+std::to_string(channels[c])).c_str())->GetVal()==last[c],"ROOT sample-index metadata wrong");
  const auto& row=rows[c];require(std::stoul(row.at("first_index"))==first[c]&&std::stoul(row.at("last_index"))==last[c],"inclusive sample-index boundaries wrong");
  require(row.at("negative_entries")=="1"&&row.at("missing_baseline")=="1"&&row.at("no_window")=="1"&&row.at("incomplete_window")=="2","missing baseline/window/edge/tie counters wrong");
 }
 auto* t=f.Get<TTree>("adc_baseline_values");require(t&&t->GetEntries()==(physics?16:20),"per-event audit rows missing");
 Long64_t entry=0,event=0;UInt_t channel=0,baseline=0,pulse=0,index=0;Int_t value=0;
 t->SetBranchAddress("source_entry",&entry);t->SetBranchAddress("physics_event_number",&event);t->SetBranchAddress("channel",&channel);t->SetBranchAddress("baseline_sum_adc",&baseline);t->SetBranchAddress("minimum_sum_adc",&pulse);t->SetBranchAddress("baseline_minus_minimum_adc",&value);t->SetBranchAddress("minimum_sample_index",&index);
 for(Long64_t i=0;i<t->GetEntries();++i){require(t->GetEntry(i)>0,"cannot read audit");require(entry==0||entry==1||entry==2||entry==5||(!physics&&entry==9),"rejected entry entered output");const auto c=std::find(channels.begin(),channels.end(),channel)-channels.begin();require(c<4&&index==centers[c],"wrong minimum position/channel");require(static_cast<int>(baseline)-static_cast<int>(pulse)==value&&pulse==500*(c+1),"wrong five-point sum");require(event==(physics?5000+7*entry:-1),"lost physics event identity");}
 t->ResetBranchAddresses();
 require(f.Get<TParameter<Long64_t>>("input_entries")->GetVal()==(physics?9:10),"input count wrong");
 require(f.Get<TParameter<Long64_t>>("rayraw_matched_entries")->GetVal()==(physics?8:10),"match count wrong");
}
int main(int argc,char** argv){if(argc!=2&&argc!=4)return 1;std::string name="/tmp/artbl-adc-baseline.XXXXXX";if(!mkdtemp(name.data()))return 1;fs::path dir(name);
 try{
  fixture(dir/"rayraw.root",false);fixture(dir/"events.root",true);
  if(argc==4){
   using artbl::cli::Json;
   const fs::path project=fs::absolute(argv[3]);setenv("ARTBL_PROJECT_DIR",project.c_str(),1);
   auto config=artbl::cli::readJson(project/"config/analysis.json");
   config["rayraw_streams"]=Json::array({"rayraw0"});config["adc_baseline"]["plots"]=false;
   config["adc_baseline"]["windows_samples"]=Json::object();
   for(unsigned c=0;c<channels.size();++c)config["adc_baseline"]["windows_samples"][std::to_string(channels[c])]=Json::array({first[c],last[c]});
   artbl::cli::writeJson(dir/"analysis.json",config);
   const auto decoded=dir/"decoded/001172",out=dir/"results/001172";
   fs::create_directories(decoded);fs::create_directories(out/"events/physics");
   fs::copy_file(dir/"rayraw.root",decoded/"rayraw0_run001172.tree.root");
   fs::copy_file(dir/"events.root",out/"events/physics/events.root");
   const auto run=[&](bool physics){
    artbl::cli::Words args{argv[2],"1172","--analysis","adc_baseline","--output-dir",(dir/"results").string(),"--analysis-config",(dir/"analysis.json").string()};
    if(physics)args.push_back("--from-events");else args.insert(args.end(),{"--decoded-dir",(dir/"decoded").string()});
    const auto log=dir/(physics?"physics.log":"rayraw.log");artbl::cli::writeText(log,"");
    const auto status=artbl::cli::launch(args,log);
    if(status){std::ifstream text(log);std::cerr<<text.rdbuf();}
    require(status==0,"real CLI mode failed; see "+dir.string());
   };
   run(false);checkOutput(out/"diagnostics/rayraw0/adc_baseline",false);
   // No manifest, AMANEQ or decoded input may be needed for event mode.
   fs::remove_all(dir/"decoded");fs::remove(out/"inputs.json");
   run(true);checkOutput(out/"adc_baseline",true);
   {TFile raw((out/"diagnostics/rayraw0/adc_baseline/adc_baseline.root").c_str());TFile physics((out/"adc_baseline/adc_baseline.root").c_str());
    require(std::string(raw.Get<TNamed>("input_source")->GetTitle())=="rayraw"&&std::string(physics.Get<TNamed>("input_source")->GetTitle())=="physics","CLI metadata mode mismatch");}
   fs::remove_all(dir);std::cout<<"Real CLI: raw 10 rows/5 valid sums and physical 9 events/4 valid sums per ch verified\n";return 0;
  }
  auto bytes=fs::file_size(dir/"events.root");auto modified=fs::last_write_time(dir/"events.root");
  require(execute(argv[1],dir/"rayraw.root",dir/"raw","rayraw")==0,"RAYRAW baseline analysis failed");checkOutput(dir/"raw",false);
  require(execute(argv[1],dir/"events.root",dir/"physics","physics")==0,"physics baseline analysis failed");checkOutput(dir/"physics",true);
  require(execute(argv[1],dir/"rayraw.root",dir/"legacy","rayraw",true)==0,"legacy ns windows rejected");checkOutput(dir/"legacy",false);
  // Index selection is independent of sampling rate; only saved time coordinates change.
  require(execute(argv[1],dir/"rayraw.root",dir/"rate100_indices","rayraw",false,100)==0,"index windows failed at 100 MHz");checkOutput(dir/"rate100_indices",false);
  {auto rows=table(dir/"rate100_indices/adc_baseline.tsv");for(unsigned c=0;c<channels.size();++c)require(std::stod(rows[c].at("window_start_ns"))==first[c]*10.&&std::stod(rows[c].at("window_end_ns"))==last[c]*10.,"time metadata did not follow sample rate");}
  // Invalid index input must fail before publishing any result.
  const std::vector<std::vector<std::string>> invalid{
   {"--sample-window","1","-1","28"},{"--sample-window","1","18.5","28"},
   {"--sample-window","1","28","18"},{"--sample-window","1","18","21"},
   {"--sample-window","1","18","4294967296"},{"--sample-window","32","18","28"},
   {"--sample-window","1","18","28","--sample-window","1","19","29"},
   {"--sample-window","1","18","28","--window","2","250","350"}
  };
  for(unsigned i=0;i<invalid.size();++i){const auto out=dir/("invalid"+std::to_string(i));require(invoke(argv[1],dir/"rayraw.root",out,"rayraw",invalid[i])!=0&&!fs::exists(out),"invalid/ambiguous index input published results");}
  require(fs::file_size(dir/"events.root")==bytes&&fs::last_write_time(dir/"events.root")==modified,"event file modified");
  fixture(dir/"bad.root",false,true);require(execute(argv[1],dir/"bad.root",dir/"bad","rayraw")!=0&&!fs::exists(dir/"bad"),"invalid ADC accepted");
  fixture(dir/"rate.root",true,false,100);require(execute(argv[1],dir/"rate.root",dir/"rate","physics")!=0&&!fs::exists(dir/"rate"),"sampling rate mismatch accepted");
  fixture(dir/"cropped.root",true,false,75,true);require(execute(argv[1],dir/"cropped.root",dir/"cropped","physics")!=0&&!fs::exists(dir/"cropped"),"cropped waveform mistaken for sample zero");
  fs::remove_all(dir);std::cout<<"AC baseline: exact per-event sums, integer channel windows, rate independence, legacy ns compatibility, invalid indices, strict five-point bounds, ties, negative values, event subset and source protection passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}
}
