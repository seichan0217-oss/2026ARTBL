#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TNamed.h>
#include <TRandom3.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool b,const std::string& why){if(!b)throw std::runtime_error(why);}
int execute(const std::string& binary,const fs::path& input,const fs::path& output,std::vector<std::string> extra={}){
    const auto pid=fork();require(pid>=0,"fork failed");if(pid==0){std::vector<std::string> args{binary,input.string(),output.string(),"--no-plots"};args.insert(args.end(),extra.begin(),extra.end());std::vector<char*> raw;for(auto& a:args)raw.push_back(a.data());raw.push_back(nullptr);execv(binary.c_str(),raw.data());_exit(127);}int status=0;require(waitpid(pid,&status,0)==pid,"wait failed");return WIFEXITED(status)?WEXITSTATUS(status):128;
}
std::map<unsigned,std::map<std::string,std::string>> readTable(const fs::path& path){
    std::ifstream file(path);require(bool(file),"missing TSV");auto split=[](const std::string& line){std::vector<std::string> out;std::istringstream stream(line);for(std::string s;std::getline(stream,s,'\t');)out.push_back(s);return out;};std::string line;std::getline(file,line);auto header=split(line);std::map<unsigned,std::map<std::string,std::string>> out;
    while(std::getline(file,line)){auto row=split(line);require(row.size()==header.size(),"bad TSV");std::map<std::string,std::string> values;for(std::size_t i=0;i<row.size();++i)values[header[i]]=row[i];out[std::stoul(values.at("hr_channel"))]=values;}return out;
}
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::string pattern="/tmp/artbl-qtc-test.XXXXXX";if(!mkdtemp(pattern.data()))return 1;const fs::path dir(pattern);
    try{
        const auto input=dir/"events.root";std::vector<double> positive;
        {TFile file(input.c_str(),"RECREATE");TTree map("channel_map","");std::string board="hr",detector;UInt_t channel=0;map.Branch("source",&board);map.Branch("detector",&detector);map.Branch("channel",&channel);
            for(auto [name,ch]:std::vector<std::pair<std::string,unsigned>>{{"mcppmt",8},{"qt_mcppmt",14},{"tof_1st_40mm_1",0},{"qt_tof_1st_40mm_1",18},{"qt_unused",15}}){detector=name;channel=ch;map.Fill();}map.Write();
            TTree config("build_config","");Long64_t veto=0;config.Branch("mcppmt_veto_ns",&veto);config.Fill();config.Write();
            TTree events("events","");Bool_t hit[19]{};Double_t q[19]{};events.Branch("hr_has_hit",hit,"hr_has_hit[19]/O");events.Branch("hr_qtc_ns",q,"hr_qtc_ns[19]/D");TRandom3 random(8056);
            for(int i=0;i<40000;++i){std::fill_n(hit,19,false);std::fill_n(q,19,0.);hit[14]=true;
                double value;do{value=random.Landau(200+.22278298*15,15);}while(value<0 || value>1000);
                q[14]=value;positive.push_back(value);events.Fill();}
            // Zero is retained; absent hits/invalid measurements must never fill.
            q[14]=0;events.Fill();hit[14]=false;q[14]=220;events.Fill();hit[14]=true;q[14]=-1;events.Fill();q[14]=std::nan("");events.Fill();events.Write();
        }
        const auto size=fs::file_size(input);const auto time=fs::last_write_time(input).time_since_epoch().count();
        require(execute(argv[1],input,dir/"manual",{"--range","14","130","500"})==0,"manual fit failed");
        auto rows=readTable(dir/"manual/qtc_landau.tsv");require(rows.size()==2 && rows.count(14) && rows.count(18),"ignored authoritative mapping/unused channel");
        const auto& row=rows.at(14);require(row.at("status")=="ok","Landau fit not usable");require(std::abs(std::stod(row.at("mpv_ns"))-200)<1,"wrong physical Landau mode");require(std::abs(std::stod(row.at("width_ns"))-15)<1,"wrong Landau width");
        require(row.at("physics_events")=="40004" && row.at("qtc_entries")=="40001" && row.at("missing")=="1" && row.at("invalid")=="2" && row.at("zero")=="1","wrong hit filtering/counts");
        require(rows.at(18).at("qtc_entries")=="0" && rows.at(18).at("mpv_ns")=="NA","empty channel fit invented");
        {TFile file((dir/"manual/qtc_landau.root").c_str());auto* h=file.Get<TH1D>("qtc_ch14");auto* fit=file.Get<TF1>("landau_ch14");auto* r=file.Get<TFitResult>("fit_result_ch14");require(h&&fit&&r,"missing histogram/fit result");require(h->Integral()==40001 && h->GetBinContent(h->FindBin(0.))==1 && h->GetBinContent(h->GetNbinsX()+1)==0,"counts/zero/overflow lost");
            double chi2=0;int bins=0;for(int b=1;b<=h->GetNbinsX();++b){const double x=h->GetBinCenter(b),err=h->GetBinError(b);if(x<130 || x>500 || err==0)continue;const double residual=(h->GetBinContent(b)-fit->Eval(x))/err;chi2+=residual*residual;++bins;}
            require(std::abs(chi2-r->Chi2())<1e-6*chi2 && int(r->Ndf())==bins-3,"not observed-error chi-square");auto* config=file.Get<TTree>("build_config");require(config&&config->GetEntries()==1 && file.Get<TNamed>("events_input"),"missing provenance");}
        require(execute(argv[1],input,dir/"automatic")==0,"automatic fit failed");auto automatic=readTable(dir/"automatic/qtc_landau.tsv");std::sort(positive.begin(),positive.end());require(std::stod(automatic.at(14).at("fit_min_ns"))==positive[std::size_t(.005*(positive.size()-1))] && std::stod(automatic.at(14).at("fit_max_ns"))==positive[std::size_t(.995*(positive.size()-1))],"wrong quantiles/zero exclusion");
        require(execute(argv[1],input,dir/"bad",{"--range","15","10","100"})!=0 && !fs::exists(dir/"bad"),"unused range accepted");
        require(fs::file_size(input)==size && fs::last_write_time(input).time_since_epoch().count()==time,"input modified");
        fs::remove_all(dir);std::cout<<"QTC Landau integration passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures: "<<dir<<'\n';return 1;}
}
