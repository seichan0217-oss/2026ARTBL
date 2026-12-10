#include <TFile.h>
#include <TF1.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
#include <cmath>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
namespace {
namespace fs = std::filesystem;
void require(bool value,const std::string& message) {if (!value) throw std::runtime_error(message);}
const std::map<unsigned,double> pedestal{{1,1000},{2,1100},{5,1200},{6,1300}},delta{{1,100},{2,50},{5,80},{6,40}};
const std::map<unsigned,std::map<Long64_t,int>> signals{{1,{{100,100},{101,-10},{102,40},{104,200}}},{2,{{100,50},{101,-5},{103,10},{104,0}}},{5,{{100,80},{101,-8},{102,12},{104,0}}},{6,{{100,40},{101,-4},{102,6},{103,5}}}};
void fixture(const fs::path& source,bool duplicate = false) {
    TFile file(source.c_str(),"RECREATE");TParameter<int>("sum_points",5).Write();TNamed("target_run","1172").Write();TNamed("pedestal_run","1173").Write();
    TTree tree("adc_corrections","");Long64_t entry = 0;UInt_t channel = 0,raw = 0;tree.Branch("entry",&entry,"entry/L");tree.Branch("channel",&channel,"channel/i");tree.Branch("raw_sum_adc",&raw,"raw_sum_adc/i");
    for (unsigned ch : {6,1,5,2}) {
        TF1 gaussian(("pedestal_gaussian_ch"+std::to_string(ch)).c_str(),"gaus",0,2000);gaussian.SetParameters(100,pedestal.at(ch),5);gaussian.Write();
        TH1D h(("target_raw_sum_ch"+std::to_string(ch)).c_str(),"",2000,0,2000);
        for (auto it = signals.at(ch).rbegin();it != signals.at(ch).rend();++it) {entry = it->first;channel = ch;raw = pedestal.at(ch)-it->second;tree.Fill();h.Fill(raw);}h.Write();h.SetDirectory(nullptr);
    }
    if (duplicate) {entry = 100;channel = 1;raw = 900;tree.Fill();}tree.Write();tree.SetDirectory(nullptr);
}
void calibration(const fs::path& source,const fs::path& table,bool invalid = false) {
    std::ofstream out(table);out << "channel\tstatus\tpedestal_mean_adc\tdelta_adc\tentries\n";
    for (auto [ch,mean] : pedestal) out << ch << "\tok\t" << mean << '\t' << (invalid && ch == 2 ? 0 : delta.at(ch)) << "\t4\n";
    auto path = table;path.replace_extension(".root");TFile root(path.c_str(),"RECREATE");TNamed("source_root",fs::absolute(source).c_str()).Write();TNamed("model","poisson_gamma").Write();TParameter<int>("sum_points",5).Write();
}
int execute(const char* binary,const fs::path& source,const fs::path& table,const fs::path& output,const fs::path& fixed = {}) {
    const auto pid = fork();require(pid >= 0,"fork failed");if (pid == 0) {
        const int fd = open((output.string()+".log").c_str(),O_CREAT|O_TRUNC|O_WRONLY,0600);if (fd < 0 || dup2(fd,1) < 0 || dup2(fd,2) < 0) _exit(126);close(fd);
        if(!fixed.empty()){execl(binary,binary,source.c_str(),"-",output.c_str(),"--fixed-scales",fixed.c_str(),"--skip-empty","--no-plots",static_cast<char*>(nullptr));_exit(127);}
        execl(binary,binary,source.c_str(),table.c_str(),output.c_str(),"--skip-empty",static_cast<char*>(nullptr));_exit(127);
    }
    int status = 0;waitpid(pid,&status,0);return WIFEXITED(status) ? WEXITSTATUS(status) : 128;
}
std::vector<std::map<std::string,std::string>> readTable(const fs::path& path) {
    std::ifstream file(path);require(bool(file),"missing pair table");std::string line;std::getline(file,line);
    const auto split = [](const std::string& value) {std::istringstream input(value);std::vector<std::string> fields;for (std::string field;std::getline(input,field,'\t');) fields.push_back(field);return fields;};
    const auto header = split(line);std::vector<std::map<std::string,std::string>> rows;while (std::getline(file,line)) {const auto fields = split(line);require(fields.size() == header.size(),"malformed pair row");std::map<std::string,std::string> row;for (std::size_t i = 0;i < fields.size();++i) row[header[i]] = fields[i];rows.push_back(row);}return rows;
}
}
int main(int argc,char** argv) {
    if (argc != 2) return 1;
    std::string name = (fs::temp_directory_path()/"artbl-pair-sums.XXXXXX").string();if (!mkdtemp(name.data())) return 1;const fs::path directory(name);
    try {
        const auto source = directory/"source.root",table = directory/"calibration.tsv",output = directory/"output";fixture(source);calibration(source,table);
        require(execute(argv[1],source,table,output) == 0,"pair analysis failed");const auto rows = readTable(output/"adc_pair_sums.tsv");require(rows.size() == 2,"missing channel pairs");
        for (const auto& row : rows) require(row.at("status") == "ok" && row.at("partner_scale") == "2" && row.at("reference_scale") == "1" && row.at("paired_entries") == "3" && row.at("reference_only") == "1" && row.at("partner_only") == "1" && row.at("delta_reference_adc") == row.at("aligned_partner_peak_adc"),"scaling/entry intersection wrong");
        TFile file((output/"adc_pair_sums.root").c_str(),"READ");auto* h12 = file.Get<TH1D>("adc_pair_sum_ch1_ch2");auto* h56 = file.Get<TH1D>("adc_pair_sum_ch5_ch6");
        require(h12 && h56 && h12->GetEntries() == 3 && h56->GetEntries() == 3,"pair histograms missing");require(h12->GetBinContent(h12->FindBin(-20)) == 1 && h12->GetBinContent(h12->FindBin(200)) == 2,"negative/zero-valued sample or pair sum wrong");
        for (double value : {-16.,24.,160.}) require(h56->GetBinContent(h56->FindBin(value)) == 1,"second pair sum wrong");
        auto* tree = file.Get<TTree>("adc_pair_sums");require(tree && tree->GetEntries() == 6,"wrong paired tree size");TTreeReader reader(tree);TTreeReaderValue<Long64_t> event(reader,"entry");TTreeReaderValue<UInt_t> first(reader,"reference_ch"),second(reader,"partner_ch");TTreeReaderValue<double> a(reader,"reference_adc"),b(reader,"partner_adc"),scaled(reader,"partner_scaled_adc"),sum(reader,"sum_adc");
        while (reader.Next()) {require(signals.at(*first).count(*event) && signals.at(*second).count(*event),"unmatched entries were paired");require(*a == signals.at(*first).at(*event) && *b == signals.at(*second).at(*event) && *scaled == 2*(*b) && *sum == *a+*scaled,"per-entry pair values wrong");}
        require(fs::file_size(output/"adc_pair_sum_ch1_ch2.png") > 0 && fs::file_size(output/"adc_pair_alignment_ch5_ch6.pdf") > 0,"pair plots missing");file.Close();
        const auto originalTime = fs::last_write_time(output/"adc_pair_sums.root");fixture(source,true);require(execute(argv[1],source,table,output) != 0,"duplicate input entry/channel accepted");require(fs::last_write_time(output/"adc_pair_sums.root") == originalTime,"failed calculation changed previous output");
        fixture(source);calibration(source,table,true);require(execute(argv[1],source,table,directory/"bad_peak") != 0 && !fs::exists(directory/"bad_peak"),"nonpositive peak difference accepted");
        calibration(source,table);fs::copy_file(source,directory/"other.root");require(execute(argv[1],directory/"other.root",table,directory/"mismatch") != 0 && !fs::exists(directory/"mismatch"),"mismatched source calibration accepted");
        {std::ofstream fixed(directory/"fixed.tsv");fixed<<"reference_ch\tpartner_ch\tstatus\treference_scale\tpartner_scale\tsource_run\tsum_points\tdelta_reference_adc\tdelta_partner_adc\n1\t2\tok\t1\t3\t1172\t5\t150\t50\n5\t6\tok\t1\t4\t1172\t5\t160\t40\n";}
        {TFile target((directory/"other.root").c_str(),"UPDATE");TNamed("target_run","1180").Write("target_run",TObject::kOverwrite);
            // Pedestal offsets belong to the target input, not the frozen peak calibration.
            for(const auto& [ch,mean]:pedestal){auto* g=target.Get<TF1>(("pedestal_gaussian_ch"+std::to_string(ch)).c_str());g->SetParameter(1,mean+10);g->Write(g->GetName(),TObject::kOverwrite);}}
        require(execute(argv[1],directory/"other.root",directory/"absent.tsv",directory/"fixed_output",directory/"fixed.tsv")==0,"fixed ADC gains require target peak fit");
        {TFile fixed((directory/"fixed_output/adc_pair_sums.root").c_str());require(fixed.Get<TNamed>("fixed_scales_tsv")&&std::string(fixed.Get<TNamed>("scale_mode")->GetTitle())=="fixed_reference","missing fixed ADC metadata");
            TTreeReader r("adc_pair_sums",&fixed);TTreeReaderValue<Long64_t> id(r,"entry");TTreeReaderValue<UInt_t> a(r,"reference_ch"),b(r,"partner_ch");TTreeReaderValue<Double_t> q1(r,"reference_adc"),q2(r,"partner_adc"),sum(r,"sum_adc");unsigned count=0;
            while(r.Next()){const double scale=*a==1?3:4;require(*q1==signals.at(*a).at(*id)+10&&*q2==signals.at(*b).at(*id)+10&&*sum==*q1+scale*(*q2),"fixed ADC gain/target pedestal wrong");++count;}require(count==6,"fixed ADC pairing changed");}
        {TFile target((directory/"other.root").c_str(),"UPDATE");TParameter<int>("sum_points",7).Write("sum_points",TObject::kOverwrite);}
        require(execute(argv[1],directory/"other.root",directory/"absent.tsv",directory/"wrong_points",directory/"fixed.tsv")!=0&&!fs::exists(directory/"wrong_points"),"incompatible fixed ADC sample count accepted");
        fs::remove_all(directory);std::cout << "ADC pair sum integration passed\n";
    } catch (const std::exception& e) {std::cerr << e.what() << "; inspect " << directory << '\n';return 1;}return 0;
}
