#include <TFile.h>
#include <TH1D.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TRandom3.h>
#include <TTree.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
namespace {
namespace fs = std::filesystem;
void require(bool value, const std::string& message) {if (!value) throw std::runtime_error(message);}
using Row = std::map<std::string, std::string>;
std::vector<Row> table(const fs::path& path) {
    std::ifstream f(path);require(bool(f), "missing " + path.string());std::string line;std::getline(f, line);
    const auto split = [](const std::string& text) {std::istringstream s(text);std::vector<std::string> values;for (std::string v;std::getline(s, v, '\t');) values.push_back(v);return values;};
    const auto header = split(line);std::vector<Row> result;
    while (std::getline(f, line)) {const auto values = split(line);require(values.size() == header.size(), "invalid summary row");Row row;for (std::size_t i = 0; i < header.size(); ++i) row[header[i]] = values[i];result.push_back(row);}return result;
}
void fixture(const fs::path& path, bool reference, bool corrupt = false, bool windowed = false) {
    TFile file(path.c_str(), "RECREATE");TTree tree("tree", "RAYRAW-only test; no AMANEQ");
    std::vector<UInt_t> adc, channels;tree.Branch("adc_ch", &channels);tree.Branch("adc", &adc);TRandom3 random(7316);
    const std::vector<unsigned> sums{450, 480, 500, 530};
    for (unsigned event = 0; event < (reference ? 20000u : 7u); ++event) {
        const unsigned sum = reference ? std::lround(random.Gaus(500, 8)) : sums[event % sums.size()];
        const auto base = sum / 5, remainder = sum % 5;
        std::vector<UInt_t> waveform{base + 40, base + 1 + remainder, base + 2, base - 6, base + 2, base + 1, base + 40};
        if (!reference && event == 4) waveform = {10, 20, 20, 20, 20, 20, 20};
        if (!reference && event == 5) waveform = {20, 20, 20, 20, 20, 20, 10};
        if (!reference && event == 6) waveform = {20, 10, 20};
        if (corrupt && event == 0) waveform[3] = 1024;
        if(windowed){
            auto center=waveform;waveform.assign(60,200);for(std::size_t i=0;i<center.size();++i)waveform[19+i]=center[i];waveform[2]=0;
            if(!reference&&event==4){waveform.assign(60,100);waveform[19]=1;}
            if(!reference&&event==5){waveform.assign(60,100);waveform[30]=1;}
            if(!reference&&event==6){waveform.assign(22,100);waveform[21]=1;}
        }
        adc.clear();channels.clear();
        for (std::size_t i = 0; i < waveform.size(); ++i) {
            channels.push_back(1);adc.push_back(waveform[i]);
            // Constant full-window sum but a distinct minimum: a Gaussian must be rejected.
            channels.push_back(2);adc.push_back(i == 3 ? 90 : 100);
            // Equal minima include sample 0: the first minimum must be selected and rejected.
            channels.push_back(5);adc.push_back(i == 0 || i == 3 ? 10 : 20);
        }
        require(tree.Fill() >= 0, "fixture fill failed");
    }
    require(tree.Write() > 0, "fixture write failed");tree.SetDirectory(nullptr);file.Close();
}
void chronologicalFixture(const fs::path& path){
    TFile file(path.c_str(),"RECREATE");TTree tree("tree","");
    std::vector<UInt_t> ch,adc;UInt_t event=0,stamp=0;Bool_t has=true;
    tree.Branch("adc_ch",&ch);tree.Branch("adc",&adc);tree.Branch("event_number",&event);tree.Branch("stamp",&stamp);tree.Branch("has_stamp",&has);
    TRandom3 random(711);constexpr unsigned count=10003;
    for(event=0;event<=count;++event){
        const auto rank=(event*37)%count;has=event<count;
        stamp=((1u<<24)-1000+2*rank)&((1u<<24)-1);
        const unsigned sum=std::lround(random.Gaus(500+10*(rank/2001),8));
        auto base=sum/5,remainder=sum%5;
        adc={base+40,base+1+remainder,base+2,base-6,base+2,base+1,base+40};ch.assign(adc.size(),1);
        if(rank%333==0)adc[0]=0; // Remains in the equal-count population, fails N-point cut.
        if(rank%613==0){ch.clear();adc.clear();}
        tree.Fill();
    }
    tree.Write();
}
int execute(const std::string& binary, const fs::path& pedestal, const fs::path& target, const fs::path& output,
            const std::string& points = "5",  const std::vector<std::string>& extra = {}) {
    const auto pid = fork();require(pid >= 0, "fork failed");
    if (pid == 0) {
        const int fd = open((output.string() + ".log").c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        if (fd < 0 || dup2(fd, STDOUT_FILENO) < 0 || dup2(fd, STDERR_FILENO) < 0) _exit(126);
        close(fd);
        std::vector<std::string> args{binary,pedestal.string(),target.string(),output.string(),"--points",points,"--pedestal-run","1173","--target-run","1172","--skip-empty","--no-plots"};
        args.insert(args.end(),extra.begin(),extra.end());std::vector<char*> raw;for(auto& s:args)raw.push_back(s.data());raw.push_back(nullptr);execv(binary.c_str(),raw.data());_exit(127);
    }
    int status = 0;require(waitpid(pid, &status, 0) == pid, "wait failed");return WIFEXITED(status) ? WEXITSTATUS(status) : 128;
}
}
int main(int argc, char** argv) {
    if (argc != 2) return 1;
    auto pattern = (fs::temp_directory_path() / "artbl-pedestal-sum.XXXXXX").string();if (!mkdtemp(pattern.data())) return 1;const fs::path directory(pattern);
    try {
        fixture(directory / "pedestal.root", true);fixture(directory / "target.root", false);
        require(execute(argv[1], directory / "pedestal.root", directory / "target.root", directory / "output") == 0, "sum calibration failed");
        const auto rows = table(directory / "output/pedestal_sum.tsv");require(rows.size() == 4, "missing channels");
        require(rows[0].at("status") == "ok" && rows[0].at("points") == "5", "Gaussian fit failed");
        require(std::abs(std::stod(rows[0].at("mean_adc")) - 500) < 0.3 && std::abs(std::stod(rows[0].at("sigma_adc")) - 8) < 0.4, "Gaussian parameters not recovered");
        require(rows[0].at("target_valid_windows") == "4", "incomplete windows were accepted");
        require(rows[1].at("status") == "insufficient_spread" && rows[2].at("status") == "no_full_window" && rows[3].at("status") == "no_samples", "failed/absent channel was silently calibrated");
        TFile file((directory / "output/pedestal_sum.root").c_str(), "READ");auto* tree = file.Get<TTree>("adc_corrections");require(tree && tree->GetEntries() == 4, "wrong raw-sum entry count");
        require(!file.Get("adc_abs_ch1")&&!tree->GetBranch("abs_adc")&&!tree->GetBranch("signed_adc")&&!tree->GetBranch("baseline_adc"),"removed ADC corrections still produced");
        const auto* method = file.Get<TNamed>("fit_method");
        require(method && std::string(method->GetTitle()).find("chi-square") != std::string::npos, "missing chi-square provenance");
        auto* source = file.Get<TH1D>("pedestal_sum_ch1");auto* gaussian = file.Get<TF1>("pedestal_gaussian_ch1");
        auto* fit = file.Get<TFitResult>("pedestal_fit_result_ch1");require(source && gaussian && fit, "missing fit artifacts");
        double expectedChi2 = 0;int fittedBins = 0;
        for (int bin = 1; bin <= source->GetNbinsX(); ++bin) {
            const double x = source->GetBinCenter(bin), observed = source->GetBinContent(bin), error = source->GetBinError(bin);
            if (x < gaussian->GetXmin() || x > gaussian->GetXmax() || error <= 0) continue;
            const auto residual = observed - gaussian->Eval(x);expectedChi2 += residual * residual / (error * error);++fittedBins;
        }
        require(std::abs(fit->Chi2() - expectedChi2) < 1e-6 * std::max(1.0, expectedChi2), "fit objective is not observed-error chi-square");
        require(static_cast<int>(fit->Ndf()) == fittedBins - 3 && std::stoi(rows[0].at("ndf")) == fittedBins - 3, "wrong chi-square degrees of freedom");
        require(std::abs(std::stod(rows[0].at("chi2")) - expectedChi2) < 1e-6 * std::max(1.0, expectedChi2), "summary does not report chi-square");
        UInt_t channel = 0, raw = 0;Long64_t entry = 0;
        tree->SetBranchAddress("channel", &channel);tree->SetBranchAddress("entry", &entry);tree->SetBranchAddress("raw_sum_adc", &raw);
        const std::array<unsigned, 4> sums{450, 480, 500, 530};
        for (unsigned i = 0; i < 4; ++i) {
            require(tree->GetEntry(i) > 0, "cannot read raw ADC row");
            require(channel == 1 && entry == i && raw == sums[i], "raw waveform sum/source entry changed");
        }
        tree->ResetBranchAddresses();file.Close();
        require(execute(argv[1], directory / "pedestal.root", directory / "pedestal.root", directory / "same") == 0, "same pedestal/target input failed");
        const auto same = table(directory / "same/pedestal_sum.tsv");require(same[0].at("target_valid_windows") == "20000", "self-calibration lost samples");
        require(execute(argv[1], directory / "pedestal.root", directory / "target.root", directory / "three", "3") == 0, "arbitrary odd point count failed");
        TFile three((directory / "three/pedestal_sum.root").c_str(), "READ");auto* h3 = three.Get<TH1D>("target_raw_sum_ch1");require(h3 && h3->GetEntries() == 5 && h3->GetBinContent(h3->FindBin(50)) == 1, "three-point selection failed");
        for (auto sum : sums) require(h3->GetBinContent(h3->FindBin(3 * (sum / 5) - 2)) > 0, "point count ignored");
        three.Close();
        require(execute(argv[1], directory / "pedestal.root", directory / "target.root", directory / "even", "4") != 0 && !fs::exists(directory / "even"), "even points accepted");
        fixture(directory / "bad.root", true, true);
        require(execute(argv[1], directory / "bad.root", directory / "target.root", directory / "bad") != 0 && !fs::exists(directory / "bad"), "invalid ADC accepted");
        fixture(directory / "window_reference.root", true, false, true);fixture(directory / "window_target.root", false, false, true);
        const auto sourceBytes=fs::file_size(directory/"window_target.root");const auto sourceModified=fs::last_write_time(directory/"window_target.root");
        require(execute(argv[1],directory/"window_reference.root",directory/"window_target.root",directory/"window","5",
                        {"--adc-window-start-ns","250","--adc-window-end-ns","410","--adc-sample-rate-mhz","75","--ch","1"})==0,"analysis-window calibration failed");
        const auto windowRows=table(directory/"window/pedestal_sum.tsv");require(windowRows.size()==1&&windowRows[0].at("status")=="ok"&&windowRows[0].at("target_valid_windows")=="4","window count/calibration incorrect");
        {TFile selected((directory/"window/pedestal_sum.root").c_str());auto* hist=selected.Get<TH1D>("target_raw_sum_ch1");require(hist&&hist->GetEntries()==4,"wrong number of bounded sums");for(auto value:sums)require(hist->GetBinContent(hist->FindBin(value))==1,"global minimum/outside neighbor used");
         const auto* first=selected.Get<TParameter<Long64_t>>("adc_window_first_index");const auto* last=selected.Get<TParameter<Long64_t>>("adc_window_last_index");require(first&&last&&first->GetVal()==19&&last->GetVal()==30,"window not recorded");}
        require(fs::file_size(directory/"window_target.root")==sourceBytes&&fs::last_write_time(directory/"window_target.root")==sourceModified,"input waveform file cropped");
        chronologicalFixture(directory/"chronological.root");
        const std::vector<std::string> sliceOptions{"--time-slices","5","--ch","1","--fit-min","450","--fit-max","600"};
        require(execute(argv[1],directory/"chronological.root",directory/"chronological.root",directory/"slices","5",sliceOptions)==0,"time-sliced calibration failed");
        const auto parts=table(directory/"slices/pedestal_time_slices.tsv");require(parts.size()==5,"wrong number of chronological fit rows");
        unsigned total=0;
        for(unsigned i=0;i<5;++i){
            require(parts[i].at("status")=="ok","slice Gaussian fit failed");
            require(std::stoul(parts[i].at("input_events"))==(i<3?2001u:2000u),"partitions were not equal-count before ADC cuts");
            require(std::abs(std::stod(parts[i].at("mean_adc"))-(500+10*i))<.8&&std::abs(std::stod(parts[i].at("sigma_adc"))-8)<.8,"slice time ordering or Gaussian recovery failed");
            require(parts[i].at("fit_min_adc")=="450"&&parts[i].at("fit_max_adc")=="600","shared manual range lost");
            total+=std::stoul(parts[i].at("input_events"));
            TFile part((directory/("slices/slice_"+std::to_string(i+1)+"_pedestal_sum.root")).c_str());
            auto* values=part.Get<TTree>("adc_corrections");require(values,"slice raw entry identities missing");
            Long64_t source=0;values->SetBranchAddress("entry",&source);
            const auto begin=std::stoul(parts[i].at("first_time_rank")),end=std::stoul(parts[i].at("last_time_rank"));
            for(Long64_t j=0;j<values->GetEntries();++j){require(values->GetEntry(j)>0,"cannot read slice sum");auto rank=static_cast<unsigned long>((source*37)%10003);require(rank>=begin&&rank<=end&&rank%333&&rank%613,"invalid, missing-stamp or wrong-time entry entered slice fit");}
            values->ResetBranchAddresses();
        }
        require(total==10003,"partition events lost/duplicated");
        {TFile summary((directory/"slices/pedestal_time_slices.root").c_str());
         require(summary.Get<TParameter<Long64_t>>("missing_timestamp_entries")->GetVal()==1,"missing timestamp count lost");
         auto* membership=summary.Get<TTree>("time_partitions");require(membership&&membership->GetEntries()==10003,"incomplete membership audit");
         Long64_t entry=0,rank=0,ticks=0,first=0;UInt_t slice=0;
         membership->SetBranchAddress("entry",&entry);membership->SetBranchAddress("time_rank",&rank);membership->SetBranchAddress("timestamp_ticks",&ticks);membership->SetBranchAddress("slice",&slice);
         for(Long64_t j=0;j<10003;++j){require(membership->GetEntry(j)>0,"membership read failed");if(!j)first=ticks;const auto expectedSlice=j<6003?j/2001+1:(j-6003)/2000+4;require(rank==j&&(entry*37)%10003==j&&ticks-first==j*2*1024*1024&&slice==expectedSlice,"counter wrap, sort or partition boundary wrong");}
         membership->ResetBranchAddresses();}
        require(execute(argv[1],directory/"chronological.root",directory/"chronological.root",directory/"slices","5",sliceOptions)==0,"rerunning time-sliced output failed");
        require(execute(argv[1],directory/"pedestal.root",directory/"target.root",directory/"split_wrong_target","5",sliceOptions)!=0&&!fs::exists(directory/"split_wrong_target"),"different target silently time-sliced");
        require(execute(argv[1],directory/"pedestal.root",directory/"pedestal.root",directory/"split_no_time","5",sliceOptions)!=0&&!fs::exists(directory/"split_no_time"),"missing timestamps silently sorted by entry");
        fs::remove_all(directory);std::cout << "Gaussian recovery, arbitrary sums, source entries, edge/tie exclusion, missing data and raw-only calibration verified.\n";
    } catch (const std::exception& error) {std::cerr << error.what() << "\nTest artifacts: " << directory << '\n';return 1;}return 0;
}
