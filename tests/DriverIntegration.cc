#include "Driver.h"
#include <fcntl.h>
#include <iostream>
#include <sys/file.h>
#include <unistd.h>
using namespace artbl::cli;
namespace {
int checks = 0;
void check(bool result, const std::string& message) { ++checks; ensure(result, message); }
void touch(const fs::path& path) { fs::create_directories(path.parent_path()); writeText(path, "fixture"); }
int fakeChild(int argc, char** argv) {
    const std::string name = fs::path(argv[0]).filename();
    const fs::path project = getenv("ARTBL_PROJECT_DIR");
    const auto record = project / "calls.json";
    auto calls = fs::exists(record) ? readJson(record) : Json::array();
    calls.push_back(Words(argv, argv + argc)); writeJson(record, calls);
    const auto option = [&](const std::string& key) {
        for (int i = 1; i + 1 < argc; ++i) if (argv[i] == key) return std::string(argv[i + 1]);
        throw std::runtime_error("Fake child missing " + key);
    };
    std::cout << "fixture child " << name << '\n'; std::cerr << "fixture stderr\n";
    if (const auto* fail = getenv("ARTBL_TEST_FAIL")) if (name == fail) return 19;
    if (name == "decode_raw") {
        const auto rid = runId(std::stoi(argv[1])); const auto directory = fs::path(option("--output-dir")) / rid;
        touch(directory / ("run" + rid + ".root")); touch(directory / ("rayraw0_run" + rid + ".tree.root"));
    } else if (name == "build_events") touch(fs::path(argv[3]) / "events.root");
    else if (name == "analyze_qtc_landau") touch(fs::path(argv[2]) / "qtc_landau.root");
    else if (name == "analyze_adc_baseline") touch(fs::path(argv[2]) / "adc_baseline.root");
    else if (name == "analyze_pedestal_sum") touch(fs::path(argv[3]) / "pedestal_sum.root");
    return 0;
}
struct Temporary {
    fs::path path;
    Temporary() { std::string pattern = "/tmp/artbl-driver-test.XXXXXX"; ensure(mkdtemp(pattern.data()), "mkdtemp"); path = pattern; }
    ~Temporary() { std::error_code error; fs::remove_all(path, error); }
};
std::string readText(const fs::path& path) { std::ifstream stream(path); return {std::istreambuf_iterator<char>(stream), {}}; }
}
int main(int argc, char** argv) {
    try {
        if (fs::path(argv[0]).filename() != "test_driver_integration") return fakeChild(argc, argv);
        ensure(argc == 3, "Expected driver and source project");
        const fs::path driver = resolved(argv[1]), source = argv[2]; Temporary tmp;
        const auto project = tmp.path / "project with spaces $(not-a-command)";
        fs::create_directories(project / "config"); fs::create_directories(project / "build");
        auto settings = loadAnalysis(source / "config/analysis.json");
        settings["qtc_pair_sums"]["fixed_scales"] = nullptr;
        settings["adc_pair_sums"]["fixed_scales"] = nullptr;
        settings["adc_signed_peaks"]["pedestal_roots"] = Json::object();
        settings["detector_correlations"]["qtc_scales"] = (project / "qtc scales.tsv").string();
        touch(project / "qtc scales.tsv");
        writeJson(project / "config/analysis.json", settings);
        auto framework = readJson(source / "config/framework.json");
        framework["raw_dir"] = (project / "raw").string();
        writeJson(project / "config/framework.json", framework);
        writeText(project / "config/efficiency_scan.tsv", "run\tx\ty\tstatus\n1172\t0\t0\tuse\n");
        const auto self = fs::read_symlink("/proc/self/exe");
        Words binaries{"decode_raw", "build_events", "analyze_tof", "analyze_tof_pairs", "analyze_efficiency", "analyze_qtc_landau", "analyze_qtc_pair_sums", "analyze_event_qtc_tof", "analyze_adc_time", "analyze_adc_peak_sums", "analyze_adc_baseline", "fit_adc_baseline", "subtract_adc_pedestal", "subtract_adc_template", "analyze_adc_baseline_pairs", "analyze_adc_threshold_efficiency", "plot_efficiency_map"};
        for (const auto& job : diagnosticPlan(diagnosticAnalyses(), settings, "001172", "/a", "/r", {"rayraw0_run001172.tree.root"}, "/o")) binaries.push_back(job.binary);
        for (const auto& name : unique(binaries)) fs::create_symlink(self, project / "build" / name);
        setenv("ARTBL_PROJECT_DIR", project.c_str(), 1);
        const auto capture = tmp.path / "driver.log";
        const auto invoke = [&](Words args) {
            Words command{driver.string()}; append(command, args); writeText(capture, ""); return launch(command, capture);
        };
        const auto callsPath = project / "calls.json";
        const auto clearCalls = [&] { fs::remove(callsPath); };
        const auto calls = [&] { return fs::exists(callsPath) ? readJson(callsPath) : Json::array(); };
        const auto directory = project / "decoded/001172";
        touch(directory / "run001172.root"); touch(directory / "rayraw0_run001172.tree.root");
        const auto decoded = (project / "decoded").string();
        const auto runOutput=project/"output/001172";
        // Unsupported selections must fail before mkdir, decode, build or analysis.
        const auto rejected=project/"unsupported output";
        check(invoke({"1172","--analysis","tof","--decoded-dir",decoded,"--output-dir",rejected.string()})!=0, "TOF accepted unselected mode");
        check(calls().empty()&&!fs::exists(rejected)&&readText(capture).find("add --from-events")!=std::string::npos,"mode error had side effects or no guidance");
        check(invoke({"1172","--from-events","--analysis","timestamps","--output-dir",rejected.string()})!=0&&calls().empty()&&!fs::exists(rejected),"physical diagnostics silently read all hits");
        check(invoke({"1172","--analysis","adc_baseline,timestamps,tof","--decoded-dir",decoded,"--output-dir",rejected.string()})!=0&&calls().empty()&&!fs::exists(rejected),"mixed selection partially executed");
        for(const auto& name:{"adc_pedestal_subtract","adc_pedestal_template","adc_baseline_pair_sums","adc_threshold_efficiency"}) {
            check(invoke({"1172","--analysis",name,"--output-dir",rejected.string()})!=0&&calls().empty()&&!fs::exists(rejected),"saved selected histogram bypassed mode guard");
        }
        const auto dryOutput=project/"not created";
        check(invoke({"1172","--analysis","all","--decoded-dir",decoded,"--output-dir",dryOutput.string(),"--dry-run"})==0,readText(capture));
        check(!fs::exists(dryOutput)&&calls().empty(),"dry-run wrote output/executed jobs");
        check(readText(capture).find("build_events")==std::string::npos&&readText(capture).find("export_timestamps")!=std::string::npos&&readText(capture).find("--input-source rayraw")!=std::string::npos,"raw all lost mode/source");
        // No flag: only decoded RAYRAW, including the default source and axis.
        check(invoke({"1172","--analysis","adc_baseline","--decoded-dir",decoded})==0,readText(capture));
        auto executed=calls();
        check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="analyze_adc_baseline"&&executed[0][1]==(directory/"rayraw0_run001172.tree.root").string()&&executed[0][2]==(runOutput/"diagnostics/rayraw0/adc_baseline").string()&&has(words(executed[0]),"rayraw"),"no-flag baseline used physics or rebuilt events");
        check(!fs::exists(runOutput/"events"),"raw analysis created physics events");
        fs::path log;
        for(const auto& entry:fs::directory_iterator(runOutput))if(fs::is_regular_file(entry.path()/"jobs.json"))log=entry.path();
        check(!log.empty()&&readJson(log/"analysis_input.json")["mode"]=="rayraw","input-mode journal missing");
        check(readText(log/"adc_baseline_rayraw0.log").find("fixture stderr")!=std::string::npos,"child stderr lost");
        clearCalls();
        check(invoke({"1172","--analysis","adc_baseline_gaussian"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&executed[0][1]==(runOutput/"diagnostics/rayraw0/adc_baseline/adc_baseline.root").string(),"no-flag Gaussian fitted selected baseline");
        clearCalls();
        check(invoke({"1172","--analysis","adc_time","--decoded-dir",decoded})==0,readText(capture));
        executed=calls();check(executed.size()==1&&has(words(executed[0]),"rayraw")&&has(words(executed[0]),"sample"),"no-flag time did not select raw sample time");
        clearCalls();
        check(invoke({"1172","--analysis","pmt_qtc_qtc","--decoded-dir",decoded})==0,readText(capture));
        executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="plot_pmt_qtc_qtc"&&executed[0][1]==(directory/"run001172.root").string(),"unselected PMT did not use decoded AMANEQ");
        clearCalls();
        // Saved physics works without the manifest or any decoded files.
        touch(runOutput/"events/physics/events.root");
        fs::remove(runOutput/"inputs.json");fs::rename(project/"decoded",project/"decoded hidden");
        check(invoke({"1172","--from-events","--analysis","pmt_qtc_qtc"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="analyze_event_qtc_tof"&&executed[0][1]==(runOutput/"events/physics/events.root").string()&&has(words(executed[0]),"--pmt-qtc-only")&&!has(words(executed[0]),"--window-ns"),"physics PMT used raw input, rebuilt events or rematched hits");
        clearCalls();
        check(invoke({"1172","--from-events","--analysis","adc_baseline"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&executed[0][1]==(runOutput/"events/physics/events.root").string()&&executed[0][2]==(runOutput/"adc_baseline").string()&&has(words(executed[0]),"physics"),"flag baseline required raw inputs or wrong output");
        check(has(words(executed[0]),"--sample-window")&&!has(words(executed[0]),"--window"),"baseline index windows lost");
        clearCalls();
        check(invoke({"1172","--from-events","--analysis","adc_baseline_gaussian"})==0,readText(capture));
        check(calls().size()==1&&calls()[0][1]==(runOutput/"adc_baseline/adc_baseline.root").string(),"flag Gaussian fitted raw baseline");
        clearCalls();
        check(invoke({"1172","--from-events","--analysis","adc_time","--adc-time-axis","index"})==0,readText(capture));
        check(calls().size()==1&&has(words(calls()[0]),"index")&&calls()[0][1]==(runOutput/"events/physics/events.root").string(),"flag time rebuilt/read raw data");
        clearCalls();
        check(invoke({"1172","--from-events"})==0,readText(capture));
        executed=calls();check(executed.size()==3&&fs::path(string(executed[0][0])).filename()=="analyze_tof"&&fs::path(string(executed[1][0])).filename()=="analyze_tof_pairs"&&fs::path(string(executed[2][0])).filename()=="analyze_efficiency","physics default rebuilt events");
        clearCalls();
        check(invoke({"1172","--from-events","--analysis","qtc_pair_sums"})==0&&calls().size()==2,"missing QTC calibration not generated");
        clearCalls();check(invoke({"1172","--from-events","--analysis","qtc_pair_sums"})==0&&calls().size()==1,"saved QTC calibration not reused");
        clearCalls();
        settings["adc_signed_peaks"]["pedestal_roots"]={{"rayraw0",(project/"reference/5 points.root").string()}};
        touch(project/"reference/5 points.root");writeJson(project/"config/analysis.json",settings);
        check(invoke({"1172","--from-events","--analysis","adc_signed_peaks","--adc-peak-model","poisson_gamma"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&has(words(executed[0]),"--target-events")&&!has(words(executed[0]),"--target-rayraw")&&executed[0][2]==(runOutput/"adc_signed_peaks_poisson_gamma").string(),"flag signed peaks did not automatically select event waveforms");
        clearCalls();
        fs::rename(project/"decoded hidden",project/"decoded");
        check(invoke({"1172","--analysis","adc_signed_peaks","--decoded-dir",decoded})==0,readText(capture));
        check(calls().size()==1&&has(words(calls()[0]),"--target-rayraw")&&!has(words(calls()[0]),"--target-events"),"no-flag signed peaks read events");
        clearCalls();
        // Every source alias is subordinate to the population flag, in either order.
        check(invoke({"1172","--analysis","adc_baseline","--adc-baseline-source","physics"})!=0&&calls().empty(),"source override bypassed absent flag");
        check(invoke({"1172","--analysis","adc_time","--adc-time-source","rayraw","--from-events"})!=0&&calls().empty(),"source override bypassed present flag");
        check(invoke({"1172","--analysis","adc_signed_peaks","--adc-peak-source","rayraw","--from-events"})!=0&&calls().empty(),"peak override bypassed flag");
        // Saved-histogram analyses still require the flag and keep fixed calibration paths.
        touch(runOutput.parent_path()/"001173/diagnostics/rayraw0/adc_baseline/adc_baseline.root");
        touch(runOutput.parent_path()/"001173/diagnostics/rayraw0/adc_baseline_gaussian/adc_baseline_gaussian.root");
        for(const auto& pair:std::vector<std::pair<std::string,std::string>>{{"adc_pedestal_subtract","subtract_adc_pedestal"},{"adc_pedestal_template","subtract_adc_template"},{"adc_baseline_pair_sums","analyze_adc_baseline_pairs"},{"adc_threshold_efficiency","analyze_adc_threshold_efficiency"}}) {
            clearCalls();check(invoke({"1172","--from-events","--analysis",pair.first})==0,readText(capture));
            executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()==pair.second,"saved histogram job decoded/rebuilt events");
            clearCalls();check(invoke({"1172","--from-events","--analysis",pair.first,"--dry-run"})==0&&calls().empty(),"saved physical histogram dry-run ran children");
        }
        clearCalls();
        const auto absent=project/"absent events";
        check(invoke({"1172","--from-events","--analysis","adc_baseline","--output-dir",absent.string()})!=0&&calls().empty(),"missing events silently decoded/built/fell back");
        clearCalls();
        // Raw-only pedestal runs do not require AMANEQ or physical events.
        touch(project/"raw/run001173.dat");
        check(invoke({"1173","--analysis","adc_time"})==0,readText(capture));
        check(calls().size()==2&&fs::path(string(calls()[0][0])).filename()=="decode_raw"&&fs::path(string(calls()[1][0])).filename()=="analyze_adc_time","no-flag raw run built events");
        clearCalls();
        fs::remove(directory/"run001172.root");
        check(invoke({"1172","--analysis","adc_baseline","--decoded-dir",decoded})==0&&calls().size()==1,"raw baseline required AMANEQ");
        clearCalls();
        check(invoke({"1172","--analysis","pedestal_sum","--decoded-dir",decoded,"--pedestal-points","5"})==0&&calls().size()==1,"pedestal sum required physics/AMANEQ");
        clearCalls();
        check(invoke({"1172","--analysis","adc_time","--decoded-dir",decoded,"--adc-time-axis","l0"})!=0&&calls().empty(),"raw L0 request executed children");
        // Stop on child failure and protect concurrent runs as before.
        setenv("ARTBL_TEST_FAIL","analyze_tof",1);
        check(invoke({"1172","--from-events","--analysis","tof"})!=0&&calls().size()==1,"child failure did not stop next job");
        unsetenv("ARTBL_TEST_FAIL");clearCalls();
        const int lock=open((runOutput/".lock").c_str(),O_RDWR|O_CLOEXEC);
        ensure(lock>=0&&flock(lock,LOCK_EX|LOCK_NB)==0,"cannot hold test lock");
        const int locked=invoke({"1172","--from-events","--analysis","tof"});close(lock);
        check(locked!=0&&calls().empty()&&readText(capture).find("Another framework process")!=std::string::npos,"concurrent run not rejected");
        check(invoke({"map","--series","rayraw_ch1","--rayraw-adc"})==0&&calls().size()==1,"map changed");
        std::cout << checks << " driver execution checks passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
