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
        const auto dryOutput = project / "not created";
        check(invoke({"1172", "--analysis", "all", "--decoded-dir", decoded, "--output-dir", dryOutput.string(), "--dry-run"}) == 0, readText(capture));
        check(!fs::exists(dryOutput) && calls().empty(), "Dry-run wrote output or executed children");
        check(readText(capture).find("build_events") != std::string::npos && readText(capture).find("export_timestamps") != std::string::npos, "Dry-run lost jobs");
        check(invoke({"1172", "--decoded-dir", decoded}) == 0, readText(capture));
        const auto runOutput = project / "output/001172";
        auto executed = calls();
        check(executed.size() == 4 && fs::path(string(executed[0][0])).filename() == "build_events", "Default build/analysis order changed");
        check(fs::path(string(executed[1][0])).filename() == "analyze_tof" && fs::path(string(executed[2][0])).filename() == "analyze_tof_pairs" && fs::path(string(executed[3][0])).filename() == "analyze_efficiency", "Default analysis jobs changed");
        check(executed[0][1] == (directory / "run001172.root").string(), "Spaced path split or shell expansion");
        check(readJson(runOutput / "inputs.json")["decoded_directory"] == directory.string(), "Decoded input manifest missing");
        fs::path log;
        for (const auto& entry : fs::directory_iterator(runOutput)) if (fs::is_regular_file(entry.path() / "jobs.json")) log = entry.path();
        check(!log.empty(), "Missing job journal");
        check(readJson(log / "jobs.json").size() == 4 && readJson(log / "analysis_configuration.json")["adc_sample_window_ns"] == settings["adc_sample_window_ns"], "Missing command/configuration snapshots");
        const auto childLog = readText(log / "build_events.log");
        check(childLog.find("fixture child") != std::string::npos && childLog.find("fixture stderr") != std::string::npos, "Child stdout/stderr lost");
        check(readText(log / "tof_fits.tsv").find("pedestal_ns") != std::string::npos && fs::is_regular_file(log / "tof_pairs.tsv"), "TOF fit/cut tables not saved");
        clearCalls();
        check(invoke({"1172", "--from-events", "--analysis", "adc_time", "--adc-time-axis", "index", "--adc-time-channels", "1,2,5,6"}) == 0, readText(capture));
        check(calls().size() == 1 && fs::path(string(calls()[0][0])).filename() == "analyze_adc_time" && string(calls()[0][2]).find("adc_time_index") != std::string::npos, "Saved events rebuilt or wrong time axis");
        clearCalls();
        const auto baselineManifest=readText(runOutput/"inputs.json");fs::remove(runOutput/"inputs.json");
        check(invoke({"1172","--from-events","--analysis","adc_baseline"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&executed[0][1]==(runOutput/"events/physics/events.root").string()&&executed[0][2]==(runOutput/"adc_baseline").string(),"baseline physics route rebuilt/read decoded data");
        check(has(words(executed[0]),"--sample-window")&&!has(words(executed[0]),"--window")&&has(words(executed[0]),text(settings["adc_baseline"]["windows_samples"]["2"][0])),"channel-dependent baseline windows lost");
        clearCalls();
        check(invoke({"1172","--analysis","adc_baseline_gaussian"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="fit_adc_baseline"&&executed[0][1]==(runOutput/"adc_baseline/adc_baseline.root").string(),"saved Gaussian fit rebuilt events or required decoded inputs");
        clearCalls();
        check(invoke({"1172","--analysis","adc_baseline_gaussian","--dry-run"})==0&&calls().empty(),"saved Gaussian dry-run incorrectly required decoded/event inputs");
        touch(runOutput/"diagnostics/rayraw0/adc_baseline/adc_baseline.root");
        touch(runOutput.parent_path()/"001173/diagnostics/rayraw0/adc_baseline_gaussian/adc_baseline_gaussian.root");
        clearCalls();
        check(invoke({"1172","--analysis","adc_pedestal_subtract"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="subtract_adc_pedestal"&&executed[0][3]==(runOutput/"adc_baseline/adc_baseline.root").string(),"pedestal subtraction rebuilt events or used wrong selected source");
        clearCalls();
        check(invoke({"1172","--analysis","adc_pedestal_subtract","--dry-run"})==0&&calls().empty(),"saved subtraction dry-run required decoded inputs");
        touch(runOutput.parent_path()/"001173/diagnostics/rayraw0/adc_baseline/adc_baseline.root");
        clearCalls();
        check(invoke({"1172","--analysis","adc_pedestal_template"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="subtract_adc_template"&&executed[0][1]==(runOutput.parent_path()/"001173/diagnostics/rayraw0/adc_baseline/adc_baseline.root").string(),"template analysis required Gaussian calibration, decoded data or event building");
        clearCalls();check(invoke({"1172","--analysis","adc_pedestal_template","--dry-run"})==0&&calls().empty(),"saved template dry-run executed child");
        clearCalls();check(invoke({"1172","--analysis","adc_baseline_pair_sums"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="analyze_adc_baseline_pairs"&&executed[0][2]==(runOutput/"adc_baseline/adc_baseline.root").string()&&executed[0][4]==(runOutput/"diagnostics/rayraw0/adc_baseline/adc_baseline.root").string(),"baseline pair sums rebuilt events or used wrong calibration/normalization input");
        clearCalls();check(invoke({"1172","--analysis","adc_baseline_pair_sums","--dry-run"})==0&&calls().empty(),"saved pair sum dry-run required decoding");
        clearCalls();check(invoke({"1172","--analysis","adc_threshold_efficiency"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&fs::path(string(executed[0][0])).filename()=="analyze_adc_threshold_efficiency"&&executed[0][2]==(runOutput/"adc_baseline/adc_baseline.root").string(),"threshold route rebuilt events or required unselected normalization");
        clearCalls();check(invoke({"1172","--analysis","adc_threshold_efficiency","--dry-run"})==0&&calls().empty(),"threshold dry-run required decoding");
        writeText(runOutput/"inputs.json",baselineManifest);
        clearCalls();
        check(invoke({"1172", "--from-events", "--analysis", "qtc_pair_sums"}) == 0, readText(capture));
        check(calls().size() == 2 && fs::path(string(calls()[0][0])).filename() == "analyze_qtc_landau", "Missing pair calibration not generated");
        clearCalls();
        check(invoke({"1172", "--from-events", "--analysis", "qtc_pair_sums"}) == 0 && calls().size() == 1, "Saved QTC calibration not reused");
        clearCalls();
        check(invoke({"1172", "--from-events", "--analysis", "qtc_pair_sums", "--qtc-fit-range", "8", "150", "300"}) == 0 && calls().size() == 2, "Manual QTC range did not force calibration");
        clearCalls();
        settings["adc_signed_peaks"]["pedestal_roots"] = {{"rayraw0", (project / "reference/5 points.root").string()}};
        touch(project / "reference/5 points.root"); writeJson(project / "config/analysis.json", settings);
        check(invoke({"1172", "--decoded-dir", decoded, "--analysis", "adc_signed_peaks"}) == 0, readText(capture));
        executed = calls();
        check(executed.size() == 1 && executed[0][1] == (project / "reference/5 points.root").string(), "Fixed reference route changed");
        const auto fixedArgs = words(executed[0]);
        auto target = std::find(fixedArgs.begin(), fixedArgs.end(), "--target-rayraw");
        check(target != fixedArgs.end() && *(target + 1) == (directory / "rayraw0_run001172.tree.root").string(), "Fixed pedestal did not use current target waveform");
        check(!fs::exists(runOutput / "diagnostics/rayraw0/pedestal_sum/pedestal_sum.root"), "Fixed reference created an unwanted pedestal sum");
        clearCalls();
        // From-events physical ADC must work without any decoded inputs or manifest.
        const auto savedManifest=readText(runOutput/"inputs.json");fs::remove(runOutput/"inputs.json");
        fs::rename(project/"decoded",project/"decoded hidden");
        check(invoke({"1172","--from-events","--analysis","adc_signed_peaks","--adc-peak-source","physics"})==0,readText(capture));
        executed=calls();check(executed.size()==1&&executed[0][1]==(project/"reference/5 points.root").string()&&executed[0][2]==(runOutput/"adc_signed_peaks").string(),"Physical ADC reference/output wrong or event rebuild triggered");
        const auto physicalArgs=words(executed[0]);target=std::find(physicalArgs.begin(),physicalArgs.end(),"--target-events");
        check(target!=physicalArgs.end()&&*(target+1)==(runOutput/"events/physics/events.root").string()&&!has(physicalArgs,"--target-rayraw"),"Physical ADC read decoded RAYRAW instead of saved events");
        clearCalls();fs::rename(project/"decoded hidden",project/"decoded");writeText(runOutput/"inputs.json",savedManifest);
        check(invoke({"1172","--decoded-dir",decoded,"--analysis","adc_signed_peaks","--adc-peak-source","physics","--adc-peak-model","gaussian"})==0,readText(capture));
        executed=calls();check(executed.size()==2&&fs::path(string(executed[0][0])).filename()=="build_events"&&executed[1][2]==(runOutput/"adc_signed_peaks_gaussian").string(),"Physical ADC decode/build/model routing failed");
        clearCalls();
        check(invoke({"1172","--from-events","--analysis","tof","--adc-peak-source","physics"})!=0&&calls().empty(),"Invalid physical source selection executed jobs");
        clearCalls();
        setenv("ARTBL_TEST_FAIL", "analyze_tof", 1);
        const auto failOutput = project / "failed";
        check(invoke({"1172", "--decoded-dir", decoded, "--output-dir", failOutput.string()}) != 0 && calls().size() == 2, "Failure did not stop remaining jobs");
        unsetenv("ARTBL_TEST_FAIL");
        for (const auto& entry : fs::directory_iterator(failOutput / "001172")) if (fs::exists(entry.path() / "jobs.json")) {
            auto journal = readJson(entry.path() / "jobs.json"); check(journal.size() == 2 && journal[1]["exit_code"] == 19, "Failed job status lost");
        }
        clearCalls();
        const int lock = open((runOutput / ".lock").c_str(), O_RDWR | O_CLOEXEC);
        ensure(lock >= 0 && flock(lock, LOCK_EX | LOCK_NB) == 0, "Cannot hold test lock");
        const int lockedStatus = invoke({"1172", "--from-events", "--analysis", "tof"}); close(lock);
        check(lockedStatus != 0 && calls().empty() && readText(capture).find("Another framework process") != std::string::npos, "Concurrent run was not rejected");
        check(invoke({"1172", "--analysis", "adc_time", "--adc-time-bin-width", "nan"}) != 0 && calls().empty(), "Invalid config executed child");
        clearCalls();
        check(invoke({"map", "--series", "rayraw_ch1", "--rayraw-adc"}) == 0 && calls().size() == 1, "Map subcommand failed");
        check(calls()[0][1] == (project / "config/efficiency_scan.tsv").string(), "Map positions path changed");
        clearCalls();
        touch(project / "raw/run001173.dat");
        check(invoke({"1173", "--analysis", "adc_time"}) == 0, readText(capture));
        check(calls().size() == 3 && fs::path(string(calls()[0][0])).filename() == "decode_raw" && fs::path(string(calls()[1][0])).filename() == "build_events", "Raw decode/build path broken");
        clearCalls();
        settings["adc_signed_peaks"]["pedestal_roots"] = Json::object(); settings["rayraw_streams"] = "all";
        writeJson(project / "config/analysis.json", settings);
        fs::remove(directory / "run001172.root");
        check(invoke({"1172", "--decoded-dir", decoded, "--analysis", "pedestal_sum", "--pedestal-points", "5"}) == 0 && calls().size() == 1, "Pedestal sum incorrectly required AMANEQ");
        clearCalls();
        touch(directory / "rayraw1_run001172.tree.root");
        const auto rayrawOutput=project/"rayraw only";
        check(invoke({"1172","--analysis","adc_time","--adc-time-source","rayraw","--decoded-dir",decoded,"--output-dir",rayrawOutput.string()})==0,readText(capture));
        executed=calls();
        check(executed.size()==2&&fs::path(string(executed[0][0])).filename()=="analyze_adc_time"&&!fs::exists(rayrawOutput/"001172/events"),"RAYRAW adc_time rebuilt or required physics events");
        for(const auto& row:executed){const auto args=words(row);auto axis=std::find(args.begin(),args.end(),"--time-axis");check(axis!=args.end()&&*(axis+1)=="sample"&&has(args,"--input-source")&&has(args,"rayraw"),"RAYRAW adc_time default source/axis incorrect");}
        clearCalls();
        check(invoke({"1172","--analysis","adc_time","--adc-time-source","rayraw","--adc-time-axis","index","--decoded-dir",decoded,"--output-dir",rayrawOutput.string()})==0&&calls().size()==2,"RAYRAW sample-index CLI failed");
        clearCalls();
        check(invoke({"1172","--analysis","adc_time","--adc-time-source","rayraw","--adc-time-axis","l0","--decoded-dir",decoded})!=0&&calls().empty(),"Invalid RAYRAW L0 request executed child");
        clearCalls();
        check(invoke({"1172","--analysis","adc_baseline","--adc-baseline-source","rayraw","--decoded-dir",decoded})==0,readText(capture));
        executed=calls();check(executed.size()==2,"baseline RAYRAW path required AMANEQ or built events");
        for(const auto& row:executed)check(fs::path(string(row[0])).filename()=="analyze_adc_baseline"&&has(words(row),"rayraw"),"wrong baseline RAYRAW command");
        clearCalls();
        check(invoke({"1172","--analysis","adc_baseline_gaussian","--adc-baseline-source","rayraw"})==0,readText(capture));
        executed=calls();check(executed.size()==2,"saved RAYRAW Gaussian fit rebuilt or missed streams");
        for(const auto& row:executed)check(fs::path(string(row[0])).filename()=="fit_adc_baseline","Gaussian fit decoded waveforms again");
        clearCalls();
        check(invoke({"1172","--analysis","adc_baseline,adc_baseline_gaussian","--adc-baseline-source","rayraw","--decoded-dir",decoded,"--output-dir",(project/"new baseline outputs").string(),"--dry-run"})==0&&calls().empty(),"new RAYRAW baseline+Gaussian dry-run required existing fit input");
        clearCalls(); fs::remove_all(project / "decoded");
        check(invoke({"1172", "--from-events", "--analysis", "adc_signed_peaks"}) == 0 && calls().size() == 1, "Saved spectrum refit incorrectly required decoded files");
        std::cout << checks << " driver execution checks passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
