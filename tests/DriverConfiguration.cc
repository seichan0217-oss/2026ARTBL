#include "Driver.h"
#include <functional>
#include <iostream>
#include <unistd.h>
using namespace artbl::cli;
namespace {
int checks = 0;
void check(bool result, const std::string& message) { ++checks; ensure(result, message); }
void rejects(const std::function<void()>& action, const std::string& message) {
    bool failed = false;
    try { action(); } catch (const std::exception&) { failed = true; }
    check(failed, message);
}
struct Temporary {
    fs::path path;
    Temporary() { std::string pattern = "/tmp/artbl-config-test.XXXXXX"; ensure(mkdtemp(pattern.data()), "mkdtemp"); path = pattern; }
    ~Temporary() { std::error_code error; fs::remove_all(path, error); }
};
const Job& job(const std::vector<Job>& jobs, const std::string& label) {
    const auto found = std::find_if(jobs.begin(), jobs.end(), [&](const auto& value) { return value.label == label; });
    ensure(found != jobs.end(), "Missing job: " + label); return *found;
}
std::string option(const Job& job, const std::string& key) {
    const auto found = std::find(job.arguments.begin(), job.arguments.end(), key);
    ensure(found != job.arguments.end() && found + 1 != job.arguments.end(), "Missing option: " + key); return *(found + 1);
}
}
int main(int argc, char** argv) {
    try {
        ensure(argc == 2, "Expected project directory"); const fs::path project = argv[1]; Temporary tmp;
        auto config = loadAnalysis(project / "config/analysis.json");
        config["qtc_pair_sums"]["fixed_scales"] = nullptr;
        config["adc_pair_sums"]["fixed_scales"] = nullptr;
        config["adc_signed_peaks"]["pedestal_roots"] = Json::object();
        const auto validate = [&](const Json& value) { const auto path = tmp.path / "analysis.json"; writeJson(path, value); return loadAnalysis(path); };
        {auto invalid=config;invalid["detector_correlations"]["mip_selection"]={{"policy","reject_both_high"},{"basis","both_ends"},{"threshold",1.6},{"fit_root",nullptr}};rejects([&]{validate(invalid);},"MIP selection accepted missing fit reference");}
        check(selectAnalyses("both") == Words({"tof", "tof_pairs", "efficiency"}), "Default analyses changed");
        check(selectAnalyses("tof,tof_pairs,tof") == Words({"tof", "tof_pairs"}), "Selection order/deduplication");
        rejects([] { selectAnalyses("adc_peaks"); }, "Removed absolute ADC analysis accepted");
        rejects([] { selectAnalyses("tof,unknown"); }, "Unknown analysis accepted");
        rejects([] { selectAnalyses("tof,"); }, "Empty analysis accepted");
        const Words dual{"adc_time","adc_baseline","adc_baseline_gaussian","adc_signed_peaks"};
        for(const auto& name:selectAnalyses("all")) {
            const bool physical=has(coreAnalyses(),name)||has(dual,name)||name=="pmt_qtc_qtc";
            const bool raw=has(diagnosticAnalyses(),name)||has(dual,name);
            for(bool fromEvents:{false,true}) {
                const bool supported=fromEvents?physical:raw;
                if(supported)check(analysesForMode(name,fromEvents)==selectAnalyses(name),"mode lost analysis "+name);
                else rejects([&]{analysesForMode(name,fromEvents);},"unsupported mode accepted "+name);
            }
        }
        rejects([]{analysesForMode("both",false);},"default physics group accepted without flag");
        rejects([]{analysesForMode("all,tof",false);},"all concealed explicit physics request");
        rejects([]{analysesForMode("adc_time,timestamps",true);},"mixed unsupported group accepted");
        check(analysesForMode("all",false).size()==22&&analysesForMode("all",true).size()==16,"all did not select supported modes");
        for(const auto& name:dual)for(bool fromEvents:{false,true}) {
            Words words{"1172","--analysis",name};if(fromEvents)words.push_back("--from-events");
            const auto args=parseArgs(words,project);
            const std::string expected=fromEvents?"physics":"rayraw";
            check(args.adcTimeSource==expected&&args.adcBaselineSource==expected&&args.adcPeakSource==expected,"flag failed to determine ADC source");
            if(name=="adc_time")check(args.adcTimeAxis==(fromEvents?"l0":"sample"),"default time axis disagrees with mode");
        }
        for(const auto& pair:std::vector<std::pair<std::string,std::string>>{{"adc_time","--adc-time-source"},{"adc_baseline","--adc-baseline-source"},{"adc_signed_peaks","--adc-peak-source"}}) {
            rejects([&]{parseArgs({"1172","--analysis",pair.first,pair.second,"physics"},project);},"physics override bypassed missing flag");
            rejects([&]{parseArgs({"1172","--from-events","--analysis",pair.first,pair.second,"rayraw"},project);},"rayraw override bypassed physics flag");
            for(bool fromEvents:{false,true}) {
                Words args{"1172","--analysis",pair.first,pair.second,fromEvents?"physics":"rayraw"};if(fromEvents)args.push_back("--from-events");
                check(parseArgs(args,project).fromEvents==fromEvents,"compatible source alias rejected");
            }
        }
        const auto plan = [&](const Words& selected, const Json& c) {
            return diagnosticPlan(selected, c, "001172", "/decoded/run001172.root", "/decoded/rayraw0_run001172.tree.root",
                {"/decoded/rayraw0_run001172.tree.root", "/decoded/rayraw1_run001172.tree.root", "/decoded/rayraw2_run001172.tree.root"}, "/results/001172");
        };
        auto all = plan(diagnosticAnalyses(), config); std::set<std::string> labels;
        for (const auto& entry : all) check(labels.insert(entry.label).second, "Duplicate diagnostic label");
        for (const auto& name : diagnosticAnalyses()) {
            check(std::any_of(all.begin(), all.end(), [&](const auto& entry) {
                return entry.label.rfind(name, 0) == 0 || (name == "rayraw_pulse_height" && entry.label.rfind("pulse_height_", 0) == 0);
            }), "Analysis has no job: " + name);
        }
        auto settings = config;
        settings["rayraw_streams"] = Json::array({"rayraw2", "rayraw0", "rayraw2"});
        auto streams = plan({"timestamps"}, settings);
        check(streams.size() == 2 && streams[0].label == "timestamps_rayraw2" && streams[1].label == "timestamps_rayraw0", "Stream order/deduplication");
        check(option(streams[0], "--rayraw-root") == "/decoded/rayraw2_run001172.tree.root", "Explicit stream routing");
        settings["rayraw_streams"] = Json::array({"rayraw9"}); rejects([&] { plan({"timestamps"}, settings); }, "Missing stream accepted");
        settings = config; settings["rayraw_streams"] = "physics";
        check(plan({"waveforms"}, settings).size() == config["waveforms"]["entries"].size(), "Physics stream selection");
        settings = config; settings["rayraw_pulse_height"]["modes"] = Json::array({"all", "matched", "both", "mcppmt"});
        const auto pulse = plan({"rayraw_pulse_height"}, settings);
        check(!has(job(pulse, "pulse_height_rayraw0_all").arguments, "--window-ns"), "Unmatched pulse got matching flags");
        check(has(job(pulse, "pulse_height_rayraw0_matched").arguments, "--hr"), "Matched pulse missing HR selection");
        check(!has(job(pulse, "pulse_height_rayraw0_mcppmt").arguments, "--hr") && has(job(pulse, "pulse_height_rayraw0_mcppmt").arguments, "--coincidence-window-ns"), "MCP pulse flags");
        settings = config; settings["pedestal_sum"]["reference_run"] = 1173; settings["pedestal_sum"]["reference_decoded_dir"] = "/reference";
        const auto pedestal = job(plan({"pedestal_sum"}, settings), "pedestal_sum_rayraw1");
        check(pedestal.arguments[0] == "/reference/001173/rayraw1_run001173.tree.root" && pedestal.arguments[1] == "/decoded/rayraw1_run001172.tree.root", "Pedestal reference/target swapped");
        settings["adc_sample_window_ns"] = Json::array({250, 410});
        check(option(job(plan({"pedestal_sum"}, settings), "pedestal_sum_rayraw1"), "--adc-window-end-ns") == "410", "ADC sample window lost");
        settings=config;settings["pedestal_sum"]["time_slices"]=5;
        const auto sliced=job(plan({"pedestal_sum"},settings),"pedestal_sum_rayraw0");
        check(option(sliced,"--time-slices")=="5"&&sliced.arguments[2]=="/results/001172/diagnostics/rayraw0/pedestal_sum_time_slices_5","time slices would overwrite fixed pedestal output");
        auto slicedArgs=parseArgs({"1173","--analysis","pedestal_sum","--pedestal-time-slices","5"},project);applyOverrides(slicedArgs);
        check(slicedArgs.analysisSettings["pedestal_sum"]["time_slices"]==5,"time-slice CLI lost");
        settings = config; settings["adc_signed_peaks"]["pedestal_roots"] = {{"rayraw0", "/reference/five.root"}};
        const auto fixed = adcSignedJob(settings, "rayraw0", "/results", "", "", "/decoded/target.root", "001172");
        check(fixed.arguments[0] == "/reference/five.root" && option(fixed, "--target-run") == "1172" && option(fixed, "--points") == "5", "Fixed pedestal target identity");
        rejects([&] { adcSignedJob(settings, "rayraw0", "/results"); }, "Fixed reference silently reused as target");
        settings = config; settings["adc_signed_peaks"]["model"] = "poisson_gaussian"; settings["adc_signed_peaks"]["fixed_gain"] = 1;
        const auto gain = adcSignedJob(settings, "rayraw0", "/results");
        check(gain.arguments[1].find("_unscaled") != std::string::npos && option(gain, "--fixed-gain") == "1", "Fixed gain routing");
        const auto dependencies = plan({"pedestal_sum", "adc_pair_sums"}, config);
        check(job(dependencies, "adc_signed_peaks_rayraw0_for_pair_sums").binary == "analyze_adc_signed_peaks", "Pair calibration dependency missing");
        settings = config; settings["adc_pair_sums"]["fixed_scales"] = "/reference/scales.tsv";
        auto fixedPairs = plan({"pedestal_sum", "adc_pair_sums"}, settings);
        check(job(fixedPairs, "adc_pair_sums_rayraw0").arguments[1] == "-", "Fixed pair scales not used");
        check(std::none_of(fixedPairs.begin(), fixedPairs.end(), [](const auto& entry) { return entry.binary == "analyze_adc_signed_peaks"; }), "Unneeded calibration scheduled");
        settings = config; settings["detector_correlations"]["enabled"] = true; settings["detector_correlations"]["qtc_scales"] = "/reference/qtc.tsv";
        const auto panels = plan({"tof_qtc", "tof_adc", "adc_qtc"}, settings);
        check(has(job(panels, "tof_qtc_detectors").arguments, "--fit-pedestal") && has(job(panels, "adc_qtc_detectors_rayraw2").arguments, "--detector-pairs"), "Detector panels missing");
        const Json sampleWindows={{"1",Json::array({18,28})},{"2",Json::array({19,29})},{"5",Json::array({22,32})},{"6",Json::array({18,29})}};
        const auto configuredWindows=config["adc_baseline"]["windows_samples"];
        check(!config["adc_baseline"].contains("windows_ns"),"configuration did not normalize to sample indices");
        settings=config;settings["adc_sample_rate_mhz"]=100;
        check(validate(settings)["adc_baseline"]["windows_samples"]==configuredWindows,"sample-index windows depend on rate");
        settings=config;settings["adc_baseline"].erase("windows_samples");
        check(validate(settings)["adc_baseline"]["windows_samples"]==sampleWindows,"missing sample windows did not receive index defaults");
        settings=config;settings["adc_baseline"].erase("windows_samples");settings["adc_baseline"]["windows_ns"]={{"1",Json::array({250,350})},{"2",Json::array({280,350})}};
        const auto legacy=validate(settings);
        check(legacy["adc_baseline"]["windows_samples"]==Json({{"1",Json::array({19,26})},{"2",Json::array({21,26})}})&&!legacy["adc_baseline"].contains("windows_ns"),"legacy time bounds were not normalized to inclusive indices");
        settings=config;settings["adc_baseline"]["points"]=1;settings["adc_baseline"]["windows_samples"]={{"1",Json::array({0,0})}};
        check(validate(settings)["adc_baseline"]["windows_samples"]["1"]==Json::array({0,0}),"single-sample window at index zero rejected");
        for (const auto& mutate : std::vector<std::function<void(Json&)>>{
            [](auto& c) { c["pedestal_sum"]["points"] = 4; },
            [](auto& c) { c["pedestal_sum"]["time_slices"] = 0; },
            [](auto& c) { c["adc_sample_window_ns"] = Json::array({250, 251}); },
            [](auto& c) { c["adc_sample_rate_mhz"] = 0; },
            [](auto& c) { c["adc_baseline"]["windows_ns"]["2"] = Json::array({280,281}); },
            [](auto& c) { c["adc_baseline"]["windows_samples"]["1"] = Json::array({18,21}); },
            [](auto& c) { c["adc_baseline"]["windows_samples"]["1"] = Json::array({28,18}); },
            [](auto& c) { c["adc_baseline"]["windows_samples"]["1"] = Json::array({-1,28}); },
            [](auto& c) { c["adc_baseline"]["windows_samples"]["1"] = Json::array({18.5,28}); },
            [](auto& c) { c["adc_baseline"]["windows_samples"]["1"] = Json::array({18,4294967296LL}); },
            [](auto& c) { c["adc_baseline"]["windows_samples"]["32"] = Json::array({18,28}); },
            [](auto& c) { c["adc_baseline"]["windows_samples"] = Json::object(); },
            [](auto& c) { c["adc_baseline"].erase("windows_samples");c["adc_baseline"]["windows_ns"] = {{"1",Json::array({280,281})}}; },
            [](auto& c) { c["adc_baseline"]["points"] = 4; },
            [](auto& c) { c["adc_threshold_efficiency"]["quantile"] = 1; },
            [](auto& c) { c["adc_threshold_efficiency"]["pedestal_bin_width"] = 0; },
            [](auto& c) { c["adc_baseline_pair_sums"]["scale_run"] = -1; },
            [](auto& c) { c["adc_baseline_pair_sums"]["pairs"] = Json::array({Json::array({1,1})}); },
            [](auto& c) { c["adc_baseline_pair_sums"]["signal_fit_range"] = Json::array({-1,600}); },
            [](auto& c) { c["adc_baseline_pair_sums"]["signal_fit_ranges"] = {{"9",Json::array({50,600})}}; },
            [](auto& c) { c["adc_baseline_pair_sums"]["normalization_fit_ranges"] = {{"1,6",Json::array({-40,0})}}; },
            [](auto& c) { c["adc_baseline_pair_sums"]["bin_width"] = 0; },
            [](auto& c) { c["adc_pedestal_subtract"]["fit_range"] = Json::array({10,-10}); },
            [](auto& c) { c["adc_pedestal_subtract"]["fit_ranges"] = {{"2",Json::array({10,0})}}; },
            [](auto& c) { c["adc_pedestal_subtract"]["pedestal_run"] = -1; },
            [](auto& c) { c["adc_pedestal_template"]["fit_range"] = Json::array({10,-10}); },
            [](auto& c) { c["adc_pedestal_template"]["fit_ranges"] = {{"1",Json::array({0,0})}}; },
            [](auto& c) { c["adc_pedestal_template"]["pedestal_run"] = -1; },
            [](auto& c) { c["adc_pedestal_subtract"]["selected_fit_ranges"] = {{"1",Json::array({0,0})}}; },
            [](auto& c) { c["adc_baseline"]["gaussian_fit_range"] = Json::array({50,-50}); },
            [](auto& c) { c["adc_baseline"]["gaussian_fit_ranges"] = {{"2", Json::array({0,0})}}; },
            [](auto& c) { c["adc_signed_peaks"]["model"] = "unknown"; },
            [](auto& c) { c["adc_signed_peaks"]["fit_range"] = Json::array({600, 50}); },
            [](auto& c) { c["adc_signed_peaks"]["pedestal_roots"] = {{"wrong", "/tmp/x"}}; },
            [](auto& c) { c["adc_pair_sums"]["pairs"] = Json::array({Json::array({1, 1})}); },
            [](auto& c) { c["channel_diff"]["lr_offset_correction"] = 1; },
            [](auto& c) { c["waveforms"]["entries"] = Json::array({-1}); },
            [](auto& c) { c["timestamps"]["arguments"] = Json::array({true}); }
        }) { auto invalid = config; mutate(invalid); rejects([&] { validate(invalid); }, "Invalid analysis configuration accepted"); }
        settings = config; settings["adc_signed_peaks"]["pedestal_roots"] = {{"rayraw0", "reference.root"}};
        check(validate(settings)["adc_signed_peaks"]["pedestal_roots"]["rayraw0"] == (tmp.path / "reference.root").string(), "Relative reference path resolution");
        auto tof = normalizeTofPairs();
        // Materialize table strings before counting: ten pairs have 36 readout rows.
        const auto fitTable = tofFitTable(tof);
        check(std::count(fitTable.begin(), fitTable.end(), '\n') == 37, "Not all ten detector pair fits generated");
        const auto pair = "tof_1st_40mm__mcppmt";
        tof["fit"]["pedestal_ns"] = 5;
        tof["fit_by_side"]["mcppmt"] = {{"range_ns", Json::array({100, 400})}};
        tof["fit_by_pair"][pair]["mcppmt"] = {{"pedestal_ns", 7}, {"fix_pedestal", true}};
        tof["regions"] = Json::array({{{"name", "region_a"}, {"reference_pair", pair}, {"qtc_side", "mcppmt"}, {"qtc_ns", Json::array({160, 240})}, {"tof_ns", Json::array({-1, 0})}}});
        tof = normalizeTofPairs(tof);
        check(tofFitTable(tof).find(std::string(pair) + "\tmcppmt\t1\t100\t400\t5\t6\t7\t1\t-\t-") != std::string::npos, "TOF fit override inheritance");
        check(tofRegionTable(tof).find("region_a\t" + std::string(pair) + "\tmcppmt\t160\t240\t-1\t0") != std::string::npos, "Region bounds/sign changed");
        for (const auto& mutate : std::vector<std::function<void(Json&)>>{
            [](auto& c) { c["qtc_cuts_ns"]["unknown"] = Json::array({0, 100}); },
            [](auto& c) { c["qtc_cuts_ns"]["mcppmt"] = Json::array({100, 100}); },
            [](auto& c) { c["qtc_qtc_axis"]["bins"] = 1001; },
            [](auto& c) { c["fit"]["min_bin_entries"] = 1; },
            [](auto& c) { c["fit_by_side"]["mcppmt"]["unknown"] = true; },
            [](auto& c) { c["regions"][0]["qtc_side"] = "tof_2nd_50mm_1"; },
            [](auto& c) { c["regions"][0]["name"] = "comparison"; }
        }) { auto invalid = tof; mutate(invalid); rejects([&] { normalizeTofPairs(invalid); }, "Invalid TOF configuration accepted"); }
        auto framework = loadFramework(project / "config/framework.json");
        framework["physics"]["coincidence_ns"] = true; writeJson(tmp.path / "framework.json", framework);
        rejects([&] { loadFramework(tmp.path / "framework.json"); }, "Boolean coincidence window accepted");
        rejects([&] { parseArgs({"1172", "--from-events", "--raw-dir", "/raw"}, project); }, "Conflicting inputs accepted");
        rejects([&] { auto args = parseArgs({"1172", "--analysis", "tof", "--adc-sum-points", "5"}, project); applyOverrides(args); }, "Misapplied override accepted");
        const auto decoded = tmp.path / "decoded"; fs::create_directory(decoded);
        writeText(decoded / "run001172.root", ""); writeText(decoded / "rayraw0_run001172.tree.root", "");
        fs::create_hard_link(decoded / "rayraw0_run001172.tree.root", decoded / "rayraw_run001172.tree.root");
        check(inputFiles(decoded, "001172").streams.size() == 1, "Hardlinked RAYRAW alias counted twice");
        auto histogram=parseArgs({"1172","--analysis","adc_baseline","--hist-x-range","-100","800","--hist-bin-width","5"},project);applyOverrides(histogram);
        check(histogram.analysisSettings["histogram_output"]["x_range"]==Json::array({-100.,800.})&&histogram.analysisSettings["histogram_output"]["bin_width"]==5,"global histogram CLI lost");
        check(has(histogramOutputArguments(histogram.analysisSettings["histogram_output"]),"--hist-bin-width"),"global histogram arguments missing");
        rejects([&]{parseArgs({"1172","--hist-bin-width","0"},project);},"zero histogram width accepted");
        rejects([&]{validateHistogramOutput({{"x_range",Json::array({10,0})}});},"reversed histogram bounds accepted");
        rejects([&]{validateHistogramOutput({{"bin_width",-1}});},"negative configured histogram width accepted");
        auto histogramConfig=config;histogramConfig["histogram_output"]={{"x_range",Json::array({-20,100})},{"bin_width",2}};
        const auto histogramPath=tmp.path/"histogram-analysis.json";writeJson(histogramPath,histogramConfig);
        auto overrideHistogram=parseArgs({"1172","--from-events","--analysis-config",histogramPath.string(),"--hist-bin-width","5"},project);applyOverrides(overrideHistogram);
        check(overrideHistogram.analysisSettings["histogram_output"]["bin_width"]==5&&overrideHistogram.analysisSettings["histogram_output"]["x_range"]==histogramConfig["histogram_output"]["x_range"],"histogram CLI/JSON precedence wrong");
        auto pairOverride=parseArgs({"1172","--from-events","--analysis","adc_baseline_pair_sums","--hist-bin-width","2"},project);applyOverrides(pairOverride);
        check(pairOverride.analysisSettings["adc_baseline_pair_sums"]["bin_width"]==2,"global width did not override pair histogram creation");
        auto fixedSettings=config;fixedSettings["adc_baseline_pair_sums"]["fixed_calibration_root"]="saved_reference.root";
        check(validate(fixedSettings)["adc_baseline_pair_sums"]["fixed_calibration_root"]==resolved(tmp.path/"saved_reference.root").string(),"fixed calibration path resolution failed");
        std::cout << checks << " driver configuration checks passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
