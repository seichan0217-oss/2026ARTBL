#pragma once
#include <nlohmann/json.hpp>
#include "../analysis/common/HistogramOptions.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <optional>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace artbl::cli {
namespace fs = std::filesystem;
using Json = nlohmann::ordered_json;
using Words = std::vector<std::string>;
inline void ensure(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }
inline bool finite(const Json& value) { return value.is_number() && std::isfinite(value.get<double>()); }
inline bool integer(const Json& value, long long low, long long high) {
    return value.is_number_integer() && value.get<long double>() >= low && value.get<long double>() <= high;
}
inline std::string text(const Json& value) { return value.is_string() ? value.get<std::string>() : value.dump(); }
inline std::string string(const Json& value) { ensure(value.is_string(), "expected a string"); return value.get<std::string>(); }
inline void defaults(Json& value, const Json& base) {
    ensure(value.is_object(), "configuration section must be an object");
    for (const auto& item : base.items()) if (!value.contains(item.key())) value[item.key()] = item.value();
}
inline void append(Words& destination, const Words& source) { destination.insert(destination.end(), source.begin(), source.end()); }
inline Words words(const Json& values) { Words result; for (const auto& value : values) result.push_back(text(value)); return result; }
inline bool has(const Words& values, const std::string& value) { return std::find(values.begin(), values.end(), value) != values.end(); }
inline fs::path resolved(const fs::path& path) { return fs::weakly_canonical(fs::absolute(path)); }
inline Json readJson(const fs::path& path) {
    std::ifstream input(path); ensure(input.good(), "Cannot read configuration: " + path.string());
    Json value; input >> value; return value;
}
inline void writeText(const fs::path& path, const std::string& value) {
    std::ofstream output(path); output.exceptions(std::ios::failbit | std::ios::badbit); output << value;
}
inline void writeJson(const fs::path& path, const Json& value) { writeText(path, value.dump(2) + "\n"); }
inline bool model(const Json& value) { return value.is_string() && has({"landau","gamma","gaussian","poisson_gaussian","poisson_gamma"}, string(value)); }
inline Words unique(const Words& values) { Words result; for (const auto& value : values) if (!has(result, value)) result.push_back(value); return result; }
std::string runId(int run);
std::string quote(const std::string& value);
std::string commandText(const Words& values);
const Words& coreAnalyses();
const Words& diagnosticAnalyses();
Words selectAnalyses(const std::string& selection);
Words analysesForMode(const std::string& selection, bool fromEvents);
Json fitDefaults();
Json checkedFit(const Json& value, const Json& base = Json());
Json normalizeTofPairs(Json value = Json());
std::string tofPairTable(const Json& config);
std::string tofFitTable(const Json& config);
std::string tofRegionTable(const Json& config);
Words tofPairOptions(const Json& config);
Json validatePedestal(Json value);
Json loadAnalysis(const fs::path& path);
Json loadFramework(const fs::path& path);
Words adcWindowOptions(const Json& config);
Words detectorPanelOptions(const Json& config);
struct Job { std::string label, binary; Words arguments; };
Job adcSignedJob(const Json&, const std::string&, const fs::path&, const std::string& modelOverride = "",
                 const std::string& suffix = "", const fs::path& target = {}, const std::string& run = "", bool physics = false);
Job adcPairJob(const Json&, const std::string&, const fs::path&);
std::vector<Job> savedAdcPlan(const Json&, const fs::path&, const std::string&, const std::string&);
std::vector<Job> diagnosticPlan(const Words&, const Json&, const std::string&, const fs::path&, const fs::path&,
                                std::vector<fs::path>, const fs::path&);
struct InputFiles { fs::path amaneq, standard; std::vector<fs::path> streams; };
InputFiles inputFiles(const fs::path&, const std::string&, bool requireAmaneq = true);
void requireFile(const fs::path&);
void runtimeEnvironment(const fs::path& project);
int launch(const Words&, const fs::path& log = {});
std::vector<fs::path> selectRayrawStreams(const Json&, const fs::path&, std::vector<fs::path>);
struct Args {
    std::optional<int> run;
    fs::path config, output, decoded, raw, analysisConfig;
    bool fromEvents = false, dryRun = false, list = false, help = false;
    bool adcTimeAxisExplicit = false;
    std::string adcTimeSource = "rayraw", adcPeakSource = "rayraw", adcBaselineSource = "rayraw";
    std::string analysis = "both", adcTimeAxis = "l0", adcTimeChannels, qtcModel = "landau", adcModel;
    std::optional<double> adcTimeBinWidth, fixedGain;
    double qtcBinWidth = 2;
    std::optional<int> adcSumPoints;
    std::vector<Words> qtcRanges;
    Json pedestalOverrides = Json::object(), histogramOverrides = Json::object(), analysisSettings;
};
Words histogramOutputArguments(const Json&);
Json validateHistogramOutput(Json);
Args parseArgs(const Words&, const fs::path& project);
void applyOverrides(Args&);
void execute(const Args&, const Json&, const fs::path& project, const fs::path& output);
int driverMain(const Words&);
}
