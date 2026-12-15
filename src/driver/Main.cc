#include "Driver.h"
#include <cerrno>
#include <cstring>
#include <fcntl.h>
#include <iostream>
#include <sys/file.h>
#include <unistd.h>

namespace artbl::cli {
namespace {
fs::path projectDirectory() {
    if (const auto* path = getenv("ARTBL_PROJECT_DIR")) return resolved(path);
    std::error_code error;
    const auto executable = fs::read_symlink("/proc/self/exe", error);
    if (!error && fs::is_directory(executable.parent_path().parent_path() / "config"))
        return resolved(executable.parent_path().parent_path());
    return resolved(ARTBL_PROJECT_DEFAULT);
}
void help() {
    std::cout << R"(Usage: artbl RUN [options]
Analyze 2026 Ar-TBL data. Build events separately with ./build/build_events RUN.
  --config FILE                 Framework configuration
  --output-dir DIR              Result root containing six-digit run folders
  --decoded-dir DIR             Read decoded ROOT in DIR/<run>
  --raw-dir DIR                 Override configured raw input directory
  --from-events                 Physical-event input; omitted = unselected decoded data
  --analysis NAMES              both (default, needs --from-events), all, diagnostics, or comma-separated names
  --analysis-config FILE        Analysis configuration
  --adc-sum-points N            Odd sample count for adc_peak_sums
  --adc-time-source SOURCE      Compatibility option; must agree with --from-events
  --adc-time-axis AXIS          l0, sample, run, or index
  --adc-time-bin-width WIDTH    ADC time/index histogram bin width
  --adc-time-channels CHS       Comma-separated ADC channels
  --qtc-fit-model MODEL         landau or poisson_landau
  --qtc-bin-width WIDTH         QTC histogram bin width in ns
  --qtc-fit-range CH MIN MAX    Per-channel range in ns; repeatable
  --adc-baseline-source SOURCE  Compatibility option; must agree with --from-events
  --adc-peak-source SOURCE      Compatibility option; must agree with --from-events
  --adc-peak-model MODEL        landau, gamma, gaussian, poisson_gaussian, poisson_gamma
  --adc-peak-fixed-gain GAIN    Fixed Poisson-Gaussian gain
  --pedestal-time-slices N      Equal-count time-ordered partitions of pedestal_sum
  --pedestal-points N           Odd sample count for pedestal_sum
  --pedestal-run RUN            Pedestal reference run
  --pedestal-decoded-dir DIR    Decoded pedestal reference root
  --list-analyses               Show analysis names
  --dry-run                     Print commands without executing or writing files
  -h, --help                    Show this help

Usage: artbl map [positions.tsv] [--input-dir DIR] [--output-dir DIR]
                 [--efficiency-subdir NAME] [--series NAME ...] [--rayraw-adc] [--stat-errors] [--dry-run]
)" << artbl::plot::histogramOptionsHelp;
}
class RunLock {
    int fd_ = -1;
public:
    RunLock(const fs::path& path, const std::string& rid) {
        fd_ = open(path.c_str(), O_CREAT | O_RDWR | O_CLOEXEC, 0644);
        ensure(fd_ >= 0, "Cannot open run lock: " + std::string(std::strerror(errno)));
        if (flock(fd_, LOCK_EX | LOCK_NB) != 0) {
            close(fd_); fd_ = -1;
            throw std::runtime_error("Another framework process is handling run " + rid);
        }
    }
    ~RunLock() { if (fd_ >= 0) close(fd_); }
    RunLock(const RunLock&) = delete;
    RunLock& operator=(const RunLock&) = delete;
};
int mapMain(const Words& supplied, const fs::path& project) {
    auto argv=supplied;const auto histogram=artbl::plot::extractHistogramOptions(argv);
    fs::path positions = project / "config/efficiency_scan.tsv", input = project / "output", output = project / "output/efficiency_map";
    std::string subdir = "efficiency"; Words series;
    bool positionSet = false, dryRun = false, rayraw = false, statErrors = false;
    for (std::size_t i = 0; i < argv.size(); ++i) {
        auto key = argv[i]; std::optional<std::string> attached;
        const auto equal = key.find('=');
        if (key.rfind("--", 0) == 0 && equal != std::string::npos) { attached = key.substr(equal + 1); key.resize(equal); }
        const auto value = [&]() {
            if (attached) { auto result = *attached; attached.reset(); return result; }
            ensure(i + 1 < argv.size(), "Missing value for " + key); return argv[++i];
        };
        if (key == "-h" || key == "--help") { help(); return 0; }
        if (key == "--input-dir") input = value();
        else if (key == "--output-dir") output = value();
        else if (key == "--efficiency-subdir") subdir = value();
        else if (key == "--series") series.push_back(value());
        else if (key == "--rayraw-adc") rayraw = true;
        else if (key == "--stat-errors") statErrors = true;
        else if (key == "--dry-run") dryRun = true;
        else { ensure(key.rfind("-", 0) != 0 && !positionSet, "Unrecognized map argument: " + key); positions = key; positionSet = true; }
        ensure(!attached, "Option does not take a value: " + key);
    }
    requireFile(positions);
    Words command{(project / "build/plot_efficiency_map").string(), resolved(positions).string(), "--input-dir", resolved(input).string(), "--output-dir", resolved(output).string(), "--efficiency-subdir", subdir};
    if (rayraw) command.push_back("--rayraw-adc");
    if (statErrors) command.push_back("--stat-errors");
    for (const auto& value : series) append(command, {"--series", value});
    append(command,histogram.arguments());
    if (dryRun) { std::cout << commandText(command) << '\n'; return 0; }
    runtimeEnvironment(project); return launch(command);
}
}
int driverMain(const Words& argv) {
    try {
        if (argv.empty()) { help(); return 0; }
        const auto project = projectDirectory();
        if (!argv.empty() && argv.front() == "map") return mapMain(Words(argv.begin() + 1, argv.end()), project);
        auto args = parseArgs(argv, project);
        if (args.help) { help(); return 0; }
        if (args.list) {
            const auto joined = [](const Words& values) { std::string result; for (const auto& value : values) { if (!result.empty()) result += ", "; result += value; } return result; };
            std::cout << "With --from-events: " << joined(analysesForMode("all",true))
                      << "\nWithout --from-events: " << joined(analysesForMode("all",false))
                      << "\n'all' selects only analyses supported by the chosen input mode."
                      << "\nUnsupported explicit combinations fail before starting any job."
                      << "\nBuild events: ./build/build_events RUN"
                      << "\nScan positions: artbl map [positions.tsv]\n"; return 0;
        }
        applyOverrides(args);
        const auto config = loadFramework(args.config);
        runtimeEnvironment(project);
        const auto output = resolved(args.output) / runId(*args.run);
        if (args.dryRun) execute(args, config, project, output);
        else {
            fs::create_directories(output);
            RunLock lock(output / ".lock", runId(*args.run));
            execute(args, config, project, output);
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "artbl: " << error.what() << '\n'; return 1;
    }
}
}
