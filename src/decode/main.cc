#include "Analysis.h"
#include "Arguments.h"
#include "OutputDirectory.h"
#include "RawInput.h"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace fs = std::filesystem;

namespace {
struct Options {
    unsigned run = 0;
    unsigned channel = 15;
    unsigned femid = 0x0a0b;
    fs::path rawDir = "/group/itdc/tbl/hadron_tbl/2026ARTBL22/rawdata/2026artbl22/data/00";
    fs::path outputDir = "output";
    bool requireRayraw = false;
};

void usage(std::ostream& out)
{
    out << "Usage: decode_raw RUN [--lr-channel 15] [--femid 0x0a0b]"
           " [--raw-dir DIR] [--output-dir DIR] [--require-rayraw]\n"
           "Reads rayraw_runXXXXXX.dat and all rayrawN_runXXXXXX.dat found for the run.\n"
           "If no RAYRAW input can be read, save AMANEQ and exit successfully unless --require-rayraw is set.\n";
}

Options parse(int argc, char** argv)
{
    Options options;
    options.run = parseUnsigned(argv[1], 999999, "run number");
    for (int i = 2; i < argc; ++i) {
        const std::string_view name = argv[i];
        if (name == "--require-rayraw") {
            options.requireRayraw = true;
            continue;
        }
        if (i + 1 == argc) throw std::runtime_error("missing value for " + std::string(name));
        const char* value = argv[++i];
        if (name == "--lr-channel") options.channel = parseUnsigned(value, 255, "LR channel");
        else if (name == "--femid") options.femid = parseUnsigned(value, 65535, "FEM ID");
        else if (name == "--raw-dir") options.rawDir = value;
        else if (name == "--output-dir") options.outputDir = value;
        else throw std::runtime_error("unknown option " + std::string(name));
    }
    return options;
}

std::vector<std::string> rayrawInputs(const fs::path& rawDir, const std::string& runName)
{
    const std::string suffix = "_" + runName + ".dat";
    const auto legacy = "rayraw_" + runName;
    constexpr std::string_view prefix = "rayraw";
    std::vector<std::string> stems;
    std::error_code error;
    for (fs::directory_iterator it(rawDir, error), end; !error && it != end; it.increment(error)) {
        const std::string filename = it->path().filename().string();
        const std::string_view name(filename);
        if (name.size() < prefix.size() + suffix.size() || name.substr(0, prefix.size()) != prefix
            || name.substr(name.size() - suffix.size()) != suffix) continue;
        const auto id = name.substr(prefix.size(), name.size() - prefix.size() - suffix.size());
        if (id.find_first_not_of("0123456789") == std::string_view::npos) stems.push_back(it->path().stem().string());
    }
    if (error) {
        std::cerr << "decode_raw: warning: cannot list RAYRAW inputs in " << rawDir << ": " << error.message() << '\n';
        if (std::find(stems.begin(), stems.end(), legacy) == stems.end()) stems.push_back(legacy);
    }
    if (stems.empty()) stems.push_back(legacy);
    std::sort(stems.begin(), stems.end(), [&](const auto& a, const auto& b) {
        if (a == legacy || b == legacy) return a == legacy && b != legacy;
        const auto number = [&](std::string_view stem) {
            const auto id = stem.substr(prefix.size(), stem.find('_') - prefix.size());
            const auto nonzero = id.find_first_not_of('0');
            return nonzero == std::string_view::npos ? id.substr(id.size() - 1) : id.substr(nonzero);
        };
        const auto first = number(a);
        const auto second = number(b);
        if (first.size() != second.size()) return first.size() < second.size();
        if (first != second) return first < second;
        return a < b;
    });
    return stems;
}

void publishAlias(const fs::path& source, const fs::path& alias)
{
    std::error_code error;
    fs::create_hard_link(source, alias, error);
    if (error) fs::copy_file(source, alias);
}

void writeTimestamps(const fs::path& path, RayrawResult& ray, const AmaneqResult& am)
{
    const auto origin = *am.minHbf * hbfNs;
    for (std::size_t i = 1; i < ray.times.size(); ++i) {
        ray.times[i] = nearestCycle(ray.times[i], ray.times[i - 1], rayrawPeriodNs);
    }
    if (!ray.times.empty()) {
        const auto shift = nearestCycle(ray.times.front(), origin, rayrawPeriodNs) - ray.times.front();
        for (auto& time : ray.times) time += shift - origin;
    }
    std::sort(ray.times.begin(), ray.times.end());

    std::ofstream file(path);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file << "rayraw_ns\tamaneq_ns\n";
    const auto rows = std::max(ray.times.size(), am.times.size());
    for (std::size_t i = 0; i < rows; ++i) {
        if (i < ray.times.size()) file << ray.times[i];
        file << '\t';
        if (i < am.times.size()) file << am.times[i] - origin;
        file << '\n';
    }
    file.close();
}

void printAmaneqSummary(const AmaneqResult& am)
{
    std::cout << "AMANEQ: " << am.frames << " board heartbeat frames, " << am.times.size()
              << " timestamps (minimum HBF " << *am.minHbf << ")\n";
}
} // namespace

int main(int argc, char** argv)
{
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        usage(std::cout);
        return 0;
    }
    if (argc < 2) {
        usage(std::cerr);
        return 1;
    }
    try {
        const auto options = parse(argc, argv);
        std::ostringstream run;
        run << std::setfill('0') << std::setw(6) << options.run;
        const auto name = "run" + run.str();
        const auto defaultRayName = "rayraw_" + name;
        const auto destination = options.outputDir / run.str();
        OutputDirectory out(destination, true);
        auto am = decodeAmaneq(options.rawDir / (name + ".dat"), out.file(name + ".root"),
                               options.femid, options.channel);
        std::ostringstream selection;
        selection << "lr";
        if (options.femid != 0x0a0b) selection << "_fem" << std::hex << options.femid << std::dec;
        selection << "_ch" << options.channel;
        const auto timestampDestination = destination / selection.str() / "decoded_timestamps";
        std::optional<OutputDirectory> timestamps;
        std::sort(am.times.begin(), am.times.end());
        for (const auto& rayName : rayrawInputs(options.rawDir, name)) {
            const auto raw = options.rawDir / (rayName + ".dat");
            const auto rayTree = out.file(rayName + ".tree.root");
            const auto rayHist = out.file(rayName + ".hist.root");
            RayrawResult ray;
            try {
                ray = decodeRayraw(raw, rayTree, rayHist);
            } catch (const RawInputError& error) {
                fs::remove(rayTree);
                fs::remove(rayHist);
                std::cerr << "decode_raw: warning: RAYRAW skipped: " << error.what() << '\n';
                continue;
            }
            const bool primary = !timestamps;
            if (primary) timestamps.emplace(timestampDestination, true);
            const auto timestampName = rayName == defaultRayName ? "timestamps.txt"
                : "timestamps_" + rayName.substr(0, rayName.find('_')) + ".txt";
            const auto timestampFile = timestamps->file(timestampName);
            writeTimestamps(timestampFile, ray, am);
            if (primary && rayName != defaultRayName) {
                publishAlias(rayTree, out.file(defaultRayName + ".tree.root"));
                publishAlias(rayHist, out.file(defaultRayName + ".hist.root"));
                publishAlias(timestampFile, timestamps->file("timestamps.txt"));
            }
            std::cout << "RAYRAW " << raw.filename() << ": " << ray.events << " events, " << ray.times.size()
                      << " timestamps" << (primary ? " (default)" : "") << '\n';
        }
        out.publish();
        if (timestamps) timestamps->publish();
        printAmaneqSummary(am);
        std::cout << "Output: " << destination << '\n';
        if (timestamps) std::cout << "Timestamps: " << timestampDestination << '\n';
        if (options.requireRayraw && !timestamps) {
            std::cerr << "decode_raw: no RAYRAW input could be decoded; AMANEQ ROOT was saved\n";
            return 1;
        }
    } catch (const std::exception& error) {
        std::cerr << "decode_raw: " << error.what() << '\n';
        return 1;
    }
}
