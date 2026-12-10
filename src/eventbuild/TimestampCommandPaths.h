#pragma once

#include "Arguments.h"
#include "TimestampTools.h"

#include <iomanip>
#include <sstream>

struct TimestampCommandPaths {
    std::filesystem::path amaneq, rayraw, output, runDir;
    std::vector<char*> arguments;

    std::filesystem::path destination(const std::filesystem::path& relativeToRun) const
    {
        return output.empty() ? runDir / relativeToRun : output;
    }

    std::filesystem::path destination(const TimestampOptions& options, const char* subdirectory = "") const
    {
        if (!output.empty()) return output;
        std::string selection;
        for (const auto source : {hr, lr}) {
            if (const auto& channel = options.channel[source]) {
                if (!selection.empty()) selection += '_';
                selection += source == hr ? "hr" : "lr";
                const auto defaultFem = source == hr ? 0x0a0du : 0x0a0bu;
                if (channel->fem != defaultFem) {
                    std::ostringstream fem;
                    fem << "_fem" << std::hex << channel->fem;
                    selection += fem.str();
                }
                selection += "_ch" + std::to_string(channel->number);
            }
        }
        std::filesystem::path path(selection);
        if (*subdirectory) path /= subdirectory;
        return destination(path);
    }
};

inline TimestampCommandPaths parseTimestampCommandPaths(int argc, char** argv, bool needsRayraw)
{
    TimestampCommandPaths paths;
    const std::string_view input = argv[1];
    int start;
    if (!input.empty() && input.find_first_not_of("0123456789") == std::string_view::npos) {
        std::ostringstream run;
        run << std::setfill('0') << std::setw(6) << parseUnsigned(input, 999999, "run number");
        const auto id = run.str();
        paths.runDir = std::filesystem::path("output") / id;
        paths.amaneq = paths.runDir / ("run" + id + ".root");
        if (needsRayraw) paths.rayraw = paths.runDir / ("rayraw_run" + id + ".tree.root");
        start = 2;
    } else {
        start = needsRayraw ? 4 : 3;
        if (argc < start || std::string_view(argv[start - 1]).substr(0, 2) == "--") {
            throw std::runtime_error("specify RUN or the ROOT file(s) followed by OUTPUT_DIR");
        }
        paths.amaneq = argv[1];
        if (needsRayraw) paths.rayraw = argv[2];
        paths.output = argv[start - 1];
    }

    for (int i = start; i < argc; ++i) {
        if (!paths.runDir.empty() && std::string_view(argv[i]) == "--output-dir") {
            if (!paths.output.empty()) throw std::runtime_error("duplicate --output-dir");
            if (++i == argc || !*argv[i] || std::string_view(argv[i]).substr(0, 2) == "--") {
                throw std::runtime_error("--output-dir requires a path");
            }
            paths.output = argv[i];
        } else {
            paths.arguments.push_back(argv[i]);
        }
    }
    return paths;
}
