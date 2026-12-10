#include "OutputDirectory.h"
#include "TimestampCommandPaths.h"

#include <iostream>
#include <string_view>

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: compare_timestamps RUN [--output-dir DIR] CHANNEL_OPTIONS [--window-ns 10000]\n"
                     "   or: compare_timestamps AMANEQ.root RAYRAW.root OUTPUT_DIR CHANNEL_OPTIONS [--window-ns 10000]\n"
                     "CHANNEL_OPTIONS: [--lr [FEMID] CH] [--hr [FEMID] CH]\n"
                     "Default FEM IDs: LR 0x0a0b, HR 0x0a0d\n";
        return help ? 0 : 1;
    }
    try {
        auto paths = parseTimestampCommandPaths(argc, argv, true);
        const auto options = parseTimestampOptions(static_cast<int>(paths.arguments.size()), paths.arguments.data(), 0, true);
        const auto destination = paths.destination(options, "compare");
        OutputDirectory output(destination, true);
        auto times = readAmaneqTimes(paths.amaneq, options);
        readRayrawTimes(paths.rayraw, times);
        const auto origin = *times.firstFrame;
        writeTimes(output.file("timestamps.tsv"), times, origin);
        const auto matched = writeMatches(output.file("matches.tsv"), times, origin, options.windowNs * ticksPerNs);
        output.publish();
        std::cout << "Timestamps: RAYRAW " << times.samples[rayraw].size()
                  << ", LR " << times.samples[lr].size() << ", HR " << times.samples[hr].size() << '\n'
                  << "Matches within " << options.windowNs << " ns: LR " << matched[lr] << ", HR " << matched[hr]
                  << "\nOutput: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "compare_timestamps: " << error.what() << '\n';
        return 1;
    }
}
