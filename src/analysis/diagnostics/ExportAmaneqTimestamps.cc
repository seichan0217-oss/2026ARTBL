#include "OutputDirectory.h"
#include "TimestampCommandPaths.h"
#include "Timing.h"

#include <fstream>
#include <iostream>
#include <optional>
#include <string_view>

namespace {
std::ofstream table(const std::filesystem::path& path)
{
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "event_number\thbf\tleading_ns\ttrailing_ns\ttimestamp_ns\n";
    return out;
}

struct Pulse {
    const Timestamp* leading = nullptr;
    const Timestamp* trailing = nullptr;
};

std::size_t writePulses(const std::filesystem::path& path, const std::vector<Timestamp>& hits,
                        Source source, unsigned edge)
{
    std::vector<Pulse> pulses;
    std::optional<std::size_t> pending;
    for (const auto& hit : hits) {
        if (hit.wordType == 0x0b) {
            pulses.push_back({&hit, nullptr});
            pending = pulses.size() - 1;
        } else if (pending) {
            pulses[*pending].trailing = &hit;
            pending.reset();
        } else {
            pulses.push_back({nullptr, &hit});
        }
    }

    auto out = table(path);
    std::size_t count = 0;
    const Time fieldTicks = source == hr ? 1 : ticksPerNs;
    for (const auto& pulse : pulses) {
        const auto& hit = pulse.leading ? *pulse.leading : *pulse.trailing;
        std::optional<Time> trailing;
        if (pulse.trailing) trailing = pulse.trailing->time;
        else if (pulse.leading->tot) trailing = pulse.leading->time + pulse.leading->tot * fieldTicks;
        if ((edge == 0x0b && !pulse.leading) || (edge == 0x0d && !trailing)) continue;

        const Time frameStart = static_cast<Time>(hit.hbf) * hbfNs * ticksPerNs;
        // AMANEQ has no event counter: this is the original ROOT entry number.
        out << hit.entry << '\t' << hit.hbf << '\t';
        if (pulse.leading) writeNs(out, pulse.leading->time - frameStart);
        out << '\t';
        if (trailing) writeNs(out, *trailing - frameStart);
        out << '\t';
        writeNs(out, hit.time);
        out << '\n';
        ++count;
    }
    out.close();
    return count;
}

void writeRayraw(const std::filesystem::path& path, const TimeSeries& times)
{
    auto out = table(path);
    for (const auto& hit : times.samples[rayraw]) {
        // Use the unwrapped HBF consistent with the exported timestamp.
        constexpr Time frameTicks = hbfNs * ticksPerNs;
        auto frame = hit.time / frameTicks;
        if (hit.time % frameTicks < 0) --frame;
        out << hit.event << '\t' << frame << "\t\t\t";
        writeNs(out, hit.time);
        out << '\n';
    }
    out.close();
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: export_timestamps RUN [--output-dir DIR] [--lr [FEMID] CH] [--hr [FEMID] CH]\n"
                     "   or: export_timestamps AMANEQ.root OUTPUT_DIR CHANNEL_OPTIONS [--rayraw-root RAYRAW.root]\n"
                     "OPTIONS: [--edge both|leading|trailing] (default: both); selects pulse rows\n"
                     "Default FEM IDs: LR 0x0a0b, HR 0x0a0d. RAYRAW is read from the same run directory.\n"
                     "Outputs hr_timestamps.txt / lr_timestamps.txt (one row per pulse), rayraw_timestamps.txt.\n"
                     "Columns: event_number, hbf, leading_ns, trailing_ns, timestamp_ns (tab-separated).\n"
                     "HR/LR event_number is the original ROOT entry. Edge times are relative to the row's HBF.\n";
        return help ? 0 : 1;
    }
    try {
        auto paths = parseTimestampCommandPaths(argc, argv, false);
        std::vector<char*> arguments;
        unsigned edge = 0;
        for (std::size_t i = 0; i < paths.arguments.size(); ++i) {
            const std::string_view name = paths.arguments[i];
            if (name != "--edge" && name != "--rayraw-root") {
                arguments.push_back(paths.arguments[i]);
                continue;
            }
            if (++i == paths.arguments.size()) throw std::runtime_error("missing value for " + std::string(name));
            const std::string_view value = paths.arguments[i];
            if (name == "--rayraw-root") paths.rayraw = value;
            else if (value == "both") edge = 0;
            else if (value == "leading") edge = 0x0b;
            else if (value == "trailing") edge = 0x0d;
            else throw std::runtime_error("--edge must be both, leading, or trailing");
        }
        if (paths.rayraw.empty()) {
            const auto stem = paths.amaneq.stem().string();
            if (stem.size() != 9 || stem.substr(0, 3) != "run" || stem.substr(3).find_first_not_of("0123456789") != std::string::npos) {
                throw std::runtime_error("specify --rayraw-root for nonstandard AMANEQ ROOT filenames");
            }
            paths.rayraw = paths.amaneq.parent_path() / ("rayraw_" + stem + ".tree.root");
        }
        const auto options = parseTimestampOptions(static_cast<int>(arguments.size()), arguments.data(), 0, false);
        const auto destination = paths.destination(options);
        auto times = readAmaneqTimes(paths.amaneq, options);
        readRayrawTimes(paths.rayraw, times);
        OutputDirectory output(destination, true);
        for (const auto source : {hr, lr}) {
            if (!options.channel[source]) continue;
            const auto filename = source == hr ? "hr_timestamps.txt" : "lr_timestamps.txt";
            const auto count = writePulses(output.file(filename), times.samples[source], source, edge);
            std::cout << (source == hr ? "HR: " : "LR: ") << count << " pulse rows\n";
        }
        writeRayraw(output.file("rayraw_timestamps.txt"), times);
        output.publish();
        std::cout << "RAYRAW: " << times.samples[rayraw].size() << " timestamps\nOutput: " << destination.string() << '\n';
    } catch (const std::exception& error) {
        std::cerr << "export_timestamps: " << error.what() << '\n';
        return 1;
    }
}
