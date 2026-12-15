#pragma once

#include "TimestampCommandPaths.h"
#include <cerrno>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <set>
#include <sys/wait.h>
#include <unistd.h>

// Run-number convenience mode is local to build_events. Other timestamp tools
// and the explicit ROOT-file interface retain their existing path semantics.
namespace artbl::eventbuild {
namespace fs = std::filesystem;
inline constexpr const char* defaultRawDirectory =
    "/group/itdc/tbl/hadron_tbl/2026ARTBL22/rawdata/2026artbl22/data/00";

struct RunInvocation {
    TimestampCommandPaths paths;
    std::vector<std::string> options, decodeCommand;
    fs::path rawDirectory, decodedDirectory, destination;
    bool dryRun = false;
};

inline bool isRunNumber(std::string_view value)
{
    return !value.empty() && value.find_first_not_of("0123456789") == std::string_view::npos;
}

inline RunInvocation prepareRun(int argc, char** argv, const fs::path& project,
                                const fs::path& binaryDirectory)
{
    RunInvocation result;
    const auto run = parseUnsigned(argv[1], 999999, "run number");
    std::ostringstream formatted;
    formatted << std::setfill('0') << std::setw(6) << run;
    const auto id = formatted.str();
    result.rawDirectory = defaultRawDirectory;
    fs::path output = project / "output", decoded;
    std::set<std::string> seen;
    for (int i = 2; i < argc; ++i) {
        const std::string name = argv[i];
        if (name == "--dry-run") {
            if (!seen.insert(name).second) throw std::runtime_error("duplicate " + name);
            result.dryRun = true;
        } else if (name == "--raw-dir" || name == "--decoded-dir" || name == "--output-dir") {
            if (!seen.insert(name).second) throw std::runtime_error("duplicate " + name);
            if (++i == argc || !*argv[i] || std::string_view(argv[i]).substr(0,2) == "--")
                throw std::runtime_error(name + " requires a path");
            if (name == "--raw-dir") result.rawDirectory = argv[i];
            else if (name == "--decoded-dir") decoded = argv[i];
            else output = argv[i];
        } else {
            result.options.push_back(name);
        }
    }
    if (!decoded.empty() && seen.count("--raw-dir"))
        throw std::runtime_error("--raw-dir and --decoded-dir cannot be used together");
    output = fs::absolute(output);
    result.rawDirectory = fs::absolute(result.rawDirectory);
    result.decodedDirectory = (decoded.empty() ? output / "decoded" : fs::absolute(decoded)) / id;
    result.destination = output / id / "events/physics";
    result.paths.runDir = output / id;
    result.paths.output = result.destination;
    result.paths.amaneq = result.decodedDirectory / ("run" + id + ".root");
    result.paths.rayraw = result.decodedDirectory / ("rayraw0_run" + id + ".tree.root");
    const auto addDefault = [&](const std::string& name, const fs::path& value) {
        if (std::find(result.options.begin(), result.options.end(), name) == result.options.end()) {
            result.options.push_back(name);
            result.options.push_back(value.string());
        }
    };
    addDefault("--jet-config", project / "config/drift_chambers.json");
    for (int i = 1; i <= 2; ++i)
        addDefault("--jet" + std::to_string(i) + "-root",
                   result.decodedDirectory / ("rayraw" + std::to_string(i) + "_run" + id + ".tree.root"));
    if (decoded.empty()) {
        result.decodeCommand = {(binaryDirectory / "decode_raw").string(), std::to_string(run),
            "--raw-dir", result.rawDirectory.string(), "--output-dir",
            (output / "decoded").string(), "--require-rayraw"};
    }
    return result;
}

inline void requireFile(const fs::path& path)
{
    if (!fs::is_regular_file(path) || access(path.c_str(), R_OK) != 0)
        throw std::runtime_error("input not readable: " + path.string());
}

inline void printCommand(const std::vector<std::string>& command)
{
    for (std::size_t i = 0; i < command.size(); ++i) {
        if (i) std::cout << ' ';
        std::cout << std::quoted(command[i]);
    }
    std::cout << std::endl;
}

inline void runDecode(const std::vector<std::string>& command)
{
    requireFile(command.at(0));
    printCommand(command);
    std::vector<char*> args;
    for (const auto& word : command) args.push_back(const_cast<char*>(word.c_str()));
    args.push_back(nullptr);
    std::cout.flush();
    const auto pid = fork();
    if (pid < 0) throw std::runtime_error("decode fork failed");
    if (!pid) {
        execv(args[0], args.data());
        std::cerr << "cannot execute decode_raw: " << std::strerror(errno) << '\n';
        _exit(127);
    }
    int status = 0;
    while (waitpid(pid, &status, 0) < 0)
        if (errno != EINTR) throw std::runtime_error("decode waitpid failed");
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0)
        throw std::runtime_error("decode_raw failed (exit " + std::to_string(
            WIFEXITED(status) ? WEXITSTATUS(status) : 128 + WTERMSIG(status)) + "); event build stopped");
}
} // namespace artbl::eventbuild
