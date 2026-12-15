#include "BuildEventRun.h"
#include <iostream>

using namespace artbl::eventbuild;
void check(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); }
RunInvocation plan(std::vector<std::string> args) {
    std::vector<char*> argv;
    for (auto& arg : args) argv.push_back(arg.data());
    return prepareRun(argv.size(), argv.data(), "/tmp/artbl project", "/tmp/artbl binaries");
}
int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--decode-fails") return 7;
    try {
        const auto p = plan({"build_events", "1171"});
        check(p.rawDirectory == defaultRawDirectory, "default raw source");
        check(p.paths.amaneq == "/tmp/artbl project/output/decoded/001171/run001171.root", "AMANEQ path");
        check(p.paths.rayraw == "/tmp/artbl project/output/decoded/001171/rayraw0_run001171.tree.root", "ADC must use rayraw0");
        check(p.destination == "/tmp/artbl project/output/001171/events/physics", "physics destination");
        check(p.decodeCommand.front() == "/tmp/artbl binaries/decode_raw" && p.decodeCommand.back() == "--require-rayraw", "decoder plan");
        check(p.options == std::vector<std::string>{"--jet-config", "/tmp/artbl project/config/drift_chambers.json",
              "--jet1-root", "/tmp/artbl project/output/decoded/001171/rayraw1_run001171.tree.root",
              "--jet2-root", "/tmp/artbl project/output/decoded/001171/rayraw2_run001171.tree.root"}, "Jet defaults");
        const auto custom = plan({"build_events", "000000", "--raw-dir", "/tmp/raw input", "--output-dir", "/tmp/new output",
            "--jet-config", "/tmp/custom.json", "--mcppmt-veto-ns", "0", "--dry-run"});
        check(custom.rawDirectory == "/tmp/raw input" && custom.dryRun, "raw override / dry run");
        check(custom.destination == "/tmp/new output/000000/events/physics", "output override");
        check(std::count(custom.options.begin(), custom.options.end(), "--jet-config") == 1 && custom.options[1] == "/tmp/custom.json", "config override");
        check(std::find(custom.options.begin(), custom.options.end(), "--mcppmt-veto-ns") != custom.options.end(), "selection override lost");
        const auto decoded = plan({"build_events", "1172", "--decoded-dir", "/tmp/decoded elsewhere"});
        check(decoded.decodeCommand.empty() && decoded.paths.amaneq == "/tmp/decoded elsewhere/001172/run001172.root", "decoded mode");
        for (const auto& args : std::vector<std::vector<std::string>>{
             {"build_events", "1000000"}, {"build_events", "1", "--raw-dir"},
             {"build_events", "1", "--raw-dir", "/tmp", "--decoded-dir", "/tmp"},
             {"build_events", "1", "--output-dir", "/tmp", "--output-dir", "/tmp"},
             {"build_events", "1", "--dry-run", "--dry-run"}}) {
            bool threw = false; try { plan(args); } catch (const std::exception&) { threw = true; }
            check(threw, "invalid invocation accepted");
        }
        check(isRunNumber("001171") && !isRunNumber("amaneq.root") && !isRunNumber("-1"), "mode detection");
        bool failed = false;
        try { runDecode({fs::read_symlink("/proc/self/exe").string(), "--decode-fails"}); }
        catch (const std::exception& error) { failed = std::string(error.what()).find("exit 7") != std::string::npos; }
        check(failed, "decode failure must stop event build");
        std::cout << "Run defaults, overrides, ROOT-mode detection and decode failure propagation passed\n";
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
