#pragma once

#include <filesystem>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

struct NamedRayrawInput {
    std::filesystem::path path;
    std::string name;
};

inline std::vector<NamedRayrawInput> resolveRayrawInputs(const std::filesystem::path& amaneq,
                                                       std::vector<std::filesystem::path> roots)
{
    if (roots.empty()) {
        const auto standard = amaneq.parent_path() / ("rayraw_" + amaneq.stem().string() + ".tree.root");
        if (std::filesystem::is_regular_file(standard)) roots.push_back(standard);
    }
    std::vector<NamedRayrawInput> inputs;
    std::set<std::string> names;
    for (const auto& path : roots) {
        const auto filename = path.filename().string();
        const auto prefix = filename.substr(0, filename.find('_'));
        const bool numbered = prefix.compare(0, 6, "rayraw") == 0
            && prefix.find_first_not_of("0123456789", 6) == std::string::npos;
        const auto name = numbered ? prefix : "rayraw_" + path.stem().string();
        if (!names.insert(name).second) throw std::runtime_error("duplicate RAYRAW stream name: " + name);
        inputs.push_back({path, name});
    }
    return inputs;
}
