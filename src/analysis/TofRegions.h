// Included inside AnalyzeTofPairs.cc after detector selection and histogram definitions.
#pragma once

struct Region {
    std::string name, referencePair, qtcSide;
    Cut qtc, tof;
};
struct ResolvedRegion {
    std::size_t start, stop;
    unsigned qtc;
};

ResolvedRegion resolveRegion(const Region& region, const Selection& selection)
{
    for (std::size_t i = 0; i < selection.detectors.size(); ++i) {
        for (std::size_t j = i + 1; j < selection.detectors.size(); ++j) {
            if (selection.detectors[i].name + "__" + selection.detectors[j].name != region.referencePair) continue;
            for (auto d : {i, j}) for (const auto& side : selection.detectors[d].sides) {
                if (side.name == region.qtcSide) return {i, j, side.qtc};
            }
            throw std::runtime_error("region QTC side does not belong to its reference pair: " + region.name);
        }
    }
    throw std::runtime_error("unknown region reference pair: " + region.referencePair);
}

std::vector<Region> readRegions(const fs::path& path, const Selection& selection)
{
    if (path.empty()) return {};
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot read region configuration " + path.string());
    std::string line;
    if (!std::getline(input, line) || line != "name\treference_pair\tqtc_side\tqtc_min_ns\tqtc_max_ns\ttof_min_ns\ttof_max_ns") {
        throw std::runtime_error("unexpected region configuration header");
    }
    std::vector<Region> regions;
    std::set<std::string> names;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::array<std::string, 7> fields;
        std::istringstream row(line);
        for (auto& field : fields) if (!std::getline(row, field, '\t') || field.empty()) throw std::runtime_error("expected seven region columns");
        std::string extra;
        if (std::getline(row, extra, '\t')) throw std::runtime_error("extra region column");
        if (!identifier(fields[0]) || fields[0] == "comparison" || !names.insert(fields[0]).second || regions.size() >= 32) {
            throw std::runtime_error("invalid/duplicate region name or too many regions");
        }
        const auto cut = [&](unsigned begin) {
            Cut value;
            if (fields[begin] != "-") value.min = number(fields[begin]);
            if (fields[begin + 1] != "-") value.max = number(fields[begin + 1]);
            if (value.min && value.max && *value.min >= *value.max) throw std::runtime_error("region minimum must be below maximum");
            return value;
        };
        Region region{fields[0], fields[1], fields[2], cut(3), cut(5)};
        if (!region.qtc.enabled() && !region.tof.enabled()) throw std::runtime_error("region requires a QTC or TOF bound");
        resolveRegion(region, selection);
        regions.push_back(std::move(region));
    }
    if (input.bad()) throw std::runtime_error("cannot finish reading region configuration");
    return regions;
}

std::string regionDescription(const Region& region)
{
    return region.name + ": " + region.referencePair + ", " + region.qtcSide + " QTC [" + region.qtc.lower() + ", "
        + region.qtc.upper() + ") ns, TOF [" + region.tof.lower() + ", " + region.tof.upper() + ") ns";
}
