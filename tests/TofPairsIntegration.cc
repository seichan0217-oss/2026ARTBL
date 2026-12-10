#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TTree.h>

#include <array>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

namespace {
namespace fs = std::filesystem;
const std::array<std::string, 5> detectors{"tof_1st_40mm", "tof_1st_50mm", "tof_2nd_50mm", "tof_1st_120mm", "mcppmt"};
const std::array<std::string, 9> names{
    "tof_1st_40mm_1", "tof_1st_40mm_2", "tof_1st_50mm_1", "tof_1st_50mm_2",
    "tof_2nd_50mm_1", "tof_2nd_50mm_2", "tof_1st_120mm_1", "tof_1st_120mm_2", "mcppmt"};
// Deliberately permuted wiring: the analyzer must read channel_map, not guess channels.
const std::array<unsigned, 9> tdc{7, 6, 5, 4, 3, 2, 1, 0, 8}, qt{17, 16, 14, 13, 12, 11, 10, 9, 18};
const std::array<double, 9> timing{1, 5, 11, 17, -3, -1, 21, 23, 0};

void require(bool condition, const std::string& message)
{
    if (!condition) throw std::runtime_error(message);
}

void fixture(const fs::path& path, bool incompleteMap = false, bool regionData = false)
{
    TFile file(path.c_str(), "RECREATE");
    TTree events("events", "Synthetic physical events");
    Long64_t event = 0;
    std::array<Bool_t, 19> present{};
    std::array<Double_t, 19> times{}, qtc{};
    std::array<Long64_t, 19> raw{};
    events.Branch("event_number", &event, "event_number/L");
    events.Branch("hr_has_hit", present.data(), "hr_has_hit[19]/O");
    events.Branch("hr_dt_ns", times.data(), "hr_dt_ns[19]/D");
    events.Branch("hr_qtc_ns", qtc.data(), "hr_qtc_ns[19]/D");
    events.Branch("hr_timestamp_ticks", raw.data(), "hr_timestamp_ticks[19]/L");
    for (event = 0; event < 9; ++event) {
        present.fill(false); times.fill(0); qtc.fill(0); raw.fill(-1);
        for (std::size_t i = 0; i < names.size(); ++i) {
            present[tdc[i]] = present[qt[i]] = true;
            times[tdc[i]] = timing[i];
            qtc[qt[i]] = i == 0 ? 10 : i == 1 ? 20 : i == 2 ? 35 : i == 8 ? 0 : 15;
            raw[tdc[i]] = 900000000000000LL + static_cast<Long64_t>((timing[i] + 100 * (i / 2)) * 1024);
        }
        if (event == 1) qtc[qt[0]] = 20;       // Upper bound excluded.
        if (event == 2) qtc[qt[0]] = 9.999;    // Below lower bound.
        if (event == 3) qtc[qt[2]] = 40;       // Pair-only upper bound.
        if (event == 4) present[qt[0]] = false;
        if (event == 5) present[tdc[3]] = false; // Cannot use a single TOF end.
        if (event == 6) qtc[qt[0]] = 19.999;
        if (event == 7) qtc[qt[1]] = 25;
        if (event == 8) present[qt[8]] = false; // Missing is different from QTC=0.
        if (regionData) {
            qtc[qt[8]] = 100 + 10 * event;
            times[tdc[8]] = 3 + (event - 4) * 0.5;
            if (event == 6) present[tdc[0]] = false;
        }
        require(events.Fill() >= 0, "cannot fill fixture");
    }
    require(events.Write() > 0, "cannot write fixture");
    TTree map("channel_map", "Permuted readout wiring");
    std::string source = "hr", name;
    UInt_t channel = 0;
    map.Branch("source", &source); map.Branch("detector", &name); map.Branch("channel", &channel, "channel/i");
    for (std::size_t i = 0; i < names.size(); ++i) {
        name = names[i]; channel = tdc[i]; map.Fill();
        if (incompleteMap && i == 7) continue;
        name = "qt_" + names[i]; channel = qt[i]; map.Fill();
    }
    name = "qt_unused"; channel = 15; map.Fill();
    require(map.Write() > 0, "cannot write wiring");
    events.SetDirectory(nullptr); map.SetDirectory(nullptr);
    file.Close();
}

void selection(const fs::path& path, bool cuts, bool reset = false)
{
    std::ofstream file(path);
    file << "pair\tdetector\tside\tqtc_min_ns\tqtc_max_ns\n";
    for (std::size_t i = 0; i < names.size(); ++i) {
        file << "*\t" << detectors[i / 2] << '\t' << names[i] << '\t';
        if (cuts && i == 0) file << "10\t20";
        else if (cuts && i == 1) file << "-\t25";
        else if (cuts && i == 8) file << "0\t-";
        else file << "-\t-";
        file << '\n';
    }
    if (cuts) file << detectors[0] << "__" << detectors[1] << '\t' << detectors[1] << '\t' << names[2] << "\t30\t40\n";
    if (reset) file << detectors[0] << "__" << detectors[2] << '\t' << detectors[0] << '\t' << names[0] << "\t-\t-\n";
    require(static_cast<bool>(file), "cannot write selection");
}

int execute(const std::string& binary, const fs::path& input, const fs::path& output, const fs::path& selection, const fs::path& log, const fs::path& regions = {})
{
    const auto pid = fork();
    require(pid >= 0, "cannot fork analyzer");
    if (pid == 0) {
        const int fd = open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        if (fd < 0 || dup2(fd, STDOUT_FILENO) < 0 || dup2(fd, STDERR_FILENO) < 0) _exit(126);
        close(fd);
        std::vector<std::string> arguments{binary, input.string(), output.string(), selection.string(),
            "--no-plots", "--tof-min", "-30", "--tof-max", "30", "--qtc-max", "50"};
        if (!regions.empty()) { arguments.push_back("--regions-config"); arguments.push_back(regions.string()); }
        std::vector<char*> argv;
        for (auto& argument : arguments) argv.push_back(argument.data());
        argv.push_back(nullptr);
        execv(binary.c_str(), argv.data());
        _exit(127);
    }
    int status = 0;
    require(waitpid(pid, &status, 0) == pid, "cannot wait for analyzer");
    return WIFEXITED(status) ? WEXITSTATUS(status) : 128;
}

using Row = std::map<std::string, std::string>;
std::vector<Row> table(const fs::path& path)
{
    std::ifstream file(path);
    require(static_cast<bool>(file), "missing " + path.string());
    const auto split = [](const std::string& line) {
        std::vector<std::string> fields;
        std::istringstream stream(line);
        for (std::string value; std::getline(stream, value, '\t');) fields.push_back(value);
        return fields;
    };
    std::string line; std::getline(file, line);
    const auto header = split(line);
    std::vector<Row> result;
    while (std::getline(file, line)) {
        const auto values = split(line);
        require(header.size() == values.size(), "bad TSV row");
        Row row;
        for (std::size_t i = 0; i < header.size(); ++i) row[header[i]] = values[i];
        result.push_back(row);
    }
    return result;
}

TH2D* histogram(TFile& file, const std::string& pair, const std::string& side, const std::string& suffix)
{
    auto* result = file.Get<TH2D>((pair + "__" + side + "__" + suffix).c_str());
    require(result != nullptr, "missing correlation histogram");
    return result;
}

void verifyQtcCorrelations(const fs::path& output, const fs::path& input, const std::vector<int>* selected = nullptr)
{
    const auto rows = table(output / "qtc_qtc_summary.tsv");
    require(rows.size() == 20, "expected twelve same-PMT TOF and eight TOF-MCP correlations");
    TFile root((output / "qtc_qtc.root").c_str(), "READ");
    require(!root.IsZombie(), "missing QTC-QTC ROOT");
    unsigned histograms = 0;
    for (const auto* item : *root.GetListOfKeys()) histograms += std::string(static_cast<const TKey*>(item)->GetClassName()) == "TH2D";
    require(histograms == 40, "expected twenty QTC correlations before/after cuts");
    TFile raw(input.c_str(), "READ");auto* tree = raw.Get<TTree>("events");
    require(tree, "missing QTC fixture events");
    std::array<Bool_t, 19> present{};std::array<Double_t, 19> qtc{};Long64_t event = 0;
    tree->SetBranchAddress("event_number", &event);
    tree->SetBranchAddress("hr_has_hit", present.data());tree->SetBranchAddress("hr_qtc_ns", qtc.data());
    unsigned tofTof = 0, tofMcp = 0;
    for (const auto& row : rows) {
        const auto xi = std::find(names.begin(), names.end(), row.at("x_side"));
        const auto yi = std::find(names.begin(), names.end(), row.at("y_side"));
        require(xi != names.end() && yi != names.end(), "unknown QTC correlation readout");
        const auto x = qt[xi - names.begin()], y = qt[yi - names.begin()];
        require(std::stoul(row.at("x_qtc_hr_ch")) == x && std::stoul(row.at("y_qtc_hr_ch")) == y, "QTC correlation ignored permuted channel map");
        if (*xi == "mcppmt" || *yi == "mcppmt") ++tofMcp;
        else { ++tofTof; require(xi->back() == yi->back(), "different PMT numbers were correlated"); }
        const auto key = *xi + "__" + *yi + "__qtc_qtc";
        auto* before = root.Get<TH2D>((key + "_before").c_str());auto* after = root.Get<TH2D>((key + "_after").c_str());
        require(before && after, "missing QTC-QTC histogram");
        std::unique_ptr<TH2D> expected(static_cast<TH2D*>(before->Clone((key + "__expected").c_str())));
        expected->SetDirectory(nullptr);expected->Reset();
        Long64_t references = 0, matched = 0, passed = 0;
        const auto accepts = [&](const std::string& prefix, double value) {
            return (row.at(prefix + "_min_ns") == "-" || value >= std::stod(row.at(prefix + "_min_ns")))
                && (row.at(prefix + "_max_ns") == "-" || value < std::stod(row.at(prefix + "_max_ns")));
        };
        for (Long64_t entry = 0; entry < tree->GetEntries(); ++entry) {
            require(tree->GetEntry(entry) > 0, "cannot read QTC fixture");
            if (selected && std::find(selected->begin(), selected->end(), event) == selected->end()) continue;
            ++references;
            if (!present[x] || !present[y]) continue;
            ++matched;expected->Fill(qtc[x], qtc[y]);
            passed += accepts("x", qtc[x]) && accepts("y", qtc[y]);
        }
        require(std::stoll(row.at("reference_events")) == references && std::stoll(row.at("qtc_events")) == matched
                && std::stoll(row.at("cut_pass_events")) == passed, "wrong QTC-QTC selection count");
        require(before->GetEntries() == matched && after->GetEntries() == passed, "QTC-QTC counts disagree with histograms");
        for (int bin = 0; bin < before->GetNcells(); ++bin) require(before->GetBinContent(bin) == expected->GetBinContent(bin), "wrong QTC axes/values or region membership");
    }
    require(tofTof == 12 && tofMcp == 8, "wrong QTC correlation combinations");
    tree->ResetBranchAddresses();
}

void verify(const fs::path& output, bool cuts, bool reset = false)
{
    const auto rows = table(output / "summary.tsv");
    require(rows.size() == 10, "expected all ten detector pairs");
    const std::array<int, 10> expectedCuts{3, 5, 5, 4, 8, 8, 7, 9, 8, 8};
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = rows[i];
        const int expectedTdc = row.at("start") == detectors[1] || row.at("stop") == detectors[1] ? 8 : 9;
        require(std::stoi(row.at("tdc_events")) == expectedTdc, "missing TDC end was accepted");
        const auto passed = reset && i == 1 ? 8 : cuts ? expectedCuts[i] : expectedTdc;
        require(std::stoi(row.at("cut_pass_events")) == passed, "wrong pair cut count: " + row.at("pair"));
        require(row.at("reference_events") == "9", "wrong physics event denominator");
    }
    TFile root((output / "tof_pairs.root").c_str(), "READ");
    require(!root.IsZombie(), "cannot read correlation ROOT");
    unsigned correlations = 0, tofs = 0;
    for (const auto* item : *root.GetListOfKeys()) {
        const auto* key = static_cast<const TKey*>(item);
        correlations += std::string(key->GetClassName()) == "TH2D";
        tofs += std::string(key->GetClassName()) == "TH1D";
    }
    require(correlations == 72 && tofs == 20, "wrong number of before/after histograms");
    const auto pair = detectors[0] + "__" + detectors[1];
    auto* before = histogram(root, pair, names[0], "before");
    auto* after = histogram(root, pair, names[0], "after");
    require(before->GetEntries() == 7, "missing QTC counted as a zero measurement");
    require(after->GetEntries() == (cuts ? 3 : 7), "wrong filtered correlation count");
    require(after->GetBinContent(after->FindBin(10, 11)) == (cuts ? 2 : 4), "TOF must use both-end means and stop-minus-start sign");
    const auto mcpPair = detectors[0] + "__" + detectors[4];
    auto* mcp = histogram(root, mcpPair, names[8], "after");
    require(mcp->GetBinContent(mcp->FindBin(0, -3)) == (cuts ? 4 : 8), "valid zero QTC or single-ended MCP time lost");
    bool rawFound = false;
    for (const auto& row : table(output / "events.tsv")) {
        if (row.at("event_number") == "0" && row.at("pair") == pair) {
            require(std::stod(row.at("tof_ns")) == 11 && std::stod(row.at("tof_raw_ns")) == 111, "wrong corrected or raw TOF");
            rawFound = true;
        }
    }
    require(rawFound, "missing event audit table");
    const auto mapping = table(output / "detector_map.tsv");
    require(mapping[0].at("tdc_hr_ch") == "7" && mapping[0].at("qtc_hr_ch") == "17", "permuted channel map ignored");
    verifyQtcCorrelations(output, output.parent_path() / "events.root");
    const auto qtcRows = table(output / "qtc_qtc_summary.tsv");
    require(qtcRows[0].at("qtc_events") == "8" && qtcRows[0].at("cut_pass_events") == (cuts ? "5" : "8"),
            "QTC-only pair incorrectly required both TOF TDCs or lost cut boundaries");
    require(qtcRows[1].at("qtc_events") == "9" && qtcRows[1].at("cut_pass_events") == (cuts ? "8" : "9"),
            "other PMT's QTC cut incorrectly gated this correlation");
    auto mcpRows = std::find_if(qtcRows.begin(), qtcRows.end(), [&](const auto& row) { return row.at("x_side") == names[0] && row.at("y_side") == "mcppmt"; });
    require(mcpRows != qtcRows.end() && mcpRows->at("qtc_events") == "7" && mcpRows->at("cut_pass_events") == (cuts ? "5" : "7"),
            "QTC=0 must be valid and missing MCP QTC must fail");
}
void verifyRegions(const std::string& binary, const fs::path& directory)
{
    fixture(directory / "region_events.root", false, true);
    const auto config = directory / "regions.tsv";
    {
        std::ofstream file(config);
        file << "name\treference_pair\tqtc_side\tqtc_min_ns\tqtc_max_ns\ttof_min_ns\ttof_max_ns\n"
             << "region_a\ttof_1st_40mm__mcppmt\tmcppmt\t100\t140\t-2\t0\n"
             << "region_b\ttof_1st_40mm__mcppmt\tmcppmt\t120\t180\t-1\t1.5\n"
             << "empty\ttof_1st_40mm__mcppmt\tmcppmt\t0\t1\t-\t-\n";
    }
    const auto output = directory / "region_result";
    require(execute(binary, directory / "region_events.root", output, directory / "no_cuts.tsv", directory / "regions.log", config) == 0,
            "region analyzer failed");
    const std::array<std::vector<int>, 3> ids{{{0, 1, 2, 3}, {2, 3, 4, 5}, {}}};
    const std::array<std::string, 3> regionNames{"region_a", "region_b", "empty"};
    for (std::size_t i = 0; i < regionNames.size(); ++i) {
        const auto folder = output / "regions" / regionNames[i];
        const auto selected = table(folder / "selected_events.tsv");
        require(selected.size() == ids[i].size(), "wrong region count: " + regionNames[i]);
        for (std::size_t e = 0; e < selected.size(); ++e) require(std::stoi(selected[e].at("event_number")) == ids[i][e], "wrong region boundary/missing-hit selection");
        verifyQtcCorrelations(folder, directory / "region_events.root", &ids[i]);
        const auto summaries = table(folder / "summary.tsv");
        require(summaries.size() == 10, "region did not generate all ten pairs");
        for (const auto& row : summaries) {
            const bool hasSecondTof = row.at("start") == detectors[1] || row.at("stop") == detectors[1];
            const int tdc = static_cast<int>(ids[i].size()) - (i == 1 && hasSecondTof ? 1 : 0);
            require(std::stoi(row.at("reference_events")) == static_cast<int>(ids[i].size()), "gate not applied to whole event");
            require(std::stoi(row.at("tdc_events")) == tdc, "pair completeness after region gate is incorrect");
        }
        for (const auto& row : table(folder / "events.tsv")) {
            const auto id = std::stoi(row.at("event_number"));
            require(std::find(ids[i].begin(), ids[i].end(), id) != ids[i].end(), "unselected event leaked into another detector pair");
        }
    }
    const auto summary = table(output / "regions/comparison/summary.tsv");
    require(summary.size() == 3 && summary[0].at("selected_events") == "4" && summary[1].at("selected_events") == "4"
            && summary[2].at("selected_events") == "0", "wrong cross-region summary");
    TFile comparison((output / "regions/comparison/comparison.root").c_str(), "READ");
    auto* h = comparison.Get<TH1D>("region_b__tof_2nd_50mm__tof_1st_120mm__tof_before");
    require(h && h->GetEntries() == 4, "selected events not propagated to an unrelated pair");
    require(comparison.Get<TH2D>("tof_1st_40mm__mcppmt__mcppmt__region_plane"), "missing region source plane");
}
} // namespace

int main(int argc, char** argv)
{
    if (argc != 2) return 1;
    auto pattern = (fs::temp_directory_path() / "artbl-tof-pairs.XXXXXX").string();
    if (!mkdtemp(pattern.data())) return 1;
    const fs::path directory = pattern;
    try {
        fixture(directory / "events.root");
        for (const std::string mode : {"no_cuts", "cuts", "reset"}) {
            const bool cuts = mode != "no_cuts", reset = mode == "reset";
            const auto config = directory / (mode + ".tsv"), output = directory / mode;
            selection(config, cuts, reset);
            require(execute(argv[1], directory / "events.root", output, config, directory / (mode + ".log")) == 0, "analyzer failed in " + mode);
            verify(output, cuts, reset);
        }
        verifyRegions(argv[1], directory);
        fixture(directory / "bad_map.root", true);
        require(execute(argv[1], directory / "bad_map.root", directory / "bad", directory / "cuts.tsv", directory / "bad.log") != 0,
                "missing QTC channel_map entry accepted");
        require(!fs::exists(directory / "bad"), "failed analysis published results");
        fs::remove_all(directory);
        std::cout << "All ten pair means, cuts, missing hits, raw time, mapping and histograms verified.\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\nTest artifacts: " << directory << '\n';
        return 1;
    }
    return 0;
}
