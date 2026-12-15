#include "../common/QtcCorrelationPlots.h"
#include <TROOT.h>
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <memory>
#include <vector>

// Replot saved pair histograms without rebuilding events, refilling bins or refitting.
void PlotSavedQtcCorrelations(const char* directory)
{
    namespace fs = std::filesystem;
    std::vector<fs::path> files;
    const std::string ending = "__qtc_qtc.root";
    for (const auto& entry : fs::directory_iterator(directory)) {
        const auto name = entry.path().filename().string();
        if (entry.is_regular_file() && name.size() > ending.size() &&
            name.compare(name.size() - ending.size(), ending.size(), ending) == 0)
            files.push_back(entry.path());
    }
    if (files.empty()) throw std::runtime_error("no saved detector-pair QTC ROOT files");
    std::sort(files.begin(), files.end());
    gROOT->SetBatch(true);
    OutputDirectory output(directory, true);
    for (const auto& path : files) {
        TFile input(path.c_str(), "READ");
        auto* original = input.Get<TH2D>("qtc_qtc");
        if (input.IsZombie() || !original) throw std::runtime_error("cannot read QTC histogram: " + path.string());
        std::unique_ptr<TH2D> histogram(static_cast<TH2D*>(original->Clone()));
        histogram->SetDirectory(nullptr);
        if (auto* palette = histogram->GetListOfFunctions()->FindObject("palette")) {
            histogram->GetListOfFunctions()->Remove(palette);
            delete palette;
        }
        const auto name = path.filename().string();
        const auto pair = name.substr(0, name.size() - ending.size());
        saveEventQtcCorrelationPlots(*histogram, pair, output);
    }
    output.publish();
    std::cout << "QTC-QTC: " << files.size() << " pairs; linear and logarithmic PNG/PDF saved; input ROOTs read only.\n";
}
