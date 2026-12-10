// Included inside AnalyzeTofPairs.cc after writeObject().
#pragma once

void compareRegions(const fs::path& directory, const fs::path& regionConfig,
                    const std::vector<Region>& regions, const Selection& selection, const Options& options)
{
    if (regions.empty()) return;
    OutputDirectory destination(directory / "regions/comparison", true);
    fs::copy_file(regionConfig, destination.file("regions.tsv"));
    std::vector<std::unique_ptr<TFile>> sources;
    sources.emplace_back(TFile::Open((directory / "tof_pairs.root").c_str(), "READ"));
    for (const auto& region : regions) sources.emplace_back(TFile::Open((directory / "regions" / region.name / "tof_pairs.root").c_str(), "READ"));
    for (const auto& source : sources) if (!source || source->IsZombie()) throw std::runtime_error("cannot open region comparison input");
    const auto get = [](TFile& source, const std::string& name) {
        auto* result = source.Get<TH1>(name.c_str());
        if (!result) throw std::runtime_error("missing comparison histogram " + name);
        return result;
    };
    TFile root(destination.file("comparison.root").c_str(), "CREATE");
    if (root.IsZombie()) throw std::runtime_error("cannot create region comparison ROOT");
    writeObject(TNamed("region_membership", "independent regions; overlapping events may appear in multiple regions; same event selection for all ten pairs"));
    writeObject(TNamed("normalization", "1D shape overlays divide by entries including underflow/overflow; empty distributions remain empty"));
    std::ofstream counts(destination.file("summary.tsv"));
    counts.exceptions(std::ios::failbit | std::ios::badbit);
    counts << "region\treference_pair\tqtc_side\tqtc_min_ns\tqtc_max_ns\ttof_min_ns\ttof_max_ns\tselected_events\tinput_events\n";
    const auto total = sources[0]->Get<TParameter<Long64_t>>("reference_events");
    if (!total) throw std::runtime_error("missing total physics event count");
    for (std::size_t i = 0; i < regions.size(); ++i) {
        const auto* count = sources[i + 1]->Get<TParameter<Long64_t>>("reference_events");
        if (!count) throw std::runtime_error("missing region event count");
        const auto& r = regions[i];
        counts << r.name << '\t' << r.referencePair << '\t' << r.qtcSide << '\t' << r.qtc.lower() << '\t' << r.qtc.upper()
               << '\t' << r.tof.lower() << '\t' << r.tof.upper() << '\t' << count->GetVal() << '\t' << total->GetVal() << '\n';
    }
    counts.close();
    const std::array<int, 10> colors{kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7,
                                     kCyan + 2, kViolet + 1, kPink + 8, kAzure + 2, kSpring + 4};
    for (std::size_t i = 0; i < selection.detectors.size(); ++i) for (std::size_t j = i + 1; j < selection.detectors.size(); ++j) {
        const auto pair = selection.detectors[i].name + "__" + selection.detectors[j].name;
        for (unsigned after = 0; after < 2; ++after) {
            const auto stage = after ? "after" : "before";
            std::vector<std::unique_ptr<TH1>> histograms;
            for (std::size_t r = 0; r < sources.size(); ++r) {
                const auto name = pair + "__tof_" + stage;
                const auto prefix = r ? regions[r - 1].name : "all";
                auto* original = get(*sources[r], name);
                histograms.emplace_back(static_cast<TH1*>(original->Clone((prefix + "__" + name).c_str())));
                histograms.back()->SetDirectory(nullptr);
                root.cd(); writeObject(*histograms.back());
            }
            if (!options.plots) continue;
            TCanvas canvas("region_tof_comparison", "TOF distributions by selected region", 1500, 700);
            canvas.Divide(2, 1);
            std::vector<std::unique_ptr<TH1>> plotted;
            std::vector<std::unique_ptr<TLegend>> legends;
            for (unsigned normalized = 0; normalized < 2; ++normalized) {
                auto* pad = canvas.cd(normalized + 1); pad->SetMargin(0.13, 0.04, 0.13, 0.12);
                legends.emplace_back(std::make_unique<TLegend>(0.54, 0.59, 0.94, 0.88));
                auto& legend = *legends.back();legend.SetBorderSize(0);legend.SetTextSize(0.026);
                double maximum = 1e-12;
                const auto start = plotted.size();
                for (std::size_t r = 0; r < histograms.size(); ++r) {
                    const auto name = std::string(histograms[r]->GetName()) + (normalized ? "__normalized" : "__counts");
                    plotted.emplace_back(static_cast<TH1*>(histograms[r]->Clone(name.c_str())));
                    auto& h = *plotted.back();h.SetDirectory(nullptr);h.SetStats(false);
                    const auto entries = h.Integral(0, h.GetNbinsX() + 1);
                    if (normalized && entries > 0) h.Scale(1.0 / entries);
                    h.SetLineColor(r ? colors[(r - 1) % colors.size()] : kGray + 2);
                    h.SetLineStyle(r ? 1 + (r - 1) / colors.size() : 2);h.SetLineWidth(2);
                    const auto caption = (r ? regions[r - 1].name : "All physics events") + ": N=" + std::to_string(static_cast<Long64_t>(histograms[r]->GetEntries()));
                    legend.AddEntry(&h, caption.c_str(), "l");
                    h.SetTitle((label(pair) + (after ? " [pair QTC cuts]" : " [before pair QTC cuts]")).c_str());
                    h.GetYaxis()->SetTitle(normalized ? "Fraction / bin (including flow in normalization)" : "Events / bin");
                    maximum = std::max(maximum, h.GetMaximum());
                    root.cd();if (normalized) writeObject(h);
                }
                for (std::size_t r = start; r < plotted.size(); ++r) {
                    auto& h = *plotted[r];h.SetMinimum(0);h.SetMaximum(maximum * 1.30);
                    h.Draw(r == start ? "HIST" : "HIST SAME");
                }
                legend.Draw();
            }
            saveDetail(canvas, destination, pair + "__tof_regions_" + stage);
            canvas.Clear();
        }
    }
    std::set<std::pair<std::string, std::string>> planes;
    for (const auto& region : regions) planes.emplace(region.referencePair, region.qtcSide);
    for (const auto& [pair, side] : planes) {
        const auto sourceName = pair + "__" + side + "__before";
        std::unique_ptr<TH2D> hist(static_cast<TH2D*>(get(*sources[0], sourceName)->Clone((pair + "__" + side + "__region_plane").c_str())));
        hist->SetDirectory(nullptr);root.cd();writeObject(*hist);
        if (!options.plots) continue;
        TCanvas canvas("region_selection_plane", "QTC-TOF region selection", 1200, 800);
        canvas.SetMargin(0.12, 0.16, 0.12, 0.12);
        hist->SetStats(false);hist->SetTitle((label(pair) + " / " + label(side) + ";QTC [ns];Offset-corrected TOF [ns];Events / bin").c_str());
        hist->Draw("COLZ");
        TLegend legend(0.14, 0.67, 0.62, 0.87);legend.SetBorderSize(0);legend.SetTextSize(0.026);
        std::vector<std::unique_ptr<TBox>> boxes;
        for (std::size_t r = 0; r < regions.size(); ++r) {
            const auto& region = regions[r];
            if (region.referencePair != pair || region.qtcSide != side) continue;
            const auto xmin = std::max(hist->GetXaxis()->GetXmin(), region.qtc.min.value_or(hist->GetXaxis()->GetXmin()));
            const auto xmax = std::min(hist->GetXaxis()->GetXmax(), region.qtc.max.value_or(hist->GetXaxis()->GetXmax()));
            const auto ymin = std::max(hist->GetYaxis()->GetXmin(), region.tof.min.value_or(hist->GetYaxis()->GetXmin()));
            const auto ymax = std::min(hist->GetYaxis()->GetXmax(), region.tof.max.value_or(hist->GetYaxis()->GetXmax()));
            boxes.emplace_back(std::make_unique<TBox>(xmin, ymin, xmax, ymax));
            auto& box = *boxes.back();box.SetFillStyle(0);box.SetLineWidth(3);box.SetLineColor(colors[r % colors.size()]);
            box.SetLineStyle(1 + r / colors.size());
            if (xmin < xmax && ymin < ymax) box.Draw();
            legend.AddEntry(&box, region.name.c_str(), "l");
        }
        legend.Draw();saveDetail(canvas, destination, pair + "__" + side + "__regions");canvas.Clear();
    }
    root.Close();if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot save region comparison ROOT");
    destination.publish();
}
