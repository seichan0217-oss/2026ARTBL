// Included inside AnalyzeTofPairs.cc after writeObject() and label().
#pragma once

struct QtcCorrelation {
    std::string pair, name;
    Side x, y;
    std::array<std::unique_ptr<TH2D>, 2> hist;
    Long64_t matched = 0, passed = 0;
};

unsigned pmtNumber(const Side& side)
{
    if (side.name.size() > 2 && side.name[side.name.size() - 2] == '_'
        && (side.name.back() == '1' || side.name.back() == '2')) return side.name.back() - '0';
    throw std::runtime_error("double-ended QTC readout must have a _1 or _2 suffix: " + side.name);
}

std::vector<QtcCorrelation> makeQtcCorrelations(const Selection& selection, const Options& options)
{
    std::vector<QtcCorrelation> result;
    for (std::size_t i = 0; i < selection.detectors.size(); ++i) for (std::size_t j = i + 1; j < selection.detectors.size(); ++j) {
        const auto& first = selection.detectors[i]; const auto& second = selection.detectors[j];
        const auto pair = first.name + "__" + second.name;
        for (auto x : first.sides) for (auto y : second.sides) {
            if (first.sides.size() == 2 && second.sides.size() == 2 && pmtNumber(x) != pmtNumber(y)) continue;
            for (auto* side : {&x, &y}) {
                const auto found = selection.overrides.find({pair, side->name});
                if (found != selection.overrides.end()) side->cut = found->second;
            }
            QtcCorrelation item{pair, x.name + "__" + y.name + "__qtc_qtc", x, y, {}, 0, 0};
            for (unsigned after = 0; after < 2; ++after) {
                const auto key = item.name + (after ? "_after" : "_before");
                const auto title = ";" + label(x.name) + " QTC [ns];" + label(y.name) + " QTC [ns];Events / bin";
                item.hist[after] = std::make_unique<TH2D>(key.c_str(), title.c_str(), options.qtcQtc.bins, options.qtcQtc.min, options.qtcQtc.max,
                                                        options.qtcQtc.bins, options.qtcQtc.min, options.qtcQtc.max);
                item.hist[after]->SetDirectory(nullptr);
            }
            result.push_back(std::move(item));
        }
    }
    if (result.size() != 20) throw std::runtime_error("expected 12 same-PMT TOF comparisons and 8 TOF-MCP comparisons");
    return result;
}

void fillQtcCorrelations(std::vector<QtcCorrelation>& correlations, const TTreeReaderArray<Bool_t>& present,
                         const TTreeReaderArray<Double_t>& qtc)
{
    for (auto& item : correlations) {
        if (!present[item.x.qtc] || !present[item.y.qtc]) continue;
        const auto x = qtc[item.x.qtc], y = qtc[item.y.qtc];
        ++item.matched; item.hist[0]->Fill(x, y);
        if (item.x.cut.accepts(true, x) && item.y.cut.accepts(true, y)) { ++item.passed; item.hist[1]->Fill(x, y); }
    }
}

void drawQtcCorrelations(std::vector<QtcCorrelation>& correlations, const OutputDirectory& destination, const std::string& subset)
{
    for (std::size_t begin = 0; begin < correlations.size(); begin += 2) {
        TCanvas canvas("qtc_qtc_pair", "QTC-QTC correlations", 1500, 1000);
        canvas.Divide(2, 2);
        for (unsigned row = 0; row < 2; ++row) for (unsigned after = 0; after < 2; ++after) {
            auto& item = correlations[begin + row];
            auto* pad = canvas.cd(row * 2 + after + 1); pad->SetMargin(0.14, 0.15, 0.15, 0.13);
            auto& hist = *item.hist[after];
            const auto title = subset + ": " + label(item.x.name) + " vs " + label(item.y.name)
                + (after ? " [QTC cuts]" : " [before QTC cuts]") + " N=" + std::to_string(after ? item.passed : item.matched);
            hist.SetTitle(title.c_str()); hist.SetStats(false); hist.SetMinimum(0);
            hist.SetMaximum(std::max(1.0, item.hist[0]->GetMaximum())); hist.Draw("COLZ");
            detailAxes(*hist.GetXaxis(), *hist.GetYaxis());
            TLine line; line.SetLineColor(kRed + 1); line.SetLineStyle(2); line.SetLineWidth(2);
            for (auto bound : {item.x.cut.min, item.x.cut.max}) if (bound && *bound >= hist.GetXaxis()->GetXmin() && *bound <= hist.GetXaxis()->GetXmax()) {
                line.DrawLine(*bound, hist.GetYaxis()->GetXmin(), *bound, hist.GetYaxis()->GetXmax());
            }
            for (auto bound : {item.y.cut.min, item.y.cut.max}) if (bound && *bound >= hist.GetYaxis()->GetXmin() && *bound <= hist.GetYaxis()->GetXmax()) {
                line.DrawLine(hist.GetXaxis()->GetXmin(), *bound, hist.GetXaxis()->GetXmax(), *bound);
            }
        }
        saveDetail(canvas, destination, correlations[begin].pair + "__qtc_qtc"); canvas.Clear();
    }
}

void writeQtcCorrelations(std::vector<QtcCorrelation>& correlations, const OutputDirectory& destination,
                          const fs::path& input, Long64_t references, const std::optional<Region>& region, const Options& options)
{
    TFile root(destination.file("qtc_qtc.root").c_str(), "CREATE");
    if (root.IsZombie()) throw std::runtime_error("cannot create qtc_qtc.root");
    writeObject(TNamed("events_input", fs::absolute(input).c_str()));
    writeObject(TNamed("selection", "same saved physics event; require both compared QTC hits; no additional TOF TDC requirement; PMT1-vs-PMT1 and PMT2-vs-PMT2 between TOFs; each end vs MCP"));
    writeObject(TNamed("cut_definition", "apply effective common/pair QTC cuts to the two plotted readouts only; lower inclusive, upper exclusive; other readout cuts do not gate this plot"));
    writeObject(TParameter<Long64_t>("reference_events", references));
    if (region) writeObject(TNamed("region_selection", regionDescription(*region).c_str()));
    std::ofstream summary(destination.file("qtc_qtc_summary.tsv"));
    summary.exceptions(std::ios::failbit | std::ios::badbit);
    summary << "pair\tx_side\ty_side\tx_qtc_hr_ch\ty_qtc_hr_ch\tx_min_ns\tx_max_ns\ty_min_ns\ty_max_ns\treference_events\tqtc_events\tcut_pass_events\n";
    for (const auto& item : correlations) {
        summary << item.pair << '\t' << item.x.name << '\t' << item.y.name << '\t' << item.x.qtc << '\t' << item.y.qtc
                << '\t' << item.x.cut.lower() << '\t' << item.x.cut.upper() << '\t' << item.y.cut.lower() << '\t' << item.y.cut.upper()
                << '\t' << references << '\t' << item.matched << '\t' << item.passed << '\n';
        for (const auto& histogram : item.hist) writeObject(*histogram);
    }
    summary.close();
    if (options.plots) drawQtcCorrelations(correlations, destination, region ? region->name : "All physics events");
    root.Close();if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot save qtc_qtc.root");
}

void compareQtcRegions(const fs::path& directory, const std::vector<Region>& regions, const Selection& selection, const Options& options)
{
    if (regions.empty() || !options.plots) return;
    OutputDirectory destination(directory / "regions/comparison", true);
    std::vector<std::unique_ptr<TFile>> sources;
    sources.emplace_back(TFile::Open((directory / "qtc_qtc.root").c_str(), "READ"));
    for (const auto& region : regions) sources.emplace_back(TFile::Open((directory / "regions" / region.name / "qtc_qtc.root").c_str(), "READ"));
    for (const auto& source : sources) if (!source || source->IsZombie()) throw std::runtime_error("cannot open QTC region comparison input");
    // Four samples per page keeps labels readable even with many configured regions.
    for (std::size_t page = 0; page < sources.size(); page += 4) {
        const auto columns = std::min<std::size_t>(4, sources.size() - page);
        for (std::size_t i = 0; i < selection.detectors.size(); ++i) for (std::size_t j = i + 1; j < selection.detectors.size(); ++j) {
            const auto& first = selection.detectors[i]; const auto& second = selection.detectors[j];
            const auto pair = first.name + "__" + second.name;
            TCanvas canvas("qtc_qtc_region_comparison", "QTC-QTC by region", 560 * columns, 1000);
            canvas.Divide(columns, 2);
            unsigned row = 0;
            for (const auto& x : first.sides) for (const auto& y : second.sides) {
                if (first.sides.size() == 2 && second.sides.size() == 2 && pmtNumber(x) != pmtNumber(y)) continue;
                const auto key = x.name + "__" + y.name + "__qtc_qtc_before";
                auto* baseline = sources[0]->Get<TH2D>(key.c_str());
                if (!baseline) throw std::runtime_error("missing baseline QTC correlation " + key);
                for (std::size_t column = 0; column < columns; ++column) {
                    const auto r = page + column;
                    auto* pad = canvas.cd(row * columns + column + 1);pad->SetMargin(0.16, 0.15, 0.16, 0.14);
                    auto* hist = sources[r]->Get<TH2D>(key.c_str());
                    if (!hist) throw std::runtime_error("missing region QTC correlation " + key);
                    const auto title = (r ? regions[r - 1].name : "All physics events") + ": " + label(x.name) + " vs " + label(y.name)
                        + " N=" + std::to_string(static_cast<Long64_t>(hist->GetEntries()));
                    hist->SetTitle(title.c_str());hist->SetStats(false);hist->SetMinimum(0);
                    hist->SetMaximum(std::max(1.0, baseline->GetMaximum()));hist->Draw("COLZ");
                    detailAxes(*hist->GetXaxis(), *hist->GetYaxis());
                }
                ++row;
            }
            saveDetail(canvas, destination, pair + "__qtc_qtc_regions" + (sources.size() > 4 ? "_page" + std::to_string(page / 4 + 1) : ""));canvas.Clear();
        }
    }
    destination.publish();
}
