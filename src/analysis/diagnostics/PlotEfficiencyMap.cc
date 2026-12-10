#include "Arguments.h"
#include "DetailedPlot.h"
#include "EfficiencyMapStatistics.h"

#include <TBox.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TGraph2D.h>
#include <TGraph2DErrors.h>
#include <TMarker.h>
#include <TROOT.h>
#include <TStyle.h>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>

namespace {
namespace fs = std::filesystem;

using Position = std::pair<double, double>;
using Series = std::pair<std::string, std::string>;

constexpr auto maxCount = std::numeric_limits<std::uint64_t>::max();
constexpr double mmPerCm = 10.0;
constexpr double halfFootprintCm = 0.5;

struct Options {
    fs::path positions = "config/efficiency_scan.tsv";
    fs::path input = "output";
    fs::path efficiencySubdir = "efficiency";
    fs::path output;
    std::set<Series> series;
    bool rayrawAdc = false;
    bool statErrors = false;
};

Series parseSeries(std::string board, std::string channel)
{
    if (board == "ac" && (channel=="1"||channel=="2"))return {"ac",channel};
    if (board == "hr" || board == "HR") return {"hr", std::to_string(parseUnsigned(channel, 31, "HR channel"))};
    if (board == "lr" || board == "LR") return {"lr", std::to_string(parseUnsigned(channel, 31, "LR channel"))};
    if (board.substr(0, 6) == "rayraw" && board.find_first_not_of("0123456789", 6) == std::string::npos) {
        return {std::move(board), channel == "-" ? channel : std::to_string(parseUnsigned(channel, 31, "RAYRAW ADC channel"))};
    }
    throw std::runtime_error("expected hr:CH, lr:CH, rayraw[N], or rayraw[N]:CH");
}

Options parseOptions(int argc, char** argv)
{
    Options options;
    int i = 1;
    if (i < argc && std::string_view(argv[i]).substr(0, 2) != "--") options.positions = argv[i++];
    for (; i < argc; ++i) {
        const std::string option = argv[i];
        if (option == "--stat-errors") { options.statErrors=true; continue; }
        if (option == "--rayraw-adc") {
            options.rayrawAdc = true;
            continue;
        }
        if (++i == argc || !*argv[i] || std::string_view(argv[i]).substr(0, 2) == "--") {
            throw std::runtime_error("missing value for " + option);
        }
        if (option == "--input-dir") options.input = argv[i];
        else if (option == "--output-dir") options.output = argv[i];
        else if (option == "--efficiency-subdir") options.efficiencySubdir = argv[i];
        else if (option == "--series") {
            const std::string value = argv[i];
            const auto colon = value.find(':');
            options.series.insert(colon == std::string::npos ? parseSeries(value, "-")
                                                               : parseSeries(value.substr(0, colon), value.substr(colon + 1)));
        } else throw std::runtime_error("unknown option " + option);
    }
    if (options.efficiencySubdir.is_absolute()) throw std::runtime_error("--efficiency-subdir must be relative to each run");
    for (const auto& part : options.efficiencySubdir) {
        if (part == "..") throw std::runtime_error("--efficiency-subdir cannot contain ..");
    }
    if (options.output.empty()) options.output = options.rayrawAdc ? "output/efficiency_map/rayraw_adc" : "output/efficiency_map";
    return options;
}

template <typename ReadRow>
void readTable(const fs::path& path, const std::string& expectedHeader, ReadRow readRow)
{
    std::ifstream table(path);
    if (!table) throw std::runtime_error("cannot open " + path.string());
    std::string line;
    bool header = false;
    unsigned row = 0;
    while (std::getline(table, line)) {
        ++row;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line.front() == '#') continue;
        try {
            if (!header) {
                if (line != expectedHeader) throw std::runtime_error("unexpected TSV header");
                header = true;
                continue;
            }
            std::vector<std::string> fields;
            std::istringstream stream(line);
            for (std::string field; std::getline(stream, field, '\t');) fields.push_back(field);
            if (line.back() == '\t') fields.emplace_back();
            readRow(fields);
        } catch (const std::exception& error) {
            throw std::runtime_error(path.string() + ":" + std::to_string(row) + ": " + error.what());
        }
    }
    if (table.bad() || !header) throw std::runtime_error("cannot read TSV from " + path.string());
}

struct Totals {
    double matched = 0;
    std::uint64_t reference = 0;
    std::vector<unsigned> runs;
    efficiency_map::Statistics statistics;

    double percent() const { return 100.0 * matched / reference; }

    void add(double nMatched, std::uint64_t nReference, unsigned run)
    {
        if (nReference > maxCount - reference) throw std::runtime_error("reference event sum exceeds the supported range");
        matched += nMatched;
        reference += nReference;
        runs.push_back(run);
    }
};

using PositionResults = std::map<Position, std::map<Series, Totals>>;

void readEfficiency(const fs::path& table, unsigned run, std::map<Series, Totals>& results,
                    std::set<Series>& availableSeries, bool& used, bool statErrors, std::string& errorDefinition)
{
    std::set<Series> seen;
    std::unique_ptr<TFile> pairRoot;
    if(statErrors) {
        const auto thresholdPath=table.parent_path()/"adc_threshold_efficiency.root";
        const bool threshold=fs::is_regular_file(thresholdPath);
        pairRoot=std::make_unique<TFile>((threshold?thresholdPath:table.parent_path()/"adc_baseline_pair_sums.root").c_str(),"READ");
        if(pairRoot->IsZombie())throw std::runtime_error("--stat-errors needs saved pair or threshold efficiency ROOT");
        const std::string definition=threshold?"Binomial 1-sigma error sqrt(eff*(1-eff)/ALL physical events), conditional on fixed pedestal threshold, P and C. Counts summed for repeated coordinates. Finite calibration/quantile uncertainty is not included.":efficiency_map::errorDefinition;
        if(errorDefinition.empty())errorDefinition=definition;
        if(errorDefinition!=definition)throw std::runtime_error("cannot mix threshold and subtraction efficiency methods");
    }
    readTable(table, "board\tchannel\tmatched_events\treference_events\tefficiency_percent", [&](const auto& fields) {
        if (fields.size() != 5) throw std::runtime_error("expected five efficiency columns");
        const auto series = parseSeries(fields[0], fields[1]);
        if (!seen.insert(series).second) throw std::runtime_error("duplicate efficiency series");
        const auto matched = plotNumber(fields[2].c_str(), "matched event count");
        if(matched<0)throw std::runtime_error("negative matched event count");
        const auto reference = parseUnsigned(fields[3], maxCount, "reference event count");
        if (matched > reference) throw std::runtime_error("matched count exceeds reference count");
        availableSeries.insert(series);
        if (reference) {
            used = true;
            results[series].add(matched, reference, run);
            if(statErrors) {
                if(series.first!="ac")throw std::runtime_error("--stat-errors currently supports AC pair efficiencies");
                results[series].statistics.add(*pairRoot,std::stoul(series.second),matched,reference);
            }
        }
    });
    if (seen.empty()) throw std::runtime_error("no efficiency rows in " + table.string());
}

std::string seriesStem(const Series& series)
{
    if(series.first=="ac")return series.second=="1"?"ac_1st":"ac_2nd";
    return series.first + (series.second == "-" ? "" : "_ch" + series.second);
}

std::string seriesTitle(const Series& series)
{
    if(series.first=="ac")return series.second=="1"?"AC 1st (ADC ch1 + ch2)":"AC 2nd (ADC ch5 + ch6)";
    if (series.first.substr(0, 6) == "rayraw") {
        return "RAYRAW" + series.first.substr(6) + (series.second == "-" ? "" : " ch" + series.second);
    }
    return (series.first == "hr" ? "HR ch" : "LR ch") + series.second;
}

std::pair<double, double> paddedRange(double minimum, double maximum)
{
    minimum /= mmPerCm;
    maximum /= mmPerCm;
    const auto pad = halfFootprintCm + std::max(0.2, 0.03 * (maximum - minimum));
    if (!std::isfinite(maximum + pad - (minimum - pad)) || minimum - pad >= maximum + pad) {
        throw std::runtime_error("scan coordinate range is too wide");
    }
    return {minimum - pad, maximum + pad};
}

void expandRange(std::pair<double, double>& range, double span)
{
    const double padding = std::max(0.0, (span - (range.second - range.first)) / 2);
    range.first -= padding;
    range.second += padding;
}

void drawMap(const Series& series, const PositionResults& positions, std::pair<double, double> xRange,
             std::pair<double, double> yRange, std::ofstream& summary, const OutputDirectory& output,
             bool statErrors, std::ofstream& errors)
{
    const auto stem = "efficiency_" + seriesStem(series);
    const auto title = seriesTitle(series) + " efficiency";
    TGraph2DErrors graph;
    graph.SetName(stem.c_str());
    graph.SetTitle((title + ";Scan x [mm];Scan y [mm];Efficiency [%]").c_str());

    const auto& formatting=artbl::plot::histogramOptions();
    const bool applies=formatting.match.empty()||fnmatch(formatting.match.c_str(),stem.c_str(),0)==0||
        fnmatch(formatting.match.c_str(),output.file(stem+".png").c_str(),0)==0;
    const bool fixedX=applies&&formatting.xRange.has_value(),fixedY=applies&&formatting.yRange.has_value();
    if(fixedX)xRange={formatting.xRange->min,formatting.xRange->max};
    if(fixedY)yRange={formatting.yRange->min,formatting.yRange->max};
    const int width=fixedX&&fixedY?1200:1520;
    const int height=fixedX&&fixedY?std::lround(width*.71/.77*(yRange.second-yRange.first)/(xRange.second-xRange.first)):720;
    if(height<200||height>10000)throw std::runtime_error("map aspect ratio is too large");
    TCanvas canvas((stem + "_canvas").c_str(), title.c_str(), width, height);
    canvas.SetCanvasSize(width, height);
    canvas.SetMargin(0.12, 0.17, 0.13, 0.10);
    canvas.SetGrid();
    const double plotWidth = canvas.GetWw() * (1 - canvas.GetLeftMargin() - canvas.GetRightMargin());
    const double plotHeight = canvas.GetWh() * (1 - canvas.GetBottomMargin() - canvas.GetTopMargin());
    const double aspect = plotWidth / plotHeight;
    if(!fixedX)expandRange(xRange, (yRange.second - yRange.first) * aspect);
    if(!fixedY)expandRange(yRange, (xRange.second - xRange.first) / aspect);
    auto* frame = canvas.DrawFrame(xRange.first, yRange.first, xRange.second, yRange.second,
                                   (title + ";Scan x [cm];Scan y [cm]").c_str());
    detailAxes(*frame->GetXaxis(), *frame->GetYaxis());
    frame->GetYaxis()->SetTitleOffset(1.18);
    frame->GetYaxis()->SetNdivisions(510);
    const int colors = gStyle->GetNumberOfColors();
    const auto efficiencyColor = [colors](double percent) {
        return gStyle->GetColorPalette(static_cast<int>((colors - 1) * percent / 100.0));
    };
    // Paint footprints before drawing any centers or labels so overlapping scans stay readable.
    TBox footprint;
    TBox outline;
    outline.SetFillStyle(0);
    outline.SetLineColor(kGray + 1);
    for (const auto& [position, data] : positions) {
        const double x = position.first / mmPerCm, y = position.second / mmPerCm;
        const auto result = data.find(series);
        const bool measured = result != data.end();
        const double left = x - halfFootprintCm, right = x + halfFootprintCm;
        const double bottom = y - halfFootprintCm, top = y + halfFootprintCm;
        if (measured) {
            footprint.SetFillColorAlpha(efficiencyColor(result->second.percent()), 0.27);
            footprint.DrawBox(left, bottom, right, top);
        }
        outline.SetLineStyle(measured ? 1 : 2);
        outline.DrawBox(left, bottom, right, top);
    }
    TMarker measured;
    measured.SetMarkerStyle(kFullSquare);
    measured.SetMarkerSize(1.15);
    TMarker missing;
    missing.SetMarkerStyle(kMultiply);
    missing.SetMarkerSize(1.45);
    missing.SetMarkerColor(kGray + 2);
    TLatex label;
    label.SetTextFont(42);
    label.SetTextAlign(21);
    label.SetTextSize(statErrors?0.0145:0.0185);
    const double labelOffset = (yRange.second - yRange.first) * 0.018;
    for (const auto& [position, data] : positions) {
        const auto [x, y] = position;
        const double plotX = x / mmPerCm, plotY = y / mmPerCm;
        const auto result = data.find(series);
        summary << x << '\t' << y << '\t' << series.first << '\t' << series.second << '\t';
        if (result == data.end()) {
            missing.DrawMarker(plotX, plotY);
            summary << "NA\tNA\tNA\t\n";
            continue;
        }
        const auto& totals = result->second;
        const auto percent = totals.percent();
        const int point=graph.GetN();
        graph.SetPoint(point, x, y, percent);
        const double statError=statErrors?totals.statistics.percentError(totals.matched,totals.reference):0;
        graph.SetPointError(point,0,0,statError);
        if(statErrors) {
            errors<<x<<'\t'<<y<<'\t'<<series.first<<'\t'<<series.second<<'\t'
                <<percent<<'\t'<<statError<<'\t'<<totals.statistics.activeBeam<<'\t'
                <<totals.statistics.pedestalVariance()<<'\t'<<totals.statistics.alphaVariance<<'\t'
                <<totals.statistics.numeratorVariance()<<'\n';
        }
        measured.SetMarkerColor(efficiencyColor(percent));
        measured.DrawMarker(plotX, plotY);
        std::ostringstream displayPercent;
        displayPercent << std::fixed << std::setprecision(statErrors?2:1) << percent;
        auto text = displayPercent.str();
        if (!statErrors && text.back() == '0') text.resize(text.size() - 2);
        text += '%';
        if(statErrors) {
            std::ostringstream uncertainty;uncertainty<<std::fixed<<std::setprecision(2)<<statError;
            text="#splitline{"+text+"}{#pm "+uncertainty.str()+"%}";
        }
        double labelX=plotX;
        if(statErrors) {
            // Edge scans are only 5 mm from the adjacent inner grid; move their labels outward.
            bool hasLeft=false,hasRight=false;double nearest=std::numeric_limits<double>::infinity();
            for(const auto& [other,data]:positions) {
                (void)data;
                if(other.second!=y||other.first==x)continue;
                hasLeft|=other.first<x;hasRight|=other.first>x;
                nearest=std::min(nearest,std::abs(other.first-x)/mmPerCm);
            }
            if(nearest<.75&&(!hasLeft||!hasRight))labelX+=hasLeft?.20:-.20;
        }
        label.DrawLatex(labelX, plotY + labelOffset, text.c_str());
        summary << totals.matched << '\t' << totals.reference << '\t' << percent << '\t';
        for (std::size_t i = 0; i < totals.runs.size(); ++i) summary << (i ? "," : "") << totals.runs[i];
        summary << '\n';
    }

    TLatex note;
    note.SetNDC();
    note.SetTextFont(42);
    note.SetTextSize(0.023);
    std::string caption = "Each square covers 1 cm #times 1 cm";
    if (static_cast<std::size_t>(graph.GetN()) != positions.size()) caption += "   |   Gray cross shows unavailable efficiency";
    note.DrawLatex(0.12, statErrors?0.050:0.036, caption.c_str());
    if(statErrors)note.DrawLatex(0.12,0.022,"Labels: efficiency and #pm1#sigma statistical error (linear approximation)");
    TPad palette("efficiency_palette", "", 0.85, 0.13, 0.98, 0.90);
    palette.Draw();
    palette.cd();
    palette.Range(0, -3, 1.0, 103);
    TBox swatch;
    for (int i = 0; i < colors; ++i) {
        swatch.SetFillColor(gStyle->GetColorPalette(i));
        swatch.DrawBox(0.10, 100.0 * i / colors, 0.32, 100.0 * (i + 1) / colors);
    }
    TGaxis scale(0.32, 0, 0.32, 100, 0, 100, 505, "+L");
    scale.SetLabelFont(42);
    scale.SetLabelSize(0.16);
    scale.SetLabelOffset(0.03);
    scale.Draw();
    TLatex units;
    units.SetNDC();
    units.SetTextFont(42);
    units.SetTextAngle(90);
    units.SetTextAlign(22);
    units.SetTextSize(0.17);
    units.DrawLatex(0.85, 0.50, "Efficiency [%]");
    canvas.cd();
    saveDetail(canvas, output, stem);
    for(const auto& item:std::vector<std::pair<std::string,double>>{{"_x_min_cm",xRange.first},{"_x_max_cm",xRange.second},{"_y_min_cm",yRange.first},{"_y_max_cm",yRange.second}})
        if(TParameter<double>((stem+item.first).c_str(),item.second).Write()<=0)throw std::runtime_error("cannot write map range");
    if (graph.Write() <= 0) throw std::runtime_error("cannot write " + stem + " graph");
}
} // namespace

int main(int argc, char** argv)
{
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << "Usage: plot_efficiency_map [RUN_POSITIONS.tsv] [--series hr:CH|lr:CH|rayraw[N]|rayraw[N]:CH|ac:1|ac:2]...\n"
                     "       [--rayraw-adc] [--efficiency-subdir efficiency] [--input-dir output] [--output-dir output/efficiency_map]\n"
                     "       [--stat-errors] [--hist-x-range MIN MAX] [--hist-y-range MIN MAX] (map axes: cm)\n"
                     "Defaults to config/efficiency_scan.tsv and all available efficiency series.\n";
        return 0;
    }
    try {
        const auto options = parseOptions(argc, argv);
        PositionResults positions;
        std::string errorDefinition;
        std::set<unsigned> seenRuns;
        std::set<Series> availableSeries;
        unsigned usedRuns = 0, missingRuns = 0, zeroReferenceRuns = 0, excludedRuns = 0;
        OutputDirectory output(options.output, true);
        std::ofstream runs(output.file("runs.tsv"));
        runs.exceptions(std::ios::failbit | std::ios::badbit);
        runs << "run\tx\ty\tstatus\tefficiency_tsv\n" << std::setprecision(17);

        readTable(options.positions, "run\tx\ty\tstatus", [&](const auto& fields) {
            if (fields.size() != 4) throw std::runtime_error("expected run, x, y, and status");
            const auto run = static_cast<unsigned>(parseUnsigned(fields[0], 999999, "run number"));
            if (!seenRuns.insert(run).second) throw std::runtime_error("duplicate run " + std::to_string(run));
            const Position position{plotNumber(fields[1].c_str(), "x coordinate"), plotNumber(fields[2].c_str(), "y coordinate")};
            const auto& [x, y] = position;
            if (fields[3] == "exclude") {
                ++excludedRuns;
                runs << run << '\t' << x << '\t' << y << "\texcluded\t\n";
                return;
            }
            if (fields[3] != "use") throw std::runtime_error("expected use or exclude in status column");
            std::ostringstream runId;
            runId << std::setw(6) << std::setfill('0') << run;
            const auto table = options.input / runId.str() / options.efficiencySubdir / "efficiency.tsv";
            auto& results = positions[position];
            const char* status = "missing_efficiency";
            if (fs::exists(table)) {
                bool used = false;
                readEfficiency(table, run, results, availableSeries, used, options.statErrors, errorDefinition);
                if (used) {
                    ++usedRuns;
                    status = "used";
                } else {
                    ++zeroReferenceRuns;
                    status = "zero_reference";
                }
            } else ++missingRuns;
            runs << run << '\t' << x << '\t' << y << '\t' << status << '\t' << table.string() << '\n';
        });
        runs.close();
        if (availableSeries.empty()) throw std::runtime_error("no efficiency.tsv data found for the selected runs under " + options.input.string());
        for (const auto& series : options.series) {
            if (!availableSeries.count(series)) throw std::runtime_error("efficiency series unavailable: " + seriesTitle(series));
        }
        auto series = options.series;
        if (series.empty()) {
            for (const auto& item : availableSeries) {
                if (!options.rayrawAdc || (item.first.substr(0, 6) == "rayraw" && item.second != "-")) series.insert(item);
            }
        }
        if (series.empty()) throw std::runtime_error("no RAYRAW ADC channels in the efficiency results");
        const auto xRange = paddedRange(positions.begin()->first.first, positions.rbegin()->first.first);
        const auto yOrder = [](const auto& a, const auto& b) { return a.first.second < b.first.second; };
        const auto yLimits = std::minmax_element(positions.begin(), positions.end(), yOrder);
        const auto yRange = paddedRange(yLimits.first->first.second, yLimits.second->first.second);

        gROOT->SetBatch(true);
        gStyle->SetPalette(kViridis);
        std::ofstream summary(output.file("efficiency_map.tsv"));
        summary.exceptions(std::ios::failbit | std::ios::badbit);
        summary << "x\ty\tboard\tchannel\tmatched_events\treference_events\tefficiency_percent\truns_used\n" << std::setprecision(17);
        std::ofstream errors;
        if(options.statErrors) {
            errors.open(output.file("statistical_errors.tsv"));errors.exceptions(std::ios::failbit|std::ios::badbit);
            errors<<std::setprecision(17)<<"x\ty\tboard\tchannel\tefficiency_percent\tstat_error_percent\tactive_beam_counts\tpedestal_variance\talpha_variance\tnumerator_variance\n";
        }
        TFile root(output.file("efficiency_map.root").c_str(), "CREATE");
        if (root.IsZombie()) throw std::runtime_error("cannot create efficiency map ROOT file");
        if(options.statErrors) {
            TNamed("statistical_error_definition",errorDefinition.c_str()).Write();
            std::ofstream definition(output.file("statistical_error_definition.txt"));
            definition<<errorDefinition<<'\n';
        }
        for (const auto& item : series) drawMap(item, positions, xRange, yRange, summary, output, options.statErrors, errors);
        if(options.statErrors)errors.close();
        summary.close();
        root.Close();
        if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot close efficiency map ROOT file");
        output.publish();
        std::cout << "Runs used: " << usedRuns << ", missing efficiency: " << missingRuns << ", zero reference: " << zeroReferenceRuns
                  << ", excluded: " << excludedRuns << "\nMaps: " << series.size() << "\nOutput: " << fs::absolute(options.output) << '\n';
    } catch (const std::exception& error) {
        std::cerr << "plot_efficiency_map: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
