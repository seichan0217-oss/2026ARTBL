#include "DetailedPlot.h"
#include "TdcChannelSelection.h"

#include <TFile.h>
#include <TF1.h>
#include <TFitResultPtr.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TROOT.h>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>

namespace {
namespace fs = std::filesystem;

struct Options {
    fs::path input, output;
    std::string runId;
    std::vector<unsigned> channels;
    bool skipEmpty = false;
};

Options parseOptions(int argc, char** argv)
{
    Options options;
    std::ostringstream run;
    run << std::setfill('0') << std::setw(6) << parseUnsigned(argv[1], 999999, "run number");
    options.runId = run.str();
    TdcChannelSelection channels;
    for (int i = 2; i < argc; ++i) {
        const std::string_view name = argv[i];
        if (name == "--skip-empty") { options.skipEmpty = true; continue; }
        if (++i == argc || !*argv[i] || std::string_view(argv[i]).substr(0, 2) == "--") {
            throw std::runtime_error("missing value for " + std::string(name));
        }
        if (name == "--ch") channels.add(argv[i]);
        else if (name == "--input-root") options.input = argv[i];
        else if (name == "--output-dir") options.output = argv[i];
        else throw std::runtime_error("unknown option " + std::string(name));
    }
    const auto directory = fs::path("output") / options.runId / "rayraw_pulse_height";
    if (options.input.empty()) options.input = directory / "pulse_height_all.root";
    if (options.output.empty()) options.output = directory / "pedestal_fit";
    options.channels = channels.detailsOnly() ? channels.channels() : std::vector<unsigned>{1, 2, 5, 6};
    return options;
}

void validateHistogram(const TH1D& histogram, const std::string& name)
{
    if (histogram.GetNbinsX() != 1024 || histogram.GetXaxis()->GetXmin() != -0.5
        || histogram.GetXaxis()->GetXmax() != 1023.5 || histogram.GetXaxis()->GetXbins()->GetSize()) {
        throw std::runtime_error(name + " needs the default one-bin-per-ADC histogram");
    }
    if (histogram.GetBinContent(0) != 0 || histogram.GetBinContent(1025) != 0
        || !std::isfinite(histogram.GetEntries()) || histogram.GetEntries() <= 0
        || histogram.Integral(1, 1024) != histogram.GetEntries()) {
        throw std::runtime_error(name + " needs nonempty, unweighted ADC data within 0..1023");
    }
}

std::unique_ptr<TF1> makeTemplate(const TH1D& distribution, const std::string& name)
{
    // The saturated Poisson estimate is n_bin / N for each unit-width ADC bin.
    const auto events = distribution.GetEntries();
    std::ostringstream shape;
    shape << std::setprecision(17) << "[0]*(";
    bool first = true;
    for (int bin = 1; bin <= distribution.GetNbinsX(); ++bin) {
        const double count = distribution.GetBinContent(bin);
        if (count < 0 || count != std::floor(count)) throw std::runtime_error("expected unweighted ADC bin counts");
        if (count == 0) continue;
        shape << (first ? "" : "+") << count / events << "*((x>="
              << distribution.GetXaxis()->GetBinLowEdge(bin) << ")&&(x<" << distribution.GetXaxis()->GetBinUpEdge(bin) << "))";
        first = false;
    }
    shape << ')';
    auto function = std::make_unique<TF1>(name.c_str(), shape.str().c_str(), -0.5, 1023.5);
    if (!function->IsValid()) throw std::runtime_error("cannot construct " + name);
    function->SetParName(0, "pedestal_events");
    function->SetParameter(0, events);
    return function;
}

void fitChannel(const Options& options, unsigned ch, TFile& input, TFile& root,
                std::ofstream& summary, const OutputDirectory& output)
{
    const auto suffix = "_ch" + std::to_string(ch);
    const auto name = "pulse_height_all" + suffix;
    const auto* source = input.Get<TH1D>(name.c_str());
    if (!source) throw std::runtime_error("missing histogram " + name + " in " + options.input.string());
    validateHistogram(*source, name);

    TH1D data(*source);
    data.SetName(("pedestal_data" + suffix).c_str());
    data.SetDirectory(nullptr);
    data.GetXaxis()->SetRange(0, 0);
    const auto events = data.GetEntries();
    auto model = makeTemplate(data, "pedestal_fit" + suffix);
    TH1D shape(data);
    shape.SetName(("pedestal_template" + suffix).c_str());
    shape.SetDirectory(nullptr);
    shape.Scale(1.0 / events);
    shape.GetYaxis()->SetTitle("Probability per ADC bin");

    const double fractions[] = {0.005, 0.995};
    double limits[2]{};
    data.GetQuantiles(2, limits, fractions);
    auto& axis = *data.GetXaxis();
    const int first = axis.FindFixBin(limits[0]), last = axis.FindFixBin(limits[1]);
    const double lower = axis.GetBinLowEdge(first), upper = axis.GetBinUpEdge(last);
    // The Gaussian diagnostic evaluates the expected count integrated over one ADC bin.
    TF1 gaussian(("pedestal_gaussian" + suffix).c_str(),
                 "[0]*0.5*(TMath::Erf((x+0.5-[1])/(sqrt(2)*[2]))-TMath::Erf((x-0.5-[1])/(sqrt(2)*[2])))", lower, upper);
    gaussian.SetParNames("gaussian_events", "mean_adc", "sigma_adc");
    const double sigma = std::clamp(data.GetStdDev(), 0.4, 0.5 * (upper - lower));
    gaussian.SetParameters(events, data.GetBinCenter(data.GetMaximumBin()), sigma);
    gaussian.SetParLimits(0, 0.001, 10 * events);
    gaussian.SetParLimits(1, lower, upper);
    gaussian.SetParLimits(2, 0.1, upper - lower);
    const int fitStatus = last - first + 1 > gaussian.GetNpar() ? static_cast<int>(data.Fit(&gaussian, "LQRN0")) : -1;
    artbl::plot::markLikelihoodFit(gaussian);
    gaussian.SetLineColor(kRed + 1);
    gaussian.SetLineStyle(2);

    root.cd();
    if (data.Write() <= 0 || shape.Write() <= 0 || model->Write() <= 0 || (fitStatus == 0 && gaussian.Write() <= 0)) {
        throw std::runtime_error("cannot write pedestal results for ch" + std::to_string(ch));
    }
    summary << ch << '\t' << events << '\t' << data.GetMean() << '\t' << data.GetStdDev() << '\t'
            << lower << '\t' << upper << '\t' << fitStatus << '\t';
    if (fitStatus == 0) {
        summary << gaussian.GetParameter(1) << '\t' << gaussian.GetParameter(2) << '\t'
                << gaussian.GetChisquare() << '\t' << gaussian.GetNDF();
    } else summary << "NA\tNA\tNA\tNA";
    summary << '\n';

    const auto stem = "pedestal_fit" + suffix;
    const auto title = "RAYRAW run " + options.runId + " ch " + std::to_string(ch) + " pedestal;Minimum raw ADC (counts);Events / ADC bin";
    TCanvas canvas((stem + "_canvas").c_str(), title.c_str(), 1200, 850);
    detailCanvas(canvas, 2);
    data.SetStats(false);
    data.SetTitle(title.c_str());
    data.SetLineColor(kBlack);
    data.SetMarkerStyle(kFullCircle);
    data.SetMarkerSize(0.75);
    data.SetFillStyle(0);
    TH1D fitted(shape);
    fitted.SetDirectory(nullptr);
    fitted.Scale(model->GetParameter(0));
    fitted.SetFillStyle(0);
    fitted.SetLineColor(kBlue + 1);
    fitted.SetLineWidth(2);

    TLegend legend(0.14, 0.85, 0.95, 0.92);
    legend.SetNColumns(3);
    legend.SetBorderSize(0);
    legend.SetFillStyle(0);
    legend.AddEntry(&data, "Reference data", "pe");
    legend.AddEntry(&fitted, "ADC-bin template fit", "l");
    if (fitStatus == 0) legend.AddEntry(&gaussian, "Single Gaussian diagnostic", "l");

    std::ostringstream countNote, fitNote;
    countNote << "Reference events " << events << "  |  Template mean " << std::fixed << std::setprecision(3)
              << data.GetMean() << " ADC  |  RMS " << data.GetStdDev() << " ADC";
    if (fitStatus == 0) {
        fitNote << "Gaussian diagnostic over " << lower << " to " << upper
                << " ADC  |  Poisson deviance / NDF " << std::fixed << std::setprecision(1)
                << gaussian.GetChisquare() << " / " << gaussian.GetNDF();
    } else fitNote << "Gaussian diagnostic unavailable";
    const auto draw = [&](int minBin, int maxBin, bool log) {
        axis.SetRange(std::max(1, minBin - 2), std::min(data.GetNbinsX(), maxBin + 2));
        histogramHeadroom(data);
        if (log) data.SetMinimum(0.5);
        canvas.SetLogy(log);
        detailAxes(axis, *data.GetYaxis());
        data.Draw("E");
        fitted.Draw("HIST SAME");
        if (fitStatus == 0) gaussian.Draw("SAME");
        data.Draw("E SAME");
        legend.Draw();
        detailNotes({countNote.str(), fitNote.str()});
        saveDetail(canvas, output, stem + (log ? "_log" : ""));
    };
    draw(first, last, false);
    draw(data.FindFirstBinAbove(0, 1, 1, data.GetNbinsX()),
         data.FindLastBinAbove(0, 1, 1, data.GetNbinsX()), true);
}
} // namespace

int main(int argc, char** argv)
{
    const bool help = argc == 2 && std::string_view(argv[1]) == "--help";
    if (argc < 2 || help) {
        std::cerr << "Usage: fit_rayraw_pedestal RUN [--ch CH[,CH...]] [--input-root FILE] [--output-dir DIR] [--skip-empty]\n"
                     "Fits the all-event minimum raw ADC histograms. Default channels are 1,2,5,6.\n";
        return help ? 0 : 1;
    }
    try {
        const auto options = parseOptions(argc, argv);
        gROOT->SetBatch(true);
        TFile input(options.input.c_str(), "READ");
        if (input.IsZombie()) throw std::runtime_error("cannot open " + options.input.string());

        OutputDirectory output(options.output, true);
        TFile root(output.file("pedestal_fit.root").c_str(), "CREATE");
        if (root.IsZombie()) throw std::runtime_error("cannot create pedestal fit ROOT file");
        TNamed provenance("source_histogram_file", fs::absolute(options.input).c_str());
        if (provenance.Write() <= 0) throw std::runtime_error("cannot write pedestal fit provenance");

        std::ofstream summary(output.file("pedestal_fit.tsv"));
        summary.exceptions(std::ios::failbit | std::ios::badbit);
        summary << "channel\tpedestal_events\ttemplate_mean_adc\ttemplate_std_dev_adc"
                   "\tgaussian_min_adc\tgaussian_max_adc\tgaussian_status\tgaussian_mean_adc\tgaussian_sigma_adc"
                   "\tgaussian_deviance\tgaussian_ndf\n" << std::setprecision(17);
        std::ofstream status(output.file("pedestal_status.tsv"));
        status.exceptions(std::ios::failbit | std::ios::badbit);
        status << "channel\tstatus\n";
        for (const auto ch : options.channels) {
            const auto name = "pulse_height_all_ch" + std::to_string(ch);
            const auto* histogram = input.Get<TH1D>(name.c_str());
            if (options.skipEmpty && histogram && histogram->GetEntries() == 0
                && histogram->Integral(0, histogram->GetNbinsX() + 1) == 0) {
                status << ch << "\tno_samples\n";
                std::cout << "Skipped ch" << ch << ": no ADC samples\n";
                continue;
            }
            fitChannel(options, ch, input, root, summary, output);
            status << ch << "\tfitted\n";
        }
        status.close();
        summary.close();
        root.Close();
        if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot close pedestal fit ROOT file");
        output.publish();
        std::cout << "Output: " << fs::absolute(options.output) << '\n';
    } catch (const std::exception& error) {
        std::cerr << "fit_rayraw_pedestal: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
