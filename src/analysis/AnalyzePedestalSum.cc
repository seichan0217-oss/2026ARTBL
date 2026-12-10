#include "DetailedPlot.h"
#include "RayrawAdcExtrema.h"
#include "TdcChannelSelection.h"
#include "TimestampTools.h"
#include <TGraphErrors.h>
#include <TStyle.h>
#include <TF1.h>
#include <TFitResult.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TTreeReaderValue.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>

namespace {
namespace fs = std::filesystem;
struct Options {
    fs::path pedestal, target, output;
    unsigned points = 5, minimumEvents = 100, timeSlices = 1;
    std::string pedestalRun = "unspecified", targetRun = "unspecified";
    std::vector<unsigned> channels{1, 2, 5, 6};
    std::optional<double> fitMin, fitMax;
    AdcPeakWindowOptions adcWindow;
    bool skipEmpty = false, plots = true;
};
double finiteNumber(const char* text) {
    std::size_t end = 0;const std::string value(text);double x = std::stod(value, &end);
    if (end != value.size() || !std::isfinite(x)) throw std::runtime_error("expected a finite ADC value");
    return x;
}
Options parse(int argc, char** argv) {
    Options o;o.pedestal = argv[1];o.target = argv[2];o.output = argv[3];TdcChannelSelection channels;
    for (int i = 4; i < argc; ++i) {
        const std::string flag(argv[i]);
        if (flag == "--skip-empty") { o.skipEmpty = true;continue; }
        if (flag == "--no-plots") { o.plots = false;continue; }
        if (++i >= argc) throw std::runtime_error("missing value for " + flag);
        if(o.adcWindow.consume(flag,argv[i]))continue;
        if (flag == "--points") {o.points = RayrawPeakSums::parsePoints(argv[i]);if (o.points > 255) throw std::runtime_error("points must be odd in 1..255");}
        else if (flag == "--time-slices") {o.timeSlices=parseUnsigned(argv[i],100,"time slices");if(o.timeSlices==0)throw std::runtime_error("time slices must be in 1..100");}
        else if (flag == "--ch") channels.add(argv[i]);
        else if (flag == "--pedestal-run") o.pedestalRun = argv[i];
        else if (flag == "--target-run") o.targetRun = argv[i];
        else if (flag == "--fit-min") o.fitMin = finiteNumber(argv[i]);
        else if (flag == "--fit-max") o.fitMax = finiteNumber(argv[i]);
        else if (flag == "--min-events") o.minimumEvents = parseUnsigned(argv[i], 1000000000, "minimum events");
        else throw std::runtime_error("unknown option " + flag);
    }
    if (channels.detailsOnly()) o.channels = channels.channels();
    if (o.minimumEvents < 10 || (o.fitMin && o.fitMax && *o.fitMin >= *o.fitMax)) throw std::runtime_error("invalid fit range/minimum events");
    o.adcWindow.validate();
    return o;
}
struct Sample {Long64_t entry;UInt_t sum;};
struct Data {std::vector<std::uint32_t> channelMasks;Long64_t entries = 0;std::array<Long64_t, 32> available{};std::array<std::vector<Sample>, 32> values;};
Data read(const fs::path& path, const Options& o) {
    RootInput input(path, {"adc_ch", "adc"});TTreeReader reader(input.tree());
    TTreeReaderValue<std::vector<UInt_t>> channels(reader, "adc_ch"), adc(reader, "adc");
    RayrawPeakSums sums(o.points,o.adcWindow.selection());Data data;
    while (reader.Next()) {
        if (channels->size() != adc->size()) input.fail("inconsistent ADC vectors");
        std::array<bool, 32> seen{};
        for (std::size_t i = 0; i < adc->size(); ++i) {
            if ((*channels)[i] >= 32 || (*adc)[i] > 1023) input.fail("ADC channel/value outside supported range");
            seen[(*channels)[i]] = true;
        }
        if(o.timeSlices>1){std::uint32_t mask=0;for(auto ch:o.channels)if(seen[ch])mask|=std::uint32_t{1}<<ch;data.channelMasks.push_back(mask);}
        const auto values = sums.read(input, *channels, *adc);
        for (auto ch : o.channels) {data.available[ch] += seen[ch];if (values[ch] != RayrawAdcExtrema::missing) data.values[ch].push_back({reader.GetCurrentEntry(), values[ch]});}
        ++data.entries;
    }
    input.checkEnd(reader);return data;
}
std::unique_ptr<TH1D> distribution(const std::string& name, const std::vector<Sample>& samples) {
    double low = 0, high = 1;
    if (!samples.empty()) {
        auto bounds = std::minmax_element(samples.begin(), samples.end(), [](auto a, auto b) {return a.sum < b.sum;});
        low = bounds.first->sum - 0.5;high = bounds.second->sum + 0.5;
    }
    auto h = std::make_unique<TH1D>(name.c_str(), ";ADC sample sum [counts];Events / ADC bin", static_cast<int>(high - low), low, high);
    h->SetDirectory(nullptr);h->SetStats(false);for (auto s : samples) h->Fill(s.sum);return h;
}
void write(const TObject& object) {if (object.Write() <= 0) throw std::runtime_error("cannot write " + std::string(object.GetName()));}
void analyzeData(const Options& o,const Data& pedestal,const Data& target,const std::string& partition="") {
    OutputDirectory output(o.output, true);TFile root(output.file("pedestal_sum.root").c_str(), "CREATE");
    if (root.IsZombie()) throw std::runtime_error("cannot create pedestal sum ROOT");
    write(TNamed("pedestal_input", fs::absolute(o.pedestal).c_str()));write(TNamed("target_input", fs::absolute(o.target).c_str()));
    if(!partition.empty())write(TNamed("time_partition",partition.c_str()));
    write(TNamed("pedestal_run", o.pedestalRun.c_str()));write(TNamed("target_run", o.targetRun.c_str()));
    write(TNamed("correction", "None: raw N-sample sums and Gaussian pedestal calibration; signed signal analysis is performed by analyze_adc_signed_peaks"));
    write(TNamed("sample_selection", "first minimum within configured sample-time window per channel; equal samples before and after, all inside window; exclude incomplete N-point windows; no extra coincidence selection"));
    o.adcWindow.writeMetadata();
    write(TNamed("fit_method", "chi-square minimization using observed sqrt(N) bin errors; empty bins excluded; unit-bin integrated Gaussian predictions"));
    write(TParameter<int>("sum_points", o.points));
    TTree corrected("adc_corrections", "Per-entry raw ADC sample sums for signed analysis and pair sums");
    Long64_t entry = 0;UInt_t channel = 0, sum = 0;
    corrected.Branch("entry", &entry, "entry/L");corrected.Branch("channel", &channel, "channel/i");corrected.Branch("raw_sum_adc", &sum, "raw_sum_adc/i");
    std::ofstream table(output.file("pedestal_sum.tsv"));table.exceptions(std::ios::failbit | std::ios::badbit);table << std::setprecision(17);
    table << "channel\tstatus\tpoints\tpedestal_entries\tpedestal_with_samples\tpedestal_valid_windows\tpedestal_incomplete_windows"
             "\ttarget_entries\ttarget_valid_windows\tfit_min_adc\tfit_max_adc\troot_status\tcovariance_status"
             "\tmean_adc\tsigma_adc\tmean_error_adc\tsigma_error_adc\tchi2\tndf\n";
    unsigned calibrated = 0;
    for (auto ch : o.channels) {
        const auto suffix = "_ch" + std::to_string(ch);const auto& values = pedestal.values[ch];const auto& targetValues = target.values[ch];
        auto hist = distribution("pedestal_sum" + suffix, values);auto raw = distribution("target_raw_sum" + suffix, targetValues);
        std::string status;TFitResultPtr result;std::unique_ptr<TF1> gaussian;
        double lower = 0, upper = 0;int fitStatus = -1, covariance = -1;
        if (values.empty()) {
            status = pedestal.available[ch] ? "no_full_window" : "no_samples";
            if (!o.skipEmpty) throw std::runtime_error("no valid pedestal samples for ch" + std::to_string(ch));
        } else if (values.size() < o.minimumEvents) status = "insufficient_events";
        else {
            const double fractions[]{0.005, 0.995};double quantiles[2]{};hist->GetQuantiles(2, quantiles, fractions);
            auto* axis = hist->GetXaxis();
            lower = o.fitMin.value_or(axis->GetBinLowEdge(std::max(1, axis->FindFixBin(quantiles[0]))));
            upper = o.fitMax.value_or(axis->GetBinUpEdge(std::min(hist->GetNbinsX(), axis->FindFixBin(quantiles[1]))));
            if (!(lower < upper) || upper - lower < 4 || hist->GetStdDev() <= 0) status = "insufficient_spread";
            else {
                gaussian = std::make_unique<TF1>(("pedestal_gaussian" + suffix).c_str(),
                    "[0]*0.5*(TMath::Erf((x+0.5-[1])/(sqrt(2)*[2]))-TMath::Erf((x-0.5-[1])/(sqrt(2)*[2])))", lower, upper);
                gaussian->SetParNames("gaussian_events", "mean_sum_adc", "sigma_sum_adc");
                gaussian->SetParameters(values.size(), std::clamp(hist->GetMean(), lower, upper), std::clamp(hist->GetStdDev(), 0.5, (upper - lower)/2));
                gaussian->SetParLimits(0, 0.001, 10.0 * values.size());gaussian->SetParLimits(1, lower, upper);gaussian->SetParLimits(2, 0.1, upper - lower);
                result = hist->Fit(gaussian.get(), "QRSN0");fitStatus = result;
                if (result.Get()) covariance = result->CovMatrixStatus();
                status = result.Get() && result->IsValid() && fitStatus == 0 && covariance >= 2 ? "ok" : "fit_failed";
                if (status == "ok" && (gaussian->GetParameter(2) <= 0.1001 || gaussian->GetParameter(2) >= (upper - lower)*0.9999)) status = "sigma_at_limit";
            }
        }
        root.cd();write(*hist);write(*raw);write(TNamed(("fit_status"+suffix).c_str(),status.c_str()));
        table << ch << '\t' << status << '\t' << o.points << '\t' << pedestal.entries << '\t' << pedestal.available[ch] << '\t' << values.size()
              << '\t' << pedestal.available[ch] - static_cast<Long64_t>(values.size()) << '\t' << target.entries << '\t' << targetValues.size()
              << '\t' << lower << '\t' << upper << '\t' << fitStatus << '\t' << covariance;
        if (status == "ok") {
            const auto mean = gaussian->GetParameter(1), sigma = gaussian->GetParameter(2);channel = ch;
            table << '\t' << mean << '\t' << sigma << '\t' << gaussian->GetParError(1) << '\t' << gaussian->GetParError(2)
                  << '\t' << result->Chi2() << '\t' << result->Ndf();
            root.cd();write(*gaussian);result->SetName(("pedestal_fit_result" + suffix).c_str());write(*result);
            for (auto value : targetValues) {
                entry = value.entry;sum = value.sum;
                if (corrected.Fill() < 0) throw std::runtime_error("cannot fill raw ADC sum tree");
            }
            ++calibrated;
            if (o.plots) {
                const auto stem = "pedestal_sum_fit" + suffix;
                TCanvas canvas(stem.c_str(), "Pedestal Gaussian fit", 1100, 750);detailCanvas(canvas, 1);
                hist->SetTitle(("Pedestal run " + o.pedestalRun + (partition.empty()?std::string():" "+partition) + " ch" + std::to_string(ch) + ";" + std::to_string(o.points) + "-sample raw ADC sum [counts];Events / ADC bin").c_str());
                hist->GetXaxis()->SetRangeUser(lower - 0.2*(upper-lower), upper + 0.2*(upper-lower));
                histogramHeadroom(*hist);hist->SetMarkerStyle(20);hist->SetMarkerSize(0.6);hist->Draw("E");
                gaussian->SetLineColor(kRed + 1);gaussian->SetLineWidth(2);gaussian->Draw("SAME");detailAxes(*hist->GetXaxis(), *hist->GetYaxis());
                std::ostringstream note;note << "Fit range: " << lower << " to " << upper << " ADC sum; " << status;
                const std::vector<std::string> notes{note.str()};
                detailNotes(notes);saveDetail(canvas, output, stem);
                hist->GetXaxis()->SetRange(0, 0);histogramHeadroom(*hist);hist->Draw("E");gaussian->Draw("SAME");detailNotes(notes);saveDetail(canvas, output, stem + "_full");canvas.Clear();

            }
        } else {for (unsigned col = 0; col < 6; ++col) table << "\tNA";}
        table << '\n';std::cout << "ch" << ch << ": " << status << ", pedestal valid " << values.size() << ", target valid " << targetValues.size() << '\n';
    }
    root.cd();write(corrected);corrected.SetDirectory(nullptr);table.close();root.Close();if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot save pedestal sum ROOT");
    output.publish();std::cout << "Calibrated channels: " << calibrated << "\nOutput: " << fs::absolute(o.output) << '\n';
}
void analyzeSlices(const Options& o,const Data& data) {
    if(!fs::equivalent(o.pedestal,o.target))throw std::runtime_error("time slices require the same pedestal and target run");
    TimeSeries series;series.firstFrame=0;readRayrawTimes(o.pedestal,series);
    const auto& times=series.samples[rayraw];
    if(times.size()<o.timeSlices)throw std::runtime_error("not enough timestamped entries for requested time slices");
    // Split the timestamped event population BEFORE channel/window selection.
    // Identical timestamps are ordered by original ROOT entry, as in readRayrawTimes.
    std::vector<int> assignment(data.entries,-1);
    std::vector<Data> slices(o.timeSlices);
    std::vector<std::size_t> bounds(o.timeSlices+1);
    const auto base=times.size()/o.timeSlices,remainder=times.size()%o.timeSlices;
    for(unsigned i=0;i<o.timeSlices;++i)bounds[i+1]=bounds[i]+base+(i<remainder);
    for(unsigned i=0;i<o.timeSlices;++i)for(auto rank=bounds[i];rank<bounds[i+1];++rank){
        const auto entry=times[rank].entry;
        if(entry<0||entry>=data.entries||assignment[entry]>=0)throw std::runtime_error("invalid/duplicate timestamp source entry");
        assignment[entry]=static_cast<int>(i);++slices[i].entries;
        for(auto ch:o.channels)if(data.channelMasks[entry]&(std::uint32_t{1}<<ch))++slices[i].available[ch];
    }
    for(auto ch:o.channels)for(const auto& sample:data.values[ch])if(assignment[sample.entry]>=0)slices[assignment[sample.entry]].values[ch].push_back(sample);
    OutputDirectory directory(o.output,true);
    // Keep the complete multi-slice result atomic; preserve the fixed calibration ROOT.
    const auto origin=times.front().time;
    const auto seconds=[&](Time t){return static_cast<double>((static_cast<long double>(t)-origin)/(ticksPerNs*1.e9L));};
    std::vector<std::unique_ptr<TFile>> files;
    for(unsigned i=0;i<o.timeSlices;++i){
        Options part=o;part.timeSlices=1;part.output=directory.file("slice_"+std::to_string(i+1));
        analyzeData(part,slices[i],slices[i],"slice "+std::to_string(i+1)+"/"+std::to_string(o.timeSlices));
        // Flatten slice artifacts so OutputDirectory can safely replace a previous run.
        const auto prefix="slice_"+std::to_string(i+1)+"_";
        for(const auto& file:fs::directory_iterator(part.output))fs::rename(file.path(),directory.file(prefix+file.path().filename().string()));
        fs::remove(part.output);
        files.push_back(std::make_unique<TFile>(directory.file(prefix+"pedestal_sum.root").c_str(),"READ"));
        if(files.back()->IsZombie())throw std::runtime_error("cannot reopen pedestal slice");
    }
    TFile root(directory.file("pedestal_time_slices.root").c_str(),"CREATE");
    if(root.IsZombie())throw std::runtime_error("cannot create time slice ROOT");
    write(TNamed("pedestal_input",fs::absolute(o.pedestal).c_str()));write(TNamed("pedestal_run",o.pedestalRun.c_str()));
    write(TNamed("partition_definition","RAYRAW stamp unwrapped using the framework 24-bit counter convention, sorted by timestamp then ROOT entry; equal event counts BEFORE channel and N-point window cuts; remainder distributed to earliest slices; entries without has_stamp excluded; no physics coincidence cut"));
    write(TNamed("time_definition","Time since first timestamped pedestal event; RAYRAW tick = 1024 ns; wrap period = 2^24 ticks; partition intervals may share a boundary timestamp"));
    write(TNamed("fit_method","Gaussian chi-square using observed sqrt(N) bin errors; empty bins excluded; unit-bin integrated predictions; same manual fit range for all slices when specified"));
    o.adcWindow.writeMetadata();write(TParameter<int>("sum_points",o.points));write(TParameter<int>("time_slices",o.timeSlices));
    write(TParameter<Long64_t>("input_entries",data.entries));write(TParameter<Long64_t>("timestamped_entries",times.size()));write(TParameter<Long64_t>("missing_timestamp_entries",data.entries-static_cast<Long64_t>(times.size())));
    Long64_t entry=0,rank=0,ticks=0;UInt_t slice=0;
    TTree membership("time_partitions","Exactly one partition per timestamped RAYRAW entry, in chronological order");
    membership.Branch("entry",&entry,"entry/L");membership.Branch("time_rank",&rank,"time_rank/L");membership.Branch("timestamp_ticks",&ticks,"timestamp_ticks/L");membership.Branch("slice",&slice,"slice/i");
    for(std::size_t j=0;j<times.size();++j){entry=times[j].entry;rank=j;ticks=times[j].time;slice=assignment[entry]+1;if(membership.Fill()<0)throw std::runtime_error("cannot save partition entry");}write(membership);membership.SetDirectory(nullptr);
    std::ofstream table(directory.file("pedestal_time_slices.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17);
    table<<"channel\tslice\tstatus\tfirst_time_rank\tlast_time_rank\tstart_s\tend_s\tinput_events\twith_waveform\tvalid_sums\tincomplete_windows\tpoints\tfit_min_adc\tfit_max_adc\tmean_adc\tmean_error_adc\tsigma_adc\tsigma_error_adc\tchi2\tndf\n";
    const int colors[]{kBlue+1,kRed+1,kGreen+2,kMagenta+1,kOrange+7};
    std::vector<std::unique_ptr<TGraphErrors>> means,sigmas;
    for(auto ch:o.channels){
        const auto suffix="_ch"+std::to_string(ch);
        auto mean=std::make_unique<TGraphErrors>(),sigma=std::make_unique<TGraphErrors>();
        mean->SetName(("pedestal_mean"+suffix).c_str());sigma->SetName(("pedestal_sigma"+suffix).c_str());
        std::unique_ptr<TCanvas> canvas;
        if(o.plots){canvas=std::make_unique<TCanvas>(("pedestal_time_slices"+suffix).c_str(),"Time-ordered pedestal fits",1500,450*((o.timeSlices+2)/3));canvas->Divide(3,(o.timeSlices+2)/3);}
        for(unsigned i=0;i<o.timeSlices;++i){
            auto& f=*files[i];auto* h=f.Get<TH1D>(("pedestal_sum"+suffix).c_str());auto* g=f.Get<TF1>(("pedestal_gaussian"+suffix).c_str());auto* fit=f.Get<TFitResult>(("pedestal_fit_result"+suffix).c_str());auto* status=f.Get<TNamed>(("fit_status"+suffix).c_str());
            if(!h||!status)throw std::runtime_error("missing slice histogram/status");
            const auto name="slice_"+std::to_string(i+1)+suffix;
            const auto start=seconds(times[bounds[i]].time),end=seconds(times[bounds[i+1]-1].time);
            root.cd();if(h->Write(("pedestal_sum_"+name).c_str())<=0)throw std::runtime_error("cannot write slice histogram");
            table<<ch<<'\t'<<i+1<<'\t'<<status->GetTitle()<<'\t'<<bounds[i]<<'\t'<<bounds[i+1]-1<<'\t'<<start<<'\t'<<end<<'\t'<<slices[i].entries<<'\t'<<slices[i].available[ch]<<'\t'<<slices[i].values[ch].size()<<'\t'<<slices[i].available[ch]-slices[i].values[ch].size()<<'\t'<<o.points;
            if(g&&fit){
                g->Write(("pedestal_gaussian_"+name).c_str());fit->Write(("pedestal_fit_result_"+name).c_str());
                table<<'\t'<<g->GetXmin()<<'\t'<<g->GetXmax()<<'\t'<<g->GetParameter(1)<<'\t'<<g->GetParError(1)<<'\t'<<g->GetParameter(2)<<'\t'<<g->GetParError(2)<<'\t'<<fit->Chi2()<<'\t'<<fit->Ndf();
                auto n=mean->GetN();mean->SetPoint(n,(start+end)/2,g->GetParameter(1));mean->SetPointError(n,0,g->GetParError(1));sigma->SetPoint(n,(start+end)/2,g->GetParameter(2));sigma->SetPointError(n,0,g->GetParError(2));
            }else for(int col=0;col<8;++col)table<<"\tNA";
            table<<'\n';
            if(canvas){
                canvas->cd(i+1);gPad->SetMargin(.15,.05,.14,.18);gPad->SetGrid();
                h->SetTitle(("Run "+o.pedestalRun+", ch"+std::to_string(ch)+", slice "+std::to_string(i+1)+"/"+std::to_string(o.timeSlices)+";"+std::to_string(o.points)+"-sample ADC sum [counts];Events / ADC bin").c_str());
                if(g)h->GetXaxis()->SetRangeUser(g->GetXmin()-.15*(g->GetXmax()-g->GetXmin()),g->GetXmax()+.15*(g->GetXmax()-g->GetXmin()));
                h->SetMarkerStyle(20);h->SetMarkerSize(.4);h->SetLineColor(colors[i%5]);histogramHeadroom(*h);h->Draw("E");detailAxes(*h->GetXaxis(),*h->GetYaxis());
                if(g){g->SetLineColor(kRed+1);g->SetLineWidth(2);g->Draw("SAME");}
                TLatex note;note.SetNDC();note.SetTextSize(.033);
                note.DrawLatex(.15,.89,Form("t = %.3f to %.3f s",start,end));
                if(!g||!fit)note.DrawLatex(.15,.84,status->GetTitle());
            }
        }
        root.cd();write(*mean);write(*sigma);
        if(canvas)saveDetail(*canvas,directory,"pedestal_time_slices"+suffix);
        means.push_back(std::move(mean));sigmas.push_back(std::move(sigma));
    }
    if(o.plots)for(bool isSigma:{false,true}){
        TCanvas canvas(isSigma?"pedestal_sigmas":"pedestal_means","Pedestal stability",1200,450*((o.channels.size()+1)/2));canvas.Divide(2,(o.channels.size()+1)/2);
        for(std::size_t i=0;i<o.channels.size();++i){
            canvas.cd(i+1);gPad->SetMargin(.15,.04,.14,.12);gPad->SetGrid();auto& graph=*(isSigma?sigmas[i]:means[i]);
            graph.SetTitle(("Run "+o.pedestalRun+", ch"+std::to_string(o.channels[i])+";Time since first pedestal event [s];Gaussian "+(isSigma?"sigma":"mean")+" [ADC sum counts]").c_str());
            graph.SetMarkerStyle(20);graph.SetMarkerSize(.9);graph.SetLineColor(kBlue+1);graph.SetMarkerColor(kBlue+1);
            if(graph.GetN()){graph.Draw("AP");detailAxes(*graph.GetXaxis(),*graph.GetYaxis());}
            else{TLatex note;note.SetNDC();note.DrawLatex(.15,.5,"No successful Gaussian fits");}
        }
        saveDetail(canvas,directory,isSigma?"pedestal_sigmas":"pedestal_means");
    }
    table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("cannot save time slice ROOT");
    files.clear();directory.publish();
    std::cout<<"Time-sliced "<<times.size()<<" / "<<data.entries<<" entries into "<<o.timeSlices<<" equal-count chronological partitions; output "<<o.output<<'\n';
}
void analyze(const Options& o) {
    const auto pedestal=read(o.pedestal,o);
    if(o.timeSlices>1){analyzeSlices(o,pedestal);return;}
    const bool same=fs::equivalent(o.pedestal,o.target);
    std::optional<Data> targetStorage;if(!same)targetStorage=read(o.target,o);
    analyzeData(o,pedestal,same?pedestal:*targetStorage);
}

}
int main(int argc, char** argv) {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << "Usage: analyze_pedestal_sum PEDESTAL_RAYRAW.root TARGET_RAYRAW.root OUT_DIR [--points 5] [--ch 1,2,5,6] [--time-slices 5]\n"
                     "[--adc-window-start-ns 250 --adc-window-end-ns 410 --adc-sample-rate-mhz 75]  [--pedestal-run RUN] [--target-run RUN] [--fit-min ADC_SUM] [--fit-max ADC_SUM] [--min-events 100] [--skip-empty] [--no-plots]\n";return 0;
    }
    if (argc < 4) {std::cerr << "specify pedestal ROOT, target ROOT and output directory\n";return 1;}
    try {gROOT->SetBatch(true);analyze(parse(argc, argv));}catch(const std::exception& e) {std::cerr << "analyze_pedestal_sum: " << e.what() << '\n';return 1;}return 0;
}
