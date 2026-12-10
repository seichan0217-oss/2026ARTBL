#include "AdcPeakFit.h"
#include "RayrawAdcExtrema.h"
#include <TTreeReaderValue.h>
#include "DetailedPlot.h"
#include "TdcChannelSelection.h"
#include <TFile.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <regex>

namespace {
namespace fs = std::filesystem;
struct Options {fs::path input, output, targetRayraw, targetEvents;std::string targetRun, rayrawStream;unsigned points=5;AdcPeakWindowOptions adcWindow;std::vector<unsigned> channels{1,2,5,6};AdcFitRange range{50,600};std::string model = "landau";std::optional<double> fixedGain;bool plots = true, skipEmpty = false;};
double number(const char* arg) {
    std::size_t end = 0;const std::string text(arg);const double value = std::stod(text,&end);
    if (end != text.size() || !std::isfinite(value)) throw std::runtime_error("expected finite ADC value");
    return value;
}
Options parse(int argc,char** argv) {
    Options o;o.input = argv[1];o.output = argv[2];TdcChannelSelection channels;
    for (int i = 3;i < argc;++i) {
        const std::string flag(argv[i]);
        if (flag == "--skip-empty") {o.skipEmpty = true;continue;}
        if (flag == "--no-plots") {o.plots = false;continue;}
        if (++i >= argc) throw std::runtime_error("missing value for " + flag);
        if (o.adcWindow.consume(flag,argv[i])) continue;
        if (flag == "--target-rayraw") o.targetRayraw=argv[i];
        else if (flag == "--target-events") o.targetEvents=argv[i];
        else if (flag == "--rayraw-stream") o.rayrawStream=argv[i];
        else if (flag == "--target-run") o.targetRun=argv[i];
        else if (flag == "--points") {o.points=RayrawPeakSums::parsePoints(argv[i]);if(o.points>255)throw std::runtime_error("points must be <=255");}
        else if (flag == "--fit-min") o.range.min = number(argv[i]);
        else if (flag == "--fit-max") o.range.max = number(argv[i]);
        else if (flag == "--ch") channels.add(argv[i]);
        else if (flag == "--model") o.model = argv[i];
        else if (flag == "--fixed-gain") o.fixedGain = number(argv[i]);
        else throw std::runtime_error("unknown option " + flag);
    }
    if (channels.detailsOnly()) o.channels = channels.channels();
    if (!(o.range.min < o.range.max)) throw std::runtime_error("fit minimum must be less than maximum");
    if (o.model != "landau" && o.model != "gamma" && o.model != "gaussian" && o.model != "poisson_gaussian" && o.model != "poisson_gamma") throw std::runtime_error("model must be landau, gamma, gaussian, poisson_gaussian or poisson_gamma");
    if ((o.model == "gamma" || o.model == "poisson_gamma") && o.range.min < 0) throw std::runtime_error("Gamma range must start at or above zero");
    if (o.fixedGain && (o.model != "poisson_gaussian" || *o.fixedGain <= 0)) throw std::runtime_error("--fixed-gain requires poisson_gaussian and a positive value");
    o.adcWindow.validate();
    if(!o.targetRayraw.empty()&&!o.targetEvents.empty())throw std::runtime_error("choose --target-rayraw or --target-events");
    if(!o.rayrawStream.empty()&&(o.targetEvents.empty()||!std::regex_match(o.rayrawStream,std::regex("rayraw[0-9]+"))))throw std::runtime_error("--rayraw-stream requires --target-events and rayrawN");
    if((!o.targetRayraw.empty()||!o.targetEvents.empty()) && (o.targetRun.empty() || o.targetRun.find_first_not_of("0123456789")!=std::string::npos))throw std::runtime_error("target input requires a numeric --target-run");
    return o;
}
void write(const TObject& object) {if (object.Write() <= 0) throw std::runtime_error("cannot write " + std::string(object.GetName()));}
std::string label(double x,int precision = 7) {std::ostringstream text;text << std::setprecision(precision) << x;return text.str();}
std::string named(TFile& file,const char* key) {const auto* value = file.Get<TNamed>(key);return value ? value->GetTitle() : "unspecified";}
bool independentRuns(TFile& file) {
    const auto pedestal = named(file,"pedestal_run"), target = named(file,"target_run");
    return pedestal != "unspecified" && target != "unspecified" && pedestal != target;
}
struct TargetData {
    std::array<std::unique_ptr<TH1D>,32> histograms;
    Long64_t entries=0, matched=0;
    std::array<Long64_t,32> withWaveform{}, valid{};
};
TargetData readTarget(const Options& o) {
    const bool physics=!o.targetEvents.empty();
    RootInput input(physics?o.targetEvents:o.targetRayraw,{"adc_ch","adc"},physics?"events":"tree");
    if(physics){
        if(!input.tree()->GetBranch("rayraw_has_match"))input.fail("missing rayraw_has_match");
        auto* config=input.tree()->GetCurrentFile()->Get<TTree>("build_config");
        if(!config||!config->GetBranch("adc_sample_rate_mhz")||!config->GetBranch("rayraw_input"))input.fail("missing ADC build_config");
        TTreeReader r(config);TTreeReaderValue<Double_t> rate(r,"adc_sample_rate_mhz");TTreeReaderValue<std::string> source(r,"rayraw_input");
        if(!r.Next()||!std::isfinite(*rate)||std::abs(*rate-o.adcWindow.rateMHz)>1e-9)input.fail("analysis ADC sampling rate differs from saved event build_config");
        // Numbered sources can be checked even when the decoded files are no longer present.
        fs::path path=*source;std::smatch match;std::string filename=path.filename().string();
        if(!o.rayrawStream.empty()&&std::regex_match(filename,match,std::regex("(rayraw[0-9]+)_run[0-9]+\\.tree\\.root"))&&match[1]!=o.rayrawStream)input.fail("fixed pedestal stream differs from saved event RAYRAW stream");
        if(!o.rayrawStream.empty()&&filename.find("_run")!=std::string::npos&&fs::is_regular_file(path)){
            const auto numbered=path.parent_path()/(o.rayrawStream+filename.substr(filename.find("_run")));
            if(fs::is_regular_file(numbered)&&!fs::equivalent(path,numbered))input.fail("fixed pedestal stream differs from saved event RAYRAW alias");
        }
    }
    TTreeReader reader(input.tree());
    TTreeReaderValue<std::vector<UInt_t>> channels(reader,"adc_ch"),adc(reader,"adc");
    std::unique_ptr<TTreeReaderValue<Bool_t>> matched;
    std::unique_ptr<TTreeReaderValue<std::vector<UInt_t>>> indices;
    if(physics){
        matched=std::make_unique<TTreeReaderValue<Bool_t>>(reader,"rayraw_has_match");
        if(input.tree()->GetBranch("adc_sample_index"))indices=std::make_unique<TTreeReaderValue<std::vector<UInt_t>>>(reader,"adc_sample_index");
    }
    TargetData data;
    std::array<std::vector<UInt_t>,32> values;RayrawPeakSums sums(o.points,o.adcWindow.selection());
    while(reader.Next()){
        ++data.entries;
        if(channels->size()!=adc->size())input.fail("inconsistent ADC vectors");
        if(indices&&(**indices).size()!=adc->size())input.fail("inconsistent ADC sample indices");
        std::array<unsigned,32> count{};
        for(std::size_t i=0;i<adc->size();++i){
            const auto ch=(*channels)[i];if(ch>=32||(*adc)[i]>1023)input.fail("invalid ADC sample");
            if(indices&&(**indices)[i]!=count[ch])input.fail("cropped/nonconsecutive waveform; rebuild events with full ADC samples before signed peak analysis");
            ++count[ch];
        }
        if(physics&&!**matched){if(!adc->empty())input.fail("unmatched event contains ADC samples");continue;}
        ++data.matched;
        const auto row=sums.read(input,*channels,*adc);
        for(auto ch:o.channels){
            data.withWaveform[ch]+=count[ch]>0;
            if(row[ch]!=RayrawAdcExtrema::missing){values[ch].push_back(row[ch]);++data.valid[ch];}
        }
    }input.checkEnd(reader);
    for(auto ch:o.channels){const auto& samples=values[ch];double low=0,high=1;
        if(!samples.empty()){const auto bounds=std::minmax_element(samples.begin(),samples.end());low=*bounds.first-.5;high=*bounds.second+.5;}
        auto h=std::make_unique<TH1D>(("target_raw_sum_ch"+std::to_string(ch)).c_str(),";Target raw ADC sample sum [counts];Entries / ADC bin",static_cast<int>(high-low),low,high);h->SetDirectory(nullptr);
        for(auto sum:samples)h->Fill(sum);
        data.histograms[ch]=std::move(h);
    }return data;
}
void analyze(const Options& o) {
    TFile input(o.input.c_str(),"READ");if (input.IsZombie()) throw std::runtime_error("cannot read pedestal_sum ROOT");
    const bool physics=!o.targetEvents.empty();
    const bool fixedReference=physics||!o.targetRayraw.empty();
    if(fixedReference){
        const auto* points=input.Get<TParameter<int>>("sum_points");
        if(!points||points->GetVal()!=static_cast<int>(o.points))throw std::runtime_error("target ADC point count differs from fixed pedestal sum_points");
    }
    auto target=fixedReference?readTarget(o):TargetData{};
    const std::string stem = "adc_signed_peaks" + (o.model == "landau" ? std::string() : "_"+o.model) + (o.fixedGain ? (*o.fixedGain == 1 ? "_unscaled" : "_fixed_gain") : "");
    const std::string modelLabel = o.model == "gamma" ? "Gamma" : o.model == "gaussian" ? "Gaussian" : o.model == "poisson_gaussian" ? "Poisson-Gaussian" : o.model == "poisson_gamma" ? "Poisson-Gamma" : "Landau";
    const auto destination = o.output / (stem+".root");
    if (fs::exists(destination) && fs::equivalent(o.input,destination)) throw std::runtime_error("input ROOT must differ from output ROOT");
    if(fs::exists(destination)&&fixedReference&&fs::equivalent(physics?o.targetEvents:o.targetRayraw,destination))throw std::runtime_error("target ROOT must differ from output ROOT");
    OutputDirectory output(o.output,true);TFile root(output.file(stem+".root").c_str(),"CREATE");
    if (root.IsZombie()) throw std::runtime_error("cannot create signed ADC ROOT");
    write(TNamed("source_root",fs::absolute(o.input).c_str()));
    write(TNamed("transformation","x = pedestal Gaussian mean from reference run - target raw N-sample ADC sum; no sigma offset; no absolute value; negative values retained"));
    write(TNamed("model",o.model.c_str()));
    if (o.fixedGain) {write(TParameter<double>("fixed_gain_adc_per_count",*o.fixedGain));write(TNamed("fixed_parameters",("origin=0; gain="+label(*o.fixedGain,17)+"; no rescaling of histogram or ADC coordinates").c_str()));}
    write(TNamed("peak_definition",o.model == "poisson_gamma" ? "Compound Poisson-Gamma: n~Poisson(lambda), x|n>0~Gamma(n*k,theta), n=0 point mass at zero; fixed origin; peak is numerical density mode within fit range; model mean=lambda*k*theta" : o.model == "poisson_gaussian" ? "x = gain*n + Gaussian(0,sigma), n ~ Poisson(lambda); normalization/lambda/sigma free; gain free unless fixed_gain_adc_per_count is recorded; fixed origin zero; peak is numerical global density mode within fit range; mean = lambda*gain; no n-dependent Gaussian width" : o.model == "gamma" ? "Gamma origin fixed to zero; k > 1, theta > 0; MPV = (k-1)*theta; MPV error uses full shape/scale covariance; delta = MPV - zero reference pedestal center" : o.model == "gaussian" ? "Gaussian normalization, mean and sigma fitted; peak = mean = mode; delta_adc = fitted mean - zero reference pedestal center" : "delta_adc = true Landau MPV in transformed coordinates; reference pedestal mean maps to zero; ROOT Landau location = MPV + 0.22278298*width"));
    write(TNamed("fit_method",(modelLabel+" chi-square using observed bin errors, zero-error bins excluded, bin-integrated model; "+((o.model == "poisson_gaussian" || o.model == "poisson_gamma") && !o.fixedGain ? "four" : "three")+" free parameters; Gaussian reference reused from pedestal_sum calibration without refitting target pedestal").c_str()));
    write(TNamed("uncertainty_definition","delta error = quadrature of conditional model MPV error and independent reference Gaussian mean error; NA for same-run/unknown reference or parameter at limit; no fit-range/model systematic"));
    write(TParameter<double>((o.model+"_fit_min_adc").c_str(),o.range.min));write(TParameter<double>((o.model+"_fit_max_adc").c_str(),o.range.max));
    for (const auto* key : {"pedestal_input","target_input","pedestal_run","target_run","sum_points","sample_selection","adc_sample_selection","adc_sample_rate_mhz","adc_window_start_ns","adc_window_end_ns","adc_window_first_index","adc_window_last_index"}) {
        if (const auto* object = input.Get(key)) {root.cd();write(*object);}
    }
    const std::string targetRun = fixedReference ? o.targetRun : named(input,"target_run"), pedestalRun = named(input,"pedestal_run");
    const bool independent = fixedReference ? pedestalRun!="unspecified" && std::stoll(pedestalRun)!=std::stoll(targetRun) : independentRuns(input);
    if(fixedReference){
        root.cd();write(TNamed("pedestal_reference_root",fs::absolute(o.input).c_str()));
        write(TNamed("target_input",fs::absolute(physics?o.targetEvents:o.targetRayraw).c_str()));write(TNamed("target_run",targetRun.c_str()));
        write(TNamed("analysis_input_kind",physics?"saved_physics_events_with_fixed_pedestal_root":"decoded_target_rayraw_with_fixed_pedestal_root"));
        write(TNamed("pedestal_reference_sample_selection",named(input,"sample_selection").c_str()));
        for(const auto* key:{"adc_window_start_ns","adc_window_end_ns","adc_sample_rate_mhz"})if(auto* value=input.Get<TParameter<double>>(key))write(TParameter<double>((std::string("pedestal_reference_")+key).c_str(),value->GetVal()));
        o.adcWindow.writeMetadata();write(TParameter<int>("sum_points",o.points));
        write(TNamed("sample_selection","Target: first minimum and all N summed neighbors within the configured analysis window; fixed Gaussian reference is never refitted"));
    }
    if(physics){
        root.cd();write(TNamed("events_input",fs::absolute(o.targetEvents).c_str()));
        write(TNamed("event_selection","Use all saved physics events with rayraw_has_match and a complete N-point sum inside the analysis window; no additional L0, QTC or ADC cut; saved event multiplicity retained"));
        write(TNamed("pedestal_stream",o.rayrawStream.c_str()));
        write(TParameter<Long64_t>("physics_events",target.entries));write(TParameter<Long64_t>("rayraw_matched_events",target.matched));
        UInt_t channel=0;Long64_t waveform=0,valid=0,rejected=0;
        TTree counts("adc_selection_counts","Physical event ADC selection per channel");
        counts.Branch("channel",&channel,"channel/i");counts.Branch("with_waveform",&waveform,"with_waveform/L");counts.Branch("valid_sums",&valid,"valid_sums/L");counts.Branch("incomplete_or_outside",&rejected,"incomplete_or_outside/L");
        for(auto ch:o.channels){channel=ch;waveform=target.withWaveform[ch];valid=target.valid[ch];rejected=waveform-valid;counts.Fill();}write(counts);counts.SetDirectory(nullptr);
        TFile events(o.targetEvents.c_str(),"READ");
        for(const auto* key:{"channel_map","build_config","hr_sync_offsets","lr_sync_offsets"})if(auto* tree=events.Get<TTree>(key)){root.cd();auto* copy=tree->CloneTree();write(*copy);delete copy;}
        root.cd();
        std::cout<<target.entries<<" saved physics events; "<<target.matched<<" RAYRAW-matched events\n";
    }
    std::ofstream table(output.file(stem+".tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table << std::setprecision(17);
    table << "channel\tstatus\tentries\tnegative_entries\tpedestal_run\tpedestal_mean_adc\tpedestal_mean_error_adc\tpedestal_sigma_adc\tpedestal_fit_min_adc\tpedestal_fit_max_adc\tpedestal_chi2\tpedestal_ndf";
    for (const auto* field : {"fit_min_adc","fit_max_adc"}) table << '\t' << o.model << '_' << field;
    const std::string positionField = o.model == "gaussian" ? "mean" : "mpv";
    const std::string widthField = o.model == "gaussian" ? "sigma" : (o.model == "gamma" || o.model == "poisson_gamma") ? "scale" : o.model == "poisson_gaussian" ? "resolution_sigma" : "width";
    table << '\t' << o.model << '_' << positionField << "_adc\t" << o.model << '_' << positionField << "_error_adc";
    table << '\t' << o.model << '_' << widthField << "_adc\t" << o.model << '_' << widthField << "_error_adc\t" << o.model << "_chi2\t" << o.model << "_ndf";
    table << "\troot_status\tcovariance_status\tdelta_adc\tdelta_error_adc\tuncertainty_status";
    if (o.model == "gamma") table << "\tgamma_shape_k\tgamma_shape_error";
    if (o.model == "poisson_gamma") table << "\tpoisson_lambda\tpoisson_lambda_error\tsingle_gamma_shape\tsingle_gamma_shape_error\tmodel_mean_adc\tmodel_mean_error_adc";
    if (o.model == "poisson_gaussian") table << "\tpoisson_lambda\tpoisson_lambda_error\tgain_adc_per_count\tgain_error_adc_per_count\tmodel_mean_adc\tmodel_mean_error_adc";
    table << '\n';
    for (const auto ch : o.channels) {
        const auto suffix = "_ch"+std::to_string(ch);
        const auto* raw = fixedReference ? target.histograms[ch].get() : input.Get<TH1D>(("target_raw_sum"+suffix).c_str());
        const auto* gaussian = input.Get<TF1>(("pedestal_gaussian"+suffix).c_str());
        const auto* reference = input.Get<TFitResult>(("pedestal_fit_result"+suffix).c_str());
        if (!raw || !gaussian || !reference || raw->GetEntries() == 0) {
            if (!o.skipEmpty) throw std::runtime_error("missing target/pedestal calibration for ch"+std::to_string(ch));
            table << ch << "\tno_samples";for (int column = 0;column < 22;++column) table << "\tNA";table << "\tno_samples";if (o.model == "gamma") table << "\tNA\tNA";if (o.model == "poisson_gaussian" || o.model == "poisson_gamma") for (unsigned col = 0;col < 6;++col) table << "\tNA";table << '\n';
            std::cout << "ch" << ch << ": no samples/calibration\n";continue;
        }
        if (!reference->IsValid() || reference->Status() != 0 || reference->CovMatrixStatus() < 2 || gaussian->GetParameter(2) <= 0) throw std::runtime_error("invalid Gaussian reference for ch"+std::to_string(ch));
        const double mean = gaussian->GetParameter(1), meanError = reference->ParError(1), sigma = gaussian->GetParameter(2);
        auto h = adcPedestalSubtracted(*raw,mean,"adc_pedestal_subtracted"+suffix);
        auto fit = o.model == "poisson_gamma" ? fitAdcPoissonGamma(*h,o.range,"physical_poisson_gamma"+suffix) : o.model == "poisson_gaussian" ? fitAdcPoissonGaussian(*h,o.range,"physical_poisson_gaussian"+suffix,o.fixedGain) : o.model == "gamma" ? fitAdcGamma(*h,o.range,"physical_gamma"+suffix) : fitAdcComponent(*h,o.range,o.model == "landau","physical_"+o.model+suffix);
        double negative = 0;for (int bin = 1;bin <= h->GetNbinsX();++bin) if (h->GetBinCenter(bin) < 0) negative += h->GetBinContent(bin);
        const double mpv = fit.usable() ? (o.model == "poisson_gamma" ? adcPoissonGammaMode(*fit.result,o.range) : o.model == "poisson_gaussian" ? adcPoissonGaussianMode(*fit.result,o.range) : o.model == "gamma" ? adcGammaMode(*fit.result) : fit.result->Parameter(1)) : 0;
        const double modeError = fit.usable() ? (o.model == "poisson_gamma" ? adcPoissonGammaModeError(*fit.result,o.range) : o.model == "poisson_gaussian" ? adcPoissonGaussianModeError(*fit.result,o.range) : o.model == "gamma" ? adcGammaModeError(*fit.result) : fit.result->ParError(1)) : 0;
        const auto uncertainty = !fit.usable() ? "fit_failed" : fit.status == "parameter_at_limit" ? "parameter_at_limit" : !std::isfinite(modeError) ? "mode_error_unavailable" : !independent ? "same_or_unknown_reference_run" : "independent_reference_run";
        const bool errorValid = fit.usable() && fit.status == "ok" && independent && std::isfinite(modeError);
        const double error = fit.usable() ? std::hypot(modeError,meanError) : 0;
        table << ch << '\t' << fit.status << '\t' << h->GetEntries() << '\t' << negative << '\t' << pedestalRun << '\t' << mean << '\t' << meanError << '\t' << sigma
              << '\t' << gaussian->GetXmin() << '\t' << gaussian->GetXmax() << '\t' << reference->Chi2() << '\t' << reference->Ndf() << '\t' << o.range.min << '\t' << o.range.max;
        if (fit.usable()) {
            const unsigned widthIndex = o.model == "poisson_gaussian" || o.model == "poisson_gamma" ? 3 : 2;
            table << '\t' << mpv << '\t' << (std::isfinite(modeError) ? label(modeError,17) : "NA")
                  << '\t' << fit.result->Parameter(widthIndex) << '\t' << fit.result->ParError(widthIndex) << '\t' << fit.result->Chi2() << '\t' << fit.result->Ndf();
        }
        else table << "\tNA\tNA\tNA\tNA\tNA\tNA";
        if (fit.result) table << '\t' << fit.result->Status() << '\t' << fit.result->CovMatrixStatus();else table << "\tNA\tNA";
        if (fit.usable()) table << '\t' << mpv;else table << "\tNA";
        if (errorValid) table << '\t' << error;else table << "\tNA";table << '\t' << uncertainty;
        if (o.model == "gamma") {
            if (fit.usable()) table << '\t' << fit.result->Parameter(1) << '\t' << fit.result->ParError(1);else table << "\tNA\tNA";
        }
        if (o.model == "poisson_gaussian") {
            if (fit.usable()) {
                const double lambda = fit.result->Parameter(1),gain = fit.result->Parameter(2);
                const double variance = gain*gain*fit.result->CovMatrix(1,1)+lambda*lambda*fit.result->CovMatrix(2,2)+2*lambda*gain*fit.result->CovMatrix(1,2);
                table << '\t' << lambda << '\t' << fit.result->ParError(1) << '\t' << gain << '\t' << fit.result->ParError(2) << '\t' << lambda*gain << '\t' << std::sqrt(std::max(0.,variance));
            } else for (unsigned col = 0;col < 6;++col) table << "\tNA";
        }
        if (o.model == "poisson_gamma") {
            if (fit.usable()) {
                const double lambda = fit.result->Parameter(1),shape = fit.result->Parameter(2),scale = fit.result->Parameter(3);
                const double gradient[]{0,shape*scale,lambda*scale,lambda*shape};double variance = 0;
                for (unsigned i = 1;i < 4;++i) for (unsigned j = 1;j < 4;++j) variance += gradient[i]*fit.result->CovMatrix(i,j)*gradient[j];
                table << '\t' << lambda << '\t' << fit.result->ParError(1) << '\t' << shape << '\t' << fit.result->ParError(2) << '\t' << lambda*shape*scale << '\t' << std::sqrt(std::max(0.,variance));
            } else for (unsigned col = 0;col < 6;++col) table << "\tNA";
        }
        table << '\n';
        root.cd();write(*h);write(*raw);write(*gaussian);write(*reference);write(TParameter<double>(("subtracted_pedestal_mean"+suffix).c_str(),mean));
        if (const auto* pedestal = input.Get<TH1D>(("pedestal_sum"+suffix).c_str())) {
            auto transformed = adcPedestalSubtracted(*pedestal,mean,"reference_pedestal_subtracted"+suffix);root.cd();write(*transformed);
        }
        if (fit.curve) {root.cd();write(*fit.curve);}
        if (fit.result) {fit.result->SetName((o.model+"_fit_result"+suffix).c_str());write(*fit.result);}
        if (o.plots) {
            const std::vector<std::string> notes = detailLines({"x = Gaussian mean(run " + pedestalRun + ") - raw sample sum; no absolute value; negative events retained",
                "Pedestal mean="+label(mean)+" #pm "+label(meanError)+"; sigma="+label(sigma)+"; Gaussian reference range ["+label(gaussian->GetXmin())+", "+label(gaussian->GetXmax())+"]",
                modelLabel+" fit status: "+fit.status,
                (o.fixedGain ? "Gain fixed="+label(*o.fixedGain)+"; " : "")+"Peak - pedestal = "+(fit.usable() ? label(mpv) : "NA")+(errorValid ? " #pm "+label(error) : "")+" ADC; "+uncertainty});
            TCanvas canvas((stem+suffix).c_str(),"Signed ADC spectrum",1200,850);detailCanvas(canvas,notes.size());
            h->SetTitle(((physics?std::string("Physics events, run "):std::string("Run "))+targetRun+", ch"+std::to_string(ch)+";Pedestal Gaussian mean - raw ADC sample sum [counts];Events / ADC bin").c_str());
            h->SetLineColor(kBlack);h->SetMarkerStyle(20);h->SetMarkerSize(0.4);
            const double low = std::min(-5*sigma,o.range.min), high = std::max(5*sigma,o.range.max)+0.1*(o.range.max-o.range.min);
            h->GetXaxis()->SetRangeUser(std::max(h->GetXaxis()->GetXmin(),low),std::min(h->GetXaxis()->GetXmax(),high));
            histogramHeadroom(*h);h->Draw("E");detailAxes(*h->GetXaxis(),*h->GetYaxis());
            if (fit.curve) {fit.curve->SetLineColor(kRed+1);fit.curve->SetLineWidth(2);fit.curve->Draw("SAME");}
            TLine zero(0,0,0,h->GetMaximum());zero.SetLineColor(kBlue+1);zero.SetLineStyle(2);zero.Draw();
            TLegend legend(0.14,0.85,0.95,0.92);legend.SetNColumns(3);legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetTextSize(0.024);
            legend.AddEntry(h.get(),"Signed ADC distribution","lep");legend.AddEntry(&zero,"Pedestal reference center","l");if (fit.curve) legend.AddEntry(fit.curve.get(),("Physical "+modelLabel).c_str(),"l");legend.Draw();detailNotes(notes);
            saveDetail(canvas,output,stem+suffix);canvas.SetLogy();h->SetMinimum(0.5);zero.SetY1(0.5);saveDetail(canvas,output,stem+suffix+"_log");
            h->GetXaxis()->SetRange(0,0);histogramHeadroom(*h);h->SetMinimum(0.5);zero.SetY2(h->GetMaximum());saveDetail(canvas,output,stem+suffix+"_full_log");canvas.Clear();
        }
        std::cout << "ch" << ch << ": " << fit.status << ", pedestal=" << mean << ", delta=" << (fit.usable() ? label(mpv) : "NA") << ", " << uncertainty << '\n';
    }
    table.close();root.Close();if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot save signed ADC ROOT");output.publish();
}
}
int main(int argc,char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {std::cout << "Usage: analyze_adc_signed_peaks PEDESTAL_SUM.root OUT_DIR [--model landau|gamma|gaussian|poisson_gaussian|poisson_gamma] [--target-rayraw TARGET.root | --target-events EVENTS.root] [--target-run RUN --points 5] [--adc-window-start-ns NS --adc-window-end-ns NS] [--fixed-gain VALUE] [--fit-min 50] [--fit-max 600] [--ch 1,2,5,6] [--skip-empty] [--no-plots]\n";return 0;}
    if (argc < 3) {std::cerr << "specify pedestal_sum ROOT and output directory\n";return 1;}
    try {gROOT->SetBatch(true);analyze(parse(argc,argv));}catch (const std::exception& e) {std::cerr << "analyze_adc_signed_peaks: " << e.what() << '\n';return 1;}return 0;
}
