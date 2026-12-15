#include "Driver.h"
namespace artbl::cli {
    static double real(const std::string& value) {
        std::size_t n=0;
        double result=std::stod(value,&n);
        ensure(n==value.size()&&std::isfinite(result),"Expected a finite number: "+value);
        return result;
    }
    static int count(const std::string& value) {
        std::size_t n=0;
        int result=std::stoi(value,&n);
        ensure(n==value.size(),"Expected an integer: "+value);
        return result;
    }
    Args parseArgs(const Words& supplied,const fs::path& project) {
        auto argv=supplied;
        const auto hist=artbl::plot::extractHistogramOptions(argv);
        Args a;
        std::optional<std::string> timeSource, baselineSource, peakSource;
        if(hist.xRange)a.histogramOverrides["x_range"]={hist.xRange->min,hist.xRange->max};
        if(hist.yRange)a.histogramOverrides["y_range"]={hist.yRange->min,hist.yRange->max};
        if(hist.binWidth)a.histogramOverrides["bin_width"]=*hist.binWidth;
        if(hist.yBinWidth)a.histogramOverrides["y_bin_width"]=*hist.yBinWidth;
        if(!hist.match.empty())a.histogramOverrides["match"]=hist.match;
        a.config=project/"config/framework.json";
        a.output=project/"output";
        a.analysisConfig=project/"config/analysis.json";
        for(std::size_t i=0;i<argv.size();++i) {
            auto name=argv[i];
            std::optional<std::string> attached;
            const auto equal=name.find('=');
            if(name.rfind("--",0)==0&&equal!=std::string::npos) {
                attached=name.substr(equal+1);
                name.resize(equal);
            }
            const auto value=[&]() {
                if(attached) {
                    auto result=*attached;
                    attached.reset();
                    return result;
                }
                ensure(i+1<argv.size(),"Missing value for "+name);
                return argv[++i];
            };
            if(name=="--help"||name=="-h")a.help=true;
            else if(name=="--from-events")a.fromEvents=true;
            else if(name=="--dry-run")a.dryRun=true;
            else if(name=="--list-analyses")a.list=true;
            else if(name=="--config")a.config=value();
            else if(name=="--output-dir")a.output=value();
            else if(name=="--decoded-dir")a.decoded=value();
            else if(name=="--raw-dir")a.raw=value();
            else if(name=="--analysis-config")a.analysisConfig=value();
            else if(name=="--analysis")a.analysis=value();
            else if(name=="--adc-sum-points")a.adcSumPoints=count(value());
            else if(name=="--adc-time-axis") { a.adcTimeAxis=value(); a.adcTimeAxisExplicit=true; }
            else if(name=="--adc-time-source")timeSource=value();
            else if(name=="--adc-time-bin-width")a.adcTimeBinWidth=real(value());
            else if(name=="--adc-time-channels")a.adcTimeChannels=value();
            else if(name=="--qtc-fit-model")a.qtcModel=value();
            else if(name=="--qtc-bin-width")a.qtcBinWidth=real(value());
            else if(name=="--qtc-fit-range") {
                Words range{value()};
                ensure(i+2<argv.size(),"--qtc-fit-range needs HR_CH MIN_NS MAX_NS");
                range.push_back(argv[++i]);
                range.push_back(argv[++i]);
                a.qtcRanges.push_back(range);
            }
            else if(name=="--adc-baseline-source")baselineSource=value();
            else if(name=="--adc-peak-source")peakSource=value();
            else if(name=="--adc-peak-model")a.adcModel=value();
            else if(name=="--adc-peak-fixed-gain")a.fixedGain=real(value());
            else if(name=="--pedestal-time-slices")a.pedestalOverrides["time_slices"]=count(value());
            else if(name=="--pedestal-points")a.pedestalOverrides["points"]=count(value());
            else if(name=="--pedestal-run")a.pedestalOverrides["reference_run"]=count(value());
            else if(name=="--pedestal-decoded-dir")a.pedestalOverrides["reference_decoded_dir"]=value();
            else if(name.rfind("--",0)==0)throw std::runtime_error("Unrecognized argument: "+name);
            else {
                ensure(!a.run,"Only one run may be specified");
                a.run=count(name);
            }
            ensure(!attached,"Option does not take a value: "+name);
        }
        if(a.help||a.list)return a;
        ensure(a.run&&*a.run>=0&&*a.run<=999999,"run must be between 0 and 999999");
        ensure(a.decoded.empty()||a.raw.empty(),"--decoded-dir and --raw-dir cannot be used together");
        ensure(!a.fromEvents||a.raw.empty(),"--from-events cannot be used with --raw-dir");
        ensure(!a.dryRun||a.fromEvents||!a.decoded.empty()||(selectAnalyses(a.analysis)==Words{"adc_baseline_gaussian"}||selectAnalyses(a.analysis)==Words{"adc_pedestal_subtract"}||selectAnalyses(a.analysis)==Words{"adc_pedestal_template"}||selectAnalyses(a.analysis)==Words{"adc_baseline_pair_sums"}||selectAnalyses(a.analysis)==Words{"adc_threshold_efficiency"}),"--dry-run needs --decoded-dir, --from-events, or a saved baseline Gaussian/subtraction analysis");
        const std::string source=a.fromEvents?"physics":"rayraw";
        const auto checkSource=[&](const std::optional<std::string>& supplied,const std::string& option,const Words& analyses) {
            if(!supplied)return;
            ensure(*supplied==source,option+" conflicts with input mode: "+(a.fromEvents?"--from-events selects physics; remove the rayraw override or omit --from-events":"without --from-events input is rayraw; add --from-events for physics"));
            const auto selected=selectAnalyses(a.analysis);
            ensure(std::any_of(analyses.begin(),analyses.end(),[&](const auto& name){return has(selected,name);}),option+" is not used by the selected analysis");
        };
        checkSource(timeSource,"--adc-time-source",{"adc_time"});
        checkSource(baselineSource,"--adc-baseline-source",{"adc_baseline","adc_baseline_gaussian"});
        checkSource(peakSource,"--adc-peak-source",{"adc_signed_peaks"});
        a.adcTimeSource=a.adcBaselineSource=a.adcPeakSource=source;
        ensure(has({"l0","sample","run","index"},a.adcTimeAxis),"--adc-time-axis must be l0, sample, run or index");
        if(!a.fromEvents&&has(selectAnalyses(a.analysis),"adc_time")) {
            if(!a.adcTimeAxisExplicit)a.adcTimeAxis="sample";
            ensure(a.adcTimeAxis=="sample"||a.adcTimeAxis=="index","Unselected RAYRAW input supports --adc-time-axis sample or index; use --from-events for L0 or run-relative event time");
        }
        ensure(a.qtcModel=="landau"||a.qtcModel=="poisson_landau","Invalid --qtc-fit-model");
        return a;
    }
    void applyOverrides(Args& a) {
        const auto selected=analysesForMode(a.analysis,a.fromEvents);
        if(a.adcSumPoints) {
            ensure(*a.adcSumPoints>=1&&*a.adcSumPoints<=255&&*a.adcSumPoints%2==1,"--adc-sum-points must be odd in 1..255");
            ensure(has(selected,"adc_peak_sums"),"--adc-sum-points requires --analysis adc_peak_sums");
        }
        if(a.adcTimeBinWidth)ensure(*a.adcTimeBinWidth>0,"--adc-time-bin-width must be positive");
        ensure(a.qtcBinWidth>0,"--qtc-bin-width must be positive");
        ensure(a.qtcRanges.empty()||has(selected,"qtc_landau")||has(selected,"qtc_pair_sums"),"--qtc-fit-range requires qtc_landau or qtc_pair_sums");
        a.analysisSettings=loadAnalysis(a.analysisConfig);
        for(const auto& item:a.histogramOverrides.items())a.analysisSettings["histogram_output"][item.key()]=item.value();
        a.analysisSettings["histogram_output"]=validateHistogramOutput(a.analysisSettings["histogram_output"]);
        const auto& histogram=a.analysisSettings["histogram_output"];
        if(has(selected,"adc_baseline_pair_sums")&&!histogram["bin_width"].is_null()&&string(histogram["match"]).empty())a.analysisSettings["adc_baseline_pair_sums"]["bin_width"]=histogram["bin_width"];
        if(!a.adcModel.empty()) {
            ensure(model(a.adcModel),"Invalid --adc-peak-model");
            ensure(has(selected,"adc_signed_peaks")||has(selected,"adc_pair_sums"),"--adc-peak-model requires adc_signed_peaks or adc_pair_sums");
            a.analysisSettings["adc_signed_peaks"]["model"]=a.adcModel;
            a.analysisSettings["adc_pair_sums"]["peak_model"]=a.adcModel;
            if(a.adcModel=="gamma")ensure(a.analysisSettings["adc_signed_peaks"]["fit_range"][0].get<double>()>=0,"Gamma fit range must start at or above zero");
        }
        if(a.fixedGain) {
            ensure(has(selected,"adc_signed_peaks")&&a.analysisSettings["adc_signed_peaks"]["model"]=="poisson_gaussian","--adc-peak-fixed-gain requires adc_signed_peaks with poisson_gaussian");
            ensure(*a.fixedGain>0,"--adc-peak-fixed-gain must be positive");
            a.analysisSettings["adc_signed_peaks"]["fixed_gain"]=*a.fixedGain;
        }
        ensure(a.pedestalOverrides.empty()||has(selected,"pedestal_sum"),"--pedestal-* options require --analysis pedestal_sum");
        for(const auto& item:a.pedestalOverrides.items())a.analysisSettings["pedestal_sum"][item.key()]=item.value();
        a.analysisSettings["pedestal_sum"]=validatePedestal(a.analysisSettings["pedestal_sum"]);
        ensure(a.analysisSettings["pedestal_sum"]["time_slices"]==1||!has(selected,"pedestal_sum")||(!has(selected,"adc_signed_peaks")&&!has(selected,"adc_pair_sums")),"Time-sliced pedestal_sum produces diagnostic fits; run it separately from adc_signed_peaks/adc_pair_sums");
    }
}
