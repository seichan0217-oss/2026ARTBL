#include "Driver.h"
#include <regex>
namespace artbl::cli {
    const Words& coreAnalyses() {
        static const Words names{"tof","tof_pairs","efficiency","qtc_landau","qtc_pair_sums","tof_qtc_sums","adc_time","adc_peak_sums","adc_baseline","adc_baseline_gaussian","adc_pedestal_subtract","adc_pedestal_template","adc_baseline_pair_sums","adc_threshold_efficiency"};
        return names;
    }
    const Words& diagnosticAnalyses() {
        static const Words names{"timestamps","compare","channel_diff","rate_qtc","pmt_qtc_qtc","timestamp_diff","rayraw_pulse_height","pedestal","waveforms","matched_waveforms","lr_lookback","interhit_time","tof_qtc","tof_adc","adc_qtc","legacy_efficiency","pedestal_sum","adc_signed_peaks","adc_pair_sums"};
        return names;
    }
    Words selectAnalyses(const std::string& selection) {
        Words all=coreAnalyses();
        append(all,diagnosticAnalyses());
        Words requested;
        std::istringstream in(selection);
        std::string name;
        while(std::getline(in,name,',')) {
            ensure(name!="adc_peaks","adc_peaks was removed; use adc_signed_peaks (reference Gaussian mean - raw ADC sum)");
            Words group{name};
            if(name=="tof")group={"tof","tof_pairs"};
            else if(name=="both")group={"tof","tof_pairs","efficiency"};
            else if(name=="all")group=all;
            else if(name=="diagnostics")group=diagnosticAnalyses();
            for(const auto& item:group) {
                ensure(has(all,item),"Unknown analysis '"+item+"'; use --list-analyses");
                requested.push_back(item);
            }
        }
        ensure(!selection.empty()&&selection.back()!=',',"Invalid empty analysis name");
        Words result;
        for(const auto& item:all)if(has(requested,item))result.push_back(item);
        return result;
    }
    Words analysesForMode(const std::string& selection, bool fromEvents) {
        // A supported mode never silently reads the other population. Histograms
        // that require selected events are also physical analyses, even if they
        // do not open events.root directly.
        const Words dual{"adc_time","adc_baseline","adc_baseline_gaussian","adc_signed_peaks","pmt_qtc_qtc"};
        const auto supports=[&](const std::string& name) {
            return has(dual,name)||has(fromEvents?coreAnalyses():diagnosticAnalyses(),name);
        };
        const auto ordered=selectAnalyses(selection);
        Words requested;
        std::istringstream input(selection);
        std::string token;
        while(std::getline(input,token,',')) {
            for(const auto& name:selectAnalyses(token)) {
                if(token=="all"&&!supports(name))continue;
                ensure(supports(name),fromEvents
                    ? "Analysis '"+name+"' does not support physical-event input; omit --from-events for unselected decoded data. No analysis was started."
                    : "Analysis '"+name+"' requires physical events (or saved physical-event histograms); add --from-events. Without --from-events no event selection or event building is performed. Build events explicitly with ./build/build_events RUN if needed.");
                requested.push_back(name);
            }
        }
        Words result;
        for(const auto& name:ordered)if(has(requested,name))result.push_back(name);
        return result;
    }
    Json validatePedestal(Json section) {
        defaults(section,{{"time_slices",1},{"points",5},{"reference_run",nullptr},{"reference_decoded_dir",nullptr},{"arguments",Json::array({"--ch","1,2,5,6","--skip-empty"})}});
        ensure(integer(section["time_slices"],1,100),"pedestal_sum.time_slices must be in 1..100");
        ensure(integer(section["points"],1,255)&&section["points"].get<int>()%2==1,"pedestal_sum.points must be odd in 1..255");
        ensure(section["reference_run"].is_null()||integer(section["reference_run"],0,999999),"pedestal_sum.reference_run must be a run or null");
        ensure(section["reference_decoded_dir"].is_null()||(section["reference_decoded_dir"].is_string()&&!string(section["reference_decoded_dir"]).empty()),"pedestal_sum.reference_decoded_dir must be a path or null");
        return section;
    }
    static bool nonblank(const Json& value) {
        return value.is_string()&&string(value).find_first_not_of(" \t\r\n")!=std::string::npos;
    }
    static void resolveOptional(Json& section,const char* key,const fs::path& parent) {
        if(!section.contains(key))section[key]=nullptr;
        if(!section[key].is_null()) {
            ensure(nonblank(section[key]),std::string(key)+" must be a path or null");
            fs::path value=string(section[key]);
            section[key]=resolved(value.is_absolute()?value:parent/value).string();
        }
    }
    static void numericBounds(const Json& value,const std::string& name) {
        ensure(value.is_array()&&value.size()==2&&finite(value[0])&&finite(value[1])&&value[0].get<double>()<value[1].get<double>(),name+" needs two finite increasing bounds");
    }
    Json validateHistogramOutput(Json value) {
        defaults(value,{{"x_range",nullptr},{"y_range",nullptr},{"bin_width",nullptr},{"y_bin_width",nullptr},{"match",""}});
        for(const auto& item:value.items())ensure(has({"x_range","y_range","bin_width","y_bin_width","match"},item.key()),"Unknown histogram_output key: "+item.key());
        for(const auto* key:{"x_range","y_range"})if(!value[key].is_null())numericBounds(value[key],std::string("histogram_output.")+key);
        for(const auto* key:{"bin_width","y_bin_width"})if(!value[key].is_null())ensure(finite(value[key])&&value[key].get<double>()>0,std::string("histogram_output.")+key+" must be positive");
        ensure(value["match"].is_string(),"histogram_output.match must be a glob string");return value;
    }
    Words histogramOutputArguments(const Json& configuration) {
        const auto value=validateHistogramOutput(configuration);Words args;
        for(const auto* key:{"x_range","y_range"})if(!value[key].is_null())append(args,{std::string("--hist-")+(std::string(key)=="x_range"?"x-range":"y-range"),text(value[key][0]),text(value[key][1])});
        if(!value["bin_width"].is_null())append(args,{"--hist-bin-width",text(value["bin_width"])});
        if(!value["y_bin_width"].is_null())append(args,{"--hist-y-bin-width",text(value["y_bin_width"])});
        if(!string(value["match"]).empty())append(args,{"--hist-match",string(value["match"])});
        return args;
    }
    Json loadAnalysis(const fs::path& path) {
        Json c=readJson(path);
        ensure(c.is_object(),"analysis configuration must be an object");
        const auto parent=resolved(path).parent_path();
        c["histogram_output"]=validateHistogramOutput(c.value("histogram_output",Json::object()));
        defaults(c,{{"adc_sample_window_ns",nullptr},{"adc_sample_rate_mhz",75.0}});
        const auto& window=c["adc_sample_window_ns"];
        const auto& rate=c["adc_sample_rate_mhz"];
        ensure(finite(rate)&&rate.get<double>()>0&&rate.get<double>()<=10000,"adc_sample_rate_mhz must be finite and positive");
        if(!window.is_null()) {
            ensure(window.is_array()&&window.size()==2&&finite(window[0])&&finite(window[1]),"ADC sample window requires two finite bounds");
            const double low=window[0],high=window[1],frequency=rate;
            ensure(low>=0&&low<=high&&high<=1e9,"Invalid ADC sample window");
            ensure(std::ceil(std::nextafter(low*frequency/1000.,-INFINITY))<=std::floor(std::nextafter(high*frequency/1000.,INFINITY)),"ADC sample window contains no samples");
        }
        for(const auto* key:{"qtc_pair_sums","adc_pair_sums"}) {
            if(!c.contains(key))c[key]=Json::object();
            ensure(c[key].is_object(),std::string(key)+" must be an object");
            resolveOptional(c[key],"fixed_scales",parent);
        }
        if(!c.contains("detector_correlations"))c["detector_correlations"]=Json::object();
        auto& extra=c["detector_correlations"];
        defaults(extra,{{"tof_axis",{{"bins",200},{"min",-10},{"max",10}}},{"qtc_bins",400},{"fit",Json::object()},{"enabled",false},{"qtc_scales",nullptr}});
        extra["fit"]=checkedFit(extra["fit"]);
        const auto& axis=extra["tof_axis"];
        ensure(axis.is_object()&&axis.size()==3&&integer(axis.at("bins"),1,10000)&&finite(axis.at("min"))&&finite(axis.at("max"))&&axis["min"].get<double>()<axis["max"].get<double>(),"Invalid detector_correlations.tof_axis");
        ensure(integer(extra["qtc_bins"],1,10000)&&extra["qtc_bins"].get<long long>()*axis["bins"].get<long long>()<=1000000,"Invalid detector correlation cell count");
        ensure(extra["enabled"].is_boolean(),"detector_correlations.enabled must be boolean");
        resolveOptional(extra,"qtc_scales",parent);
        ensure(!extra["enabled"].get<bool>()||!extra["qtc_scales"].is_null(),"detector_correlations needs qtc_scales when enabled");
        if(!extra.contains("mip_selection"))extra["mip_selection"]=Json::object();
        auto& mip=extra["mip_selection"];defaults(mip,{{"policy","none"},{"basis","sum"},{"threshold",nullptr},{"fit_root",nullptr}});
        ensure(mip["policy"].is_string()&&has({"none","each_end_below","reject_both_high"},string(mip["policy"])),"Invalid detector_correlations.mip_selection.policy");
        ensure(mip["basis"].is_string()&&has({"sum","both_ends"},string(mip["basis"])),"Invalid detector_correlations.mip_selection.basis");
        resolveOptional(mip,"fit_root",parent);
        if(mip["policy"]!="none")ensure(finite(mip["threshold"])&&mip["threshold"].get<double>()>0&&!mip["fit_root"].is_null(),"MIP selection needs a positive threshold and fit_root");
        else ensure(mip["threshold"].is_null()&&mip["fit_root"].is_null(),"MIP threshold/fit_root require an explicit enabled policy");
        if(!c.contains("adc_baseline"))c["adc_baseline"]=Json::object();
        auto& baseline=c["adc_baseline"];
        defaults(baseline,{{"points",5}});
        ensure(!(baseline.contains("windows_samples")&&baseline.contains("windows_ns")),"adc_baseline: specify only windows_samples (indices) or legacy windows_ns");
        // Normalize older analysis files once; the analysis always receives integer bounds.
        if(baseline.contains("windows_ns")){
            const auto& legacy=baseline["windows_ns"];
            ensure(legacy.is_object()&&!legacy.empty(),"adc_baseline.windows_ns must map ADC channels to time bounds");
            Json indices=Json::object();
            for(const auto& item:legacy.items()){
                numericBounds(item.value(),"adc_baseline legacy channel window");
                const double low=item.value()[0],high=item.value()[1],frequency=rate;
                ensure(low>=0&&high<=1e9,"Invalid legacy ADC baseline time window");
                const auto first=std::ceil(std::nextafter(low*frequency/1000.,-INFINITY));
                const auto last=std::floor(std::nextafter(high*frequency/1000.,INFINITY));
                ensure(first<=last&&last<=4294967295.,"Invalid legacy ADC baseline sample indices");
                indices[item.key()]=Json::array({static_cast<long long>(first),static_cast<long long>(last)});
            }
            baseline.erase("windows_ns");baseline["windows_samples"]=std::move(indices);
        }
        defaults(baseline,{{"windows_samples",{{"1",Json::array({18,28})},{"2",Json::array({19,29})},{"5",Json::array({22,32})},{"6",Json::array({18,29})}}}});
        defaults(baseline,{{"gaussian_fit_range",nullptr},{"gaussian_fit_ranges",Json::object()}});
        if(!baseline["gaussian_fit_range"].is_null())numericBounds(baseline["gaussian_fit_range"],"adc_baseline.gaussian_fit_range");
        ensure(baseline["gaussian_fit_ranges"].is_object(),"adc_baseline.gaussian_fit_ranges must be an object");
        for(const auto& item:baseline["gaussian_fit_ranges"].items()){
            ensure(std::regex_match(item.key(),std::regex("([0-9]|[12][0-9]|3[01])")),"Invalid Gaussian ADC channel");
            numericBounds(item.value(),"adc_baseline Gaussian channel fit range");
        }
        defaults(baseline,{{"plots",true}});ensure(baseline["plots"].is_boolean(),"adc_baseline.plots must be boolean");
        ensure(integer(baseline["points"],1,255)&&baseline["points"].get<int>()%2==1,"adc_baseline.points must be odd in 1..255");
        ensure(baseline["windows_samples"].is_object()&&!baseline["windows_samples"].empty(),"adc_baseline.windows_samples must map ADC channels to inclusive sample-index bounds");
        for(const auto& item:baseline["windows_samples"].items()){
            ensure(std::regex_match(item.key(),std::regex("([0-9]|[12][0-9]|3[01])")),"Invalid baseline ADC channel");
            const auto& bounds=item.value();
            ensure(bounds.is_array()&&bounds.size()==2&&integer(bounds[0],0,4294967295LL)&&integer(bounds[1],0,4294967295LL),"adc_baseline.windows_samples requires two nonnegative integer sample indices");
            const auto first=bounds[0].get<long long>(),last=bounds[1].get<long long>();
            ensure(first<=last&&last-first+1>=baseline["points"].get<int>(),"ADC baseline window has fewer than N samples or reversed bounds");
        }
        if(!c.contains("adc_baseline_pair_sums"))c["adc_baseline_pair_sums"]=Json::object();
        auto& pairSums=c["adc_baseline_pair_sums"];
        defaults(pairSums,{{"pedestal_run",1173},{"scale_run",1172},{"stream","rayraw0"},{"pairs",Json::array({Json::array({1,2}),Json::array({5,6})})},{"bin_width",2},{"signal_fit_range",Json::array({50,600})},{"signal_fit_ranges",Json::object()},{"normalization_fit_range",nullptr},{"normalization_fit_ranges",Json::object()}});
        defaults(pairSums,{{"plots",true}});ensure(pairSums["plots"].is_boolean(),"adc_baseline_pair_sums.plots must be boolean");
        ensure(integer(pairSums["pedestal_run"],0,999999)&&integer(pairSums["scale_run"],0,999999),"adc_baseline_pair_sums pedestal_run and scale_run must be run numbers");
        ensure(pairSums["stream"].is_string()&&std::regex_match(string(pairSums["stream"]),std::regex("rayraw[0-9]+")),"Invalid ADC pair stream");
        for(const auto* key:{"pedestal_root","calibration_root","beam_root","unselected_root","fixed_calibration_root"})resolveOptional(pairSums,key,parent);
        ensure(pairSums["pairs"].is_array()&&!pairSums["pairs"].empty(),"ADC baseline pairs must be a nonempty array");
        std::set<std::string> pairKeys;std::set<int> pairChannels;
        for(const auto& pair:pairSums["pairs"]){
            ensure(pair.is_array()&&pair.size()==2&&integer(pair[0],0,31)&&integer(pair[1],0,31)&&pair[0]!=pair[1],"Invalid baseline ADC pair");
            const auto key=text(pair[0])+","+text(pair[1]);ensure(pairKeys.insert(key).second,"Duplicate baseline ADC pair");pairChannels.insert(pair[0].get<int>());pairChannels.insert(pair[1].get<int>());
        }
        ensure(finite(pairSums["bin_width"])&&pairSums["bin_width"].get<double>()>0,"ADC pair bin_width must be positive");
        numericBounds(pairSums["signal_fit_range"],"ADC pair signal_fit_range");ensure(pairSums["signal_fit_range"][0].get<double>()>=0,"Poisson-Gamma fit bounds must be nonnegative");
        ensure(pairSums["signal_fit_ranges"].is_object(),"ADC pair signal_fit_ranges must be an object");
        for(const auto& item:pairSums["signal_fit_ranges"].items()){
            ensure(std::regex_match(item.key(),std::regex("([0-9]|[12][0-9]|3[01])"))&&pairChannels.count(std::stoi(item.key())),"Invalid/unused pair signal channel");numericBounds(item.value(),"ADC pair signal range");ensure(item.value()[0].get<double>()>=0,"Poisson-Gamma fit bounds must be nonnegative");
        }
        if(!pairSums["normalization_fit_range"].is_null())numericBounds(pairSums["normalization_fit_range"],"ADC pair normalization_fit_range");
        ensure(pairSums["normalization_fit_ranges"].is_object(),"ADC pair normalization_fit_ranges must be an object");
        for(const auto& item:pairSums["normalization_fit_ranges"].items()){ensure(pairKeys.count(item.key()),"Invalid/unused normalization ADC pair");numericBounds(item.value(),"ADC pair normalization range");}
        if(!c.contains("adc_threshold_efficiency"))c["adc_threshold_efficiency"]=Json::object();
        auto& threshold=c["adc_threshold_efficiency"];
        defaults(threshold,{{"reference_root",nullptr},{"beam_root",nullptr},{"quantile",0.99865},{"pedestal_bin_width",2},{"bin_width",2},{"plots",true}});
        for(const auto* key:{"reference_root","beam_root"})resolveOptional(threshold,key,parent);
        ensure(finite(threshold["quantile"])&&threshold["quantile"].get<double>()>0&&threshold["quantile"].get<double>()<1,"adc_threshold_efficiency.quantile must be in (0,1)");
        for(const auto* key:{"pedestal_bin_width","bin_width"})ensure(finite(threshold[key])&&threshold[key].get<double>()>0,"ADC threshold bin widths must be positive");
        ensure(threshold["plots"].is_boolean(),"adc_threshold_efficiency.plots must be boolean");
        if(!c.contains("adc_pedestal_subtract"))c["adc_pedestal_subtract"]=Json::object();
        auto& subtraction=c["adc_pedestal_subtract"];
        defaults(subtraction,{{"pedestal_run",1173},{"stream","rayraw0"},{"pedestal_root",nullptr},{"fit_range",nullptr},{"fit_ranges",Json::object()}});
        ensure(integer(subtraction["pedestal_run"],0,999999),"adc_pedestal_subtract.pedestal_run must be a run number");
        ensure(subtraction["stream"].is_string()&&std::regex_match(string(subtraction["stream"]),std::regex("rayraw[0-9]+")),"Invalid pedestal subtraction stream");
        resolveOptional(subtraction,"pedestal_root",parent);
        if(!subtraction["fit_range"].is_null())numericBounds(subtraction["fit_range"],"adc_pedestal_subtract.fit_range");
        ensure(subtraction["fit_ranges"].is_object(),"adc_pedestal_subtract.fit_ranges must be an object");
        for(const auto& item:subtraction["fit_ranges"].items()){
            ensure(std::regex_match(item.key(),std::regex("([0-9]|[12][0-9]|3[01])")),"Invalid subtraction ADC channel");
            numericBounds(item.value(),"pedestal subtraction channel range");
        }
        for(const auto* obsolete:{"normalization_range","selected_fit_range","selected_fit_ranges"})
            ensure(!subtraction.contains(obsolete),"adc_pedestal_subtract uses the unselected Gaussian unchanged; selected fitting/normalization options are not supported");
        if(!c.contains("adc_pedestal_template"))c["adc_pedestal_template"]=Json::object();
        auto& empirical=c["adc_pedestal_template"];
        defaults(empirical,{{"pedestal_run",1173},{"stream","rayraw0"},{"pedestal_root",nullptr},{"fit_range",nullptr},{"fit_ranges",Json::object()}});
        ensure(integer(empirical["pedestal_run"],0,999999),"adc_pedestal_template.pedestal_run must be a run number");
        ensure(empirical["stream"].is_string()&&std::regex_match(string(empirical["stream"]),std::regex("rayraw[0-9]+")),"Invalid template pedestal stream");
        resolveOptional(empirical,"pedestal_root",parent);
        if(!empirical["fit_range"].is_null())numericBounds(empirical["fit_range"],"adc_pedestal_template.fit_range");
        ensure(empirical["fit_ranges"].is_object(),"adc_pedestal_template.fit_ranges must be an object");
        for(const auto& item:empirical["fit_ranges"].items()){
            ensure(std::regex_match(item.key(),std::regex("([0-9]|[12][0-9]|3[01])")),"Invalid ADC template channel");
            numericBounds(item.value(),"ADC template channel fit range");
        }
        c["pedestal_sum"]=validatePedestal(c.value("pedestal_sum",Json::object()));
        if(!c.contains("adc_signed_peaks"))c["adc_signed_peaks"]=Json::object();
        auto& signedPeaks=c["adc_signed_peaks"];
        defaults(signedPeaks,{{"pedestal_roots",Json::object()},{"model","landau"},{"fit_range",signedPeaks.value("landau_range",Json::array({50,600}))},{"arguments",Json::array({"--ch","1,2,5,6","--skip-empty"})}});
        ensure(signedPeaks["pedestal_roots"].is_object(),"adc_signed_peaks.pedestal_roots must map rayrawN to ROOT paths");
        const std::regex streamPattern("rayraw[0-9]+");
        for(auto& item:signedPeaks["pedestal_roots"].items()) {
            ensure(std::regex_match(item.key(),streamPattern)&&nonblank(item.value()),"Invalid fixed pedestal stream or ROOT path");
            fs::path ref=string(item.value());
            item.value()=resolved(ref.is_absolute()?ref:parent/ref).string();
        }
        ensure(model(signedPeaks["model"]),"Invalid adc_signed_peaks.model");
        if(signedPeaks.contains("fixed_gain")&&!signedPeaks["fixed_gain"].is_null())ensure(finite(signedPeaks["fixed_gain"])&&signedPeaks["fixed_gain"].get<double>()>0,"fixed_gain must be finite and positive");
        numericBounds(signedPeaks["fit_range"],"adc_signed_peaks.fit_range");
        if(signedPeaks["model"]=="gamma"||signedPeaks["model"]=="poisson_gamma")ensure(signedPeaks["fit_range"][0].get<double>()>=0,"Gamma fit range must start at or above zero");
        auto& pair=c["adc_pair_sums"];
        defaults(pair,{{"peak_model","poisson_gamma"},{"pairs",Json::array({Json::array({1,2}),Json::array({5,6})})},{"bin_width",2},{"arguments",Json::array({"--skip-empty"})}});
        ensure(model(pair["peak_model"]),"Invalid adc_pair_sums.peak_model");
        ensure(finite(pair["bin_width"])&&pair["bin_width"].get<double>()>0,"ADC pair bin_width must be positive");
        ensure(pair["pairs"].is_array()&&!pair["pairs"].empty(),"ADC pairs must be a nonempty list");
        std::set<std::string> pairIds;
        for(const auto& channels:pair["pairs"]) {
            ensure(channels.is_array()&&channels.size()==2&&integer(channels[0],0,31)&&integer(channels[1],0,31)&&channels[0]!=channels[1]&&pairIds.insert(channels.dump()).second,"ADC pairs require unique pairs of distinct channels");
        }
        for(const auto* key:{"hr_channel","lr_channel"})ensure(integer(c.at(key),0,31),std::string("analysis.")+key+" must be in 0..31");
        const auto requested=c.value("rayraw_streams",Json("all"));
        if(requested!="all"&&requested!="physics") {
            ensure(requested.is_array()&&!requested.empty(),"rayraw_streams must be all, physics, or a list of rayrawN");
            for(const auto& stream:requested)ensure(stream.is_string()&&std::regex_match(string(stream),streamPattern),"Invalid rayraw_streams entry");
        }
        if(!c.contains("pmt_qtc_qtc"))c["pmt_qtc_qtc"]={{"arguments",Json::array({"--window-ns",10,"--calibration-window-ns",1000,"--bin-width",2})}};
        for(const auto& name:diagnosticAnalyses()) {
            auto& section=c.at(name);
            ensure(section.is_object(),name+" must be an object");
            auto arguments=section.value("arguments",Json::array());
            ensure(arguments.is_array(),name+".arguments must be an array");
            for(const auto& arg:arguments)ensure(arg.is_string()||finite(arg),name+".arguments must contain strings or finite numbers");
        }
        for(const auto* name:{"channel_diff","rate_qtc"}) {
            const auto& boards=c[name].at("boards");
            ensure(boards.is_array()&&!boards.empty(),"Expected HR/LR boards");
            for(const auto& b:boards)ensure(b=="hr"||b=="lr","Invalid board");
        }
        auto& diff=c["channel_diff"];
        defaults(diff,{{"lr_offset_correction",false},{"lr_calibration_window_ns",1000}});
        ensure(diff["lr_offset_correction"].is_boolean()&&finite(diff["lr_calibration_window_ns"])&&diff["lr_calibration_window_ns"].get<double>()>=0&&diff["lr_calibration_window_ns"].get<double>()<=1e9,"Invalid LR offset settings");
        const auto& entries=c.at("waveforms").at("entries");
        ensure(entries.is_array()&&!entries.empty(),"waveforms.entries requires nonnegative entry numbers");
        for(const auto& entry:entries)ensure(integer(entry,0,std::numeric_limits<long long>::max()),"Invalid waveform entry");
        const auto& pulse=c.at("rayraw_pulse_height");
        const auto& modes=pulse.at("modes");
        ensure(modes.is_array()&&!modes.empty(),"Missing pulse-height modes");
        for(const auto& mode:modes)ensure(mode.is_string()&&has({"all","matched","both","mcppmt"},string(mode)),"Invalid pulse-height mode");
        for(const auto* key:{"window_ns","coincidence_ns"})ensure(integer(pulse.at(key),0,1000000000),"Invalid pulse-height timing window");
        return c;
    }
    Json loadFramework(const fs::path& path) {
        Json c=readJson(path);
        auto& physics=c.at("physics");
        defaults(physics,{{"mcppmt_veto_ns",100}});
        for(const auto* key:{"coincidence_ns","hr_sync_ns","hr_calibration_ns","rayraw_lookback_ns","l0_match_window_ns","mcppmt_veto_ns"})ensure(integer(physics.at(key),0,1000000000),std::string("physics.")+key+" must be a nonnegative integer in ns");
        ensure(integer(c.at("efficiency").at("adc_lookback_ns"),0,1000000000),"Invalid efficiency ADC lookback");
        if (physics.contains("jet_matching_config")) {
            ensure(physics["jet_matching_config"].is_string()&&!string(physics["jet_matching_config"]).empty(),"Invalid physics.jet_matching_config");
            ensure(physics.value("event_selection",Json("mcppmt_unique"))=="mcppmt_unique","Jet matching requires mcppmt_unique");
        }
        const auto mode=physics.value("event_selection",Json("mcppmt_unique"));
        ensure(mode=="mcppmt_unique"||mode=="coincidence_span","Invalid physics.event_selection");
        for(const auto* key:{"adc_sample_rate_mhz","adc_timestamp_offset_ns"})ensure(finite(physics.at(key)),std::string("physics.")+key+" must be finite");
        ensure(physics["adc_sample_rate_mhz"].get<double>()>0&&physics["adc_sample_rate_mhz"].get<double>()<=10000,"Invalid ADC sampling rate");
        ensure(std::abs(physics["adc_timestamp_offset_ns"].get<double>())<=1e9,"ADC timestamp offset exceeds supported range");
        const auto& cuts=c["efficiency"].at("adc_thresholds");
        ensure(cuts.is_array()&&cuts.size()==4,"ADC thresholds require four values");
        for(const auto& value:cuts)ensure(integer(value,0,32768),"Invalid ADC threshold");
        ensure(physics.at("rayraw_stream").is_string()&&std::regex_match(string(physics["rayraw_stream"]),std::regex("default|rayraw[0-9]+")),"Invalid physics.rayraw_stream");
        const auto& tof=c.at("tof");
        ensure(tof.at("start").is_array()&&tof.at("stop").is_array()&&tof["start"].size()==2&&tof["stop"].size()>=1&&tof["stop"].size()<=2,"TOF requires two start signals and one or two stop signals");
        for(const auto* side:{"start","stop"})for(const auto& value:tof[side])ensure(value.is_string()&&std::regex_match(string(value),std::regex("(adc|qtc):[0-9]+")),"TOF signals must use adc:CH or qtc:CH");
        c["tof_pairs"]=normalizeTofPairs(c.value("tof_pairs",Json()));
        return c;
    }
    Words adcWindowOptions(const Json& c) {
        if(!c.contains("adc_sample_window_ns")||c["adc_sample_window_ns"].is_null())return {};
        const auto& w=c["adc_sample_window_ns"];
        return {"--adc-window-start-ns",text(w[0]),"--adc-window-end-ns",text(w[1]),"--adc-sample-rate-mhz",text(c.value("adc_sample_rate_mhz",Json(75)))};
    }
    Words detectorPanelOptions(const Json& c) {
        const auto& a=c["tof_axis"];
        const auto& f=c["fit"];
        Words v{"--tof-min",text(a["min"]),"--tof-max",text(a["max"]),"--y-bins",text(a["bins"]),"--x-bins",text(c["qtc_bins"]),"--fit-min-entries",text(f["min_bin_entries"]),"--fit-min-points",text(f["min_points"]),"--fit-pedestal",text(f["pedestal_ns"])};
        if(!f["enabled"].get<bool>())v.push_back("--fit-disabled");
        if(f["fix_pedestal"].get<bool>())v.push_back("--fit-fixed-pedestal");
        for(const auto& item:std::vector<std::pair<std::string,std::string>>{{"range_ns","--fit-"},{"pedestal_limits_ns","--fit-pedestal-"}})for(unsigned b=0;b<2;++b)if(!f[item.first][b].is_null())append(v,{item.second+(b?"max":"min"),text(f[item.first][b])});
        return v;
    }
}
