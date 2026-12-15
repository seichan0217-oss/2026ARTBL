#include "Driver.h"
#include <regex>
namespace artbl::cli {
    Job adcSignedJob(const Json& c,const std::string& tag,const fs::path& output,const std::string& overrideModel,const std::string& suffix,const fs::path& target,const std::string& run,bool physics) {
        const auto& s=c["adc_signed_peaks"];
        const auto base=output/"diagnostics"/tag;
        const auto kind=overrideModel.empty()?string(s["model"]):overrideModel;
        std::string directory="adc_signed_peaks"+(kind=="landau"?std::string():"_"+kind);
        const auto fixed=s.value("fixed_gain",Json());
        if(!fixed.is_null()&&kind=="poisson_gaussian")directory+=fixed.get<double>()==1?"_unscaled":"_fixed_gain";
        const auto reference=s.value("pedestal_roots",Json::object()).value(tag,Json());
        ensure(!physics||!reference.is_null(),"Physical ADC signed peaks need adc_signed_peaks.pedestal_roots for "+tag);
        ensure(reference.is_null()||!target.empty(),"fixed pedestal ROOT requires the target run's decoded RAYRAW input");
        Words args{reference.is_null()?(base/"pedestal_sum/pedestal_sum.root").string():string(reference),((physics?output:base)/directory).string(),
        "--fit-min",text(s["fit_range"][0]),"--fit-max",text(s["fit_range"][1]),"--model",kind};
        append(args,words(s["arguments"]));
        if(!reference.is_null()) {
            append(args,{physics?"--target-events":"--target-rayraw",target.string(),"--target-run",std::to_string(std::stoi(run)),"--points",text(c["pedestal_sum"]["points"])});
            append(args,adcWindowOptions(c));
            if(physics)append(args,{"--rayraw-stream",tag});
        }
        if(!fixed.is_null()&&kind=="poisson_gaussian")append(args,{"--fixed-gain",text(fixed)});
        return {"adc_signed_peaks_"+(physics?std::string("physics"):tag)+suffix,"analyze_adc_signed_peaks",args};
    }
    Job adcPairJob(const Json& c,const std::string& tag,const fs::path& output) {
        const auto& s=c["adc_pair_sums"];
        const auto base=output/"diagnostics"/tag;
        const auto kind=string(s["peak_model"]);
        const auto stem="adc_signed_peaks"+(kind=="landau"?std::string():"_"+kind);
        Words args{(base/"pedestal_sum/pedestal_sum.root").string(),(base/stem/(stem+".tsv")).string(),(base/("adc_pair_sums_"+kind)).string(),"--bin-width",text(s["bin_width"])};
        if(!s.value("fixed_scales",Json()).is_null()) {
            args[1]="-";
            args[2]=(base/"adc_pair_sums_fixed").string();
            append(args,{"--fixed-scales",string(s["fixed_scales"])});
        }
        for(const auto& pair:s["pairs"])append(args,{"--pair",text(pair[0])+","+text(pair[1])});
        append(args,words(s["arguments"]));
        return {"adc_pair_sums_"+tag,"analyze_adc_pair_sums",args};
    }
    static int streamNumber(const std::string& name) {
        return std::stoi(name.substr(6));
    }
    std::vector<Job> savedAdcPlan(const Json& c,const fs::path& output,const std::string& physics,const std::string& analysis) {
        Words available;
        const auto directory=output/"diagnostics";
        if(fs::is_directory(directory))for(const auto& item:fs::directory_iterator(directory)) {
            const auto tag=item.path().filename().string();
            if(std::regex_match(tag,std::regex("rayraw[0-9]+"))&&fs::is_regular_file(item.path()/"pedestal_sum/pedestal_sum.root"))available.push_back(tag);
        }
        std::sort(available.begin(),available.end(),[](const auto& a,const auto& b) {
            return streamNumber(a)<streamNumber(b);
        });
        const auto requested=c.value("rayraw_streams",Json("all"));
        Words tags;
        if(requested=="all")tags=available;
        else if(requested=="physics") {
            if(physics=="default") {
                if(!available.empty())tags={available.front()};
            } else tags={physics};
        } else tags=unique(words(requested));
        ensure(!tags.empty(),analysis+" needs saved diagnostics/rayrawN/pedestal_sum/pedestal_sum.root; run pedestal_sum first");
        std::vector<Job> result;
        for(const auto& tag:tags) {
            ensure(has(available,tag),"Missing saved pedestal_sum ROOT for "+tag);
            result.push_back(analysis=="adc_signed_peaks"?adcSignedJob(c,tag,output):adcPairJob(c,tag,output));
        }
        return result;
    }
    static std::string streamName(const fs::path& path) {
        const auto name=path.filename().string();
        return name.substr(0,name.find("_run"));
    }
    std::vector<fs::path> selectRayrawStreams(const Json& c,const fs::path& physicsRayraw,std::vector<fs::path> streams) {
        const auto requested=c.value("rayraw_streams",Json("all"));
        if(requested=="physics")streams={physicsRayraw};
        else if(requested!="all") {
            std::map<std::string,fs::path> available;
            for(const auto& path:streams)available[streamName(path)]=path;
            streams.clear();
            for(const auto& tag:unique(words(requested))) {
                ensure(available.count(tag),"Requested RAYRAW stream not available: "+tag);
                streams.push_back(available.at(tag));
            }
        }
        return streams;
    }
    std::vector<Job> diagnosticPlan(const Words& selected,const Json& c,const std::string& rid,const fs::path& amaneq,const fs::path& physicsRayraw,std::vector<fs::path> streams,const fs::path& runOutput) {
        const auto output=runOutput/"diagnostics";
        const Words timing{"--hr",text(c["hr_channel"]),"--lr",text(c["lr_channel"])};
        streams=selectRayrawStreams(c,physicsRayraw,std::move(streams));
        std::vector<Job> result;
        const auto arguments=[&](const std::string& name) {
            return words(c[name].value("arguments",Json::array()));
        };
        const auto add=[&](const std::string& label,const std::string& binary,Words values,const std::string& name="") {
            if(!name.empty())append(values,arguments(name));
            result.push_back({label,binary,std::move(values)});
        };
        const auto adcWindow=adcWindowOptions(c);
        for(const auto& name:Words{"channel_diff","rate_qtc"})if(has(selected,name))for(const auto& board:unique(words(c[name]["boards"]))) {
            Words values{amaneq.string(),(output/board/name).string(),"--tdc",board};
            if(name=="channel_diff")append(values,{"--ref-ch",text(c[board=="hr"?"hr_channel":"lr_channel"]),"--rayraw-root",physicsRayraw.string()});
            if(name=="channel_diff"&&board=="hr"&&c[name]["lr_offset_correction"].get<bool>())append(values,{"--lr-offset-correction","--lr-calibration-window-ns",text(c[name]["lr_calibration_window_ns"])});
            add(name+"_"+board,name=="channel_diff"?"plot_ch_diff":"plot_rate_qtc",values,name);
        }
        if(has(selected,"pmt_qtc_qtc"))add("pmt_qtc_qtc","plot_pmt_qtc_qtc",{amaneq.string(),(output/"pmt_qtc_qtc").string()},"pmt_qtc_qtc");
        if(has(selected,"interhit_time"))add("interhit_time","plot_interhit_time",{amaneq.string(),(output/"interhit_time").string()},"interhit_time");
        for(const auto& name:Words{"lr_lookback","legacy_efficiency"})if(has(selected,name)) {
            Words values{amaneq.string(),(output/name).string()};
            append(values,arguments(name));
            for(const auto& path:streams)append(values,{"--rayraw-root",path.string()});
            add(name,name=="lr_lookback"?"plot_lr_lookback":"plot_channel_efficiency",values);
        }
        const auto& extra=c["detector_correlations"];
        Words detectorOptions;
        if(extra["enabled"].get<bool>())detectorOptions={"--detector-pairs","--qtc-scales",string(extra["qtc_scales"])};
        if(has(selected,"tof_qtc")) {
            add("tof_qtc","plot_tof_qtc",{amaneq.string(),(output/"tof_qtc").string()},"tof_qtc");
            if(!detectorOptions.empty()) {
                Words values{amaneq.string(),(output/"tof_qtc/detector_pairs").string()};
                append(values,arguments("tof_qtc"));
                append(values,detectorOptions);
                append(values,detectorPanelOptions(extra));
                add("tof_qtc_detectors","plot_tof_qtc",values);
            }
        }
        for(const auto& rayraw:streams) {
            const auto tag=streamName(rayraw);
            const auto base=output/tag;
            for(const auto& name:Words{"timestamps","compare","timestamp_diff","matched_waveforms"})if(has(selected,name)) {
                Words values=name=="timestamps"?Words{amaneq.string(),(base/name).string(),"--rayraw-root",rayraw.string()}:Words{amaneq.string(),rayraw.string(),(base/name).string()};
                append(values,timing);
                const std::map<std::string,std::string> binary{{"timestamps","export_timestamps"},{"compare","compare_timestamps"},{"timestamp_diff","plot_timestamp_diff"},{"matched_waveforms","extract_matched_waveforms"}};
                add(name+"_"+tag,binary.at(name),values,name);
            }
            if(has(selected,"pedestal")) {
                const auto source=base/"pedestal_input";
                Words values{amaneq.string(),rayraw.string(),source.string()};
                append(values,adcWindow);
                append(values,{"--mode","all","--bins","1024"});
                add("pedestal_input_"+tag,"plot_rayraw_pulse_height",values);
                add("pedestal_"+tag,"fit_rayraw_pedestal",{std::to_string(std::stoi(rid)),"--input-root",(source/"pulse_height_all.root").string(),"--output-dir",(base/"pedestal").string()},"pedestal");
            }
            if(has(selected,"pedestal_sum")) {
                const auto& s=c["pedestal_sum"];
                const auto referenceRun=s["reference_run"];
                auto reference=rayraw;
                if(!referenceRun.is_null()&&referenceRun.get<int>()!=std::stoi(rid)) {
                    const auto directory=s["reference_decoded_dir"].is_null()?rayraw.parent_path().parent_path():fs::path(string(s["reference_decoded_dir"]));
                    const auto referenceId=runId(referenceRun.get<int>());
                    reference=directory/referenceId/(tag+"_run"+referenceId+".tree.root");
                }
                const auto slices=s.value("time_slices",1);
                ensure(slices==1||reference==rayraw,"Time-sliced pedestal_sum needs the pedestal run itself; clear reference_run");
                const auto directory=slices==1?std::string("pedestal_sum"):"pedestal_sum_time_slices_"+std::to_string(slices);
                Words values{reference.string(),rayraw.string(),(base/directory).string(),"--points",text(s["points"]),"--pedestal-run",referenceRun.is_null()?std::to_string(std::stoi(rid)):text(referenceRun),"--target-run",std::to_string(std::stoi(rid))};
                append(values,adcWindow);
                if(slices>1)append(values,{"--time-slices",std::to_string(slices)});
                add("pedestal_sum_"+tag,"analyze_pedestal_sum",values,"pedestal_sum");
            }
            const auto& references=c["adc_signed_peaks"]["pedestal_roots"];
            if(has(selected,"adc_signed_peaks")&&(references.empty()||references.contains(tag)))result.push_back(adcSignedJob(c,tag,runOutput,"","",rayraw,rid));
            if(has(selected,"adc_pair_sums")) {
                const auto kind=string(c["adc_pair_sums"]["peak_model"]);
                if(c["adc_pair_sums"]["fixed_scales"].is_null()&&(has(selected,"pedestal_sum")||has(selected,"adc_signed_peaks"))&&!(has(selected,"adc_signed_peaks")&&c["adc_signed_peaks"]["model"]==kind))result.push_back(adcSignedJob(c,tag,runOutput,kind,"_for_pair_sums",rayraw,rid));
                result.push_back(adcPairJob(c,tag,runOutput));
            }
            if(has(selected,"rayraw_pulse_height"))for(const auto& mode:unique(words(c["rayraw_pulse_height"]["modes"]))) {
                Words values{amaneq.string(),rayraw.string(),(base/"pulse_height"/mode).string(),"--mode",mode};
                if(mode=="both"||mode=="matched")append(values,timing);
                if(mode!="all")append(values,{"--window-ns",text(c["rayraw_pulse_height"]["window_ns"])});
                if(mode=="mcppmt")append(values,{"--coincidence-window-ns",text(c["rayraw_pulse_height"]["coincidence_ns"])});
                append(values,adcWindow);
                add("pulse_height_"+tag+"_"+mode,"plot_rayraw_pulse_height",values,"rayraw_pulse_height");
            }
            if(has(selected,"waveforms"))for(const auto& entry:unique(words(c["waveforms"]["entries"])))add("waveforms_"+tag+"_"+entry,"export_rayraw_waveforms",{rayraw.string(),entry,(base/("waveforms_entry"+entry)).string()},"waveforms");
            for(const auto& name:Words{"tof_adc","adc_qtc"})if(has(selected,name)) {
                Words values{amaneq.string(),rayraw.string(),(base/name).string()};
                append(values,adcWindow);
                add(name+"_"+tag,"plot_"+name,values,name);
                if(!detectorOptions.empty()) {
                    values={amaneq.string(),rayraw.string(),(base/name/"detector_pairs").string()};
                    append(values,adcWindow);
                    append(values,arguments(name));
                    append(values,detectorOptions);
                    add(name+"_detectors_"+tag,"plot_"+name,values);
                }
            }
        }
        return result;
    }
}
