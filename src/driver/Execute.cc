#include "Driver.h"
#include <chrono>
#include <ctime>
#include <iostream>
#include <unistd.h>
namespace artbl::cli {
    static fs::path logDirectory(const fs::path& output) {
        const auto now=std::chrono::system_clock::to_time_t(std::chrono::system_clock::now())+9*3600;
        std::tm time{};
        gmtime_r(&now,&time);
        char prefix[32];
        std::strftime(prefix,sizeof(prefix),"%Y%m%d_%H%M%S.",&time);
        std::string pattern=(output/(std::string(prefix)+"XXXXXX")).string();
        ensure(mkdtemp(pattern.data()),"Cannot create log directory");
        return pattern;
    }
    void execute(const Args& a,const Json& c,const fs::path& project,const fs::path& output) {
        const auto log=a.dryRun?fs::path():logDirectory(output);
        const auto rid=runId(*a.run);
        std::cout<<"Input: "<<(a.fromEvents?"physical events":"unselected decoded data")<<std::endl;
        std::cout<<"Run "<<rid<<"; logs: "<<(log.empty()?"None":log.string())<<std::endl;
        if(!log.empty()) {
            writeJson(log/"configuration.json",c);
            writeJson(log/"analysis_configuration.json",a.analysisSettings);
            writeJson(log/"analysis_input.json",{{"mode",a.fromEvents?"physics":"rayraw"},{"from_events",a.fromEvents},{"analyses",analysesForMode(a.analysis,a.fromEvents)}});
        }
        Json records=Json::array();
        std::set<std::string> labels;
        const auto step=[&](Job job) {
            ensure(labels.insert(job.label).second,"Duplicate analysis job label: "+job.label);
            Words command{(project/"build"/job.binary).string()};
            append(command,job.arguments);
            if(job.binary!="decode_raw"&&job.binary!="build_events")append(command,histogramOutputArguments(a.analysisSettings["histogram_output"]));
            if(a.dryRun) {
                std::cout<<commandText(command)<<std::endl;
                return;
            }
            const auto path=log/(job.label+".log");
            std::cout<<"  "<<job.label<<std::endl;
            writeText(path,Json(command).dump()+"\n");
            const int status=launch(command,path);
            records.push_back({{"job",job.label},{"command",command},{"exit_code",status},{"log",path.string()}});
            writeJson(log/"jobs.json",records);
            ensure(status==0,job.binary+" exited "+std::to_string(status)+"; see "+path.string());
        };
        const auto add=[&](const std::string& binary,Words values,const std::string& label="") {
            step({label.empty()?binary:label,binary,std::move(values)});
        };
        const auto& physics=c["physics"];
        const auto& efficiency=c["efficiency"];
        const auto& settings=a.analysisSettings;
        const auto physicsOutput=output/"events/physics";
        auto selected=analysesForMode(a.analysis,a.fromEvents);
        const bool physicalSigned=has(selected,"adc_signed_peaks")&&a.adcPeakSource=="physics";
        const bool physicalPmt=has(selected,"pmt_qtc_qtc")&&a.fromEvents;
        Words diagnostics;
        for(const auto& name:selected)if(has(diagnosticAnalyses(),name)&&!(name=="adc_signed_peaks"&&physicalSigned)&&!(name=="pmt_qtc_qtc"&&physicalPmt))diagnostics.push_back(name);
        const bool rayrawAdc=has(selected,"adc_time")&&a.adcTimeSource=="rayraw";
        const bool rayrawBaseline=has(selected,"adc_baseline")&&a.adcBaselineSource=="rayraw";
        const bool needsEvents=physicalSigned||physicalPmt||std::any_of(selected.begin(),selected.end(),[&](const auto& name) {
            return has(coreAnalyses(),name)&&name!="adc_baseline_gaussian"&&name!="adc_pedestal_subtract"&&name!="adc_pedestal_template"&&name!="adc_baseline_pair_sums"&&name!="adc_threshold_efficiency"&&!(name=="adc_time"&&rayrawAdc)&&!(name=="adc_baseline"&&rayrawBaseline);
        });
        fs::path amaneq,rayraw;
        std::vector<fs::path> streams;
        const auto fitBaselines=[&]() {
            std::vector<fs::path> inputs;
            if(a.adcBaselineSource=="physics")inputs={output/"adc_baseline/adc_baseline.root"};
            else {
                const auto requested=settings.value("rayraw_streams",Json("all"));Words tags;
                if(has(selected,"adc_baseline")){
                    for(const auto& path:selectRayrawStreams(settings,rayraw,streams)){
                        const auto filename=path.filename().string();tags.push_back(filename.substr(0,filename.find("_run")));
                    }
                }else if(requested=="all"){
                    const auto base=output/"diagnostics";
                    if(fs::is_directory(base))for(const auto& item:fs::directory_iterator(base)){
                        const auto tag=item.path().filename().string();
                        if(tag.rfind("rayraw",0)==0&&tag.size()>6&&tag.find_first_not_of("0123456789",6)==std::string::npos&&fs::is_regular_file(item.path()/"adc_baseline/adc_baseline.root"))tags.push_back(tag);
                    }
                    std::sort(tags.begin(),tags.end(),[](const auto& x,const auto& y){return std::stoi(x.substr(6))<std::stoi(y.substr(6));});
                }else if(requested=="physics")tags={physics["rayraw_stream"]=="default"?"rayraw0":string(physics["rayraw_stream"])};
                else tags=unique(words(requested));
                for(const auto& tag:tags)inputs.push_back(output/"diagnostics"/tag/"adc_baseline/adc_baseline.root");
            }
            ensure(!inputs.empty(),"No saved adc_baseline ROOT; run --analysis adc_baseline first");
            if(!a.dryRun||!has(selected,"adc_baseline"))for(const auto& path:inputs)requireFile(path);
            const auto& cfg=settings["adc_baseline"];
            for(const auto& path:inputs){
                Words args{path.string(),(path.parent_path().parent_path()/"adc_baseline_gaussian").string()};
                if(!cfg["gaussian_fit_range"].is_null())append(args,{"--fit-min",text(cfg["gaussian_fit_range"][0]),"--fit-max",text(cfg["gaussian_fit_range"][1])});
                for(const auto& item:cfg["gaussian_fit_ranges"].items())append(args,{"--range",item.key(),text(item.value()[0]),text(item.value()[1])});
                requireFile(project/"build/fit_adc_baseline");
                add("fit_adc_baseline",args,"adc_baseline_gaussian_"+path.parent_path().parent_path().filename().string());
            }
        };
        if(selected==Words{"adc_baseline_gaussian"}){
            fitBaselines();std::cout<<"Results: "<<output.string()<<std::endl;return;
        }
        const auto subtractPedestal=[&]() {
            const auto& cfg=settings["adc_pedestal_subtract"];
            const auto tag=string(cfg["stream"]);
            const auto calibration=cfg["pedestal_root"].is_null()?output.parent_path()/runId(cfg["pedestal_run"].get<int>())/"diagnostics"/tag/"adc_baseline_gaussian/adc_baseline_gaussian.root":fs::path(string(cfg["pedestal_root"]));
            const auto raw=output/"diagnostics"/tag/"adc_baseline/adc_baseline.root";
            const auto target=output/"adc_baseline/adc_baseline.root";
            if(!a.dryRun)for(const auto& input:{calibration,raw,target})requireFile(input);
            Words args{calibration.string(),raw.string(),target.string(),(output/"adc_pedestal_subtract").string()};
            if(!cfg["fit_range"].is_null())append(args,{"--fit-range",text(cfg["fit_range"][0]),text(cfg["fit_range"][1])});
            for(const auto& item:cfg["fit_ranges"].items())append(args,{"--range",item.key(),text(item.value()[0]),text(item.value()[1])});
            requireFile(project/"build/subtract_adc_pedestal");add("subtract_adc_pedestal",args);
        };
        if(selected==Words{"adc_pedestal_subtract"}){
            subtractPedestal();std::cout<<"Results: "<<output.string()<<std::endl;return;
        }
        const auto subtractTemplate=[&]() {
            const auto& cfg=settings["adc_pedestal_template"];const auto tag=string(cfg["stream"]);
            const auto reference=cfg["pedestal_root"].is_null()?output.parent_path()/runId(cfg["pedestal_run"].get<int>())/"diagnostics"/tag/"adc_baseline/adc_baseline.root":fs::path(string(cfg["pedestal_root"]));
            const auto raw=output/"diagnostics"/tag/"adc_baseline/adc_baseline.root",target=output/"adc_baseline/adc_baseline.root";
            if(!a.dryRun)for(const auto& path:{reference,raw,target})requireFile(path);
            Words args{reference.string(),raw.string(),target.string(),(output/"adc_pedestal_template").string()};
            if(!cfg["fit_range"].is_null())append(args,{"--fit-range",text(cfg["fit_range"][0]),text(cfg["fit_range"][1])});
            for(const auto& item:cfg["fit_ranges"].items())append(args,{"--range",item.key(),text(item.value()[0]),text(item.value()[1])});
            requireFile(project/"build/subtract_adc_template");add("subtract_adc_template",args);
        };
        if(selected==Words{"adc_pedestal_template"}){subtractTemplate();std::cout<<"Results: "<<output.string()<<std::endl;return;}
        const auto baselinePairSums=[&](){
            const auto& cfg=settings["adc_baseline_pair_sums"];const auto tag=string(cfg["stream"]);
            const auto input=[&](const char* key,const fs::path& fallback){return cfg[key].is_null()?fallback:fs::path(string(cfg[key]));};
            const auto pedestal=input("pedestal_root",output.parent_path()/runId(cfg["pedestal_run"].get<int>())/"diagnostics"/tag/"adc_baseline/adc_baseline.root");
            const auto calibration=input("calibration_root",output.parent_path()/runId(cfg["scale_run"].get<int>())/"adc_baseline/adc_baseline.root");
            const auto target=input("beam_root",output/"adc_baseline/adc_baseline.root"),raw=input("unselected_root",output/"diagnostics"/tag/"adc_baseline/adc_baseline.root");
            if(!a.dryRun)for(const auto& path:{pedestal,calibration,target,raw})requireFile(path);
            Words args{pedestal.string(),calibration.string(),target.string(),raw.string(),(output/"adc_baseline_pair_sums").string(),"--bin-width",text(cfg["bin_width"]),"--signal-fit-range",text(cfg["signal_fit_range"][0]),text(cfg["signal_fit_range"][1])};
            if(!cfg["plots"].get<bool>())args.push_back("--no-plots");
            if(!cfg["fixed_calibration_root"].is_null()){requireFile(string(cfg["fixed_calibration_root"]));append(args,{"--fixed-calibration",string(cfg["fixed_calibration_root"])});}
            for(const auto& pair:cfg["pairs"])append(args,{"--pair",text(pair[0]),text(pair[1])});
            for(const auto& item:cfg["signal_fit_ranges"].items())append(args,{"--signal-range",item.key(),text(item.value()[0]),text(item.value()[1])});
            if(!cfg["normalization_fit_range"].is_null())append(args,{"--normalization-fit-range",text(cfg["normalization_fit_range"][0]),text(cfg["normalization_fit_range"][1])});
            for(const auto& item:cfg["normalization_fit_ranges"].items()){const auto comma=item.key().find(',');append(args,{"--normalization-range",item.key().substr(0,comma),item.key().substr(comma+1),text(item.value()[0]),text(item.value()[1])});}
            requireFile(project/"build/analyze_adc_baseline_pairs");add("analyze_adc_baseline_pairs",args);
        };
        if(selected==Words{"adc_baseline_pair_sums"}){baselinePairSums();std::cout<<"Results: "<<output.string()<<std::endl;return;}
        const auto thresholdEfficiency=[&](){
            const auto& cfg=settings["adc_threshold_efficiency"];
            ensure(!cfg["reference_root"].is_null(),"adc_threshold_efficiency.reference_root must point to a fixed calibration pair ROOT (saved P/C and pedestal samples)");
            const auto reference=fs::path(string(cfg["reference_root"]));
            const auto target=cfg["beam_root"].is_null()?output/"adc_baseline/adc_baseline.root":fs::path(string(cfg["beam_root"]));
            if(!a.dryRun){requireFile(reference);requireFile(target);}
            Words args{reference.string(),target.string(),(output/"adc_threshold_efficiency").string(),"--quantile",text(cfg["quantile"]),"--pedestal-bin-width",text(cfg["pedestal_bin_width"]),"--bin-width",text(cfg["bin_width"])};
            if(!cfg["plots"].get<bool>())args.push_back("--no-plots");
            requireFile(project/"build/analyze_adc_threshold_efficiency");add("analyze_adc_threshold_efficiency",args);
        };
        if(selected==Words{"adc_threshold_efficiency"}){thresholdEfficiency();std::cout<<"Results: "<<output.string()<<std::endl;return;}
        const auto references=settings["adc_signed_peaks"]["pedestal_roots"];
        if(physicalSigned) {
            const auto tag=physics["rayraw_stream"]=="default"?"rayraw0":string(physics["rayraw_stream"]);
            ensure(references.contains(tag),"No fixed pedestal ROOT configured for physics stream "+tag);
            requireFile(string(references[tag]));
        }
        if(!physicalSigned&&selected==Words{"adc_signed_peaks"}&&!references.empty()) {
            const auto requested=settings.value("rayraw_streams",Json("all"));
            Words tags;
            if(requested=="all") {
                for(const auto& item:references.items())tags.push_back(item.key());
                std::sort(tags.begin(),tags.end(),[](const auto& x,const auto& y) {
                    return std::stoi(x.substr(6))<std::stoi(y.substr(6));
                });
            }
            else if(requested=="physics")tags={physics["rayraw_stream"]=="default"?"rayraw0":string(physics["rayraw_stream"])};
            else tags=unique(words(requested));
            ensure(!tags.empty(),"No fixed pedestal ROOT configured");
            for(const auto& tag:tags)ensure(references.contains(tag),"No fixed pedestal ROOT configured for "+tag);
            const auto manifest=output/"inputs.json";
            fs::path directory;
            if(!a.decoded.empty())directory=resolved(a.decoded)/rid;
            else if(fs::is_regular_file(manifest)&&a.raw.empty())directory=string(readJson(manifest).at("decoded_directory"));
            else directory=project/"output/decoded"/rid;
            bool missing=false;
            for(const auto& tag:tags)missing|=!fs::is_regular_file(directory/(tag+"_run"+rid+".tree.root"));
            if(!a.raw.empty()||missing) {
                ensure(a.decoded.empty()&&!a.fromEvents,"Fixed pedestal analysis needs this run's decoded RAYRAW files; specify --decoded-dir");
                add("decode_raw",{std::to_string(*a.run),"--raw-dir",resolved(a.raw.empty()?fs::path(string(c["raw_dir"])):a.raw).string(),"--output-dir",(project/"output/decoded").string(),"--require-rayraw"});
                directory=project/"output/decoded"/rid;
            }
            for(const auto& tag:tags) {
                requireFile(string(references[tag]));
                const auto target=directory/(tag+"_run"+rid+".tree.root");
                if(!a.dryRun)requireFile(target);
                const auto job=adcSignedJob(settings,tag,output,"","",target,rid);
                requireFile(project/"build"/job.binary);
                step(job);
            }
            if(!a.dryRun)writeJson(output/"inputs.json",{{"decoded_directory",directory.string()}});
            std::cout<<"Results: "<<output.string()<<std::endl;
            return;
        }
        const Words savedNames{"adc_signed_peaks","adc_pair_sums"};
        if(!physicalSigned&&!selected.empty()&&std::all_of(selected.begin(),selected.end(),[&](const auto& name) {
            return has(savedNames,name);
        })) {
            for(const auto& name:selected)for(const auto& job:savedAdcPlan(settings,output,string(physics["rayraw_stream"]),name)) {
                requireFile(project/"build"/job.binary);
                step(job);
            }
            std::cout<<"Results: "<<output.string()<<std::endl;
            return;
        }
        const Words rayrawNames{"pedestal_sum","adc_signed_peaks","adc_pair_sums"};
        const bool rayrawOnly=!needsEvents&&!selected.empty()&&std::all_of(selected.begin(),selected.end(),[&](const auto& name) {
            return has(rayrawNames,name)||name=="adc_baseline_gaussian"||(name=="adc_time"&&rayrawAdc)||(name=="adc_baseline"&&rayrawBaseline);
        });
        const auto readInputs=[&](const fs::path& directory) {
            const auto inputs=inputFiles(directory,rid,!rayrawOnly);
            amaneq=inputs.amaneq;
            streams=inputs.streams;
            rayraw=physics["rayraw_stream"]=="default"?inputs.standard:directory/(string(physics["rayraw_stream"])+"_run"+rid+".tree.root");
            requireFile(rayraw);
        };
        if(!a.fromEvents) {
            fs::path directory;
            if(!a.decoded.empty())directory=resolved(a.decoded)/rid;
            else {
                const auto raw=resolved(a.raw.empty()?fs::path(string(c["raw_dir"])):a.raw);
                requireFile(raw/("run"+rid+".dat"));
                const auto destination=project/"output/decoded";
                add("decode_raw",{std::to_string(*a.run),"--raw-dir",raw.string(),"--output-dir",destination.string(),"--require-rayraw"});
                directory=destination/rid;
            }
            readInputs(directory);
            if(!a.dryRun)writeJson(output/"inputs.json",{{"decoded_directory",directory.string()}});
            ensure(!needsEvents,"Internal routing error: unselected mode must not build physics events");
        }
        if((!diagnostics.empty()||rayrawAdc||rayrawBaseline)&&rayraw.empty()) {
            fs::path directory;
            if(!a.decoded.empty())directory=resolved(a.decoded)/rid;
            else {
                const auto manifest=output/"inputs.json";
                ensure(fs::is_regular_file(manifest),"Diagnostics with --from-events need --decoded-dir or a saved inputs.json");
                directory=string(readJson(manifest).at("decoded_directory"));
            }
            readInputs(directory);
        }
        const auto events=physicsOutput/"events.root";
        if(needsEvents)ensure(fs::is_regular_file(events),"Saved physical events not found: "+events.string()+". Build them explicitly with ./build/build_events RUN (using the same --output-dir), then rerun with --from-events; no automatic event building or raw fallback is performed.");
        const auto plan=diagnostics.empty()?std::vector<Job>{}:diagnosticPlan(diagnostics,settings,rid,amaneq,rayraw,streams,output);
        for(const auto& job:plan)requireFile(project/"build"/job.binary);
        if(has(selected,"tof")) {
            Words values{events.string(),(output/"tof").string()};
            append(values,words(c["tof"]["start"]));
            append(values,words(c["tof"]["stop"]));
            append(values,adcWindowOptions(settings));
            add("analyze_tof",values);
        }
        if(has(selected,"tof_pairs")) {
            const auto table=(log.empty()?output/"RUN_LOG":log)/"tof_pairs.tsv";
            const auto fit=table.parent_path()/"tof_fits.tsv";
            if(!log.empty()) {
                writeText(table,tofPairTable(c["tof_pairs"]));
                writeText(fit,tofFitTable(c["tof_pairs"]));
            }
            Words values{events.string(),(output/"tof_pairs").string(),table.string(),"--fit-config",fit.string()};
            if(!c["tof_pairs"]["regions"].empty()) {
                const auto regions=table.parent_path()/"tof_regions.tsv";
                if(!log.empty())writeText(regions,tofRegionTable(c["tof_pairs"]));
                append(values,{"--regions-config",regions.string()});
            }
            append(values,tofPairOptions(c["tof_pairs"]));
            add("analyze_tof_pairs",values);
        }
        const auto ranges=[&](Words& values) {
            for(const auto& range:a.qtcRanges) {
                values.push_back("--range");
                append(values,range);
            }
        };
        if(has(selected,"qtc_landau")) {
            Words values{events.string(),(output/(a.qtcModel=="landau"?"qtc_landau":"qtc_poisson_landau")).string(),"--bin-width",text(a.qtcBinWidth),"--model",a.qtcModel};
            ranges(values);
            add("analyze_qtc_landau",values);
        }
        if(has(selected,"qtc_pair_sums")) {
            const auto fixed=settings["qtc_pair_sums"].value("fixed_scales",Json());
            if(!fixed.is_null()) {
                requireFile(string(fixed));
                add("analyze_qtc_pair_sums",{events.string(),"-",(output/"qtc_pair_sums").string(),"--bin-width",text(a.qtcBinWidth),"--fixed-scales",string(fixed)});
            }
            else {
                const auto calibration=output/"qtc_landau/qtc_landau.root";
                const bool landauJustRun=has(selected,"qtc_landau")&&a.qtcModel=="landau";
                if(!landauJustRun&&(!fs::is_regular_file(calibration)||!a.fromEvents||!a.qtcRanges.empty())) {
                    Words values{events.string(),calibration.parent_path().string(),"--bin-width",text(a.qtcBinWidth),"--model","landau"};
                    ranges(values);
                    add("analyze_qtc_landau",values,"qtc_landau_for_pair_sums");
                }
                if(!a.dryRun)requireFile(calibration);
                add("analyze_qtc_pair_sums",{events.string(),calibration.string(),(output/"qtc_pair_sums").string(),"--bin-width",text(a.qtcBinWidth)});
            }
        }
        if(physicalPmt){
            Words options;const auto arguments=words(settings["pmt_qtc_qtc"].value("arguments",Json::array()));bool cut=false;
            for(std::size_t i=0;i<arguments.size();++i){
                const auto& flag=arguments[i];if(flag=="--no-plots"){options.push_back(flag);continue;}
                ensure(i+1<arguments.size(),"pmt_qtc_qtc: missing value for "+flag);
                const auto value=arguments[++i];
                if(flag=="--window-ns"||flag=="--calibration-window-ns")continue; // Saved events need no additional matching.
                ensure(has({"--bin-width","--mip-fit-root","--max-mip"},flag),"Unsupported pmt_qtc_qtc option for physics input: "+flag);
                append(options,{flag,value});if(flag=="--max-mip")cut=true;
            }
            Words values{events.string(),(output/(cut?"pmt_qtc_qtc_mip_cut":"pmt_qtc_qtc")).string(),"--pmt-qtc-only"};append(values,options);
            requireFile(project/"build/analyze_event_qtc_tof");add("analyze_event_qtc_tof",values,"pmt_qtc_qtc_physics");
        }
        if(has(selected,"tof_qtc_sums")) {
            const auto& extra=settings["detector_correlations"];
            auto scales=extra.value("qtc_scales",Json());
            if(scales.is_null())scales=settings["qtc_pair_sums"].value("fixed_scales",Json());
            ensure(!scales.is_null(),"tof_qtc_sums needs detector_correlations.qtc_scales");
            requireFile(string(scales));
            const auto& mip=extra["mip_selection"];const bool cut=mip["policy"]!="none";
            const auto directory=cut?"tof_qtc_sums_"+string(mip["policy"])+(mip["policy"]=="reject_both_high"?"_"+string(mip["basis"]):"")+"_mip"+text(mip["threshold"]):"tof_qtc_sums";
            Words values{events.string(),(output/directory).string(),"--qtc-scales",string(scales)};
            append(values,detectorPanelOptions(extra));
            if(cut){requireFile(string(mip["fit_root"]));append(values,{"--mip-fit-root",string(mip["fit_root"]),"--max-mip",text(mip["threshold"]),"--detector-mip-policy",string(mip["policy"]),"--detector-mip-basis",string(mip["basis"])});}
            add("analyze_event_qtc_tof",values);
        }
        if(has(selected,"adc_time")) {
            const auto stem=a.adcTimeAxis=="l0"?"adc_time":"adc_time_"+a.adcTimeAxis;
            const auto options=[&](Words& values) {
                append(values,{"--time-axis",a.adcTimeAxis});
                if(a.adcTimeBinWidth)append(values,{"--time-bin-width",text(*a.adcTimeBinWidth)});
                if(!a.adcTimeChannels.empty())append(values,{"--ch",a.adcTimeChannels});
            };
            if(rayrawAdc) {
                for(const auto& path:selectRayrawStreams(settings,rayraw,streams)) {
                    const auto filename=path.filename().string();
                    const auto tag=filename.substr(0,filename.find("_run"));
                    Words values{path.string(),(output/"diagnostics"/tag/stem).string(),"--input-source","rayraw","--skip-empty","--adc-sample-rate-mhz",text(settings["adc_sample_rate_mhz"])};
                    options(values);
                    add("analyze_adc_time",values,"adc_time_"+tag);
                }
            } else {
                Words values{events.string(),(output/stem).string()};
                options(values);
                add("analyze_adc_time",values);
            }
        }
        if(has(selected,"adc_baseline")) {
            const auto& cfg=settings["adc_baseline"];
            Words options{"--points",text(cfg["points"]),"--adc-sample-rate-mhz",text(settings["adc_sample_rate_mhz"]),"--run",std::to_string(*a.run)};
            for(const auto& item:cfg["windows_samples"].items())append(options,{"--sample-window",item.key(),text(item.value()[0]),text(item.value()[1])});
            if(!cfg["plots"].get<bool>())options.push_back("--no-plots");
            if(rayrawBaseline){
                for(const auto& path:selectRayrawStreams(settings,rayraw,streams)){
                    const auto filename=path.filename().string(),tag=filename.substr(0,filename.find("_run"));
                    Words values{path.string(),(output/"diagnostics"/tag/"adc_baseline").string(),"--input-source","rayraw","--skip-empty"};append(values,options);
                    add("analyze_adc_baseline",values,"adc_baseline_"+tag);
                }
            }else{
                Words values{events.string(),(output/"adc_baseline").string(),"--input-source","physics"};append(values,options);add("analyze_adc_baseline",values);
            }
        }
        if(has(selected,"adc_baseline_gaussian"))fitBaselines();
        if(has(selected,"adc_pedestal_subtract"))subtractPedestal();
        if(has(selected,"adc_pedestal_template"))subtractTemplate();
        if(has(selected,"adc_baseline_pair_sums"))baselinePairSums();
        if(has(selected,"adc_threshold_efficiency"))thresholdEfficiency();
        if(physicalSigned) {
            const auto tag=physics["rayraw_stream"]=="default"?"rayraw0":string(physics["rayraw_stream"]);
            ensure(references.contains(tag),"No fixed pedestal ROOT configured for physics stream "+tag);
            requireFile(string(references[tag]));
            const auto job=adcSignedJob(settings,tag,output,"","",events,rid,true);
            requireFile(project/"build"/job.binary);
            step(job);
        }
        if(has(selected,"adc_peak_sums")) {
            Words values{events.string(),(output/"adc_peak_sums").string(),"--points",a.adcSumPoints?std::to_string(*a.adcSumPoints):text(settings["pedestal_sum"]["points"])};
            append(values,adcWindowOptions(settings));
            add("analyze_adc_peak_sums",values);
        }
        if(has(selected,"efficiency")) {
            Words values{events.string(),(output/"efficiency").string(),text(efficiency["adc_lookback_ns"])};
            append(values,words(efficiency["adc_thresholds"]));
            add("analyze_efficiency",values);
        }
        for(const auto& job:plan)step(job);
        std::cout<<"Results: "<<output.string()<<std::endl;
    }
}
