#include "RootInput.h"
#include "FixedPairScales.h"
#include "DetectorQtcPanels.h"
#include "EventQtcCorrelations.h"
#include "EventPmtQtcCorrelations.h"
#include <TROOT.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
namespace fs=std::filesystem;
namespace {
struct Options {
    fs::path source,output,scales,mipFit;std::optional<double> maxMip,pmtBinWidth;
    int xBins=400,yBins=200;double yMin=-10,yMax=10;bool plots=true,pmtOnly=false;
    QtcFitSettings fit;std::string mipPolicy="none",mipBasis="sum";
};
double number(const std::string& text){std::size_t n=0;double v=std::stod(text,&n);if(n!=text.size()||!std::isfinite(v))throw std::runtime_error("invalid finite number: "+text);return v;}
unsigned positive(const std::string& text){double v=number(text);if(v<1||v>1000000||std::floor(v)!=v)throw std::runtime_error("invalid positive count");return static_cast<unsigned>(v);}
Options parse(int argc,char** argv){
    Options o;o.source=argv[1];o.output=argv[2];
    for(int i=3;i<argc;++i){const std::string flag=argv[i];
        if(flag=="--pmt-qtc-only"){o.pmtOnly=true;continue;}
        if(flag=="--no-plots"){o.plots=false;continue;}if(flag=="--fit-disabled"){o.fit.enabled=false;continue;}if(flag=="--fit-fixed-pedestal"){o.fit.fixedPedestal=true;continue;}
        if(++i==argc)throw std::runtime_error("missing value for "+flag);
        const std::string value=argv[i];
        if(flag=="--qtc-scales")o.scales=value;
        else if(flag=="--mip-fit-root")o.mipFit=value;
        else if(flag=="--max-mip")o.maxMip=number(value);
        else if(flag=="--detector-mip-policy")o.mipPolicy=value;
        else if(flag=="--detector-mip-basis")o.mipBasis=value;
        else if(flag=="--bin-width")o.pmtBinWidth=number(value);
        else if(flag=="--x-bins")o.xBins=positive(value);else if(flag=="--y-bins")o.yBins=positive(value);
        else if(flag=="--tof-min")o.yMin=number(value);else if(flag=="--tof-max")o.yMax=number(value);
        else if(flag=="--fit-min")o.fit.min=number(value);else if(flag=="--fit-max")o.fit.max=number(value);
        else if(flag=="--fit-min-entries")o.fit.minEntries=positive(value);else if(flag=="--fit-min-points")o.fit.minPoints=positive(value);
        else if(flag=="--fit-pedestal")o.fit.pedestal=number(value);
        else if(flag=="--fit-pedestal-min")o.fit.pedestalMin=number(value);else if(flag=="--fit-pedestal-max")o.fit.pedestalMax=number(value);
        else throw std::runtime_error("unknown option "+flag);
    }
    if((o.scales.empty()&&!o.pmtOnly)||o.yMin>=o.yMax||static_cast<long long>(o.xBins)*o.yBins>1000000||static_cast<long long>(o.xBins)*o.xBins>1000000||o.fit.minEntries<2||o.fit.minPoints<4||
       (o.fit.min&&o.fit.max&&*o.fit.min>=*o.fit.max)||(o.fit.pedestalMin&&o.fit.pedestalMax&&*o.fit.pedestalMin>=*o.fit.pedestalMax))throw std::runtime_error("invalid histogram/fit settings or missing --qtc-scales");
    if(o.maxMip.has_value()!=!o.mipFit.empty()||(o.maxMip&&*o.maxMip<=0)||(o.pmtBinWidth&&*o.pmtBinWidth<=0))throw std::runtime_error("invalid MIP cut/bin width settings; specify --mip-fit-root and --max-mip together");
    if(o.mipPolicy!="none"&&o.mipPolicy!="each_end_below"&&o.mipPolicy!="reject_both_high")throw std::runtime_error("unknown detector MIP policy");
    if(o.mipBasis!="sum"&&o.mipBasis!="both_ends")throw std::runtime_error("unknown detector MIP basis");
    if(o.pmtOnly&&o.mipPolicy!="none")throw std::runtime_error("detector MIP policy is for summed TOF-QTC mode");
    if(!o.pmtOnly&&(o.pmtBinWidth||(o.maxMip.has_value()!=(o.mipPolicy!="none"))))throw std::runtime_error("summed MIP mode needs --mip-fit-root, --max-mip and explicit --detector-mip-policy; --bin-width is PMT-only");
    return o;
}
struct Detector {std::string name;std::vector<unsigned> tdc,qtc;double scale=1;};
std::vector<Detector> readMapping(RootInput& input,const FixedPairScales& scales){
    auto* map=input.tree()->GetCurrentFile()->Get<TTree>("channel_map");if(!map)input.fail("missing channel_map");
    std::map<std::string,unsigned> channels;std::set<unsigned> used;
    TTreeReader reader(map);TTreeReaderValue<std::string> source(reader,"source"),name(reader,"detector");TTreeReaderValue<UInt_t> channel(reader,"channel");
    while(reader.Next())if(*source=="hr")if(*channel>=19||!used.insert(*channel).second||!channels.emplace(*name,*channel).second)input.fail("invalid/duplicate HR mapping");
    input.checkEnd(reader);
    const auto resolve=[&](const std::string& name){const auto found=channels.find(name);if(found==channels.end())input.fail("missing channel_map detector: "+name);return found->second;};
    std::vector<Detector> detectors;
    for(const auto* name:{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm","mcppmt"}){
        Detector d;d.name=name;
        if(d.name=="mcppmt"){d.tdc={resolve(d.name)};d.qtc={resolve("qt_"+d.name)};}
        else {for(const auto* side:{"_1","_2"}){d.tdc.push_back(resolve(d.name+side));d.qtc.push_back(resolve("qt_"+d.name+side));}
            const auto& row=scales.at(d.qtc[0],d.qtc[1]);if(row.at("detector")!=d.name||row.at("calibration_model")!="landau")input.fail("fixed QTC scales/channel_map mismatch");d.scale=FixedPairScales::value(row,"partner_scale");}
        detectors.push_back(std::move(d));
    }
    return detectors;
}
struct Measurement {Long64_t entry,event;double start,stop,tof,qtc,first,second;};
struct Pair {unsigned start,stop;Long64_t tdcEvents=0,missingForCut=0,rejectedMip=0;std::array<Long64_t,2> before{};std::array<double,2> minQtc{{INFINITY,INFINITY}},maxQtc{};std::array<std::vector<Measurement>,2> rows;std::vector<EventQtcPairRow> joint;};
void copyMetadata(TFile& source,TFile& output){
    for(const auto* key:{"channel_map","build_config"})if(auto* tree=source.Get<TTree>(key)){output.cd();auto* copy=tree->CloneTree();detectorQtcWrite(*copy);delete copy;}
}
void analyze(const Options& o){
    RootInput input(o.source,{"event_number","hr_has_hit","hr_dt_ns","hr_qtc_ns"},"events");
    if(o.pmtOnly){artbl::pmt_qtc::analyze(input,o.source,o.output/"qtc_qtc_pmts",o.xBins,o.plots,o.mipFit,o.maxMip,o.pmtBinWidth);std::cout<<"Per-PMT QTC correlations: 24 pairs; output "<<(o.output/"qtc_qtc_pmts")<<'\n';return;}
    FixedPairScales scales(o.scales);
    const auto detectors=readMapping(input,scales);std::vector<Pair> pairs;
    std::vector<unsigned> qtcChannels;for(const auto& detector:detectors)for(auto ch:detector.qtc)qtcChannels.push_back(ch);
    const LandauMipCut mipCut(o.mipFit,o.maxMip,qtcChannels,detectors.back().qtc[0]);
    std::array<double,5> oneMip{};
    if(o.maxMip)for(unsigned d=0;d<4;++d){const auto& detector=detectors[d];oneMip[d]=mipCut.mpvs.at(detector.qtc[0])+detector.scale*mipCut.mpvs.at(detector.qtc[1]);if(!std::isfinite(oneMip[d])||oneMip[d]<=0)input.fail("invalid summed 1 MIP reference");}
    const auto writeMipMetadata=[&](){
        detectorQtcWrite(TNamed("detector_mip_policy",o.mipPolicy.c_str()));detectorQtcWrite(TNamed("detector_mip_basis",o.mipBasis.c_str()));
        if(!o.maxMip)return;
        detectorQtcWrite(TNamed("mip_fit_root",fs::absolute(o.mipFit).c_str()));detectorQtcWrite(TNamed("mip_fit_events_input",mipCut.fitInput.c_str()));detectorQtcWrite(TParameter<double>("max_mip",*o.maxMip));
        detectorQtcWrite(TNamed("mip_cut_definition",o.mipPolicy=="each_end_below"?"Require all constituent QTCs in both participating detectors positive; every TOF PMT QTC < threshold*its Landau MPV; MCP has no upper limit; unrelated detectors ignored":"For a TOF-TOF pair require both summed QTCs measurable; reject only when BOTH TOFs are >=threshold MIP (inclusive equality); TOF-MCP pairs unchanged, MCP is never considered high; unrelated detectors ignored"));
        detectorQtcWrite(TNamed("high_mip_definition",o.mipBasis=="both_ends"?"A TOF is high only if QTC1 >= threshold*MPV1 AND QTC2 >= threshold*MPV2; reject a TOF-TOF event only if both participating TOFs are high (all four ends high); MCP is exempt":"A TOF is high if corrected QTC sum >= threshold*(MPV1+C*MPV2); reject only if both participating TOFs are high; MCP exempt"));
        detectorQtcWrite(TNamed("summed_mip_definition","Qsum=Q1+C*Q2; 1 MIP reference=Landau MPV1+C*Landau MPV2; MIP=Qsum/reference; C fixed to run1172; no pedestal subtraction; no Landau fit of the sum"));
        for(unsigned d=0;d<4;++d){detectorQtcWrite(TParameter<double>(("one_mip_"+detectors[d].name).c_str(),oneMip[d]));for(auto ch:detectors[d].qtc)detectorQtcWrite(TParameter<double>(("mip_mpv_ch"+std::to_string(ch)).c_str(),mipCut.mpvs.at(ch)));}
    };
    for(unsigned a=0;a<detectors.size();++a)for(unsigned b=a+1;b<detectors.size();++b){Pair p{};p.start=a;p.stop=b;pairs.push_back(std::move(p));}
    TTreeReader reader(input.tree());TTreeReaderValue<Long64_t> event(reader,"event_number");TTreeReaderArray<Bool_t> has(reader,"hr_has_hit");TTreeReaderArray<Double_t> times(reader,"hr_dt_ns"),qtc(reader,"hr_qtc_ns");Long64_t total=0;
    while(reader.Next()){
        if(has.GetSize()!=19||times.GetSize()!=19||qtc.GetSize()!=19)input.fail("expected 19 HR channels");
        const Long64_t entry=total++;std::array<bool,5> hasTime{},hasQtc{};std::array<double,5> mean{},charge{},first{},second{};
        for(unsigned d=0;d<detectors.size();++d){const auto& detector=detectors[d];hasTime[d]=hasQtc[d]=true;
            for(const auto ch:detector.tdc){if(!has[ch]){hasTime[d]=false;continue;}if(!std::isfinite(times[ch]))input.fail("nonfinite present TDC");mean[d]+=times[ch]/detector.tdc.size();}
            for(unsigned side=0;side<detector.qtc.size();++side){const auto ch=detector.qtc[side];if(!has[ch]){hasQtc[d]=false;continue;}if(!std::isfinite(qtc[ch])||qtc[ch]<0)input.fail("invalid present QTC");if(qtc[ch]==0){hasQtc[d]=false;continue;}(side?second[d]:first[d])=qtc[ch];}
            charge[d]=first[d]+(detector.qtc.size()==2?detector.scale*second[d]:0);
            if(hasQtc[d]&&!std::isfinite(charge[d]))input.fail("nonfinite QTC sum");
        }
        for(auto& pair:pairs){if(!hasTime[pair.start]||!hasTime[pair.stop])continue;++pair.tdcEvents;
            for(unsigned side=0;side<2;++side){const auto d=side?pair.stop:pair.start;if(hasQtc[d]){++pair.before[side];pair.minQtc[side]=std::min(pair.minQtc[side],charge[d]);pair.maxQtc[side]=std::max(pair.maxQtc[side],charge[d]);}}
            if(o.mipPolicy=="each_end_below"){
                if(!hasQtc[pair.start]||!hasQtc[pair.stop]){++pair.missingForCut;continue;}
                bool pass=true;for(auto d:{pair.start,pair.stop})if(d<4)for(auto ch:detectors[d].qtc)pass=pass&&mipCut.accepts(ch,qtc[ch]);
                if(!pass){++pair.rejectedMip;continue;}
            }else if(o.mipPolicy=="reject_both_high"&&pair.start<4&&pair.stop<4){
                if(!hasQtc[pair.start]||!hasQtc[pair.stop]){++pair.missingForCut;continue;}
                const auto high=[&](unsigned d){if(o.mipBasis=="sum")return charge[d]>=(*o.maxMip)*oneMip[d];const auto& c=detectors[d].qtc;return qtc[c[0]]>=mipCut.limits.at(c[0])&&qtc[c[1]]>=mipCut.limits.at(c[1]);};
                if(high(pair.start)&&high(pair.stop)){++pair.rejectedMip;continue;}
            }
            if(hasQtc[pair.start]&&hasQtc[pair.stop])pair.joint.push_back({entry,*event,charge[pair.start],charge[pair.stop],mean[pair.stop]-mean[pair.start]});
            for(unsigned side=0;side<2;++side){const auto d=side?pair.stop:pair.start;if(hasQtc[d])pair.rows[side].push_back({entry,*event,mean[pair.start],mean[pair.stop],mean[pair.stop]-mean[pair.start],charge[d],first[d],second[d]});}
        }
    }input.checkEnd(reader);
    // All source validation completes before writing results. Source events are never rebuilt.
    std::vector<DetectorQtcPanelInput> panels;std::ostringstream counts;counts<<"pair\tphysics_events\ttdc_events\tstart_qtc_events\tstop_qtc_events\tqtc_qtc_events\tstart_qtc_before_cut\tstop_qtc_before_cut\tmissing_for_mip_cut\trejected_mip\n";
    gROOT->SetBatch(true);
    for(const auto& pair:pairs){const auto name=detectors[pair.start].name+"__"+detectors[pair.stop].name;
        counts<<name<<'\t'<<total<<'\t'<<pair.tdcEvents<<'\t'<<pair.rows[0].size()<<'\t'<<pair.rows[1].size()<<'\t'<<pair.joint.size()<<'\t'<<pair.before[0]<<'\t'<<pair.before[1]<<'\t'<<pair.missingForCut<<'\t'<<pair.rejectedMip<<'\n';
        if(o.mipPolicy=="none")writeEventQtcCorrelations(pair.joint,detectors[pair.start].name,detectors[pair.stop].name,o.output,o.source,*input.tree()->GetCurrentFile(),scales,total,o.xBins,o.plots);
        for(unsigned side=0;side<2;++side){const auto& detector=detectors[side?pair.stop:pair.start];const auto& rows=pair.rows[side];
            const auto destination=o.output/name/("qtc_"+detector.name);const auto path=destination/"tof_qtc.root";
            if(fs::exists(path)&&fs::equivalent(path,o.source))throw std::runtime_error("output would replace source events");
            OutputDirectory output(destination,true);TFile root(output.file("tof_qtc.root").c_str(),"CREATE");if(root.IsZombie())throw std::runtime_error("cannot write event QTC ROOT");
            double low=0,high=1;if(pair.before[side]){const double min=pair.minQtc[side],max=pair.maxQtc[side],pad=max>min?(max-min)*.05:.5;low=std::max(0.,min-pad);high=max+pad;}
            TH2D h("tof_qtc",";corrected QTC [ns];Offset-corrected TOF [ns];Physical events / bin",o.xBins,low,high,o.yBins,o.yMin,o.yMax);h.SetDirectory(nullptr);
            TProfile profile("tof_qtc_profile",";corrected QTC [ns];Mean offset-corrected TOF [ns]",o.xBins,low,high);profile.SetDirectory(nullptr);
            TTree events("events","Saved physics-event identities and QTC/TOF values; strictly positive plotted QTCs required");Measurement row{};double scale=detector.scale;
            events.Branch("event_entry",&row.entry,"event_entry/L");events.Branch("event_number",&row.event,"event_number/L");events.Branch("start_ns",&row.start,"start_ns/D");events.Branch("stop_ns",&row.stop,"stop_ns/D");events.Branch("tof_ns",&row.tof,"tof_ns/D");events.Branch("corrected_qtc_ns",&row.qtc,"corrected_qtc_ns/D");events.Branch("reference_qtc_ns",&row.first,"reference_qtc_ns/D");events.Branch("partner_qtc_ns",&row.second,"partner_qtc_ns/D");events.Branch("partner_scale",&scale,"partner_scale/D");
            std::ofstream table(output.file("events.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<std::setprecision(17)<<"event_entry\tevent_number\tstart_ns\tstop_ns\ttof_ns\tcorrected_qtc_ns\treference_qtc_ns\tpartner_qtc_ns\tpartner_scale\n";
            for(const auto& value:rows){row=value;if(detector.qtc.size()==1)row.second=std::numeric_limits<double>::quiet_NaN();h.Fill(row.qtc,row.tof);profile.Fill(row.qtc,row.tof);if(events.Fill()<0)throw std::runtime_error("cannot fill event QTC row");table<<row.entry<<'\t'<<row.event<<'\t'<<row.start<<'\t'<<row.stop<<'\t'<<row.tof<<'\t'<<row.qtc<<'\t'<<row.first<<'\t'<<row.second<<'\t'<<scale<<'\n';}
            auto fit=fitQtcTof(profile,o.fit,"tof_qtc");root.cd();detectorQtcWrite(h);detectorQtcWrite(events);events.SetDirectory(nullptr);writeDetectorQtcFit(profile,fit,o.fit);
            detectorQtcWrite(TNamed("analysis_input_kind","saved_physics_events"));detectorQtcWrite(TNamed("events_input",fs::absolute(o.source).c_str()));detectorQtcWrite(TParameter<Long64_t>("physics_events",total));detectorQtcWrite(TParameter<Long64_t>("tdc_events",pair.tdcEvents));
            detectorQtcWrite(TNamed("start_detector",detectors[pair.start].name.c_str()));detectorQtcWrite(TNamed("stop_detector",detectors[pair.stop].name.c_str()));detectorQtcWrite(TNamed("qtc_detector",detector.name.c_str()));
            detectorQtcWrite(TNamed("qtc_definition",detector.qtc.size()==2?"QTC_PMT1 + fixed_reference_scale * QTC_PMT2 within same saved physics event":"single MCP-PMT QTC within saved physics event; no doubling"));
            detectorQtcWrite(TParameter<double>("qtc_partner_scale",detector.scale));detectorQtcWrite(TParameter<int>("qtc_scale_source_run",scales.sourceRun));detectorQtcWrite(TNamed("qtc_fixed_scales_tsv",scales.text.c_str()));
            detectorQtcWrite(TParameter<int>("qtc_positive_required",1));
            detectorQtcWrite(TNamed("qtc_validity_definition","Every QTC used by the plotted detector must be finite and strictly positive; both TOF ends required, one MCP-PMT QTC; unrelated detector QTC does not veto the plot"));
            detectorQtcWrite(TNamed("selection_definition",o.mipPolicy!="none"?"Saved eventbuild selection retained; pair TDCs and plotted positive QTC required; additional detector MIP policy and missing-for-cut counts are recorded separately; unrelated detectors ignored":"Saved eventbuild selection retained; pair TDCs and the plotted detector QTC(s) must be present; other detector QTC not required; every plotted QTC must be strictly positive; no further QTC/TOF/ADC or fit-range event cut"));
            writeMipMetadata();
            copyMetadata(*input.tree()->GetCurrentFile(),root);table.close();root.Close();if(root.TestBit(TFile::kWriteError))throw std::runtime_error("ROOT write failed");output.publish();
            panels.push_back({detectors[pair.start].name,detectors[pair.stop].name,detector.name,path});
        }
    }
    writeDetectorQtcPanels(panels,o.output/"summaries",o.plots);
    if(o.mipPolicy=="none")artbl::pmt_qtc::analyze(input,o.source,o.output/"qtc_qtc_pmts",o.xBins,o.plots);
    OutputDirectory top(o.output,true);
    if(o.maxMip){TFile metadata(top.file("mip_selection.root").c_str(),"CREATE");writeMipMetadata();metadata.Close();
        std::ofstream calibration(top.file("mip_reference.tsv"));calibration.exceptions(std::ios::failbit|std::ios::badbit);calibration<<std::setprecision(17)<<"detector\tfirst_ch\tsecond_ch\tmpv1_ns\tmpv2_ns\tfixed_C\tone_mip_sum_ns\n";
        for(unsigned d=0;d<4;++d){const auto& x=detectors[d];calibration<<x.name<<'\t'<<x.qtc[0]<<'\t'<<x.qtc[1]<<'\t'<<mipCut.mpvs.at(x.qtc[0])<<'\t'<<mipCut.mpvs.at(x.qtc[1])<<'\t'<<x.scale<<'\t'<<oneMip[d]<<'\n';}}
    std::ofstream table(top.file("summary.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table<<counts.str();table.close();top.publish();
    std::cout<<"Saved physics events: "<<total<<"; detector pairs: "<<pairs.size()<<"; QTC-TOF fits: "<<panels.size()<<"\nOutput: "<<fs::absolute(o.output)<<'\n';
}
}
int main(int argc,char** argv){
    if(argc<3||(argc==2&&std::string(argv[1])=="--help")){std::cout<<"Usage: analyze_event_qtc_tof EVENTS.root OUTPUT_DIR --qtc-scales FILE.tsv [--pmt-qtc-only (unscaled PMT correlations; --qtc-scales optional)] [--mip-fit-root FILE --max-mip 1.6] [--detector-mip-policy each_end_below|reject_both_high --detector-mip-basis sum|both_ends] [--bin-width 2 (PMT-only)] [--no-plots] [--tof-min -10 --tof-max 10 --x-bins 400 --y-bins 200] [--fit-min QTC --fit-max QTC]\n";return argc==2?0:1;}
    try{analyze(parse(argc,argv));return 0;}catch(const std::exception& e){std::cerr<<"analyze_event_qtc_tof: "<<e.what()<<'\n';return 1;}
}
