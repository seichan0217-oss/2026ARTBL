#include "DetailedPlot.h"
#include "FixedPairScales.h"
#include <TFile.h>
#include <TF1.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <array>
#include <memory>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

namespace {
namespace fs = std::filesystem;
using Row = std::map<std::string,std::string>;
struct Calibration {double pedestal,delta;std::string status;};
struct Frame {std::array<int,32> raw;Frame() {raw.fill(-1);}};
struct Options {fs::path source,peaks,output,fixedPath;std::vector<std::pair<unsigned,unsigned>> pairs{{1,2},{5,6}};double binWidth = 2;bool skipEmpty = false,plots = true;};
double number(const std::string& value) {std::size_t end = 0;const auto result = std::stod(value,&end);if (end != value.size() || !std::isfinite(result)) throw std::runtime_error("invalid finite number: "+value);return result;}
std::vector<std::string> split(const std::string& line,char delimiter) {std::vector<std::string> fields;std::istringstream input(line);for (std::string field;std::getline(input,field,delimiter);) fields.push_back(field);return fields;}
Options parse(int argc,char** argv) {
    Options o;o.source = argv[1];o.peaks = argv[2];o.output = argv[3];bool explicitPairs = false;
    for (int i = 4;i < argc;++i) {
        const std::string flag(argv[i]);if (flag == "--skip-empty") {o.skipEmpty = true;continue;}if (flag == "--no-plots") {o.plots = false;continue;}
        if (++i >= argc) throw std::runtime_error("missing value for "+flag);
        if (flag == "--fixed-scales") o.fixedPath = argv[i];
        else if (flag == "--bin-width") o.binWidth = number(argv[i]);
        else if (flag == "--pair") {
            const auto fields = split(argv[i],',');if (fields.size() != 2) throw std::runtime_error("--pair needs CH,CH");
            const double a = number(fields[0]),b = number(fields[1]);if (a < 0 || a > 31 || b < 0 || b > 31 || std::floor(a) != a || std::floor(b) != b || a == b) throw std::runtime_error("invalid pair channels");
            if (!explicitPairs) {o.pairs.clear();explicitPairs = true;}o.pairs.emplace_back(a,b);
        } else throw std::runtime_error("unknown option "+flag);
    }
    if (o.binWidth <= 0 || std::set<std::pair<unsigned,unsigned>>(o.pairs.begin(),o.pairs.end()).size() != o.pairs.size()) throw std::runtime_error("invalid bin width or duplicate pair");
    return o;
}
void write(const TObject& object) {if (object.Write() <= 0) throw std::runtime_error("cannot save "+std::string(object.GetName()));}
std::string label(double value) {std::ostringstream out;out << std::setprecision(7) << value;return out.str();}
std::unique_ptr<TH1D> histogram(const std::string& name,double low,double high,double width,const std::vector<double>& values) {
    low = std::floor(low/width)*width;high = (std::floor(high/width)+1)*width;const double bins = std::round((high-low)/width);
    if (!std::isfinite(bins) || bins < 1 || bins > 1000000) throw std::runtime_error("histogram range too large; increase bin width");
    auto h = std::make_unique<TH1D>(name.c_str(),";Pedestal-subtracted ADC sum [counts];Paired RAYRAW entries / bin",static_cast<int>(bins),low,high);h->SetDirectory(nullptr);h->SetStats(false);for (auto value : values) h->Fill(value);return h;
}
void zoom(TH1D& h) {const double p[]{0.001,0.995};double q[2]{};h.GetQuantiles(2,q,p);const double pad = std::max(5.,(q[1]-q[0])*0.08);h.GetXaxis()->SetRangeUser(std::max(h.GetXaxis()->GetXmin(),q[0]-pad),std::min(h.GetXaxis()->GetXmax(),q[1]+pad));}
void analyze(const Options& o) {
    TFile input(o.source.c_str(),"READ");if (input.IsZombie()) throw std::runtime_error("cannot read ADC input");
    const auto* points = input.Get<TParameter<int>>("sum_points");
    if (!points || points->GetVal() < 1 || points->GetVal() > 255 || points->GetVal()%2!=1) throw std::runtime_error("invalid sample count");
    std::unique_ptr<FixedPairScales> fixed;std::unique_ptr<TFile> fits;
    auto peakRoot = o.peaks;peakRoot.replace_extension(".root");std::string allText;std::map<unsigned,Calibration> calibration;
    if(!o.fixedPath.empty()) {
        fixed=std::make_unique<FixedPairScales>(o.fixedPath);allText=fixed->text;
        for(const auto& [a,b]:o.pairs) {
            const auto& row=fixed->at(a,b);
            if(FixedPairScales::value(row,"sum_points")!=points->GetVal())throw std::runtime_error("fixed ADC scales sample count mismatch");
            for(const auto ch:{a,b}) {
                const auto* gaussian=input.Get<TF1>(("pedestal_gaussian_ch"+std::to_string(ch)).c_str());
                const auto* raw=input.Get<TH1D>(("target_raw_sum_ch"+std::to_string(ch)).c_str());
                if(!raw)throw std::runtime_error("missing target raw ADC histogram");
                if(raw->GetEntries()==0){calibration[ch]={0,0,"no_samples"};continue;}
                if(!gaussian||!std::isfinite(gaussian->GetParameter(1)))throw std::runtime_error("missing/invalid target pedestal Gaussian");
                const double delta=FixedPairScales::value(row,ch==a?"delta_reference_adc":"delta_partner_adc");
                if(delta<=0)throw std::runtime_error("invalid fixed reference peak distance");
                calibration[ch]={gaussian->GetParameter(1),delta,"ok"};
            }
        }
    } else {
        fits=std::make_unique<TFile>(peakRoot.c_str(),"READ");if (fits->IsZombie()) throw std::runtime_error("missing matching peak ROOT");
        const auto* provenance = fits->Get<TNamed>("source_root");if (!provenance || !fs::equivalent(o.source,provenance->GetTitle())) throw std::runtime_error("peak calibration is for a different source ROOT");
        const auto* fitPoints = fits->Get<TParameter<int>>("sum_points");
        if (!points || !fitPoints || points->GetVal() < 1 || points->GetVal() > 255 || points->GetVal() != fitPoints->GetVal()) throw std::runtime_error("sample count mismatch");
        std::ifstream file(o.peaks);if (!file) throw std::runtime_error("cannot read peak TSV");std::string line;std::getline(file,line);allText = line+'\n';const auto header = split(line,'\t');
        while (std::getline(file,line)) {
            allText += line+'\n';const auto values = split(line,'\t');if (values.size() != header.size()) throw std::runtime_error("malformed peak TSV");Row row;for (std::size_t i = 0;i < header.size();++i) row[header[i]] = values[i];
            const double ch = number(row.at("channel"));if (ch < 0 || ch > 31 || ch != std::floor(ch) || calibration.count(ch)) throw std::runtime_error("invalid/duplicate calibration channel");
            if (row.at("status") != "ok") {calibration.emplace(ch,Calibration{0,0,row.at("status")});continue;}
            const double pedestal = number(row.at("pedestal_mean_adc")),delta = number(row.at("delta_adc"));if (delta <= 0) throw std::runtime_error("peak-pedestal difference must be positive");
            const auto* gaussian = input.Get<TF1>(("pedestal_gaussian_ch"+std::to_string(static_cast<unsigned>(ch))).c_str());
            const auto* raw = input.Get<TH1D>(("target_raw_sum_ch"+std::to_string(static_cast<unsigned>(ch))).c_str());
            if (!gaussian || !raw || std::abs(gaussian->GetParameter(1)-pedestal) > 1e-8 || raw->GetEntries() != number(row.at("entries"))) throw std::runtime_error("stale or mismatched pedestal/target calibration");
            calibration.emplace(ch,Calibration{pedestal,delta,"ok"});
        }
    }
    std::set<unsigned> channels;for (const auto& [a,b] : o.pairs) {channels.insert(a);channels.insert(b);}
    auto* data = input.Get<TTree>("adc_corrections");if (!data) throw std::runtime_error("missing per-entry ADC sums");
    for (const auto* branch : {"entry","channel","raw_sum_adc"}) if (!data->GetBranch(branch)) throw std::runtime_error("missing ADC branch");
    std::map<Long64_t,Frame> frames;TTreeReader reader(data);TTreeReaderValue<Long64_t> entry(reader,"entry");TTreeReaderValue<UInt_t> channel(reader,"channel"),raw(reader,"raw_sum_adc");
    while (reader.Next()) {
        if (*entry < 0 || *channel > 31 || *raw > static_cast<unsigned>(points->GetVal())*1023) throw std::runtime_error("invalid per-entry ADC row");
        if (!channels.count(*channel)) continue;
        auto& value = frames[*entry].raw[*channel];if (value >= 0) throw std::runtime_error("duplicate entry/channel ADC row");value = *raw;
    }
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) throw std::runtime_error("failed to read ADC rows");
    const auto destination = o.output/"adc_pair_sums.root";
    if (fs::exists(destination) && (fs::equivalent(destination,o.source) || (fits&&fs::equivalent(destination,peakRoot)))) throw std::runtime_error("output must differ from input ROOT files");
    OutputDirectory output(o.output,true);TFile root(output.file("adc_pair_sums.root").c_str(),"CREATE");if (root.IsZombie()) throw std::runtime_error("cannot create pair ROOT");
    write(TNamed("source_root",fs::absolute(o.source).c_str()));write(TNamed("peak_calibration_tsv",allText.c_str()));write(TNamed("peak_calibration_path",fs::absolute(fixed?o.fixedPath:o.peaks).c_str()));
    write(TNamed("scale_mode",fixed?"fixed_reference":"per_run_fit"));
    if(fixed){write(TNamed("fixed_scales_path",fs::absolute(o.fixedPath).c_str()));write(TNamed("fixed_scales_tsv",fixed->text.c_str()));write(TParameter<int>("scale_source_run",fixed->sourceRun));}
    write(TNamed("definition","Q_ch = reference pedestal Gaussian mean - raw sample sum; reference channel unchanged; partner multiplied by delta_reference/delta_partner; sum only identical RAYRAW entry; no absolute value; no coincidence selection"));
    write(TNamed("uncertainty_definition","scaling coefficients treated as fixed point estimates; no fit/calibration uncertainty propagated"));
    for (const auto* name : {"target_run","pedestal_run","sum_points","sample_selection","adc_sample_selection","adc_sample_rate_mhz","adc_window_start_ns","adc_window_end_ns","adc_window_first_index","adc_window_last_index"}) if (const auto* object = input.Get(name)) {root.cd();write(*object);}
    if (fits) if (const auto* model = fits->Get<TNamed>("model")) {root.cd();write(*model);}
    TTree result("adc_pair_sums","Scaled sums for channel pairs with the same RAYRAW entry");Long64_t event = 0;UInt_t referenceCh = 0,partnerCh = 0,referenceRaw = 0,partnerRaw = 0;double referenceAdc = 0,partnerAdc = 0,partnerScaled = 0,sum = 0;
    result.Branch("entry",&event,"entry/L");result.Branch("reference_ch",&referenceCh,"reference_ch/i");result.Branch("partner_ch",&partnerCh,"partner_ch/i");result.Branch("reference_raw_sum_adc",&referenceRaw,"reference_raw_sum_adc/i");result.Branch("partner_raw_sum_adc",&partnerRaw,"partner_raw_sum_adc/i");
    result.Branch("reference_adc",&referenceAdc,"reference_adc/D");result.Branch("partner_adc",&partnerAdc,"partner_adc/D");result.Branch("partner_scaled_adc",&partnerScaled,"partner_scaled_adc/D");result.Branch("sum_adc",&sum,"sum_adc/D");
    double appliedScale=0;result.Branch("partner_scale",&appliedScale,"partner_scale/D");
    std::ofstream table(output.file("adc_pair_sums.tsv"));table.exceptions(std::ios::failbit|std::ios::badbit);table << std::setprecision(17) << "reference_ch\tpartner_ch\tstatus\tdelta_reference_adc\tdelta_partner_adc\treference_scale\tpartner_scale\taligned_partner_peak_adc\tpaired_entries\treference_only\tpartner_only\tscale_mode\tscale_source_run\n";
    for (const auto& [a,b] : o.pairs) {
        const auto ia = calibration.find(a),ib = calibration.find(b);const auto suffix = "_ch"+std::to_string(a)+"_ch"+std::to_string(b);
        if (ia == calibration.end() || ib == calibration.end() || ia->second.status != "ok" || ib->second.status != "ok") {
            if (!o.skipEmpty || (ia != calibration.end() && ia->second.status != "no_samples" && ia->second.status != "ok") || (ib != calibration.end() && ib->second.status != "no_samples" && ib->second.status != "ok")) throw std::runtime_error("missing or failed pair calibration");
            table << a << '\t' << b << "\tno_samples\tNA\tNA\tNA\tNA\tNA\t0\t0\t0\t" << (fixed?"fixed_reference":"per_run_fit") << '\t' << (fixed?std::to_string(fixed->sourceRun):"current") << '\n';continue;
        }
        const auto ca = ia->second,cb = ib->second;const double scale = fixed?FixedPairScales::value(fixed->at(a,b),"partner_scale"):ca.delta/cb.delta;if (!std::isfinite(scale)) throw std::runtime_error("nonfinite scale coefficient");std::vector<double> first,second,scaled,sums;Long64_t firstOnly = 0,secondOnly = 0;
        for (const auto& [id,frame] : frames) {
            const int ra = frame.raw[a],rb = frame.raw[b];if (ra < 0 || rb < 0) {firstOnly += ra >= 0;secondOnly += rb >= 0;continue;}
            referenceAdc = ca.pedestal-ra;partnerAdc = cb.pedestal-rb;partnerScaled = scale*partnerAdc;sum = referenceAdc+partnerScaled;
            if (!std::isfinite(sum)) throw std::runtime_error("nonfinite scaled sum");
            first.push_back(referenceAdc);second.push_back(partnerAdc);scaled.push_back(partnerScaled);sums.push_back(sum);
            appliedScale=scale;event = id;referenceCh = a;partnerCh = b;referenceRaw = ra;partnerRaw = rb;if (result.Fill() < 0) throw std::runtime_error("cannot fill pair tree");
        }
        table << a << '\t' << b << '\t' << (sums.empty() ? "no_paired_entries" : "ok") << '\t' << ca.delta << '\t' << cb.delta << "\t1\t" << scale << '\t' << cb.delta*scale << '\t' << sums.size() << '\t' << firstOnly << '\t' << secondOnly << '\t' << (fixed?"fixed_reference":"per_run_fit") << '\t' << (fixed?std::to_string(fixed->sourceRun):"current") << '\n';
        root.cd();write(TParameter<double>(("partner_scale"+suffix).c_str(),scale));if (sums.empty()) continue;
        const auto bounds = std::minmax_element(sums.begin(),sums.end());auto h = histogram("adc_pair_sum"+suffix,*bounds.first,*bounds.second,o.binWidth,sums);write(*h);
        double low = std::min({*std::min_element(first.begin(),first.end()),*std::min_element(second.begin(),second.end()),*std::min_element(scaled.begin(),scaled.end())});double high = std::max({*std::max_element(first.begin(),first.end()),*std::max_element(second.begin(),second.end()),*std::max_element(scaled.begin(),scaled.end())});
        auto h1 = histogram("reference_adc"+suffix,low,high,o.binWidth,first),h2 = histogram("partner_adc"+suffix,low,high,o.binWidth,second),hs = histogram("partner_scaled_adc"+suffix,low,high,o.binWidth,scaled);write(*h1);write(*h2);write(*hs);
        if (o.plots) {
            const auto notes = detailLines({"Q = pedestal Gaussian mean - raw sample sum; same RAYRAW entry required; no absolute value", "ch"+std::to_string(a)+" scale=1; ch"+std::to_string(b)+" scale="+label(scale)+(fixed?"; run "+std::to_string(fixed->sourceRun)+" peak distances ":"; peak distances ")+label(ca.delta)+" and "+label(cb.delta)+" ADC", "Paired entries: "+std::to_string(sums.size())+"; reference-only="+std::to_string(firstOnly)+"; partner-only="+std::to_string(secondOnly)});
            TCanvas canvas(("adc_pair_sum"+suffix).c_str(),"ADC pair sum",1200,850);detailCanvas(canvas,notes.size());zoom(*h);histogramHeadroom(*h);h->SetTitle(("Scaled ch"+std::to_string(a)+" + ch"+std::to_string(b)+";Sum in reference ch ADC counts;Paired RAYRAW entries / bin").c_str());h->Draw("HIST");detailAxes(*h->GetXaxis(),*h->GetYaxis());detailNotes(notes);saveDetail(canvas,output,"adc_pair_sum"+suffix);h->SetMinimum(0.5);canvas.SetLogy();saveDetail(canvas,output,"adc_pair_sum"+suffix+"_log");h->GetXaxis()->SetRange(0,0);histogramHeadroom(*h);h->SetMinimum(0.5);saveDetail(canvas,output,"adc_pair_sum"+suffix+"_full_log");canvas.Clear();canvas.SetLogy(false);
            zoom(*h1);h2->GetXaxis()->SetRange(h1->GetXaxis()->GetFirst(),h1->GetXaxis()->GetLast());hs->GetXaxis()->SetRange(h1->GetXaxis()->GetFirst(),h1->GetXaxis()->GetLast());h1->SetMaximum(std::max({h1->GetMaximum(),h2->GetMaximum(),hs->GetMaximum()})*1.2);h1->SetMinimum(0);h1->SetLineColor(kBlue+1);h2->SetLineColor(kGray+2);hs->SetLineColor(kRed+1);h1->SetTitle(("Peak alignment ch"+std::to_string(a)+" / ch"+std::to_string(b)+";Pedestal-subtracted ADC counts;Paired RAYRAW entries / bin").c_str());h1->Draw("HIST");h2->Draw("HIST SAME");hs->Draw("HIST SAME");detailAxes(*h1->GetXaxis(),*h1->GetYaxis());TLegend legend(0.14,0.85,0.95,0.92);legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetNColumns(3);legend.AddEntry(h1.get(),"Reference","l");legend.AddEntry(h2.get(),"Partner before scaling","l");legend.AddEntry(hs.get(),"Partner after scaling","l");legend.Draw();detailNotes(notes);saveDetail(canvas,output,"adc_pair_alignment"+suffix);canvas.Clear();
        }
        std::cout << "ch" << a << "+ch" << b << ": scale=" << scale << ", paired=" << sums.size() << '\n';
    }
    root.cd();write(result);result.SetDirectory(nullptr);table.close();root.Close();if (root.TestBit(TFile::kWriteError)) throw std::runtime_error("cannot save pair ROOT");output.publish();
}
}
int main(int argc,char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--help") {std::cout << "Usage: analyze_adc_pair_sums PEDESTAL_SUM.root PEAKS.tsv OUTPUT_DIR [--fixed-scales TABLE.tsv] [--pair 1,2] [--pair 5,6] [--bin-width 2] [--skip-empty] [--no-plots]\n";return 0;}
    if (argc < 4) return 1;
    try {gROOT->SetBatch(true);analyze(parse(argc,argv));}catch (const std::exception& e) {std::cerr << "analyze_adc_pair_sums: " << e.what() << '\n';return 1;}return 0;
}
