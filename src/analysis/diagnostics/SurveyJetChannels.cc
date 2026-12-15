#include "../common/HistogramLegend.h"
#include "OutputDirectory.h"
#include "RootInput.h"
#include <TH1D.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTreeReaderValue.h>
#include <nlohmann/json.hpp>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <regex>
#include <sstream>
#include <vector>

namespace {
namespace fs=std::filesystem;
using Json=nlohmann::ordered_json;
constexpr unsigned channels=128;
const std::array<std::string,4> categories{"xy_present","x_missing_only","y_missing_only","xy_missing"};
const std::array<std::pair<const char*,unsigned>,7> groups{{{"all",15},{"xy_present",1},{"x_missing_only",2},{"y_missing_only",4},{"xy_missing",8},{"x_missing_any",10},{"y_missing_any",12}}};
void require(bool ok,const std::string& message){if(!ok)throw std::runtime_error(message);}
void write(const TObject& object){require(object.Write()>0,"cannot write "+std::string(object.GetName()));}
double fraction(Long64_t n,Long64_t total){return total?double(n)/total:std::numeric_limits<double>::quiet_NaN();}
Json finite(double x){return std::isfinite(x)?Json(x):Json(nullptr);}
Long64_t sum(const std::array<Long64_t,4>& values,unsigned mask){Long64_t n=0;for(unsigned i=0;i<4;++i)if(mask&(1u<<i))n+=values[i];return n;}
struct Moments {
    Long64_t n=0;long double sx=0,sy=0,sxx=0,syy=0,sxy=0;
    void add(double x,double y){++n;sx+=x;sy+=y;sxx+=x*x;syy+=y*y;sxy+=x*y;}
    double pearson()const{if(n<2)return std::numeric_limits<double>::quiet_NaN();const auto vx=sxx-sx*sx/n,vy=syy-sy*sy/n;return vx>0&&vy>0?double((sxy-sx*sy/n)/std::sqrt(vx*vy)):std::numeric_limits<double>::quiet_NaN();}
    double meanDifference()const{return n?double((sx-sy)/n):std::numeric_limits<double>::quiet_NaN();}
    double stdDifference()const{return n?std::sqrt(std::max(0.L,(sxx+syy-2*sxy)/n-std::pow((sx-sy)/n,2))):std::numeric_limits<double>::quiet_NaN();}
};
struct Correlation {Moments stats;std::unique_ptr<TH2D> joint;std::unique_ptr<TH1D> difference;};
struct Channel {
    Long64_t hits=0;
    std::array<Long64_t,4> present{},trailing{},anyEdge{},capacity{};
    std::vector<Long64_t> multiplicity;
    std::unique_ptr<TH1D> maximum;
    std::array<Correlation,2> refs;
};
struct Category {
    Long64_t n=0,overflow=0,noLeading=0,noTdc=0,noStamp=0,otherLeading=0,candidateX=0,candidateY=0;
};
void draw1(TH1& h,bool log=false){gPad->SetMargin(.13,.04,.13,.08);gPad->SetLogy(log);h.SetLineColor(kBlue+1);h.SetLineWidth(2);h.SetMinimum(log?.5:0);h.SetMaximum(std::max(1.,h.GetBinContent(h.GetMaximumBin()))*(log?3:1.25));h.Draw("HIST");}
void draw2(TH2& h,bool log=true){gPad->SetMargin(.13,.17,.13,.08);gPad->SetLogz(log);h.GetZaxis()->SetTitleOffset(1.4);h.SetMinimum(log?.5:0);h.Draw("COLZ");}
void save(TCanvas& canvas,const OutputDirectory& out,const std::string& stem){for(const auto* ext:{".png",".pdf"})saveHistogramCanvas(canvas,out.file(stem+ext));}
void annotate(TH1& h,const std::string& rows){h.SetStats(false);artbl::plot::setHistogramSummaryRows(h,rows);}
std::unique_ptr<TH1D> asNs(const TH1D& counts,double tick,const std::string& name){
    auto ns=std::unique_ptr<TH1D>(static_cast<TH1D*>(counts.Clone(name.c_str())));ns->SetDirectory(nullptr);
    double stats[4]{};ns->GetStats(stats);ns->GetXaxis()->Set(ns->GetNbinsX(),0,counts.GetXaxis()->GetXmax()*tick);stats[2]*=tick;stats[3]*=tick*tick;ns->PutStats(stats);ns->GetXaxis()->SetTitle("Maximum leading TDC per record [ns]");return ns;
}
void analyze(const fs::path& cfgPath,const std::array<fs::path,2>& inputs,const fs::path& destination,bool plots){
    Json cfg;{std::ifstream f(cfgPath);require(bool(f),"cannot open configuration");f>>cfg;}
    const double tick=cfg.at("tdc").at("nominal_tick_ns");const unsigned modulus=cfg.at("tdc").at("count_modulus");
    const auto settings=cfg.at("channel_survey");const unsigned width=settings.at("tdc_bin_width_counts"),corrWidth=settings.at("correlation_bin_width_counts"),floorChannels=settings.at("plot_channels_min");
    const double zoomLow=settings.at("tdc_display_range_ns").at(0),zoomHigh=settings.at("tdc_display_range_ns").at(1);
    const double diffLow=settings.at("difference_display_range_ns").at(0),diffHigh=settings.at("difference_display_range_ns").at(1);
    require(std::isfinite(tick)&&tick>0&&modulus==32768&&width>0&&modulus%width==0&&corrWidth>0&&modulus%corrWidth==0&&floorChannels>0&&floorChannels<=channels,"invalid survey settings");
    require(zoomLow>=0&&zoomHigh>zoomLow&&zoomHigh<=modulus*tick&&std::isfinite(diffLow)&&std::isfinite(diffHigh)&&diffLow<diffHigh,"invalid display ranges");
    OutputDirectory out(destination,true);
    TFile root(out.file("jet_channel_survey.root").c_str(),"CREATE");require(!root.IsZombie(),"cannot create output ROOT");
    write(TNamed("configuration_json",cfg.dump(2).c_str()));write(TNamed("definition","All records in each decoded stream independently, without MCP/finger selection or stamp matching. Missing X/Y means no leading in mapped reference channel anywhere in the record. Maximum raw leading TDC selected independently per channel, no TDC gate or modulo unwrap. Correlations pair maxima within the same record only; difference is (channel_count-reference_count)*configured tick. Trailing presence and >=16-hit counts are diagnostics, not proof of an overflow cause. Reference candidate wire groups are hypotheses, not calibrated mappings."));
    Json report={{"selection","all_records_no_timestamp_or_physics_selection"},{"missing_definition","no leading hit anywhere in the record"},{"tick_ns",tick},{"streams",Json::object()}};
    std::ofstream stats(out.file("channel_summary.tsv")),condition(out.file("conditional_presence.tsv")),groupTable(out.file("missing_xy_summary.tsv")),correlations(out.file("correlations.tsv")),multiplicityTable(out.file("multiplicity.tsv"));
    for(auto* f:{&stats,&condition,&groupTable,&correlations,&multiplicityTable}){f->exceptions(std::ios::failbit|std::ios::badbit);*f<<std::setprecision(17);}
    stats<<"stream\tchannel\ttotal_records\tleading_records\tleading_fraction\tleading_hits\ttrailing_records\tany_tdc_records\tat_least_16_leading_records\tcapacity_fraction_all\tcapacity_fraction_given_hit\tmaximum_tdc_peak_count\tmaximum_tdc_peak_ns\n";
    condition<<"stream\tgroup\tchannel\tgroup_records\tleading_records\tleading_fraction\tleading_fraction_error\ttrailing_records\tany_tdc_records\tat_least_16_leading_records\n";
    groupTable<<"stream\tgroup\trecords\toverflow_records\tno_leading_any_channel\tno_tdc_any_channel\tno_stamp\tother_channels_have_leading\tother_x_candidates_have_leading\tother_y_candidates_have_leading\n";
    correlations<<"stream\tchannel\treference_channel\tpaired_records\tpearson\tmean_tdc_difference_ns\tstd_tdc_difference_ns\n";
    multiplicityTable<<"stream\tchannel\tleading_hits_per_record\trecords\n";
    for(unsigned board=0;board<2;++board){
        const std::string stream="rayraw"+std::to_string(board+1),chamber=board?"Downstream":"Upstream";
        unsigned refX=channels,refY=channels;for(const auto& p:cfg.at("planes"))if(p.at("stream")==stream){if(p.at("coordinate")=="x")refX=p.at("channel");else if(p.at("coordinate")=="y")refY=p.at("channel");}
        require(refX<channels&&refY<channels&&refX!=refY,"missing reference X/Y channels");const std::array<unsigned,2> refs{refX,refY};
        std::array<std::vector<unsigned>,2> candidates;
        const bool hasCandidates=settings.at("candidate_groups").contains(stream);
        if(hasCandidates)for(unsigned a=0;a<2;++a){candidates[a]=settings["candidate_groups"][stream][a?"y":"x"].get<std::vector<unsigned>>();for(auto ch:candidates[a])require(ch<channels,"invalid candidate channel");}
        RootInput source(inputs[board],{"event_number","overflow","has_stamp","tdc_lead_ch","tdc_lead","tdc_trail_ch","tdc_trail"});
        std::string title="Run";std::smatch match;const auto fileName=inputs[board].filename().string();if(std::regex_search(fileName,match,std::regex("run([0-9]{6})")))title="Run "+match[1].str();
        std::array<Channel,channels> data;std::array<Category,4> categoryStats{};unsigned displayed=floorChannels;
        for(unsigned ch=0;ch<channels;++ch){auto& p=data[ch];p.maximum=std::make_unique<TH1D>((stream+"_ch"+std::to_string(ch)+"_maximum_counts").c_str(),(title+";Maximum leading TDC per record [count];hits").c_str(),modulus/width,0,modulus);p.maximum->SetDirectory(nullptr);p.maximum->Sumw2();}
        root.cd();write(TNamed((stream+"_input").c_str(),fs::canonical(inputs[board]).c_str()));
        TTree audit((stream+"_record_audit").c_str(),"All raw records, no physical-event association; category 0=XY,1=X missing only,2=Y missing only,3=both missing");
        Long64_t index=-1;UInt_t event=0;Bool_t overflow=false,hasStamp=false;Int_t category=0;
        std::array<UInt_t,channels> leading{},trailing{};std::array<Int_t,channels> maxima{},maxIndex{};
        audit.Branch("source_entry",&index);audit.Branch("raw_event_number",&event);audit.Branch("overflow",&overflow);audit.Branch("has_stamp",&hasStamp);audit.Branch("xy_category",&category);
        audit.Branch("leading_count",leading.data(),"leading_count[128]/i");audit.Branch("trailing_count",trailing.data(),"trailing_count[128]/i");audit.Branch("maximum_tdc_count",maxima.data(),"maximum_tdc_count[128]/I");audit.Branch("maximum_vector_index",maxIndex.data(),"maximum_vector_index[128]/I");
        TTreeReader r(source.tree());TTreeReaderValue<UInt_t> number(r,"event_number");TTreeReaderValue<Bool_t> over(r,"overflow"),stamp(r,"has_stamp");
        TTreeReaderValue<std::vector<UInt_t>> lc(r,"tdc_lead_ch"),lv(r,"tdc_lead"),tc(r,"tdc_trail_ch"),tv(r,"tdc_trail");
        Long64_t records=0;
        while(r.Next()){
            require(lc->size()==lv->size()&&tc->size()==tv->size(),"inconsistent TDC vectors");leading.fill(0);trailing.fill(0);maxima.fill(-1);maxIndex.fill(-1);
            for(std::size_t i=0;i<lc->size();++i){const auto ch=(*lc)[i],v=(*lv)[i];require(ch<channels&&v<modulus,"invalid leading data");++leading[ch];if(int(v)>maxima[ch]){maxima[ch]=v;maxIndex[ch]=i;}displayed=std::max(displayed,ch+1);}
            for(std::size_t i=0;i<tc->size();++i){const auto ch=(*tc)[i];require(ch<channels&&(*tv)[i]<modulus,"invalid trailing data");++trailing[ch];displayed=std::max(displayed,ch+1);}
            category=leading[refX]?(leading[refY]?0:2):(leading[refY]?1:3);auto& group=categoryStats[category];++group.n;group.overflow+=*over;group.noLeading+=lc->empty();group.noTdc+=lc->empty()&&tc->empty();group.noStamp+=!*stamp;
            bool other=false;for(unsigned ch=0;ch<channels;++ch)if(ch!=refX&&ch!=refY&&leading[ch])other=true;group.otherLeading+=other;
            for(unsigned a=0;a<2;++a){bool present=false;for(auto ch:candidates[a])if(ch!=refs[a]&&leading[ch])present=true;if(a)group.candidateY+=present;else group.candidateX+=present;}
            for(unsigned ch=0;ch<channels;++ch){auto& p=data[ch];p.hits+=leading[ch];p.present[category]+=leading[ch]>0;p.trailing[category]+=trailing[ch]>0;p.anyEdge[category]+=leading[ch]>0||trailing[ch]>0;p.capacity[category]+=leading[ch]>=16;
                if(p.multiplicity.size()<=leading[ch])p.multiplicity.resize(leading[ch]+1);
                ++p.multiplicity[leading[ch]];
                if(maxima[ch]<0)continue;
                p.maximum->Fill(maxima[ch]);
                for(unsigned a=0;a<2;++a)if(maxima[refs[a]]>=0){auto& corr=p.refs[a];corr.stats.add(maxima[ch],maxima[refs[a]]);
                    if(!corr.joint){const auto stem=stream+"_ch"+std::to_string(ch)+"_vs_ch"+std::to_string(refs[a]);corr.joint=std::make_unique<TH2D>((stem+"_maximum_ns").c_str(),(title+";ch"+std::to_string(refs[a])+" maximum TDC [ns];ch"+std::to_string(ch)+" maximum TDC [ns];Records / bin").c_str(),modulus/corrWidth,0,modulus*tick,modulus/corrWidth,0,modulus*tick);corr.joint->SetDirectory(nullptr);
                        corr.difference=std::make_unique<TH1D>((stem+"_difference_ns").c_str(),(title+";(channel TDC - reference TDC) [ns];Records / bin").c_str(),2*modulus/width+1,(-modulus-.5*width)*tick,(modulus+.5*width)*tick);corr.difference->SetDirectory(nullptr);}
                    corr.joint->Fill(maxima[refs[a]]*tick,maxima[ch]*tick);corr.difference->Fill((maxima[ch]-maxima[refs[a]])*tick);
                }
            }
            index=r.GetCurrentEntry();event=*number;overflow=*over;hasStamp=*stamp;require(audit.Fill()>0,"cannot fill audit");++records;
        }
        source.checkEnd(r);require(records==source.tree()->GetEntries(),"lost source records");root.cd();write(audit);audit.SetDirectory(nullptr);
        Json boardReport={{"records",records},{"x_reference_channel",refX},{"y_reference_channel",refY},{"candidate_groups_are_reference_hypotheses",hasCandidates},{"groups",Json::object()},{"channels",Json::array()}};
        std::array<TH2D*,3> matrices{};std::array<std::unique_ptr<TH2D>,3> ownedMatrices;
        for(unsigned m=0;m<3;++m){const auto stem=stream+(m==0?"_conditional_leading_percent":m==1?"_conditional_any_edge_percent":"_conditional_capacity_percent");ownedMatrices[m]=std::make_unique<TH2D>(stem.c_str(),(title+";Channel;Record group;Records with hit [%]").c_str(),channels,-.5,channels-.5,groups.size()+1,-.5,groups.size()+.5);matrices[m]=ownedMatrices[m].get();matrices[m]->SetDirectory(nullptr);matrices[m]->GetYaxis()->SetBinLabel(groups.size()+1," ");}
        for(unsigned g=0;g<groups.size();++g){const auto [groupName,mask]=groups[g];Category total;for(unsigned c=0;c<4;++c)if(mask&(1u<<c)){const auto& x=categoryStats[c];total.n+=x.n;total.overflow+=x.overflow;total.noLeading+=x.noLeading;total.noTdc+=x.noTdc;total.noStamp+=x.noStamp;total.otherLeading+=x.otherLeading;total.candidateX+=x.candidateX;total.candidateY+=x.candidateY;}
            boardReport["groups"][groupName]={{"records",total.n},{"overflow_records",total.overflow},{"no_leading_any_channel",total.noLeading},{"no_tdc_any_channel",total.noTdc},{"no_stamp",total.noStamp},{"other_channels_have_leading",total.otherLeading},{"other_x_candidates_have_leading",hasCandidates?Json(total.candidateX):Json(nullptr)},{"other_y_candidates_have_leading",hasCandidates?Json(total.candidateY):Json(nullptr)}};
            groupTable<<stream<<'\t'<<groupName<<'\t'<<total.n<<'\t'<<total.overflow<<'\t'<<total.noLeading<<'\t'<<total.noTdc<<'\t'<<total.noStamp<<'\t'<<total.otherLeading<<'\t'<<(hasCandidates?std::to_string(total.candidateX):"n/a")<<'\t'<<(hasCandidates?std::to_string(total.candidateY):"n/a")<<'\n';
            for(auto* h:matrices)h->GetYaxis()->SetBinLabel(g+1,(std::string(groupName)+" (N="+std::to_string(total.n)+")").c_str());
            for(unsigned ch=0;ch<channels;++ch){const auto& p=data[ch];const auto n=sum(p.present,mask),trail=sum(p.trailing,mask),any=sum(p.anyEdge,mask),cap=sum(p.capacity,mask);const auto f=fraction(n,total.n);
                condition<<stream<<'\t'<<groupName<<'\t'<<ch<<'\t'<<total.n<<'\t'<<n<<'\t'<<f<<'\t'<<(total.n?std::sqrt(f*(1-f)/total.n):std::numeric_limits<double>::quiet_NaN())<<'\t'<<trail<<'\t'<<any<<'\t'<<cap<<'\n';
                matrices[0]->SetBinContent(ch+1,g+1,total.n?100*f:-1);matrices[1]->SetBinContent(ch+1,g+1,total.n?100*fraction(any,total.n):-1);matrices[2]->SetBinContent(ch+1,g+1,total.n?100*fraction(cap,total.n):-1);
            }
        }
        for(unsigned m=0;m<3;++m){auto* h=matrices[m];h->SetMinimum(0);h->SetMaximum(100);annotate(*h,chamber+" ("+stream+")\nTotal records = "+std::to_string(records));root.cd();write(*h);
            if(plots){TCanvas canvas(h->GetName(),"Conditional channel presence",1800,850);gPad->SetMargin(.13,.16,.13,.08);h->GetXaxis()->SetRangeUser(-.5,displayed-.5);h->GetYaxis()->SetLabelSize(.025);h->Draw("COLZ");save(canvas,out,h->GetName());}}
        TH1D occupancy((stream+"_leading_record_fraction").c_str(),(title+";Channel;Records with leading hit [%]").c_str(),channels,-.5,channels-.5);
        TH1D saturation((stream+"_capacity_given_hit_fraction").c_str(),(title+";Channel;Records at >=16 hits / hit records [%]").c_str(),channels,-.5,channels-.5);
        TH2D multiplicity((stream+"_leading_multiplicity").c_str(),(title+";Channel;Leading hits per record (64 = >=64);Records / bin").c_str(),channels,-.5,channels-.5,65,-.5,64.5);
        for(unsigned ch=0;ch<channels;++ch){auto& p=data[ch];const auto n=sum(p.present,15),cap=sum(p.capacity,15);occupancy.SetBinContent(ch+1,100*fraction(n,records));occupancy.SetBinError(ch+1,records?100*std::sqrt(fraction(n,records)*(1-fraction(n,records))/records):0);saturation.SetBinContent(ch+1,n?100*fraction(cap,n):0);
            const double mode=n?p.maximum->GetBinCenter(p.maximum->GetMaximumBin()):std::numeric_limits<double>::quiet_NaN();stats<<stream<<'\t'<<ch<<'\t'<<records<<'\t'<<n<<'\t'<<fraction(n,records)<<'\t'<<p.hits<<'\t'<<sum(p.trailing,15)<<'\t'<<sum(p.anyEdge,15)<<'\t'<<cap<<'\t'<<fraction(cap,records)<<'\t'<<fraction(cap,n)<<'\t'<<mode<<'\t'<<mode*tick<<'\n';
            Json row={{"channel",ch},{"leading_records",n},{"leading_hits",p.hits},{"trailing_records",sum(p.trailing,15)},{"at_least_16_leading_records",cap},{"references",Json::array()}};
            for(std::size_t k=0;k<p.multiplicity.size();++k){multiplicityTable<<stream<<'\t'<<ch<<'\t'<<k<<'\t'<<p.multiplicity[k]<<'\n';const int bin=multiplicity.GetBin(ch+1,std::min<std::size_t>(k,64)+1);multiplicity.SetBinContent(bin,multiplicity.GetBinContent(bin)+p.multiplicity[k]);}
            auto ns=asNs(*p.maximum,tick,stream+"_ch"+std::to_string(ch)+"_maximum_ns");
            for(auto* h:{p.maximum.get(),ns.get()}){std::ostringstream note;note<<chamber<<" ch"<<ch<<"\nEvents = "<<n<<"\nTotal records = "<<records<<"\nEntries = "<<n<<"\nStd Dev = "<<artbl::plot::number(artbl::plot::fullStdDev(*h)[0])<<"\nAt >=16 hits = "<<cap;annotate(*h,note.str());root.cd();write(*h);}
            for(unsigned a=0;a<2;++a){auto& c=p.refs[a];correlations<<stream<<'\t'<<ch<<'\t'<<refs[a]<<'\t'<<c.stats.n<<'\t'<<c.stats.pearson()<<'\t'<<c.stats.meanDifference()*tick<<'\t'<<c.stats.stdDifference()*tick<<'\n';row["references"].push_back({{"reference_channel",refs[a]},{"paired_records",c.stats.n},{"pearson",finite(c.stats.pearson())},{"mean_tdc_difference_ns",finite(c.stats.meanDifference()*tick)},{"std_tdc_difference_ns",finite(c.stats.stdDifference()*tick)}});
                if(c.joint){annotate(*c.joint,chamber+" ch"+std::to_string(ch)+" / ch"+std::to_string(refs[a])+"\nPaired records = "+std::to_string(c.stats.n)+"\nPearson = "+artbl::plot::number(c.stats.pearson()));annotate(*c.difference,chamber+" ch"+std::to_string(ch)+" - ch"+std::to_string(refs[a])+"\nEntries = "+std::to_string(c.stats.n)+"\nMean = "+artbl::plot::number(c.stats.meanDifference()*tick)+" ns\nStd Dev = "+artbl::plot::number(c.stats.stdDifference()*tick)+" ns");root.cd();write(*c.joint);write(*c.difference);}}
            boardReport["channels"].push_back(row);
            if(ch<displayed){const auto stem=stream+"_ch"+std::to_string(ch);TH1D mult((stem+"_multiplicity").c_str(),(title+";Leading hits per record;Records / bin").c_str(),std::max<std::size_t>(1,p.multiplicity.size()),-.5,std::max<std::size_t>(1,p.multiplicity.size())-.5);mult.SetDirectory(nullptr);mult.Sumw2();for(std::size_t k=0;k<p.multiplicity.size();++k){mult.SetBinContent(k+1,p.multiplicity[k]);mult.SetBinError(k+1,std::sqrt(double(p.multiplicity[k])));}mult.SetEntries(records);annotate(mult,chamber+" ch"+std::to_string(ch)+"\nTotal records = "+std::to_string(records)+"\nZero-hit records = "+std::to_string(records-n)+"\nAt >=16 hits = "+std::to_string(cap));root.cd();write(mult);
                if(!plots)continue;
                TCanvas canvas((stem+"_maximum_and_multiplicity").c_str(),"Maximum and multiplicity",1800,700);canvas.Divide(2,1);canvas.cd(1);draw1(*ns,true);canvas.cd(2);draw1(mult,true);save(canvas,out,"channel_"+stem+"_maximum_and_multiplicity");
                TCanvas joint((stem+"_references").c_str(),"Within-record reference correlations",1800,1200);joint.Divide(2,2);for(unsigned a=0;a<2;++a){auto& c=p.refs[a];if(!c.joint)continue;joint.cd(2*a+1);draw2(*c.joint);joint.cd(2*a+2);c.difference->GetXaxis()->SetRangeUser(diffLow,diffHigh);draw1(*c.difference,true);}save(joint,out,"correlation_"+stem+"_references");
            }
        }
        for(auto* h:{&occupancy,&saturation}){annotate(*h,chamber+" ("+stream+")\nTotal records = "+std::to_string(records));h->SetDirectory(nullptr);root.cd();write(*h);}
        annotate(multiplicity,chamber+" ("+stream+")\nTotal records = "+std::to_string(records));multiplicity.SetDirectory(nullptr);root.cd();write(multiplicity);
        if(plots){TCanvas canvas((stream+"_occupancy").c_str(),"All-channel occupancy",1800,1200);canvas.Divide(1,3);canvas.cd(1);occupancy.GetXaxis()->SetRangeUser(-.5,displayed-.5);occupancy.SetMaximum(105);draw1(occupancy);canvas.cd(2);saturation.GetXaxis()->SetRangeUser(-.5,displayed-.5);draw1(saturation);canvas.cd(3);multiplicity.GetXaxis()->SetRangeUser(-.5,displayed-.5);multiplicity.GetYaxis()->SetRangeUser(-.5,20.5);draw2(multiplicity);save(canvas,out,stream+"_occupancy");
            const auto book=out.file(stream+"_maximum_tdc_ns.pdf");TCanvas pages((stream+"_maximum_pages").c_str(),"All-channel maximum TDC",1800,1200);pages.Print((book.string()+"[").c_str());for(unsigned start=0;start<displayed;start+=8){pages.Clear();pages.Divide(4,2);std::vector<std::unique_ptr<TH1D>> hs;for(unsigned j=start;j<std::min(start+8,displayed);++j){hs.push_back(asNs(*data[j].maximum,tick,stream+"_page_ch"+std::to_string(j)));annotate(*hs.back(),chamber+" ch"+std::to_string(j)+"\nEvents = "+std::to_string(sum(data[j].present,15)));pages.cd(j-start+1);hs.back()->GetXaxis()->SetRangeUser(zoomLow,zoomHigh);draw1(*hs.back(),true);}saveHistogramCanvas(pages,book);pages.Clear();}pages.Print((book.string()+"]").c_str());}
        report["streams"][stream]=boardReport;
        std::cout<<stream<<": records="<<records<<", XY="<<categoryStats[0].n<<", X missing only="<<categoryStats[1].n<<", Y missing only="<<categoryStats[2].n<<", both missing="<<categoryStats[3].n<<'\n';
    }
    {std::ofstream f(out.file("summary.json"));f<<report.dump(2)<<'\n';}{std::ofstream f(out.file("config_used.json"));f<<cfg.dump(2)<<'\n';}
    for(auto* f:{&stats,&condition,&groupTable,&correlations,&multiplicityTable})f->close();
    root.Close();require(!root.TestBit(TFile::kWriteError),"output ROOT write failure");out.publish();
}
}
int main(int argc,char** argv){
    if(argc==2&&std::string_view(argv[1])=="--help"){std::cout<<"Usage: survey_jet_channels CONFIG.json RAYRAW1.root RAYRAW2.root OUT_DIR [--no-plots]\nAll records independently, all 128 encoded channels; no physics/stamp or TDC-window cut.\n";return 0;}
    try{require(argc==5||(argc==6&&std::string_view(argv[5])=="--no-plots"),"need CONFIG RAYRAW1.root RAYRAW2.root OUT_DIR [--no-plots]");gROOT->SetBatch(true);gStyle->SetPalette(kViridis);analyze(argv[1],{argv[2],argv[3]},argv[4],argc==5);}catch(const std::exception& e){std::cerr<<"survey_jet_channels: "<<e.what()<<'\n';return 1;}return 0;
}
