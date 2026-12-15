#include "AdcPeakFit.h"
#include <TFile.h>
#include <TH2D.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TParameter.h>
#include <TNamed.h>
#include <TRandom3.h>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <fstream>
#include <map>
#include <set>
#include <vector>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool b,const char* message){if(!b)throw std::runtime_error(message);}
int execute(const std::string& binary,const fs::path& events,const fs::path& fits,const fs::path& output,const fs::path& fixed={}){
    const auto pid=fork();require(pid>=0,"fork failed");if(pid==0){if(!fixed.empty()){execl(binary.c_str(),binary.c_str(),events.c_str(),"-",output.c_str(),"--fixed-scales",fixed.c_str(),"--no-plots",nullptr);_exit(127);}execl(binary.c_str(),binary.c_str(),events.c_str(),fits.c_str(),output.c_str(),"--no-plots",nullptr);_exit(127);}int status=0;require(waitpid(pid,&status,0)==pid,"wait failed");return WIFEXITED(status)?WEXITSTATUS(status):128;
}
struct Event{Long64_t id;std::array<double,19> q{};std::array<bool,19> valid{};};
int main(int argc,char** argv){
    if(argc!=2)return 1;
    std::string temporary="/tmp/artbl-qtc-pair-test.XXXXXX";if(!mkdtemp(temporary.data()))return 1;const fs::path dir(temporary);
    try{
        const std::array<std::string,4> names{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm"};
        const std::array<std::array<unsigned,2>,4> channels{{{17,9},{14,10},{12,16},{11,13}}};
        std::vector<Event> expected;std::map<unsigned,std::unique_ptr<TH1D>> histograms;
        for(const auto& pair:channels)for(unsigned ch:pair){histograms[ch]=std::make_unique<TH1D>(("qtc_ch"+std::to_string(ch)).c_str(),"",501,0,1002);histograms[ch]->SetDirectory(nullptr);}
        {TFile root((dir/"events.root").c_str(),"RECREATE");TTree mapping("channel_map","");std::string source="hr",detector;UInt_t ch=0;mapping.Branch("source",&source);mapping.Branch("channel",&ch);mapping.Branch("detector",&detector);
            for(unsigned p=0;p<4;++p)for(unsigned side=0;side<2;++side){detector=names[p]+"_"+std::to_string(side+1);ch=2*p+side;mapping.Fill();detector="qt_"+detector;ch=channels[p][side];mapping.Fill();}
            mapping.Write();
            TTree events("events","");Long64_t number=0;Bool_t hit[19]{};Double_t qtc[19]{};events.Branch("event_number",&number,"event_number/L");events.Branch("hr_has_hit",hit,"hr_has_hit[19]/O");events.Branch("hr_qtc_ns",qtc,"hr_qtc_ns[19]/D");
            const auto save=[&](Event frame){number=frame.id;for(unsigned c=0;c<19;++c){hit[c]=frame.valid[c];qtc[c]=frame.q[c];if(frame.valid[c]&&std::isfinite(frame.q[c])&&frame.q[c]>=0&&histograms.count(c))histograms[c]->Fill(frame.q[c]);}events.Fill();expected.push_back(frame);};
            TRandom3 random(84405);
            for(int i=0;i<5000;++i){Event frame{};frame.id=i/2;for(unsigned p=0;p<4;++p)for(unsigned side=0;side<2;++side){const unsigned c=channels[p][side];const double mode=(120+20*p)/(side+1.),width=4/(side+1.);double value;do{value=random.Landau(mode+.22278298*width,width);}while(value<0||value>1000);frame.valid[c]=true;frame.q[c]=value;}save(frame);}
            Event zero{};zero.id=7000;zero.valid[17]=zero.valid[9]=true;zero.q[17]=0;zero.q[9]=75;save(zero);
            Event one{};one.id=7001;one.valid[17]=true;one.q[17]=100;save(one);
            Event invalid{};invalid.id=7002;invalid.valid[17]=invalid.valid[9]=true;invalid.q[17]=110;invalid.q[9]=std::nan("");save(invalid);
            events.Write();
        }
        {TFile fits((dir/"fits.root").c_str(),"RECREATE");TNamed("events_input",(dir/"events.root").c_str()).Write();for(auto& [ch,h]:histograms){const bool first=ch==17||ch==14||ch==12||ch==11;auto fit=fitAdcComponent(*h,{first?90.:40.,first?300.:170.},true,"landau_ch"+std::to_string(ch));require(fit.status=="ok","fixture fit failed");h->Write();fit.curve->Write();fit.result->Write(("fit_result_ch"+std::to_string(ch)).c_str());}}
        const auto bytes=fs::file_size(dir/"events.root");const auto date=fs::last_write_time(dir/"events.root");
        require(execute(argv[1],dir/"events.root",dir/"fits.root",dir/"output")==0,"pair analysis failed");
        TFile out((dir/"output/qtc_pair_sums.root").c_str());TFile fits((dir/"fits.root").c_str());
        std::map<unsigned,unsigned> index;std::array<double,4> scales{};std::array<std::unique_ptr<TH1D>,4> audit;std::array<std::unique_ptr<TH2D>,4> correlations;
        for(unsigned p=0;p<4;++p){index[channels[p][0]]=p;const auto* a=fits.Get<TF1>(("landau_ch"+std::to_string(channels[p][0])).c_str());const auto* b=fits.Get<TF1>(("landau_ch"+std::to_string(channels[p][1])).c_str());scales[p]=a->GetParameter(1)/b->GetParameter(1);const auto* saved=out.Get<TParameter<double>>((names[p]+"__partner_scale").c_str());require(saved&&std::abs(saved->GetVal()-scales[p])<1e-12,"wrong scaling coefficient");auto* h=out.Get<TH1D>((names[p]+"__qtc_pair_sum").c_str());require(h,"missing sum spectrum");audit[p].reset(static_cast<TH1D*>(h->Clone(("audit"+std::to_string(p)).c_str())));audit[p]->SetDirectory(nullptr);audit[p]->Reset();}
        TTreeReader rows("qtc_pair_sums",&out);TTreeReaderValue<Long64_t> entry(rows,"event_entry"),event(rows,"event_number");TTreeReaderValue<UInt_t> ref(rows,"reference_ch"),partner(rows,"partner_ch");TTreeReaderValue<Double_t> q1(rows,"reference_qtc_ns"),q2(rows,"partner_qtc_ns"),scaled(rows,"partner_scaled_qtc_ns"),sum(rows,"sum_qtc_ns");std::set<std::pair<Long64_t,unsigned>> seen;unsigned count=0;
        while(rows.Next()){require(*entry>=0&&*entry<Long64_t(expected.size()),"bad event entry");const auto& frame=expected[*entry];const unsigned p=index.at(*ref);require(*event==frame.id&&*partner==channels[p][1]&&seen.emplace(*entry,p).second,"event mismatch/duplicate pair");require(frame.valid[*ref]&&frame.valid[*partner]&&std::isfinite(frame.q[*partner])&&frame.q[*ref]>0&&frame.q[*partner]>0,"invalid/missing event included");const double value=frame.q[*ref]+scales[p]*frame.q[*partner];require(std::abs(*q1-frame.q[*ref])<1e-12&&std::abs(*q2-frame.q[*partner])<1e-12&&std::abs(*scaled-scales[p]*frame.q[*partner])<1e-10&&std::abs(*sum-value)<1e-10,"incorrect event sum");audit[p]->Fill(value);++count;}
        require(rows.GetEntryStatus()==TTreeReader::kEntryBeyondEnd&&count==20000,"lost positive events or retained zero/missing values");
        for(unsigned p=0;p<4;++p){auto* h=out.Get<TH1D>((names[p]+"__qtc_pair_sum").c_str());for(int b=0;b<=h->GetNbinsX()+1;++b)require(h->GetBinContent(b)==audit[p]->GetBinContent(b),"wrong histogram bins");}
        require(out.Get<TNamed>("pmt_qtc_qtc_definition"),"missing raw PMT correlation definition");
        for(unsigned p=0;p<4;++p){
            auto* h=out.Get<TH2D>((names[p]+"__pmt_qtc_qtc").c_str());
            require(h&&h->GetEntries()==5000&&h->Integral()==5000,"PMT correlation lost pairs or kept zero/missing QTC");
            require(h->GetXaxis()->GetBinWidth(1)==2&&h->GetYaxis()->GetBinWidth(1)==2,"correlation bin width not inherited");
            require(std::string(h->GetXaxis()->GetTitle()).find("ch"+std::to_string(channels[p][0]))!=std::string::npos&&std::string(h->GetYaxis()->GetTitle()).find("ch"+std::to_string(channels[p][1]))!=std::string::npos,"wrong PMT correlation channel labels");
            correlations[p].reset(static_cast<TH2D*>(h->Clone(("expected_raw_pmt"+std::to_string(p)).c_str())));
            correlations[p]->SetDirectory(nullptr);correlations[p]->Reset();
            for(const auto& frame:expected){
                const auto a=channels[p][0],b=channels[p][1];
                if(frame.valid[a]&&frame.valid[b]&&std::isfinite(frame.q[a])&&std::isfinite(frame.q[b])&&frame.q[a]>0&&frame.q[b]>0)
                    correlations[p]->Fill(frame.q[a],frame.q[b]);
            }
            for(int b=0;b<h->GetNcells();++b)require(h->GetBinContent(b)==correlations[p]->GetBinContent(b),"PMT correlation joined different events, swapped channels, or scaled raw QTC");
            require(std::abs(h->GetCorrelationFactor()-correlations[p]->GetCorrelationFactor())<1e-12,"wrong raw QTC correlation coefficient");
        }
        {std::ifstream table(dir/"output/pmt_qtc_qtc_summary.tsv");std::string line;unsigned lines=0;while(std::getline(table,line))++lines;require(lines==5,"missing four-detector correlation summary");}
        out.Close();fits.Close();
        require(fs::file_size(dir/"events.root")==bytes&&fs::last_write_time(dir/"events.root")==date,"source events changed");
        fs::copy_file(dir/"events.root",dir/"different.root");require(execute(argv[1],dir/"different.root",dir/"fits.root",dir/"bad_source")!=0&&!fs::exists(dir/"bad_source"),"provenance mismatch accepted");
        {std::ofstream frozen(dir/"fixed.tsv");frozen<<"detector\treference_ch\tpartner_ch\tstatus\treference_scale\tpartner_scale\tsource_run\treference_mpv_ns\tpartner_mpv_ns\treference_fit_chi2_ndf\tpartner_fit_chi2_ndf\tcalibration_model\n";
            for(unsigned i=0;i<4;++i)frozen<<names[i]<<'\t'<<channels[i][0]<<'\t'<<channels[i][1]<<"\tok\t1\t3\t1172\t150\t50\t2\t3\tlandau\n";}
        require(execute(argv[1],dir/"different.root",dir/"missing.root",dir/"fixed_output",dir/"fixed.tsv")==0,"fixed gains rejected different run/no target fit");
        {TFile frozen((dir/"fixed_output/qtc_pair_sums.root").c_str());
            const auto* mode=frozen.Get<TNamed>("scale_mode");require(mode&&std::string(mode->GetTitle())=="fixed_reference"&&frozen.Get<TNamed>("fixed_scales_tsv"),"missing frozen calibration metadata");require(frozen.Get<TParameter<int>>("qtc_positive_required")->GetVal()==1,"missing positive QTC policy");
            for(unsigned p=0;p<4;++p){
                auto* h=frozen.Get<TH2D>((names[p]+"__pmt_qtc_qtc").c_str());require(h&&h->GetNcells()==correlations[p]->GetNcells(),"fixed-scale mode changed raw correlation axes");
                for(int b=0;b<h->GetNcells();++b)require(h->GetBinContent(b)==correlations[p]->GetBinContent(b),"gain=3 changed the unscaled PMT correlation");
            }
            TTreeReader r("qtc_pair_sums",&frozen);TTreeReaderValue<Double_t> a(r,"reference_qtc_ns"),b(r,"partner_qtc_ns"),sum(r,"sum_qtc_ns"),gain(r,"partner_scale");unsigned count=0;
            while(r.Next()){require(*gain==3&&std::abs(*sum-(*a+3*(*b)))<1e-10,"frozen QTC gain was refitted/incorrect");++count;}require(count==20000,"frozen mode changed event selection");}
        {std::ofstream bad(dir/"bad_fixed.tsv");bad<<"reference_ch\tpartner_ch\tstatus\treference_scale\tpartner_scale\tsource_run\n17\t9\tok\t1\t-2\t1172\n";}
        require(execute(argv[1],dir/"different.root",dir/"missing.root",dir/"bad_fixed",dir/"bad_fixed.tsv")!=0&&!fs::exists(dir/"bad_fixed"),"negative fixed gain accepted");
        {TFile modified((dir/"fits.root").c_str(),"UPDATE");auto* h=modified.Get<TH1D>("qtc_ch17");h->AddBinContent(1);h->Write("qtc_ch17",TObject::kOverwrite);}
        require(execute(argv[1],dir/"events.root",dir/"fits.root",dir/"stale")!=0&&!fs::exists(dir/"stale"),"stale calibration published");
        fs::remove_all(dir);std::cout<<"QTC pair sums: mapping, event identity, sums, raw PMT correlations, gain independence, zeros, missing hits and calibration checks passed\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<dir<<'\n';return 1;}
}
