#include <TFile.h>
#include <TH2D.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TProfile.h>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <iostream>
#include <map>
#include <vector>
#include <array>
#include <cmath>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
namespace fs=std::filesystem;
void require(bool value,const std::string& message){if(!value)throw std::runtime_error(message);}
using Row=std::map<std::string,std::string>;
std::vector<Row> table(const fs::path& path){
    std::ifstream in(path);require(bool(in),"missing table "+path.string());
    const auto split=[](const std::string& line){std::vector<std::string> v;std::istringstream s(line);for(std::string f;std::getline(s,f,'\t');)v.push_back(f);return v;};
    std::string line;std::getline(in,line);const auto header=split(line);std::vector<Row> result;
    while(std::getline(in,line)){const auto fields=split(line);require(fields.size()==header.size(),"table column mismatch");Row row;for(unsigned i=0;i<header.size();++i)row[header[i]]=fields[i];result.push_back(row);}return result;
}
int execute(const std::vector<std::string>& args,const fs::path& log){
    auto pid=fork();require(pid>=0,"fork failed");if(pid==0){int fd=open(log.c_str(),O_CREAT|O_TRUNC|O_WRONLY,0600);if(fd<0||dup2(fd,1)<0||dup2(fd,2)<0)_exit(126);close(fd);std::vector<char*> raw;for(const auto& s:args)raw.push_back(const_cast<char*>(s.c_str()));raw.push_back(nullptr);execv(raw[0],raw.data());_exit(127);}int status=0;waitpid(pid,&status,0);return WIFEXITED(status)?WEXITSTATUS(status):128;
}
void fixtures(const fs::path& base){
    {TFile file((base/"amaneq.root").c_str(),"RECREATE");TTree t("tree","");UInt_t fem=0x0a0d,type=5,hbf=0;Bool_t has=true;std::vector<UInt_t> ch,tdc,tot,word;
        t.Branch("fem_id",&fem);t.Branch("fem_type",&type);t.Branch("hbf",&hbf);t.Branch("has_hbd1",&has);t.Branch("channel",&ch);t.Branch("tdc",&tdc);t.Branch("tot",&tot);t.Branch("word_type",&word);
        for(unsigned event=0;event<6;++event){ch.clear();tdc.clear();tot.clear();word.clear();for(unsigned c=0;c<19;++c){if(c==15||(event==1&&c==10)||(event==2&&c==7)||(event==3&&c==18))continue;ch.push_back(c);tdc.push_back((10000+10000*event+c+(event==0&&(c==2||c==3)?30:0))*1024);unsigned q=100+10*c+event;if(c==10&&event==4)q=0;tot.push_back(q*1024);word.push_back(0x0b);}t.Fill();}t.Write();}
    {TFile file((base/"rayraw.root").c_str(),"RECREATE");TTree t("tree","");UInt_t event=0,stamp=0;Bool_t has=true;std::vector<UInt_t> ch,adc;
        t.Branch("event_number",&event);t.Branch("has_stamp",&has);t.Branch("stamp",&stamp);t.Branch("adc_ch",&ch);t.Branch("adc",&adc);
        for(event=0;event<6;++event){stamp=(10000+10000*event-1000)/1024;ch.clear();adc.clear();for(unsigned i=0;i<60;++i){ch.push_back(13);adc.push_back(i==0?0:i==23?200:i==24?100+event:i==25?300:500);ch.push_back(14);adc.push_back(1);}t.Fill();}t.Write();}
    {std::ofstream out(base/"scales.tsv");out<<"reference_ch\tpartner_ch\tstatus\treference_scale\tpartner_scale\tsource_run\tdetector\tcalibration_model\n";
        const std::array<std::string,4> names{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm"};const std::array<unsigned,4> ch{9,11,13,16};for(unsigned i=0;i<4;++i)out<<ch[i]<<'\t'<<ch[i]+1<<"\tok\t1\t"<<i+2<<"\t1172\t"<<names[i]<<"\tlandau\n";}
}
int main(int argc,char** argv){
    if(argc!=4)return 1;
    std::string pattern="/tmp/artbl-detector-correlations.XXXXXX";if(!mkdtemp(pattern.data()))return 1;const fs::path base(pattern);
    try{
        fixtures(base);
        const auto bytes=fs::file_size(base/"rayraw.root"),date=fs::file_size(base/"amaneq.root");
        for(unsigned mode=0;mode<3;++mode){
            const std::string stem=mode==0?"tof_qtc":mode==1?"tof_adc":"adc_qtc";const auto output=base/stem;
            std::vector<std::string> command{argv[mode+1],(base/"amaneq.root").string()};if(mode)command.push_back((base/"rayraw.root").string());command.push_back(output.string());
            command.insert(command.end(),{"--detector-pairs","--qtc-scales",(base/"scales.tsv").string(),"--no-hr-sync","--no-plots"});
            if(mode)command.insert(command.end(),{"--adc","13","--peak-sum-points","3","--adc-window-start-ns","250","--adc-window-end-ns","410","--adc-sample-rate-mhz","75"});
            require(execute(command,base/(stem+".log"))==0,"batch failed: "+stem);
            unsigned roots=0;for(const auto& entry:fs::recursive_directory_iterator(output))if(entry.path().filename()==stem+".root")++roots;
            require(roots==(mode==1?10u:20u),"wrong detector pair/plot count");
            const auto first=output/"tof_1st_40mm__tof_1st_50mm"/(mode==1?"": "qtc_tof_1st_40mm");
            const auto rows=table(first/(stem+".tsv"));require(rows.size()==(mode==1?6u:5u),"missing QTC partner/unrelated detector changes selection");
            bool sawZero=false,sawMissingUnrelated=false;
            for(const auto& row:rows){const unsigned e=std::llround((std::stod(row.at("start_ns"))-10000.5)/10000);require(e<6,"bad event association");require(std::abs(std::stod(row.at("tof_ns"))-(e==0?32:2))<1e-9,"TOF does not use both end mean times");if(e==2)sawMissingUnrelated=true;
                if(mode){require(std::stod(row.at("adc"))==600+e&&std::stoul(row.at("adc_samples"))==3,"ADC channel/selection was changed or scaled");}
                if(mode!=1){const double q1=190+e,q2=e==4?0:200+e;require(std::abs(std::stod(row.at("qtc_ns"))-(q1+2*q2))<1e-8,"incorrect fixed-scale QTC sum");require(std::stod(row.at("qtc_partner_scale"))==2,"fixed gain changed");if(e==4)sawZero=true;}
            }
            require(sawMissingUnrelated&&(mode==1||sawZero),"unrelated missing hit or zero QTC removed");
            if(mode!=1){const auto mcp=output/"tof_1st_40mm__mcppmt/qtc_mcppmt";const auto rows=table(mcp/(stem+".tsv"));require(rows.size()==5,"MCP-PMT selected as two channels");for(const auto& row:rows){const unsigned e=std::llround((std::stod(row.at("start_ns"))-10000.5)/10000);require(std::stod(row.at("qtc_ns"))==280+e,"MCP-PMT was scaled/doubled");}
                TFile root((first/(stem+".root")).c_str());require(root.Get<TParameter<int>>("qtc_scale_source_run")->GetVal()==1172&&root.Get<TParameter<double>>("qtc_partner_scale")->GetVal()==2&&root.Get<TH2D>(stem.c_str())->GetEntries()==5,"missing scale metadata/counts");}
        }
        {
            const auto first=base/"tof_qtc/tof_1st_40mm__tof_1st_50mm/qtc_tof_1st_40mm/tof_qtc.root";
            TFile file(first.c_str());auto* h=file.Get<TH2D>("tof_qtc");auto* profile=file.Get<TProfile>("tof_qtc_profile");
            require(h&&profile&&h->GetYaxis()->GetXmin()==-10&&h->GetYaxis()->GetXmax()==10&&h->GetNbinsY()==200,"TOF panel axis differs from reference");
            require(profile->GetEntries()==5&&h->GetEntries()==5&&h->Integral()==4,"display range applied as event/profile cut");
            require(std::string(h->GetXaxis()->GetTitle())=="corrected QTC [ns]"&&file.Get<TParameter<int>>("fit_pedestal_fixed")->GetVal()==0,"QTC label/free pedestal wrong");
            require(file.Get<TNamed>("fit_status")&&std::string(file.Get<TNamed>("fit_function")->GetTitle()).find("sqrt")!=std::string::npos,"missing shared fit artifacts");
            TFile summary((base/"tof_qtc/summaries/detector_qtc_tof.root").c_str());
            require(!summary.IsZombie()&&summary.Get<TH2D>("tof_1st_40mm__mcppmt__mcppmt")&&summary.Get<TProfile>("tof_1st_40mm__mcppmt__tof_1st_40mm__profile"),"missing two-detector summary");
            const auto results=table(base/"tof_qtc/summaries/fit_results.tsv");require(results.size()==20,"wrong fit summary count");
            for(const auto& row:results)require(row.at("pedestal_fixed")=="0"&&row.at("matched_entries")==row.at("profile_entries"),"fit fixed pedestal or discarded TOF overflow");
        }
        // Single-channel legacy mode still has the original width and selection.
        const auto legacy=base/"legacy";
        require(execute({argv[1],(base/"amaneq.root").string(),legacy.string(),"--start","hr:0,hr:1","--stop","hr:2,hr:3","--qtc","hr:9","--no-hr-sync","--no-plots"},base/"legacy.log")==0,"legacy mode broken");
        const auto original=table(legacy/"tof_qtc.tsv");require(original.size()==6&&std::stod(original.front().at("qtc_ns"))==190&&!original.front().count("qtc_partner_scale"),"one-sided legacy result changed");
        // Default HR synchronization uses only the current pair, not all cached detectors.
        require(execute({argv[1],(base/"amaneq.root").string(),(base/"synced").string(),"--detector-pairs","--qtc-scales",(base/"scales.tsv").string(),"--no-plots"},base/"synced.log")==0,"synchronized mode failed");
        const auto synced=table(base/"synced/tof_1st_40mm__tof_1st_50mm/qtc_tof_1st_40mm/tof_qtc.tsv");require(synced.size()==4,"synchronization required unrelated detector channels or accepted the outlying hit");
        require(fs::file_size(base/"rayraw.root")==bytes&&fs::file_size(base/"amaneq.root")==date,"source ROOT modified");
        fs::remove_all(base);std::cout<<"Detector correlations: all pairs, means, QTC sums, MCP single, missing/zero hits, ADC unchanged and legacy mode passed\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"; fixtures "<<base<<'\n';return 1;}return 0;
}
