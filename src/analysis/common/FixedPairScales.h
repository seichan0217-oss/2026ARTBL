#pragma once
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// A frozen table is deliberately independent of the target run's fit results.
class FixedPairScales {
public:
    using Row = std::map<std::string,std::string>;
    std::string text;
    int sourceRun = -1;
    std::map<std::pair<unsigned,unsigned>,Row> rows;
    explicit FixedPairScales(const std::filesystem::path& path) {
        std::ifstream file(path);if(!file)throw std::runtime_error("cannot read fixed scales: "+path.string());
        std::string line;std::vector<std::string> header;
        while(std::getline(file,line)) {
            text+=line+'\n';if(!line.empty()&&line.back()=='\r')line.pop_back();
            if(line.empty()||line[0]=='#')continue;
            const auto fields=split(line);
            if(header.empty()){header=fields;continue;}
            if(fields.size()!=header.size())throw std::runtime_error("malformed fixed scales TSV");
            Row row;for(std::size_t i=0;i<header.size();++i)if(!row.emplace(header[i],fields[i]).second)throw std::runtime_error("duplicate scales column");
            const auto a=channel(row.at("reference_ch")),b=channel(row.at("partner_ch"));
            const double scale=value(row,"partner_scale"),run=value(row,"source_run");
            if(a==b||row.at("status")!="ok"||scale<=0||value(row,"reference_scale")!=1||run<0||run>999999||run!=std::floor(run))throw std::runtime_error("invalid fixed pair scale");
            if(sourceRun>=0&&sourceRun!=static_cast<int>(run))throw std::runtime_error("mixed reference runs in fixed scales");
            sourceRun=static_cast<int>(run);
            if(!rows.emplace(std::make_pair(a,b),std::move(row)).second)throw std::runtime_error("duplicate fixed channel pair");
        }
        if(rows.empty())throw std::runtime_error("empty fixed scales TSV");
    }
    const Row& at(unsigned a,unsigned b) const {
        const auto found=rows.find({a,b});if(found==rows.end())throw std::runtime_error("missing fixed scale for ch"+std::to_string(a)+",ch"+std::to_string(b));return found->second;
    }
    static double value(const Row& row,const std::string& key) {
        const auto& s=row.at(key);std::size_t n=0;const double v=std::stod(s,&n);
        if(n!=s.size()||!std::isfinite(v))throw std::runtime_error("invalid fixed scale value for "+key);
        return v;
    }
private:
    static unsigned channel(const std::string& s) {const double v=value({{"ch",s}},"ch");if(v<0||v>31||v!=std::floor(v))throw std::runtime_error("invalid fixed scale channel");return static_cast<unsigned>(v);}
    static std::vector<std::string> split(const std::string& s) {std::vector<std::string> fields;std::istringstream in(s);for(std::string f;std::getline(in,f,'\t');)fields.push_back(f);return fields;}
};
