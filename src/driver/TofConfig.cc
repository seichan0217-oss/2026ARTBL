#include "Driver.h"
#include <regex>
namespace artbl::cli {
    Json fitDefaults() {
        return {{"enabled",true},{"range_ns",Json::array({nullptr,nullptr})},{"min_bin_entries",5},{"min_points",6},
        {"pedestal_ns",0.0},{"fix_pedestal",false},{"pedestal_limits_ns",Json::array({nullptr,nullptr})}};
    }
    static void bounds(const Json& limits, const std::string& label) {
        ensure(limits.is_array() && limits.size()==2, label + " requires [minimum, maximum]");
        for (const auto& value : limits) ensure(value.is_null() || finite(value), label + " bounds must be finite or null");
        ensure(limits[0].is_null() || limits[1].is_null() || limits[0].get<double>() < limits[1].get<double>(), label + " requires minimum < maximum");
    }
    Json checkedFit(const Json& value, const Json& base) {
        const auto known=fitDefaults();
        ensure(value.is_object(), "QTC fit settings must be an object");
        Json result=base.is_null()?known:base;
        for (const auto& item:value.items()) {
            ensure(known.contains(item.key()), "Unknown QTC fit setting: " + item.key());
            result[item.key()]=item.value();
        }
        for (const auto* key:{"enabled","fix_pedestal"}) ensure(result[key].is_boolean(), std::string("tof_pairs.fit.")+key+" must be true or false");
        ensure(integer(result["min_bin_entries"],2,1000000) && integer(result["min_points"],4,1000000), "Invalid minimum statistics for QTC fit");
        ensure(finite(result["pedestal_ns"]), "QTC fit pedestal_ns must be finite");
        for (const auto* key:{"range_ns","pedestal_limits_ns"}) bounds(result[key], std::string("QTC fit ")+key);
        return result;
    }
    Json normalizeTofPairs(Json config) {
        if (config.is_null()) config=Json::object();
        Json detectors=Json::array();
        for (const auto* name:{"tof_1st_40mm","tof_1st_50mm","tof_2nd_50mm","tof_1st_120mm","mcppmt"}) {
            std::string n=name;
            Json sides=n=="mcppmt"?Json::array({n}):Json::array({n+"_1",n+"_2"});
            detectors.push_back({{"name",n},{"sides",sides}});
        }
        Json cuts=Json::object();
        for(const auto& d:detectors)for(const auto& side:d["sides"])cuts[string(side)]=Json::array({nullptr,nullptr});
        defaults(config,{{"detectors",detectors},{"qtc_cuts_ns",cuts},{"pair_qtc_cuts_ns",Json::object()},{"regions",Json::array()},
        {"tof_axis",{{"bins",200},{"min",-10},{"max",10}}},{"qtc_axis",{{"bins",400},{"min",0},{"max",400}}},
        {"qtc_qtc_axis",{{"bins",400},{"min",0},{"max",800}}},{"plots",true},{"fit",fitDefaults()},
        {"fit_by_side",Json::object()},{"fit_by_pair",Json::object()}});
        detectors=config["detectors"];
        ensure(detectors.is_array()&&detectors.size()==5,"tof_pairs.detectors requires four double-ended TOFs and one MCP-PMT");
        std::set<std::string> names,sides;
        unsigned one=0,two=0;
        const std::regex identifier("[a-z][a-z0-9_]*");
        for(const auto& d:detectors) {
            const auto name=string(d.at("name"));
            const auto& ends=d.at("sides");
            ensure(std::regex_match(name,identifier)&&name.find("__")==std::string::npos&&names.insert(name).second,"Invalid/duplicate detector name");
            ensure(ends.is_array()&&(ends.size()==1||ends.size()==2),name+".sides must list one or two readouts");
            one+=ends.size()==1;
            two+=ends.size()==2;
            for(const auto& side:ends)ensure(side.is_string()&&std::regex_match(string(side),identifier)&&sides.insert(string(side)).second,"Invalid/duplicate readout name");
        }
        ensure(one==1&&two==4&&sides.size()==9,"Expected distinct readout ends (2+2+2+2+1)");
        const auto checkCuts=[&](const Json& values,const std::set<std::string>& allowed) {
            ensure(values.is_object(),"QTC cuts must map readout names to bounds");
            for(const auto& item:values.items()) {
                ensure(allowed.count(item.key()),"QTC cut side does not belong to the selected detectors: "+item.key());
                bounds(item.value(),"QTC cut for "+item.key());
            }
        };
        checkCuts(config["qtc_cuts_ns"],sides);
        std::map<std::string,std::set<std::string>> pairs;
        for(unsigned a=0;a<5;++a)for(unsigned b=a+1;b<5;++b) {
            auto& values=pairs[string(detectors[a]["name"])+"__"+string(detectors[b]["name"])];
            for(unsigned d:{a,b})for(const auto& side:detectors[d]["sides"])values.insert(string(side));
        }
        ensure(config["pair_qtc_cuts_ns"].is_object(),"tof_pairs.pair_qtc_cuts_ns must be an object");
        for(const auto& item:config["pair_qtc_cuts_ns"].items()) {
            ensure(pairs.count(item.key()),"Unknown TOF pair: "+item.key());
            checkCuts(item.value(),pairs.at(item.key()));
        }
        const auto& regions=config["regions"];
        ensure(regions.is_array()&&regions.size()<=32,"tof_pairs.regions requires up to 32 regions");
        std::set<std::string> regionNames;
        for(const auto& r:regions) {
            ensure(r.is_object()&&r.size()==5,"Each region requires exactly five fields");
            for(const auto* key:{"name","reference_pair","qtc_side","qtc_ns","tof_ns"})ensure(r.contains(key),"Missing region field");
            const auto name=string(r["name"]),pair=string(r["reference_pair"]),side=string(r["qtc_side"]);
            ensure(std::regex_match(name,identifier)&&name!="comparison"&&regionNames.insert(name).second,"Invalid/duplicate region name");
            ensure(pairs.count(pair)&&pairs.at(pair).count(side),"Invalid region reference pair/readout");
            bounds(r["qtc_ns"],"Region QTC");
            bounds(r["tof_ns"],"Region TOF");
            bool bounded=false;
            for(const auto* key:{"qtc_ns","tof_ns"})for(const auto& v:r[key])bounded|=!v.is_null();
            ensure(bounded,"A region must have at least one QTC or TOF bound");
        }
        for(const auto* name:{"tof_axis","qtc_axis","qtc_qtc_axis"}) {
            const auto& axis=config[name];
            ensure(axis.is_object()&&integer(axis.at("bins"),1,10000)&&finite(axis.at("min"))&&finite(axis.at("max")),std::string("Invalid tof_pairs.")+name);
            ensure(axis["min"].get<double>()<axis["max"].get<double>()&&std::isfinite(axis["max"].get<double>()-axis["min"].get<double>()),"TOF axis requires finite minimum < maximum");
        }
        ensure(config["tof_axis"]["bins"].get<long long>()*config["qtc_axis"]["bins"].get<long long>()<=1000000,"TOF axes exceed 1000000 cells");
        const auto n=config["qtc_qtc_axis"]["bins"].get<long long>();
        ensure(n*n<=1000000,"QTC-QTC axes exceed 1000000 cells");
        ensure(config["plots"].is_boolean(),"tof_pairs.plots must be true or false");
        config["fit"]=checkedFit(config["fit"]);
        ensure(config["fit_by_side"].is_object()&&config["fit_by_pair"].is_object(),"TOF fit overrides must be objects");
        for(const auto& item:config["fit_by_side"].items()) {
            ensure(sides.count(item.key()),"Unknown fit readout");
            checkedFit(item.value(),config["fit"]);
        }
        for(const auto& item:config["fit_by_pair"].items()) {
            ensure(pairs.count(item.key())&&item.value().is_object(),"Unknown fit pair");
            for(const auto& side:item.value().items()) {
                ensure(pairs.at(item.key()).count(side.key()),"Unknown pair fit readout");
                checkedFit(side.value(),checkedFit(config["fit_by_side"].value(side.key(),Json::object()),config["fit"]));
            }
        }
        return config;
    }
    static std::string tableValue(const Json& value) {
        return value.is_null()?"-":text(value);
    }
    std::string tofPairTable(const Json& c) {
        std::ostringstream out;
        out<<"pair\tdetector\tside\tqtc_min_ns\tqtc_max_ns\n";
        std::map<std::string,std::string> owner;
        for(const auto& d:c["detectors"])for(const auto& s:d["sides"]) {
            const auto side=string(s),name=string(d["name"]);
            owner[side]=name;
            const auto limits=c["qtc_cuts_ns"].value(side,Json::array({nullptr,nullptr}));
            out<<"*\t"<<name<<'\t'<<side<<'\t'<<tableValue(limits[0])<<'\t'<<tableValue(limits[1])<<'\n';
        }
        for(const auto& p:c["pair_qtc_cuts_ns"].items())for(const auto& cut:p.value().items())out<<p.key()<<'\t'<<owner.at(cut.key())<<'\t'<<cut.key()<<'\t'<<tableValue(cut.value()[0])<<'\t'<<tableValue(cut.value()[1])<<'\n';
        return out.str();
    }
    Words tofPairOptions(const Json& c) {
        Words result;
        for(const auto& kind:Words{"tof","qtc","qtc-qtc"}) {
            std::string key=kind;
            std::replace(key.begin(),key.end(),'-','_');
            for(const auto* field:{"bins","min","max"})append(result,{"--"+kind+"-"+field,text(c[key+"_axis"][field])});
        }
        if(!c["plots"].get<bool>())result.push_back("--no-plots");
        return result;
    }
    std::string tofFitTable(const Json& c) {
        std::ostringstream out;
        out<<"pair\tside\tenabled\tqtc_min_ns\tqtc_max_ns\tmin_bin_entries\tmin_points\tpedestal_ns\tfix_pedestal\tpedestal_min_ns\tpedestal_max_ns\n";
        const auto& d=c["detectors"];
        for(unsigned a=0;a<5;++a)for(unsigned b=a+1;b<5;++b) {
            const auto pair=string(d[a]["name"])+"__"+string(d[b]["name"]);
            for(unsigned i:{a,b})for(const auto& sideValue:d[i]["sides"]) {
                const auto side=string(sideValue);
                auto fit=checkedFit(c["fit_by_side"].value(side,Json::object()),c["fit"]);
                const auto overrides=c["fit_by_pair"].value(pair,Json::object());
                fit=checkedFit(overrides.value(side,Json::object()),fit);
                out<<pair<<'\t'<<side<<'\t'<<fit["enabled"].get<bool>()<<'\t'<<tableValue(fit["range_ns"][0])<<'\t'<<tableValue(fit["range_ns"][1])
                <<'\t'<<text(fit["min_bin_entries"])<<'\t'<<text(fit["min_points"])<<'\t'<<text(fit["pedestal_ns"])<<'\t'<<fit["fix_pedestal"].get<bool>()
                <<'\t'<<tableValue(fit["pedestal_limits_ns"][0])<<'\t'<<tableValue(fit["pedestal_limits_ns"][1])<<'\n';
            }
        }
        return out.str();
    }
    std::string tofRegionTable(const Json& c) {
        std::ostringstream out;
        out<<"name\treference_pair\tqtc_side\tqtc_min_ns\tqtc_max_ns\ttof_min_ns\ttof_max_ns\n";
        for(const auto& r:c["regions"])out<<string(r["name"])<<'\t'<<string(r["reference_pair"])<<'\t'<<string(r["qtc_side"])<<'\t'<<tableValue(r["qtc_ns"][0])<<'\t'<<tableValue(r["qtc_ns"][1])<<'\t'<<tableValue(r["tof_ns"][0])<<'\t'<<tableValue(r["tof_ns"][1])<<'\n';
        return out.str();
    }
}
