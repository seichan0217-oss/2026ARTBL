#include "HistogramOptions.h"
#include <iostream>
int artblAnalysisMain(int,char**);
int main(int argc,char** argv){
    try{
        std::vector<std::string> args(argv+1,argv+argc);
        artbl::plot::histogramOptions()=artbl::plot::extractHistogramOptions(args);
        std::vector<char*> filtered{argv[0]};for(auto& arg:args)filtered.push_back(arg.data());filtered.push_back(nullptr);
        const auto status=artblAnalysisMain(static_cast<int>(filtered.size()-1),filtered.data());
        for(const auto& arg:args)if(arg=="--help"||arg=="-h"){std::cout<<artbl::plot::histogramOptionsHelp;break;}
        return status;
    }catch(const std::exception& e){std::cerr<<argv[0]<<": "<<e.what()<<'\n';return 1;}
}
