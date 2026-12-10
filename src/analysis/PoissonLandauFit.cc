#include "PoissonLandauFit.h"
#include <TMath.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <vector>
namespace {
unsigned lastCount(double lambda) {return unsigned(std::ceil(lambda+12*std::sqrt(lambda)+25));}
const std::vector<double>& probabilities(double lambda) {
    thread_local double previous=-1;thread_local std::vector<double> weights;
    if(lambda!=previous){weights.resize(lastCount(lambda)+1);weights[0]=std::exp(-lambda);for(unsigned n=1;n<weights.size();++n)weights[n]=weights[n-1]*lambda/n;previous=lambda;}
    return weights;
}
// Landau is 1-stable, with a logarithmic location shift under addition.
// ROOT location ell=m+0.22278298*c. The n-fold sum has location
// n*ell + n*c*log(n), width n*c, and actual mode n*m + n*c*log(n).
double location(unsigned n,const double* p){return n*(p[2]+p[3]*(adcLandauModeShift+std::log(double(n))));}
double density(double x,const double* p){
    const auto& weights=probabilities(p[1]);double y=0;
    for(unsigned n=1;n<weights.size();++n)if(weights[n]>1e-20)y+=weights[n]*TMath::Landau(x,location(n,p),n*p[3],true);
    return y; // normalization and zero atom do not affect the continuous mode
}
std::string portableFormula(unsigned limit,double binWidth){
    std::ostringstream f;f<<std::setprecision(17)<<"[0]*(TMath::Poisson(0,[1])*((x-"<<binWidth/2<<"<=0 && x+"<<binWidth/2<<">0)?1.:0.)";
    for(unsigned n=1;n<=limit;++n){
        f<<"+TMath::Poisson("<<n<<",[1])*(TMath::LandauI((x+"<<binWidth/2<<"-"<<n<<"*([2]+[3]*(0.22278298+"<<std::log(double(n))<<")))/("<<n<<"*[3]))-TMath::LandauI((x-"<<binWidth/2<<"-"<<n<<"*([2]+[3]*(0.22278298+"<<std::log(double(n))<<")))/("<<n<<"*[3])))";
    }
    return f.str()+")";
}
}
double poissonLandauBin(double x,const double* p,double binWidth){
    if(!(p[1]>0 && p[3]>0))return 0;
    const auto& weights=probabilities(p[1]);double y=(x-binWidth/2<=0 && x+binWidth/2>0)?weights[0]:0;
    for(unsigned n=1;n<weights.size();++n)if(weights[n]>1e-20){const double ell=location(n,p),width=n*p[3];y+=weights[n]*(TMath::LandauI((x+binWidth/2-ell)/width)-TMath::LandauI((x-binWidth/2-ell)/width));}
    return p[0]*y;
}
AdcComponentFit fitPoissonLandau(TH1D& data,AdcFitRange range,const std::string& name){
    if(!std::isfinite(range.min)||!std::isfinite(range.max)||range.min>=range.max)throw std::runtime_error("invalid Poisson-Landau range");
    AdcComponentFit best;const double binWidth=data.GetBinWidth(1),span=range.max-range.min;unsigned occupied=0;
    for(int b=1;b<=data.GetNbinsX();++b){
        if(std::abs(data.GetBinWidth(b)-binWidth)>1e-10)throw std::runtime_error("Poisson-Landau requires uniform bins");
        const double x=data.GetBinCenter(b),y=data.GetBinContent(b);if(x<range.min||x>range.max)continue;
        if(y<0||!std::isfinite(y))throw std::runtime_error("invalid histogram counts");
        best.entries+=y;occupied+=y>0;
    }
    if(best.entries<100||occupied<=4||span<2*binWidth)return best;
    const auto landau=fitAdcComponent(data,range,true,name+"_seed");
    const double mainMode=landau.result?landau.result->Parameter(1):data.GetBinCenter(data.GetMaximumBin());
    const double mainWidth=landau.result?landau.result->Parameter(2):span*.05;
    const std::array<double,4> lower{.001,.02,0.,binWidth*.01};
    const std::array<double,4> upper{std::max(1000.,data.GetEntries()*100),50.,std::max(range.max*2,span*2),span};
    unsigned seed=0;
    for(double lambda:{.05,.5,1.5,4.,12.,32.}){
        TF1 curve((name+"_seed"+std::to_string(seed++)).c_str(),[binWidth](double* x,double* p){return poissonLandauBin(x[0],p,binWidth);},range.min,range.max,4);curve.AddToGlobalList(false);
        curve.SetParNames("normalization_events","poisson_lambda","single_response_MPV_ns","single_response_width_ns");
        const double count=std::max(1.,std::floor(lambda)),width=std::clamp(mainWidth/count,2*lower[3],upper[3]*.9);
        const double singleMode=std::clamp(mainMode/count-width*std::log(count),1e-4,upper[2]*.9);
        double p[]{1.,lambda,singleMode,width};const double fraction=poissonLandauBin((range.min+range.max)/2,p,span);
        curve.SetParameters(std::clamp(best.entries/std::max(1e-6,fraction),1.,upper[0]*.9),lambda,singleMode,width);
        for(unsigned j=0;j<4;++j)curve.SetParLimits(j,lower[j],upper[j]);
        const auto result=data.Fit(&curve,"QRSN0");if(!result.Get())continue;
        const bool usable=result->IsValid()&&result->Status()==0&&result->CovMatrixStatus()>=2;
        if(best.result && !((usable&&!best.usable())||(usable==best.usable()&&result->Chi2()<best.result->Chi2())))continue;
        best.result=std::make_unique<TFitResult>(*result.Get());best.status=usable?"ok":"fit_failed";
        if(usable)for(unsigned j=0;j<4;++j){const double v=result->Parameter(j),tol=std::max(1e-6,std::abs(v)*1e-5);if(v<=lower[j]+tol||v>=upper[j]-tol)best.status="parameter_at_limit";}
    }
    if(best.result){
        best.curve=std::make_unique<TF1>(name.c_str(),portableFormula(lastCount(best.result->Parameter(1)),binWidth).c_str(),range.min,range.max);best.curve->AddToGlobalList(false);
        best.curve->SetParNames("normalization_events","poisson_lambda","single_response_MPV_ns","single_response_width_ns");
        for(unsigned j=0;j<4;++j){best.curve->SetParameter(j,best.result->Parameter(j));best.curve->SetParError(j,best.result->ParError(j));best.curve->SetParLimits(j,lower[j],upper[j]);}
        best.curve->SetChisquare(best.result->Chi2());best.curve->SetNDF(best.result->Ndf());best.curve->SetNpx(2000);
    }
    return best;
}
double poissonLandauMode(const TFitResult& fit,AdcFitRange range){
    const double p[]{1.,fit.Parameter(1),fit.Parameter(2),fit.Parameter(3)};
    const unsigned steps=unsigned(std::clamp(std::ceil((range.max-range.min)/std::max(.01,p[3]/4)),2000.,100000.));
    const double step=(range.max-range.min)/steps;double best=-1,xbest=range.min;
    for(unsigned i=0;i<=steps;++i){const double x=range.min+i*step,y=density(x,p);if(y>best){best=y;xbest=x;}}
    double lo=std::max(range.min,xbest-step),hi=std::min(range.max,xbest+step);
    for(unsigned i=0;i<60;++i){const double a=lo+(hi-lo)/3,b=hi-(hi-lo)/3;if(density(a,p)<density(b,p))lo=a;else hi=b;}
    return (lo+hi)/2;
}
