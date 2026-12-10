#include "PoissonLandauFit.h"
#include <TMath.h>
#include <TFile.h>
#include <TRandom3.h>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <unistd.h>
void require(bool b,const char* s){if(!b)throw std::runtime_error(s);}
int main(){try{
    // Independent numerical convolution of two single responses, rather than
    // repeating the analytic 1-stable location identity from the implementation.
    const double m=45,c=3,w=2;const double ell=m+.22278298*c;
    for(double x:{85.,100.,150.,300.}){
        const double low=m-12*c,high=x-m+12*c;const int steps=20000;const double step=(high-low)/steps;double integral=0;
        for(int i=0;i<=steps;++i){const double y=low+i*step;
            const double f=TMath::Landau(y,ell,c,true)*(TMath::LandauI((x+w/2-y-ell)/c)-TMath::LandauI((x-w/2-y-ell)/c));
            integral+=(i==0||i==steps?1:(i%2?4:2))*f;
        }integral*=step/3;
        const double nloc=2*ell+2*c*std::log(2.);
        const double analytic=TMath::LandauI((x+w/2-nloc)/(2*c))-TMath::LandauI((x-w/2-nloc)/(2*c));
        require(std::abs(integral-analytic)<std::max(1e-7,analytic*3e-4),"incorrect n-fold Landau location shift");
    }
    const double p[]{150000.,1.8,m,c};TH1D h("mixture","",350,0,700);h.SetDirectory(nullptr);TRandom3 random(90255);
    // Generate individual Landau responses then sum them; no analytic mixture generator.
    for(int i=0;i<150000;++i){const unsigned n=random.Poisson(1.8);double x=0;for(unsigned j=0;j<n;++j)x+=random.Landau(ell,c);h.Fill(x);}
    auto fit=fitPoissonLandau(h,{0,600},"poisson_landau");require(fit.usable()&&fit.status=="ok","compound fit failed");
    const auto& r=*fit.result;std::cout<<"recovered lambda="<<r.Parameter(1)<<" MPV="<<r.Parameter(2)<<" width="<<r.Parameter(3)<<"\n";
    require(std::abs(r.Parameter(1)-p[1])<.05 && std::abs(r.Parameter(2)-m)<.5 && std::abs(r.Parameter(3)-c)<.3,"compound response parameters not recovered");
    double chi2=0;unsigned bins=0;for(int b=1;b<=h.GetNbinsX();++b){const double x=h.GetBinCenter(b),err=h.GetBinError(b);if(x<0||x>600||err==0)continue;const double res=(h.GetBinContent(b)-poissonLandauBin(x,r.GetParams(),2))/err;chi2+=res*res;++bins;}
    require(std::abs(chi2-r.Chi2())<1e-5*chi2 && r.Ndf()==bins-4,"wrong chi-square/NDF");
    const auto path=std::filesystem::temp_directory_path()/("artbl-poisson-landau-"+std::to_string(getpid())+".root");
    {TFile output(path.c_str(),"RECREATE");fit.curve->Write();r.Write("result");}
    {TFile input(path.c_str());auto* saved=input.Get<TF1>("poisson_landau");require(saved,"missing portable curve");for(double x:{1.,21.,51.,101.,201.,501.})require(std::abs(saved->Eval(x)-poissonLandauBin(x,r.GetParams(),2))<1e-7*std::max(1.,saved->Eval(x)),"saved curve differs from fitted model");}
    std::filesystem::remove(path);std::cout<<"Poisson-Landau convolution, recovery and serialization passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
