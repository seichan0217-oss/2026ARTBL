#include "AdcPeakFit.h"
#include <TFile.h>
#include <TMath.h>
#include <TNamed.h>
#include <TRandom3.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>
#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>
namespace {
namespace fs = std::filesystem;
void require(bool value, const std::string& reason) {if (!value) throw std::runtime_error(reason);}
std::vector<std::map<std::string, std::string>> table(const fs::path& path) {
    std::ifstream file(path);require(bool(file), "missing fit table");std::string line;std::getline(file, line);
    const auto split = [](const std::string& text) {std::vector<std::string> result;std::istringstream stream(text);for (std::string part;std::getline(stream, part, '\t');) result.push_back(part);return result;};
    const auto header = split(line);std::vector<std::map<std::string, std::string>> rows;
    while (std::getline(file, line)) {const auto values = split(line);require(values.size() == header.size(), "malformed table row");std::map<std::string, std::string> row;for (std::size_t i = 0; i < header.size(); ++i) row[header[i]] = values[i];rows.push_back(row);}return rows;
}
int execute(const std::string& binary, const fs::path& input, const fs::path& output, const std::vector<std::string>& extra) {
    const auto pid = fork();require(pid >= 0, "fork failed");
    if (pid == 0) {
        const int fd = open((output.string()+".log").c_str(), O_WRONLY|O_CREAT|O_TRUNC, 0600);
        if (fd < 0 || dup2(fd, STDOUT_FILENO) < 0 || dup2(fd, STDERR_FILENO) < 0) _exit(126);
        close(fd);std::vector<std::string> args{binary, input.string(), output.string()};args.insert(args.end(), extra.begin(), extra.end());
        std::vector<char*> raw;for (auto& arg : args) raw.push_back(arg.data());raw.push_back(nullptr);execv(binary.c_str(), raw.data());_exit(127);
    }
    int status = 0;require(waitpid(pid, &status, 0) == pid, "wait failed");return WIFEXITED(status) ? WEXITSTATUS(status) : 128;
}
void checkChi2(const TH1D& h, const TF1& curve, const TFitResult& result, double low, double high) {
    double chi2 = 0;int bins = 0;
    for (int bin = 1; bin <= h.GetNbinsX(); ++bin) {
        const auto x = h.GetBinCenter(bin), error = h.GetBinError(bin);if (x < low || x > high || error == 0) continue;
        const double residual = (h.GetBinContent(bin)-curve.Eval(x))/error;chi2 += residual*residual;++bins;
    }
    require(std::abs(chi2-result.Chi2()) < 1e-6*std::max(1.0, chi2), "fit is not observed-error chi-square");
    require(static_cast<int>(result.Ndf()) == bins-curve.GetNumberFreeParameters(), "wrong chi-square degrees of freedom");
}
}
int main(int argc, char** argv) {
    if (argc != 2) return 1;
    std::string pattern = (fs::temp_directory_path()/"artbl-adc-peak-fit.XXXXXX").string();if (!mkdtemp(pattern.data())) return 1;const fs::path directory(pattern);
    try {
        TH1D h("calibration_mixture", ";ADC;Events", 600, 0, 600);h.SetDirectory(nullptr);TRandom3 random(48155);
        for (int bin = 1; bin <= h.GetNbinsX(); ++bin) {
            const double low = h.GetBinLowEdge(bin), high = low+1;
            const double gaussian = 200000*0.5*(TMath::Erf((high-20)/(std::sqrt(2.)*4))-TMath::Erf((low-20)/(std::sqrt(2.)*4)));
            const double landau = 300000*(TMath::LandauI((high-160)/18-adcLandauModeShift)-TMath::LandauI((low-160)/18-adcLandauModeShift));
            h.SetBinContent(bin, random.PoissonD(gaussian+landau));
        }
        h.SetEntries(h.Integral());
        auto gaussianCheck=fitAdcComponent(h,{5,36},false,"gaussian_check");
        auto landauCheck=fitAdcComponent(h,{80,340},true,"landau_check");
        require(gaussianCheck.status=="ok"&&landauCheck.status=="ok","combined ADC fit header did not converge");
        require(std::abs(gaussianCheck.result->Parameter(1)-20)<0.1&&std::abs(landauCheck.result->Parameter(1)-160)<0.5,"Gaussian mean/Landau mode changed");
        checkChi2(h,*gaussianCheck.curve,*gaussianCheck.result,5,36);
        checkChi2(h,*landauCheck.curve,*landauCheck.result,80,340);
        // Independent Gaussian pedestal reference; target includes both signs.
        TH1D signedTarget("expected_signed", "", 680, -80, 600);signedTarget.SetDirectory(nullptr);
        for (int bin = 1; bin <= h.GetNbinsX(); ++bin) signedTarget.SetBinContent(bin+80, h.GetBinContent(bin));
        signedTarget.SetBinContent(signedTarget.FindBin(-24.5),400);signedTarget.SetBinContent(signedTarget.FindBin(-1.5),200);
        signedTarget.SetBinContent(0,2);signedTarget.SetBinContent(signedTarget.GetNbinsX()+1,3);
        signedTarget.SetEntries(signedTarget.Integral(0,signedTarget.GetNbinsX()+1));
        auto raw = adcPedestalSubtracted(signedTarget,1000.3,"target_raw_sum_ch1");
        auto roundtrip = adcPedestalSubtracted(*raw,1000.3,"roundtrip");
        for (int bin = 0; bin <= signedTarget.GetNbinsX()+1; ++bin) {
            require(roundtrip->GetBinContent(bin) == signedTarget.GetBinContent(bin), "reflection lost counts/flow bins");
            require(std::abs(roundtrip->GetBinError(bin)-signedTarget.GetBinError(bin)) < 1e-10, "reflection lost errors");
        }
        require(roundtrip->GetEntries() == signedTarget.GetEntries(), "reflection changed event count");
        TH1D pedestal("pedestal_sum_ch1","",200,900.3,1100.3);pedestal.SetDirectory(nullptr);
        for (int bin = 1; bin <= pedestal.GetNbinsX(); ++bin) {
            const double low = pedestal.GetBinLowEdge(bin), high = low+1;
            pedestal.SetBinContent(bin,200000*0.5*(TMath::Erf((high-1000.3)/(std::sqrt(2.)*4))-TMath::Erf((low-1000.3)/(std::sqrt(2.)*4))));
        }
        pedestal.SetEntries(pedestal.Integral());
        auto calibration = fitAdcComponent(pedestal,{960,1040},false,"pedestal_gaussian_ch1");
        require(calibration.status == "ok", "signed ADC fixture calibration failed");
        calibration.result->SetName("pedestal_fit_result_ch1");
        {TFile file((directory/"signed_input.root").c_str(),"RECREATE");raw->Write();pedestal.Write();calibration.curve->Write();calibration.result->Write();TNamed("pedestal_run","1173").Write();TNamed("target_run","1172").Write();}
        require(execute(argv[1],directory/"signed_input.root",directory/"signed_output",{"--fit-min","50","--fit-max","600","--ch","1,2","--skip-empty"}) == 0,"signed ADC analysis failed");
        const auto signedRows = table(directory/"signed_output/adc_signed_peaks.tsv");
        require(signedRows.size() == 2 && signedRows[0].at("status") == "ok" && signedRows[1].at("status") == "no_samples", "signed ADC fit/missing channel status wrong");
        const auto& signedRow = signedRows[0];
        require(signedRow.at("negative_entries") == "600", "negative ADC values were clipped/folded");
        require(std::abs(std::stod(signedRow.at("landau_mpv_adc"))-160) < 0.5,"signed ADC physical peak not recovered");
        require(signedRow.at("landau_fit_min_adc") == "50" && signedRow.at("landau_fit_max_adc") == "600", "signed ADC fit range ignored");
        const double signedError = std::hypot(std::stod(signedRow.at("landau_mpv_error_adc")),calibration.result->ParError(1));
        require(std::abs(std::stod(signedRow.at("delta_error_adc"))-signedError) < 1e-10,"independent pedestal uncertainty missing");
        TFile signedOutput((directory/"signed_output/adc_signed_peaks.root").c_str(),"READ");
        const auto* signedH = signedOutput.Get<TH1D>("adc_pedestal_subtracted_ch1");
        const auto* signedFit = signedOutput.Get<TF1>("physical_landau_ch1");const auto* signedResult = signedOutput.Get<TFitResult>("landau_fit_result_ch1");
        require(signedH && signedFit && signedResult,"missing signed ADC fit data");
        for (int bin = 0; bin <= raw->GetNbinsX()+1; ++bin) {
            const int reflected = raw->GetNbinsX()+1-bin;
            require(signedH->GetBinContent(reflected) == raw->GetBinContent(bin),"signed ADC bin counts wrong");
            if (bin >= 1 && bin <= raw->GetNbinsX()) require(std::abs(signedH->GetBinCenter(reflected)-(calibration.result->Parameter(1)-raw->GetBinCenter(bin))) < 1e-10,"signed ADC bin coordinate wrong");
        }
        checkChi2(*signedH,*signedFit,*signedResult,50,600);
        require(signedOutput.Get<TNamed>("transformation") && std::string(signedOutput.Get<TNamed>("transformation")->GetTitle()).find("no absolute value") != std::string::npos,"signed ADC definition missing");
        require(fs::file_size(directory/"signed_output/adc_signed_peaks_ch1.png") > 0,"missing signed ADC plot");signedOutput.Close();
        require(execute(argv[1],directory/"signed_input.root",directory/"signed_invalid",{"--fit-min","600","--fit-max","50"}) != 0 && !fs::exists(directory/"signed_invalid"),"invalid signed ADC range accepted");
        require(execute(argv[1],directory/"signed_input.root",directory/"signed_missing",{"--ch","2"}) != 0 && !fs::exists(directory/"signed_missing"),"strict missing signed ADC input accepted");
        // Known Gamma(shape=5, scale=40): mode 160; retain independent negative samples.
        TH1D gammaTarget("expected_gamma", "", 1000, -100, 900);gammaTarget.SetDirectory(nullptr);
        for (int bin = 1;bin <= gammaTarget.GetNbinsX();++bin) {
            const double low = std::max(0.,gammaTarget.GetBinLowEdge(bin)), high = std::max(0.,gammaTarget.GetBinLowEdge(bin)+1);
            gammaTarget.SetBinContent(bin,random.PoissonD(300000*(TMath::Gamma(5.,high/40)-TMath::Gamma(5.,low/40))));
        }
        gammaTarget.SetBinContent(gammaTarget.FindBin(-24.5),400);gammaTarget.SetBinContent(gammaTarget.FindBin(-1.5),200);gammaTarget.SetEntries(gammaTarget.Integral());
        auto gammaRaw = adcPedestalSubtracted(gammaTarget,calibration.result->Parameter(1),"target_raw_sum_ch1");
        {TFile file((directory/"gamma_input.root").c_str(),"RECREATE");gammaRaw->Write();pedestal.Write();calibration.curve->Write();calibration.result->Write();TNamed("pedestal_run","1173").Write();TNamed("target_run","1172").Write();}
        require(execute(argv[1],directory/"gamma_input.root",directory/"gamma_output",{"--model","gamma","--fit-min","50","--fit-max","600","--ch","1,2","--skip-empty"}) == 0,"Gamma ADC analysis failed");
        const auto gammaRows = table(directory/"gamma_output/adc_signed_peaks_gamma.tsv");
        require(gammaRows.size() == 2 && gammaRows[0].at("status") == "ok" && gammaRows[1].at("status") == "no_samples","Gamma status rows incorrect");
        const auto& grow = gammaRows[0];
        require(std::abs(std::stod(grow.at("gamma_shape_k"))-5) < 0.05 && std::abs(std::stod(grow.at("gamma_scale_adc"))-40) < 0.4,"Gamma shape/scale not recovered");
        require(std::abs(std::stod(grow.at("gamma_mpv_adc"))-160) < 0.6 && grow.at("negative_entries") == "600","Gamma mode or sign handling wrong");
        TFile gammaOutput((directory/"gamma_output/adc_signed_peaks_gamma.root").c_str(),"READ");
        const auto* gammaH = gammaOutput.Get<TH1D>("adc_pedestal_subtracted_ch1");const auto* gammaCurve = gammaOutput.Get<TF1>("physical_gamma_ch1");const auto* gammaResult = gammaOutput.Get<TFitResult>("gamma_fit_result_ch1");
        require(gammaH && gammaCurve && gammaResult,"missing Gamma histogram/fit");checkChi2(*gammaH,*gammaCurve,*gammaResult,50,600);
        const double k = gammaResult->Parameter(1), theta = gammaResult->Parameter(2);
        const double modeVariance = theta*theta*gammaResult->CovMatrix(1,1)+(k-1)*(k-1)*gammaResult->CovMatrix(2,2)+2*theta*(k-1)*gammaResult->CovMatrix(1,2);
        require(std::abs(std::stod(grow.at("gamma_mpv_error_adc"))-std::sqrt(modeVariance)) < 1e-10,"Gamma mode covariance omitted");
        TF1 gammaDensity("gamma_density","TMath::GammaDist(x,[0],0,[1])",50,600);gammaDensity.SetParameters(k,theta);
        require(std::abs(gammaDensity.GetMaximumX()-std::stod(grow.at("gamma_mpv_adc"))) < 0.01,"Gamma peak confused with mean");
        require(std::abs(gammaCurve->GetMaximumX()-std::stod(grow.at("gamma_mpv_adc"))) < 0.01,"integrated Gamma model mode wrong");
        require(std::string(gammaOutput.Get<TNamed>("model")->GetTitle()) == "gamma","Gamma model metadata missing");
        require(fs::file_size(directory/"gamma_output/adc_signed_peaks_gamma_ch1.png") > 0,"missing Gamma plot");
        for (int bin = 0;bin <= gammaTarget.GetNbinsX()+1;++bin) require(gammaH->GetBinContent(bin) == gammaTarget.GetBinContent(bin),"Gamma fit changed spectrum");
        gammaOutput.Close();
        require(execute(argv[1],directory/"gamma_input.root",directory/"gamma_negative",{"--model","gamma","--fit-min","-10"}) != 0 && !fs::exists(directory/"gamma_negative"),"Gamma negative range accepted");
        // Independent signal Gaussian: mean/mode=200 and sigma=45; fit only 50..600.
        TH1D normalTarget("expected_gaussian", "", 1000, -100, 900);normalTarget.SetDirectory(nullptr);
        for (int bin = 1;bin <= normalTarget.GetNbinsX();++bin) {
            const double low = normalTarget.GetBinLowEdge(bin), high = low+1;
            normalTarget.SetBinContent(bin,random.PoissonD(180000*0.5*(TMath::Erf((high-200)/(std::sqrt(2.)*45))-TMath::Erf((low-200)/(std::sqrt(2.)*45)))));
        }
        normalTarget.SetBinContent(normalTarget.FindBin(-24.5),400);normalTarget.SetBinContent(normalTarget.FindBin(-1.5),200);normalTarget.SetEntries(normalTarget.Integral());
        auto normalRaw = adcPedestalSubtracted(normalTarget,calibration.result->Parameter(1),"target_raw_sum_ch1");
        {TFile file((directory/"normal_input.root").c_str(),"RECREATE");normalRaw->Write();pedestal.Write();calibration.curve->Write();calibration.result->Write();TNamed("pedestal_run","1173").Write();TNamed("target_run","1172").Write();}
        require(execute(argv[1],directory/"normal_input.root",directory/"normal_output",{"--model","gaussian","--fit-min","50","--fit-max","600","--ch","1,2","--skip-empty"}) == 0,"signal Gaussian analysis failed");
        const auto normalRows = table(directory/"normal_output/adc_signed_peaks_gaussian.tsv");
        require(normalRows.size() == 2 && normalRows[0].at("status") == "ok" && normalRows[1].at("status") == "no_samples","Gaussian status rows incorrect");
        const auto& nrow = normalRows[0];
        require(std::abs(std::stod(nrow.at("gaussian_mean_adc"))-200) < 0.4 && std::abs(std::stod(nrow.at("gaussian_sigma_adc"))-45) < 0.4,"signal Gaussian parameters not recovered");
        require(std::abs(std::stod(nrow.at("delta_adc"))-std::stod(nrow.at("gaussian_mean_adc"))) < 1e-10,"Gaussian delta not equal to mean/mode");
        require(nrow.at("gaussian_fit_min_adc") == "50" && nrow.at("gaussian_fit_max_adc") == "600","Gaussian fit range ignored");
        TFile normalOutput((directory/"normal_output/adc_signed_peaks_gaussian.root").c_str(),"READ");
        const auto* normalH = normalOutput.Get<TH1D>("adc_pedestal_subtracted_ch1");const auto* normalCurve = normalOutput.Get<TF1>("physical_gaussian_ch1");const auto* normalResult = normalOutput.Get<TFitResult>("gaussian_fit_result_ch1");
        require(normalH && normalCurve && normalResult,"missing signal Gaussian fit output");checkChi2(*normalH,*normalCurve,*normalResult,50,600);
        require(std::abs(normalCurve->GetMaximumX()-normalResult->Parameter(1)) < 0.01,"Gaussian mean is not peak");
        require(std::abs(std::stod(nrow.at("delta_error_adc"))-std::hypot(normalResult->ParError(1),calibration.result->ParError(1))) < 1e-10,"Gaussian pedestal uncertainty missing");
        for (int bin = 0;bin <= normalTarget.GetNbinsX()+1;++bin) require(normalH->GetBinContent(bin) == normalTarget.GetBinContent(bin),"Gaussian fit changed spectrum");
        require(std::string(normalOutput.Get<TNamed>("model")->GetTitle()) == "gaussian","Gaussian model provenance missing");
        require(fs::file_size(directory/"normal_output/adc_signed_peaks_gaussian_ch1.png") > 0,"missing signal Gaussian plot");normalOutput.Close();
        // Generate counts and Gaussian noise independently of the fitted bin model.
        const double pgParameters[]{1,4,45,30};double probability = 0,firstMoment = 0,secondMoment = 0;
        for (int bin = -500;bin < 3000;++bin) {
            const double x = bin+0.5,p = adcPoissonGaussianBin(x,pgParameters,1);
            probability += p;firstMoment += x*p;secondMoment += x*x*p;
        }
        require(std::abs(probability-1) < 1e-10 && std::abs(firstMoment-180) < 1e-8,"Poisson-Gaussian normalization/mean wrong");
        require(std::abs(secondMoment-firstMoment*firstMoment-9000) < 0.1,"Poisson-Gaussian variance wrong");
        TH1D pgTarget("expected_poisson_gaussian","",1000,-100,900);pgTarget.SetDirectory(nullptr);
        for (unsigned event = 0;event < 180000;++event) pgTarget.Fill(45*random.PoissonD(4)+random.Gaus(0,30));
        auto pgRaw = adcPedestalSubtracted(pgTarget,calibration.result->Parameter(1),"target_raw_sum_ch1");
        {TFile file((directory/"pg_input.root").c_str(),"RECREATE");pgRaw->Write();pedestal.Write();calibration.curve->Write();calibration.result->Write();TNamed("pedestal_run","1173").Write();TNamed("target_run","1172").Write();}
        require(execute(argv[1],directory/"pg_input.root",directory/"pg_output",{"--model","poisson_gaussian","--fit-min","50","--fit-max","600","--ch","1,2","--skip-empty"}) == 0,"Poisson-Gaussian signal analysis failed");
        const auto pgRows = table(directory/"pg_output/adc_signed_peaks_poisson_gaussian.tsv");
        require(pgRows.size() == 2 && pgRows[0].at("status") == "ok" && pgRows[1].at("status") == "no_samples","Poisson-Gaussian status rows incorrect");
        const auto& pgrow = pgRows[0];
        require(std::stod(pgrow.at("poisson_lambda_error")) < 0.2 && std::stod(pgrow.at("gain_error_adc_per_count")) < 3 && std::stod(pgrow.at("poisson_gaussian_resolution_sigma_error_adc")) < 10,"Poisson-Gaussian parameters unconstrained");
        require(std::abs(std::stod(pgrow.at("poisson_lambda"))-4) < 4*std::stod(pgrow.at("poisson_lambda_error")) && std::abs(std::stod(pgrow.at("gain_adc_per_count"))-45) < 4*std::stod(pgrow.at("gain_error_adc_per_count")) && std::abs(std::stod(pgrow.at("poisson_gaussian_resolution_sigma_adc"))-30) < 4*std::stod(pgrow.at("poisson_gaussian_resolution_sigma_error_adc")),"Poisson-Gaussian parameters not recovered within statistical uncertainty");
        TFile pgOutput((directory/"pg_output/adc_signed_peaks_poisson_gaussian.root").c_str(),"READ");
        const auto* pgH = pgOutput.Get<TH1D>("adc_pedestal_subtracted_ch1");const auto* pgCurve = pgOutput.Get<TF1>("physical_poisson_gaussian_ch1");const auto* pgResult = pgOutput.Get<TFitResult>("poisson_gaussian_fit_result_ch1");
        require(pgH && pgCurve && pgResult,"missing Poisson-Gaussian fit output");checkChi2(*pgH,*pgCurve,*pgResult,50,600);
        const double pfit[]{pgResult->Parameter(0),pgResult->Parameter(1),pgResult->Parameter(2),pgResult->Parameter(3)};
        for (int bin = 1;bin <= pgH->GetNbinsX();++bin) {
            const double x = pgH->GetBinCenter(bin);if (x < 50 || x > 600) continue;
            require(std::abs(pgCurve->Eval(x)-adcPoissonGaussianBin(x,pfit,1)) < 1e-7*std::max(1.,pgCurve->Eval(x)),"saved convolution curve differs from fitting model");
        }
        const auto independentDensity = [](double x,const double* p) {double y = 0;for (unsigned n = 0;n <= 200;++n) y += TMath::Poisson(n,p[1])*TMath::Gaus(x,n*p[2],p[3],true);return p[0]*y;};
        TF1 pgDensity("independent_pg_density",[&](double* x,double* p){return independentDensity(x[0],p);},50,600,4);pgDensity.SetParameters(pfit);pgDensity.SetNpx(2000);
        const double peak = std::stod(pgrow.at("poisson_gaussian_mpv_adc"));
        require(std::abs(pgDensity.GetMaximumX()-peak) < 0.02,"convolution density mode wrong");
        const double hx = 0.05,secondDerivative = (independentDensity(peak+hx,pfit)-2*independentDensity(peak,pfit)+independentDensity(peak-hx,pfit))/(hx*hx);
        double gradient[4]{};
        for (unsigned j = 1;j < 4;++j) {
            std::vector<double> plus(pfit,pfit+4),minus = plus;const double hp = pfit[j]*0.0002;plus[j] += hp;minus[j] -= hp;
            const double mixed = (independentDensity(peak+hx,plus.data())-independentDensity(peak-hx,plus.data())-independentDensity(peak+hx,minus.data())+independentDensity(peak-hx,minus.data()))/(4*hx*hp);
            gradient[j] = -mixed/secondDerivative;
        }
        double pgModeVariance = 0;for (unsigned i = 1;i < 4;++i) for (unsigned j = 1;j < 4;++j) pgModeVariance += gradient[i]*pgResult->CovMatrix(i,j)*gradient[j];
        require(pgrow.at("poisson_gaussian_mpv_error_adc") != "NA" && std::abs(std::stod(pgrow.at("poisson_gaussian_mpv_error_adc"))-std::sqrt(pgModeVariance)) < 0.02*std::sqrt(pgModeVariance),"convolution mode covariance error wrong");
        require(std::abs(std::stod(pgrow.at("model_mean_adc"))-pfit[1]*pfit[2]) < 1e-10,"convolution mean confused with mode");
        for (int bin = 0;bin <= pgTarget.GetNbinsX()+1;++bin) require(pgH->GetBinContent(bin) == pgTarget.GetBinContent(bin),"convolution fit changed spectrum");
        require(fs::file_size(directory/"pg_output/adc_signed_peaks_poisson_gaussian_ch1.png") > 0,"missing convolution plot");pgOutput.Close();
        // Compound Poisson-Gamma: independent exponential responses (shape=2).
        const double pcParameters[]{1,4,2,20};double pcProbability = 0,pcMean = 0,pcMoment2 = 0;
        for (int bin = -10;bin < 3000;++bin) {
            const double x = bin+0.5,p = adcPoissonGammaBin(x,pcParameters,1);pcProbability += p;pcMean += x*p;pcMoment2 += x*x*p;
        }
        require(std::abs(pcProbability-1) < 1e-9,"Poisson-Gamma total probability including zero mass wrong");
        // The atom at zero is histogrammed at bin center +0.5.
        require(std::abs(pcMean-160-0.5*std::exp(-4.)) < 1e-4,"Poisson-Gamma mean wrong");
        require(std::abs(pcMoment2-(160*160+9600)) < 0.2,"Poisson-Gamma second moment wrong");
        TH1D pcTarget("expected_poisson_gamma","",1000,-100,900);pcTarget.SetDirectory(nullptr);
        for (unsigned event = 0;event < 180000;++event) {
            const unsigned n = random.Poisson(4);double signal = 0;for (unsigned i = 0;i < 2*n;++i) signal += random.Exp(20);pcTarget.Fill(signal);
        }
        auto pcRaw = adcPedestalSubtracted(pcTarget,calibration.result->Parameter(1),"target_raw_sum_ch1");
        {TFile file((directory/"pc_input.root").c_str(),"RECREATE");pcRaw->Write();pedestal.Write();calibration.curve->Write();calibration.result->Write();TNamed("pedestal_run","1173").Write();TNamed("target_run","1172").Write();}
        require(execute(argv[1],directory/"pc_input.root",directory/"pc_output",{"--model","poisson_gamma","--fit-min","50","--fit-max","600","--ch","1,2","--skip-empty"}) == 0,"Poisson-Gamma analysis failed");
        const auto pcRows = table(directory/"pc_output/adc_signed_peaks_poisson_gamma.tsv");
        require(pcRows.size() == 2 && pcRows[0].at("status") == "ok" && pcRows[1].at("status") == "no_samples","Poisson-Gamma status rows incorrect");
        const auto& pcrow = pcRows[0];require(std::abs(std::stod(pcrow.at("poisson_lambda"))-4) < 4*std::stod(pcrow.at("poisson_lambda_error")) && std::abs(std::stod(pcrow.at("single_gamma_shape"))-2) < 4*std::stod(pcrow.at("single_gamma_shape_error")) && std::abs(std::stod(pcrow.at("poisson_gamma_scale_adc"))-20) < 4*std::stod(pcrow.at("poisson_gamma_scale_error_adc")),"compound Poisson-Gamma parameters not recovered within statistical uncertainty");
        TFile pcOutput((directory/"pc_output/adc_signed_peaks_poisson_gamma.root").c_str(),"READ");
        const auto* pcH = pcOutput.Get<TH1D>("adc_pedestal_subtracted_ch1");const auto* pcCurve = pcOutput.Get<TF1>("physical_poisson_gamma_ch1");const auto* pcResult = pcOutput.Get<TFitResult>("poisson_gamma_fit_result_ch1");
        require(pcH && pcCurve && pcResult,"missing Poisson-Gamma fit");checkChi2(*pcH,*pcCurve,*pcResult,50,600);
        const double pcFit[]{pcResult->Parameter(0),pcResult->Parameter(1),pcResult->Parameter(2),pcResult->Parameter(3)};
        for (int bin = 1;bin <= pcH->GetNbinsX();++bin) {
            const double x = pcH->GetBinCenter(bin);if (x >= 50 && x <= 600) require(std::abs(pcCurve->Eval(x)-adcPoissonGammaBin(x,pcFit,1)) < 1e-7*std::max(1.,pcCurve->Eval(x)),"saved compound Gamma curve differs from fit model");
            require(pcH->GetBinContent(bin) == pcTarget.GetBinContent(bin),"Poisson-Gamma modified input spectrum");
        }
        require(std::abs(std::stod(pcrow.at("model_mean_adc"))-pcFit[1]*pcFit[2]*pcFit[3]) < 1e-10,"Poisson-Gamma model mean wrong");
        require(fs::file_size(directory/"pc_output/adc_signed_peaks_poisson_gamma_ch1.png") > 0,"missing Poisson-Gamma plot");pcOutput.Close();
        // High-lambda probabilities must not underflow at exp(-lambda).
        const double highLambda[]{1,1200,1,20};double highNorm = 0;
        for (int bin = 800;bin < 1600;++bin) highNorm += adcPoissonGaussianBin(bin+0.5,highLambda,1);
        require(std::abs(highNorm-1) < 1e-9,"high-lambda Poisson weights underflowed");
        TH1D fixedTarget("expected_fixed_gain","",1000,-100,900);fixedTarget.SetDirectory(nullptr);TRandom3 fixedRandom(48156);
        for (unsigned event = 0;event < 180000;++event) fixedTarget.Fill(fixedRandom.PoissonD(220)+fixedRandom.Gaus(0,30));
        auto fixedRaw = adcPedestalSubtracted(fixedTarget,calibration.result->Parameter(1),"target_raw_sum_ch1");
        {TFile file((directory/"fixed_input.root").c_str(),"RECREATE");fixedRaw->Write();pedestal.Write();calibration.curve->Write();calibration.result->Write();TNamed("pedestal_run","1173").Write();TNamed("target_run","1172").Write();}
        require(execute(argv[1],directory/"fixed_input.root",directory/"fixed_output",{"--model","poisson_gaussian","--fixed-gain","1","--fit-min","50","--fit-max","600","--ch","1,2","--skip-empty","--no-plots"}) == 0,"fixed-gain Poisson-Gaussian fit failed");
        const auto fixedRows = table(directory/"fixed_output/adc_signed_peaks_poisson_gaussian_unscaled.tsv");
        require(fixedRows.size() == 2 && fixedRows[0].at("status") == "ok" && fixedRows[1].at("status") == "no_samples","fixed-gain status rows incorrect");
        const auto& fixedRow = fixedRows[0];
        require(fixedRow.at("gain_adc_per_count") == "1" && fixedRow.at("gain_error_adc_per_count") == "0","gain was not fixed to one");
        require(std::abs(std::stod(fixedRow.at("poisson_lambda"))-220) < 0.6 && std::abs(std::stod(fixedRow.at("poisson_gaussian_resolution_sigma_adc"))-30) < 0.6,"fixed-gain fit did not recover known signal");
        TFile fixedOutput((directory/"fixed_output/adc_signed_peaks_poisson_gaussian_unscaled.root").c_str(),"READ");
        const auto* fixedH = fixedOutput.Get<TH1D>("adc_pedestal_subtracted_ch1");const auto* fixedCurve = fixedOutput.Get<TF1>("physical_poisson_gaussian_ch1");const auto* fixedResult = fixedOutput.Get<TFitResult>("poisson_gaussian_fit_result_ch1");
        require(fixedH && fixedCurve && fixedResult,"missing fixed-gain fit objects");
        require(fixedResult->IsParameterFixed(2) && fixedCurve->GetNumberFreeParameters() == 3,"fixed gain counted as free parameter");
        checkChi2(*fixedH,*fixedCurve,*fixedResult,50,600);
        for (int bin = 0;bin <= fixedTarget.GetNbinsX()+1;++bin) require(fixedH->GetBinContent(bin) == fixedTarget.GetBinContent(bin),"fixed-gain fit rescaled input spectrum");
        require(fixedOutput.Get<TNamed>("fixed_parameters") && std::string(fixedOutput.Get<TNamed>("fixed_parameters")->GetTitle()).find("gain=1") != std::string::npos,"fixed gain not recorded");fixedOutput.Close();
        fs::remove_all(directory);std::cout << "ADC peak integration passed\n";
    } catch (const std::exception& e) {std::cerr << e.what() << "; inspect " << directory << '\n';return 1;}return 0;
}
