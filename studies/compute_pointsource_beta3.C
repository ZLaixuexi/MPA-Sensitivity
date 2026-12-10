#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
#include <fstream>
#include <TFile.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TString.h>
#include <TStyle.h>

using namespace std;

// ===============================
// 质子能谱
// ===============================
double proton_spectrum(double x)
{
    return 4.5e-5 * pow(x / 1000., -2.90) * exp(-x / 3e4)
        + 2.8e-5 * pow(x / 1000., -2.45) * exp(-x / 4.8e6)
        + 2.3e-4 * pow(x / 1000., -2.77) * exp(-x / 3.6e4)
            * exp(-18.4 / pow(sqrt(pow(x, 2) - pow(0.938, 2)) / 4, 0.33))
        + 8.0e-19 * pow(x / 1e8, -2.67) * exp(-x / 1e9)
            * 1. / cosh(19e6 / x);
}

// ===============================
// Li & Ma 5 sigma, exact bisection
// ===============================
static double LiMaS(double Noff, double Ns)
{
    if (Noff <= 0) return 0.0;
    double x = Ns / Noff;
    double term = 2.0 * Noff * ( (1.0 + x) * log1p(x) - x );
    return (term > 0.0) ? sqrt(term) : 0.0;
}

double SolveNs(double Noff)
{
    if (Noff <= 0) return 0.0;
    double lo = 0.0, hi = 5.0 * sqrt(Noff) + 25.0;
    while (LiMaS(Noff, hi) < 5.0) hi *= 2.0;
    for(int k=0; k<200; k++) {
        double mid = 0.5 * (lo + hi);
        if (LiMaS(Noff, mid) < 5.0) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// ===============================
// 单一方案: 75m:40 (5Qmax+1x90%)
// 对比: 平谱(当前实现) vs 伽马谱 beta=-3
// ===============================
void compute_pointsource_beta3(double beta = -3.0)
{
    gStyle->SetOptStat(0);

    const double sim_total_proton = 1.0;
    const double alpha_psf = 0.68;
    const double area_km2 = 56.0;

    const int nbin = 8;
    const double logE_min = 5.5;
    const double dlogE = 0.25;

    // 75m:40 (5Qmax+1x90%)
    double zsum[nbin]  = { 1.91e-3, 3.345e-4, 1.789e-4, 2.806e-5,
                           2.867e-5, 4.554e-4, 0, 0 };
    double alphaFac[nbin] = { 0.52, 0.547, 0.502, 0.568, 0.651, 0.90,
                              0.8998, 0.8997 };

    const double phi68[nbin] = {0.7843, 0.5717, 0.4404, 0.3444,
                                0.2715, 0.2261, 0.1760, 0.1540};

    const int nscale = 3;
    const double scaleFactor[nscale] = { 1.0, 3.0, 10.0 };
    const char* scaleName[nscale] = { "1 yr", "3 yr", "10 yr" };

    const double theta_low[3]  = { 0., 20., 35. };
    const double theta_high[3] = { 20., 35., 50. };
    double cos_theta[3];
    for(int t=0; t<3; t++) {
        double mid = 0.5 * (theta_low[t] + theta_high[t]);
        cos_theta[t] = cos(mid * M_PI / 180.0);
    }

    // exposure
    TFile *fExp = TFile::Open("crab_results_0.1bin.root");
    if (!fExp || fExp->IsZombie()) {
        cerr << "Error: cannot open crab_results_0.1bin.root" << endl;
        return;
    }
    TH1F *htheta = (TH1F*)fExp->Get("hZenAll");
    double exposure_sec[3] = {0., 0., 0.};
    for(int t=0; t<3; t++) {
        int b1 = htheta->FindBin(theta_low[t]  + 1e-6);
        int b2 = htheta->FindBin(theta_high[t] - 1e-6);
        exposure_sec[t] = htheta->Integral(b1, b2);
    }
    fExp->Close();

    // efficiencies
    TFile *fEff = TFile::Open("trigger_eff_v3_zen3.root");
    if (!fEff || fEff->IsZombie()) {
        cerr << "Error: cannot open trigger_eff_v3_zen3.root" << endl;
        return;
    }
    TGraph *gEffProton[3], *gEffGamma[3];
    const char* th[3] = { "0_20", "20_35", "35_50" };
    for(int t=0; t<3; t++) {
        gEffProton[t] = (TGraph*)fEff->Get(TString::Format("eff6_proton_%s", th[t]));
        gEffGamma[t]  = (TGraph*)fEff->Get(TString::Format("eff6_gamma_%s",  th[t]));
        if(!gEffProton[t] || !gEffGamma[t]) {
            cerr << "Error: missing eff graphs" << endl;
            return;
        }
    }

    const double geom_area_m2 = area_km2 * 1e6;

    ofstream fout("point_source_beta3.csv");
    fout << "scale_label,E_TeV,Noff,Ns,E2_flat,E2_beta,E2_beta0,ratio_beta_flat" << endl;

    cout << "beta = " << beta << " ; config 75m:40 (5Qmax+1x90%)" << endl;
    cout << setw(6) << "scale" << setw(12) << "E[TeV]"
         << setw(12) << "Noff" << setw(12) << "Ns"
         << setw(14) << "E2 flat" << setw(14) << "E2 beta"
         << setw(10) << "beta/flat" << endl;

    for(int s=0; s<nscale; s++) {
        double sf = scaleFactor[s];

        for(int i=0; i<nbin; i++) {
            if(zsum[i] <= 0) continue;

            double logE1 = logE_min + i * dlogE;
            double logE2 = logE1 + dlogE;
            double E1 = pow(10., logE1);
            double E2 = pow(10., logE2);
            double Ec = pow(10., (logE1 + logE2) / 2.0);
            double DeltaE = E2 - E1;

            // proton spectrum integral
            int Nstep = 5000;
            double dE = DeltaE / Nstep;
            double spec_int = 0.0;
            for(int j=0; j<Nstep; j++)
                spec_int += proton_spectrum(E1 + (j + 0.5) * dE) * dE;

            double theta_win = phi68[i] * M_PI / 180.0;
            double omega = 2.0 * M_PI * (1.0 - cos(theta_win));

            double Noff = 0.0;
            double Kflat = 0.0;
            double Kbeta = 0.0;
            double Kbeta0 = 0.0;

            for(int t=0; t<3; t++) {
                double logE_PeV = log10(Ec / 1e6);

                double eff_p = gEffProton[t]->Eval(logE_PeV);
                double Aeff_p = geom_area_m2 * eff_p * cos_theta[t];
                Noff += spec_int * Aeff_p * exposure_sec[t] * omega;

                double eff_g = gEffGamma[t]->Eval(logE_PeV);
                double Aeff_g = geom_area_m2 * eff_g * cos_theta[t];
                Kflat += Aeff_g * exposure_sec[t];

                // bin-averaged effective area with (E/Ec)^beta weight
                int M = 200;
                double lr = log(E2 / E1);
                double sum_b = 0.0, sum_0 = 0.0;
                for(int j=0; j<M; j++) {
                    double u = (j + 0.5) / M;
                    double E = E1 * exp(u * lr);
                    double dEs = E * lr / M;
                    double eff = gEffGamma[t]->Eval(log10(E / 1e6));
                    double A = geom_area_m2 * eff * cos_theta[t];
                    double w = pow(E / Ec, beta);
                    sum_b += A * w * dEs;
                    sum_0 += A * dEs;
                }
                Kbeta += (sum_b / DeltaE) * exposure_sec[t];
                Kbeta0 += (sum_0 / DeltaE) * exposure_sec[t];
            }

            Noff *= zsum[i] / sim_total_proton * sf;
            Kflat *= sf;
            Kbeta *= sf;
            Kbeta0 *= sf;

            double Ns = SolveNs(Noff);

            double Fflat = Ns / (alphaFac[i] * alpha_psf * (Kflat * 1e4) * DeltaE);
            double Fbeta = Ns / (alphaFac[i] * alpha_psf * (Kbeta * 1e4) * DeltaE);
            double Fbeta0 = Ns / (alphaFac[i] * alpha_psf * (Kbeta0 * 1e4) * DeltaE);

            double E_TeV = Ec / 1000.0;
            double E2flat = E_TeV * E_TeV * Fflat * 1000;
            double E2beta = E_TeV * E_TeV * Fbeta * 1000;
            double E2beta0 = E_TeV * E_TeV * Fbeta0 * 1000;

            cout << setw(6) << scaleName[s]
                 << setw(12) << setprecision(4) << E_TeV
                 << setw(12) << scientific << setprecision(3) << Noff
                 << setw(12) << fixed << setprecision(3) << Ns
                 << setw(14) << scientific << setprecision(4) << E2flat
                 << setw(14) << E2beta
                 << setw(10) << fixed << setprecision(3) << E2beta / E2flat
                 << endl;

            fout << scaleName[s] << "," << E_TeV << ","
                 << Noff << "," << Ns << ","
                 << E2flat << "," << E2beta << "," << E2beta0 << ","
                 << E2beta / E2flat << endl;
        }
    }

    fout.close();
    fEff->Close();
    cout << "wrote point_source_beta3.csv" << endl;
}
