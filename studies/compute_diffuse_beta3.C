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

// proton spectrum
double proton_spectrum(double x)
{
    return 4.5e-5 * pow(x / 1000., -2.90) * exp(-x / 3e4)
        + 2.8e-5 * pow(x / 1000., -2.45) * exp(-x / 4.8e6)
        + 2.3e-4 * pow(x / 1000., -2.77) * exp(-x / 3.6e4)
            * exp(-18.4 / pow(sqrt(pow(x, 2) - pow(0.938, 2)) / 4, 0.33))
        + 8.0e-19 * pow(x / 1e8, -2.67) * exp(-x / 1e9)
            * 1. / cosh(19e6 / x);
}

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
// 弥散: 单一方案 75m:40 (5Qmax+1x90%)
// 对比: 平谱 vs 伽马谱 beta=-3
// ===============================
void compute_diffuse_beta3(double beta = -3.0)
{
    gStyle->SetOptStat(0);

    const double sim_total_proton = 1.0;
    const double area_km2 = 56.0;

    const int nbin = 8;
    const double logE_min = 5.5;
    const double dlogE = 0.25;

    // 75m:40 (5Qmax+1x90%)
    double zsum[nbin] = { 1.91e-3, 3.345e-4, 1.789e-4, 2.806e-5,
                          2.867e-5, 4.554e-4, 0, 0 };
    double alphaFac[nbin] = { 0.52, 0.547, 0.502, 0.568, 0.651, 0.90,
                              0.8998, 0.8997 };

    const int nscale = 3;
    const double scaleFactor[nscale] = { 1.0, 3.0, 10.0 };
    const char* scaleName[nscale] = { "1 yr", "3 yr", "10 yr" };

    // ROI (same as compute_sensitivity_multi.C)
    vector<int> valid_indices = {
        1, 2, 5, 6,
        7, 8, 9, 10, 11, 12,
        13, 14, 15, 16, 17, 18,
        19, 20, 21, 22, 23, 24
    };
    vector<double> b_center = {
        -5.0, -3.0, 3.0, 5.0,
        -5.0, -3.0, -1.0, 1.0, 3.0, 5.0,
        -5.0, -3.0, -1.0, 1.0, 3.0, 5.0,
        -5.0, -3.0, -1.0, 1.0, 3.0, 5.0
    };
    const double delta_l_rad = 40.0 * M_PI / 180.0;
    const int nFiles = valid_indices.size();

    vector<double> omega_single(nFiles, 0.0);
    for(int k=0; k<nFiles; k++) {
        double b1 = b_center[k] - 1.0;
        double b2 = b_center[k] + 1.0;
        omega_single[k] = delta_l_rad * (sin(b2*M_PI/180.0) - sin(b1*M_PI/180.0));
    }

    const double theta_low[3]  = { 0., 20., 35. };
    const double theta_high[3] = { 20., 35., 50. };
    double cos_theta[3];
    for(int t=0; t<3; t++) {
        double mid = 0.5 * (theta_low[t] + theta_high[t]);
        cos_theta[t] = cos(mid * M_PI / 180.0);
    }

    // exposure per sky cell
    vector<vector<double> > exp_per_file(nFiles, vector<double>(3, 0.0));
    double total_exp_omega[3][nscale] = {{0.}};
    for(int s=0; s<nscale; s++)
        for(int t=0; t<3; t++) total_exp_omega[t][s] = 0.0;

    for(int k=0; k<nFiles; k++) {
        TString fname = TString::Format(
            "DGE_40_2_exposure/src_%02d_results_0.1bin.root", valid_indices[k]);
        TFile *f = TFile::Open(fname);
        if(!f || f->IsZombie()) continue;
        TH1F *h = (TH1F*)f->Get(TString::Format(
            "hZenAll_src_%02d", valid_indices[k]));
        if(!h) { f->Close(); continue; }
        for(int t=0; t<3; t++) {
            int b1 = h->FindBin(theta_low[t]  + 1e-6);
            int b2 = h->FindBin(theta_high[t] - 1e-6);
            exp_per_file[k][t] = h->Integral(b1, b2);
            for(int s=0; s<nscale; s++)
                total_exp_omega[t][s] += exp_per_file[k][t]
                                       * omega_single[k] * scaleFactor[s];
        }
        f->Close();
    }

    // efficiencies
    TFile *fEff = TFile::Open("trigger_eff_v3_zen3.root");
    if(!fEff || fEff->IsZombie()) {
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

    ofstream fout("diffuse_beta3.csv");
    fout << "scale_label,E_TeV,Noff,Ns,E2_flat,E2_beta,E2_beta0,ratio_beta_flat" << endl;

    cout << "beta = " << beta << " ; diffuse 75m:40 (5Qmax+1x90%)" << endl;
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

            int Nstep = 5000;
            double dE = DeltaE / Nstep;
            double spec_int = 0.0;
            for(int j=0; j<Nstep; j++)
                spec_int += proton_spectrum(E1 + (j + 0.5) * dE) * dE;

            double Noff = 0.0;
            double Kflat = 0.0;
            double Kbeta = 0.0;
            double Kbeta0 = 0.0;

            // background: sum over cells and zenith
            for(int k=0; k<nFiles; k++) {
                for(int t=0; t<3; t++) {
                    double logE_PeV = log10(Ec / 1e6);
                    double eff_p = gEffProton[t]->Eval(logE_PeV);
                    double Aeff_p = geom_area_m2 * eff_p * cos_theta[t];
                    Noff += spec_int * Aeff_p * exp_per_file[k][t]
                          * omega_single[k];
                }
            }
            Noff *= zsum[i] / sim_total_proton * sf;

            // signal: gamma effective exposure
            for(int t=0; t<3; t++) {
                double logE_PeV = log10(Ec / 1e6);
                double eff_g = gEffGamma[t]->Eval(logE_PeV);
                double Aeff_g = geom_area_m2 * eff_g * cos_theta[t];
                Kflat += Aeff_g * total_exp_omega[t][s];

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
                Kbeta += (sum_b / DeltaE) * total_exp_omega[t][s];
                Kbeta0 += (sum_0 / DeltaE) * total_exp_omega[t][s];
            }

            double Ns = SolveNs(Noff);

            double Fflat = Ns / (alphaFac[i] * (Kflat * 1e4) * DeltaE);
            double Fbeta = Ns / (alphaFac[i] * (Kbeta * 1e4) * DeltaE);
            double Fbeta0 = Ns / (alphaFac[i] * (Kbeta0 * 1e4) * DeltaE);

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
    cout << "wrote diffuse_beta3.csv" << endl;
}
