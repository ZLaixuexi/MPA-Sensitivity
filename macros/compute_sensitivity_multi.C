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
// 质子能谱 (单位: m^{-2} s^{-1} sr^{-1} eV^{-1})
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
// Li & Ma 显著性 S(Ns) (5 sigma)
// S(Ns) = sqrt( 2*Noff*((1+x)*ln(1+x) - x) ),  x = Ns/Noff
// 用 log1p 提高小比值精度; 二分求解 S(Ns)=5, 收敛到机器精度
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
// 一个方案 = 布局 + Qmax 方案
// alpha 实际值 = alphaFac * 0.68
// ===============================
struct Config {
    const char* label;
    const char* effFile;
    const char* effPrefix;      // v3/v4 文件: "eff6" (ed6) 或 "eff4"; 100m 文件: "eff100"
    double area_km2;            // 总面积
    double zsum[8];
    double alphaFac[8];
};

// ---------- 方案表：加/改方案只改这里 ----------
static Config cfgs[] = {

    // ================= 50m, 5 km^2 (原 25 的 1/5), trigger_eff_v4_zen3.root (eff6) =================
    { "50m:40 (2Qmax+4x90%)", "trigger_eff_v4_zen3.root", "eff6", 25.0,
      { 1.64e-4, 4.06e-5, 5e-4,    5.71e-5, 4.82e-5, 9.32e-5, 0, 0 },
      { 0.505, 0.505, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "50m:40 (5Qmax+1x90%)", "trigger_eff_v4_zen3.root", "eff6", 25.0,
      { 1.64e-4, 4.06e-5, 1.98e-5, 9.49e-6, 2.03e-5, 9.32e-5, 0, 0 },
      { 0.505, 0.505, 0.501, 0.628, 0.801, 0.9, 0.8998, 0.8997 } },

    { "50m:30 (2Qmax+4x90%)", "trigger_eff_v4_zen3.root", "eff6", 25.0,
      { 3.73e-4, 8.12e-5, 1.01e-3,  8.88e-5, 6.28e-5, 1.16e-4, 0, 0 },
      { 0.501, 0.506, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "50m:30 (5Qmax+1x90%)", "trigger_eff_v4_zen3.root", "eff6", 25.0,
      { 3.73e-4, 8.12e-5, 7.97e-5, 1.22e-5, 2.03e-5, 1.16e-4, 0, 0 },
      { 0.501, 0.506, 0.5, 0.625, 0.785, 0.9, 0.8998, 0.8997 } },

    { "50m:20 (2Qmax+4x90%)", "trigger_eff_v4_zen3.root", "eff6", 25.0,
      { 1.18e-3, 2.76e-4, 1.88e-3,  2.43e-4, 1.08e-4, 1.25e-4, 0, 0 },  // 原稿 1/08e-4, 按 1.08e-4
      { 0.509, 0.518, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "50m:20 (5Qmax+1x90%)", "trigger_eff_v4_zen3.root", "eff6", 25.0,
      { 1.18e-3, 2.76e-4, 2.10e-4,  1.43e-5, 2.12e-5, 1.25e-4, 0, 0 },
      { 0.509, 0.518, 0.511, 0.55, 0.792, 0.9, 0.8998, 0.8997 } },

    // ================= 75m, 11.2 km^2 (原 56 的 1/5), trigger_eff_v3_zen3.root (eff6) =================
    { "75m:40 (2Qmax+4x90%)", "trigger_eff_v3_zen3.root", "eff6", 56.0,
      { 1.91e-3, 3.345e-4, 2.1e-3,  6.64e-4, 9.74e-4, 4.554e-4, 0, 0 },
      { 0.52, 0.547, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "75m:40 (5Qmax+1x90%)", "trigger_eff_v3_zen3.root", "eff6", 56.0,
      { 1.91e-3, 3.345e-4, 1.789e-4, 2.806e-5, 2.867e-5, 4.554e-4, 0, 0 },
      { 0.52, 0.547, 0.502, 0.568, 0.651, 0.9, 0.8998, 0.8997 } },

    { "75m:30 (2Qmax+4x90%)", "trigger_eff_v3_zen3.root", "eff6", 56.0,
      { 9.28e-3, 8.51e-4, 4.51e-3,  1.07e-3, 9.53e-4, 5.2e-4, 0, 0 },
      { 0.754, 0.536, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "75m:30 (5Qmax+1x90%)", "trigger_eff_v3_zen3.root", "eff6", 56.0,
      { 9.28e-3, 8.51e-4, 3.84e-4,  2.39e-5, 3.17e-5, 5.2e-4, 0, 0 },
      { 0.754, 0.536, 0.61, 0.517, 0.594, 0.9, 0.8998, 0.8997 } },

    { "75m:20 (2Qmax+4x90%)", "trigger_eff_v3_zen3.root", "eff6", 56.0,
      { 3.1e-2,  5.6e-3,  9.69e-3,  2.76e-3, 1.41e-3, 5.87e-4, 0, 0 },
      { 0.819, 0.709, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "75m:20 (5Qmax+1x90%)", "trigger_eff_v3_zen3.root", "eff6", 56.0,
      { 3.1e-2,  5.6e-3,  8.58e-4,  7.84e-5, 2.89e-5, 5.87e-4, 0, 0 },
      { 0.819, 0.709, 0.591, 0.501, 0.516, 0.9, 0.8998, 0.8997 } },

    // ================= 100m, 20 km^2 (原 100 的 1/5), trigger_eff_100m_zen3.root (eff100) =================
    { "100m:40 (2Qmax+4x90%)", "trigger_eff_100m_zen3.root", "eff100", 100.0,
      { 1.83e-2, 2.99e-3, 8.67e-3,  3.91e-3, 3.07e-3, 8.80e-4, 0, 0 },
      { 0.656, 0.503, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "100m:40 (5Qmax+1x90%)", "trigger_eff_100m_zen3.root", "eff100", 100.0,
      { 1.83e-2, 2.99e-3, 7.17e-4,  5.52e-5, 1.57e-5, 8.80e-4, 0, 0 },
      { 0.656, 0.503, 0.587, 0.501, 0.572, 0.9, 0.8998, 0.8997 } },

    { "100m:30 (2Qmax+4x90%)", "trigger_eff_100m_zen3.root", "eff100", 100.0,
      { 5.80e-2, 7.5e-3,  1.39e-2,  5.65e-3, 4.41e-3, 1.230e-3, 0, 0 },
      { 0.862, 0.539, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "100m:30 (5Qmax+1x90%)", "trigger_eff_100m_zen3.root", "eff100", 100.0,
      { 5.8e-2,  7.5e-3,  3.77e-3,  1.10e-4, 3.40e-5, 1.23e-3, 0, 0 },
      { 0.862, 0.539, 0.67, 0.532, 0.5, 0.9, 0.8998, 0.8997 } },

    { "100m:20 (2Qmax+4x90%)", "trigger_eff_100m_zen3.root", "eff100", 100.0,
      { 1.27e-1, 3.11e-2, 3.48e-2,  8.65e-3, 7.06e-3, 1.39e-3, 0, 0 },
      { 0.898, 0.675, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "100m:20 (5Qmax+1x90%)", "trigger_eff_100m_zen3.root", "eff100", 100.0,
      { 1.27e-1, 3.11e-2, 4.72e-3,  3.34e-4, 7.14e-4, 1.39e-3, 0, 0 },
      { 0.898, 0.675, 0.518, 0.576, 0.732, 0.9, 0.8998, 0.8997 } },
};
static const int ncfg = sizeof(cfgs) / sizeof(Config);

// ===============================
// 主函数
// ===============================
void compute_sensitivity_multi(double areaScale = 1.0)
{
    gStyle->SetOptStat(0);

    // 面积倍率: 1.0 = 标称面积; 0.2 = 缩到 1/5
    TString suffix;
    if (fabs(areaScale - 1.0) < 1e-9)      suffix = "";
    else if (fabs(areaScale - 0.2) < 1e-9) suffix = "_area1_5";
    else                                   suffix = TString::Format("_area%.3g", areaScale);

    const double sim_total_proton = 1.0;

    const int nbin = 8;
    const double logE_min = 5.5;
    const double dlogE = 0.25;

    const int nscale = 3;
    const double scaleFactor[nscale] = { 1.0, 3.0, 10.0 };
    const char* scaleName[nscale] = { "1 yr", "3 yr", "10 yr" };

    // 天顶角区间
    const double theta_low[3]  = { 0., 20., 35. };
    const double theta_high[3] = { 20., 35., 50. };
    double cos_theta[3];
    for(int t=0; t<3; t++) {
        double mid = 0.5 * (theta_low[t] + theta_high[t]);
        cos_theta[t] = cos(mid * M_PI / 180.0);
    }

    // 有效文件及其银纬中心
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
    for (int k = 0; k < nFiles; ++k) {
        double b1 = b_center[k] - 1.0;
        double b2 = b_center[k] + 1.0;
        omega_single[k] = delta_l_rad * (sin(b2 * M_PI / 180.0) - sin(b1 * M_PI / 180.0));
    }

    // 每个能段的谱积分 / 中心能量（与方案无关，只算一次）
    double spec_integral[nbin], Ecenter[nbin], DeltaE[nbin], logE_low[nbin], logE_high[nbin];
    for(int i=0; i<nbin; i++) {
        double logE1 = logE_min + i * dlogE;
        double logE2 = logE1 + dlogE;
        double E1 = pow(10., logE1);
        double E2 = pow(10., logE2);
        Ecenter[i] = pow(10., (logE1 + logE2) / 2.0);
        DeltaE[i]   = E2 - E1;
        logE_low[i] = logE1;
        logE_high[i]= logE2;

        int Nstep = 5000;
        double dE = (E2 - E1) / Nstep;
        double sum = 0.0;
        for(int j=0; j<Nstep; j++) {
            double E = E1 + (j + 0.5) * dE;
            sum += proton_spectrum(E) * dE;
        }
        spec_integral[i] = sum;
    }

    // ---------- 曝光时间：与方案无关，只读一次 ----------
    vector<vector<double> > exp_per_file(nFiles, vector<double>(3, 0.0));
    // 信号归一化需要的是曝光加权立体角 sum_k T_k(t)*Omega_k,
    // 不能把 sum_k T_k 与 Omega_total 相乘（那会把立体角重复计 N_patch 次）
    double total_exposure_omega_1yr[3] = { 0., 0., 0. };

    for (int k = 0; k < nFiles; ++k) {
        int idx = valid_indices[k];
        TString fname = TString::Format("DGE_40_2_exposure/src_%02d_results_0.1bin.root", idx);
        TFile *fExp = TFile::Open(fname);
        if (!fExp || fExp->IsZombie()) {
            cerr << "Warning: Cannot open " << fname << ", skipping." << endl;
            continue;
        }
        TString hname = TString::Format("hZenAll_src_%02d", idx);
        TH1F *htheta = (TH1F*)fExp->Get(hname);
        if (!htheta) {
            cerr << "Warning: " << fname << " has no " << hname << ", skipping" << endl;
            fExp->Close();
            continue;
        }
        for (int t = 0; t < 3; t++) {
            int bin_low  = htheta->FindBin(theta_low[t]  + 1e-6);
            int bin_high = htheta->FindBin(theta_high[t] - 1e-6);
            exp_per_file[k][t] = htheta->Integral(bin_low, bin_high);   // 1 yr, seconds
            total_exposure_omega_1yr[t] += exp_per_file[k][t] * omega_single[k];  // s*sr
        }
        fExp->Close();
    }

    // ---------- 结果存储 ----------
    // res[c][s][i] = {Noff, Ns, Phi_gamma, E2dNdE}
    vector<vector<vector<vector<double> > > > res(
        ncfg, vector<vector<vector<double> > >(
            nscale, vector<vector<double> >(nbin, vector<double>(4, 0.0))));

    TString detName = TString("sensitivity_details") + suffix + ".txt";
    ofstream fdet(detName.Data());
    fdet << "Detailed sensitivity results (per config, per exposure scale)\n";

    // ---------- 逐个方案计算 ----------
    for (int c = 0; c < ncfg; ++c) {
        const Config &cfg = cfgs[c];
        const double geom_area_m2 = cfg.area_km2 * areaScale * 1e6;

        TFile *fEff = TFile::Open(cfg.effFile);
        if (!fEff || fEff->IsZombie()) {
            cerr << "Error: Cannot open " << cfg.effFile << " (config " << cfg.label << ")" << endl;
            continue;
        }
        TGraph *gEffProton[3], *gEffGamma[3];
        bool ok = true;
        const char* th[3] = { "0_20", "20_35", "35_50" };
        for(int t=0; t<3; t++) {
            gEffProton[t] = (TGraph*)fEff->Get(TString::Format("%s_proton_%s", cfg.effPrefix, th[t]));
            gEffGamma[t]  = (TGraph*)fEff->Get(TString::Format("%s_gamma_%s",  cfg.effPrefix, th[t]));
            if(!gEffProton[t] || !gEffGamma[t]) ok = false;
        }
        if(!ok) {
            cerr << "Error: missing '" << cfg.effPrefix << "' graphs in " << cfg.effFile
                 << " (config " << cfg.label << ")" << endl;
            fEff->Close();
            continue;
        }

        // 每个格子的单位 Noff (1 yr)
        vector<vector<double> > Noff_grid(nbin, vector<double>(nFiles, 0.0));
        for (int k = 0; k < nFiles; ++k) {
            for (int i = 0; i < nbin; i++) {
                double logE_PeV = log10(Ecenter[i] / 1e6);
                double Ntotal = 0.0;
                for (int t = 0; t < 3; t++) {
                    double eff_proton = gEffProton[t]->Eval(logE_PeV);
                    double Aeff_proton_m2 = geom_area_m2 * eff_proton * cos_theta[t];
                    Ntotal += spec_integral[i] * Aeff_proton_m2
                              * exp_per_file[k][t] * omega_single[k];
                }
                Noff_grid[i][k] = Ntotal * cfg.zsum[i] / sim_total_proton;
            }
        }

        fdet << defaultfloat << setprecision(6);
        fdet << "\n=================================================================\n"
             << "  " << cfg.label << "   (eff: " << cfg.effFile << ":" << cfg.effPrefix
             << ", area = " << cfg.area_km2 * areaScale << " km2)\n"
             << "=================================================================\n";

        for (int s = 0; s < nscale; ++s) {
            double sf = scaleFactor[s];
            fdet << "--- scaleFactor = " << sf << " (" << scaleName[s] << ") ---\n";
            fdet << "Energy bin (GeV)  Noff_total  Ns(5sigma)  Phi_gamma  E2dNdE[TeV cm-2 s-1 sr-1]\n";

            for(int i=0; i<nbin; i++) {
                double Noff = 0.0;
                for (int k = 0; k < nFiles; ++k) Noff += Noff_grid[i][k];
                Noff *= sf;
                if (Noff <= 0) {
                    fdet << setw(18) << TString::Format("10^%.2f~10^%.2f", logE_low[i], logE_high[i]).Data()
                         << "  (zsum=0, skipped)\n";
                    continue;
                }

                double sum_AeffT_omega_m2s_sr = 0.0;   // m^2*s*sr
                double logE_PeV = log10(Ecenter[i] / 1e6);
                for(int t=0; t<3; t++) {
                    double eff_gamma = gEffGamma[t]->Eval(logE_PeV);
                    double Aeff_gamma_m2 = geom_area_m2 * eff_gamma * cos_theta[t];
                    sum_AeffT_omega_m2s_sr += Aeff_gamma_m2 * total_exposure_omega_1yr[t];
                }
                sum_AeffT_omega_m2s_sr *= sf;

                double Ns = SolveNs(Noff);   // Li & Ma 5 sigma, 不做 10 光子下限

                // 分母已含曝光加权立体角, 不再另乘 omega_total
                double Phi = Ns / (cfg.alphaFac[i] * (sum_AeffT_omega_m2s_sr * 1e4)
                                   * DeltaE[i]);
                double E_TeV = Ecenter[i] / 1000.0;
                double E2dNdE = E_TeV * E_TeV * (Phi * 1000);

                res[c][s][i][0] = Noff;
                res[c][s][i][1] = Ns;
                res[c][s][i][2] = Phi;
                res[c][s][i][3] = E2dNdE;

                fdet << setw(18) << TString::Format("10^%.2f~10^%.2f", logE_low[i], logE_high[i]).Data()
                     << "  " << setw(10) << setprecision(3) << scientific << Noff
                     << "  " << setw(10) << setprecision(4) << Ns
                     << "  " << setw(11) << setprecision(4) << Phi
                     << "  " << setw(11) << setprecision(4) << E2dNdE << "\n";
            }
        }
        fEff->Close();
        cout << "done: " << cfg.label << endl;
    }
    fdet.close();

    // ---------- 汇总对比表：每个尺度一张，行=方案，列=能段 ----------
    bool col_active[nbin];
    for (int i = 0; i < nbin; ++i) {
        col_active[i] = false;
        for (int c = 0; c < ncfg; ++c) if (cfgs[c].zsum[i] > 0) col_active[i] = true;
    }
    for (int s = 0; s < nscale; ++s) {
        cout << "\n==============================================================================" << endl;
        cout << " SUMMARY (" << scaleName[s] << ", scaleFactor = " << scaleFactor[s] << ")"
             << "   E^2 dN/dE [TeV cm^-2 s^-1 sr^-1]" << endl;
        cout << "==============================================================================" << endl;
        cout << left << setw(28) << "Config";
        for (int i = 0; i < nbin; ++i) {
            if (!col_active[i]) continue;
            cout << right << setw(12) << TString::Format("E%.0fTeV", Ecenter[i]/1000.0).Data();
        }
        cout << endl;
        cout << string(28 + 12*6, '-') << endl;
        for (int c = 0; c < ncfg; ++c) {
            cout << left << setw(28) << cfgs[c].label << right;
            for (int i = 0; i < nbin; ++i) {
                if (!col_active[i]) continue;
                if (res[c][s][i][0] <= 0) cout << setw(12) << "  --";
                else cout << setw(12) << setprecision(3) << scientific << res[c][s][i][3];
            }
            cout << endl;
        }
        cout << endl;
    }

    // ---------- CSV ----------
    TString csvName = TString("sensitivity_summary") + suffix + ".csv";
    ofstream fout(csvName.Data());
    fout << "config,effFile,effPrefix,area_km2,scaleFactor,scale_label,logE_low,logE_high,"
         << "E_center_TeV,zsum,Noff_total,Ns_5sigma,Phi_gamma,E2dNdE_TeV_cm2_s_sr" << endl;
    for (int c = 0; c < ncfg; ++c) {
        for (int s = 0; s < nscale; ++s) {
            for (int i = 0; i < nbin; ++i) {
                fout << cfgs[c].label << ","
                     << cfgs[c].effFile << ","
                     << cfgs[c].effPrefix << ","
                     << cfgs[c].area_km2 * areaScale << ","
                     << scaleFactor[s] << ","
                     << scaleName[s] << ","
                     << logE_low[i] << ","
                     << logE_high[i] << ","
                     << Ecenter[i]/1000.0 << ","
                     << cfgs[c].zsum[i] << ","
                     << res[c][s][i][0] << ","
                     << res[c][s][i][1] << ","
                     << res[c][s][i][2] << ","
                     << res[c][s][i][3] << endl;
            }
        }
    }
    fout.close();
    cout << "Wrote " << csvName << " and " << detName << endl;
}
