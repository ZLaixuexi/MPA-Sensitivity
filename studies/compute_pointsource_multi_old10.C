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
// Li & Ma 显著性 S(Ns) 与 5 sigma 所需的 Ns
// S(Ns) = sqrt( 2*Noff*((1+x)*ln(1+x) - x) ),  x = Ns/Noff
// 用 log1p 提高小比值精度; 二分求解 S(Ns)=5, 收敛到机器精度
// ===============================
static double LiMaS(double Noff, double Ns)
{
    double term = 2.0 * ( (Noff+Ns)*log1p(Ns/Noff) - Ns );
    return (term > 0.0) ? sqrt(term) : 0.0;
}

double SolveNs(double Noff)
{
    double Ns = 1.0;
    for(int iter=0; iter<10000; iter++)
    {
        double S = LiMaS(Noff, Ns);
        if(fabs(S-5.0) < 1e-6) break;
        if(S < 5.0)  Ns *= 1.05;
        else         Ns *= 0.95;
    }
    if(Ns < 1.0) {
        double lo = 0.0, hi = 1.0;
        while(LiMaS(Noff, hi) < 5.0) hi *= 2.0;
        for(int k=0; k<200; k++) {
            double mid = 0.5 * (lo + hi);
            if(LiMaS(Noff, mid) < 5.0) lo = mid; else hi = mid;
        }
        Ns = 0.5 * (lo + hi);
    }
    return Ns;
}

// ===============================
// 一个方案 = 布局 + Qmax 方案 (与 compute_sensitivity_multi.C 相同)
// alphaFac 为弥散口径的值; 点源再乘 0.68
// ===============================
struct Config {
    const char* label;
    const char* effFile;
    const char* effPrefix;
    double area_km2;
    double zsum[8];
    double alphaFac[8];
};

static Config cfgs[] = {

    // ================= 50m, 25 km^2, trigger_eff_v4_zen3.root (eff6) =================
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
      { 1.18e-3, 2.76e-4, 1.88e-3,  2.43e-4, 1.08e-4, 1.25e-4, 0, 0 },
      { 0.509, 0.518, 0.9, 0.9, 0.9, 0.9, 0.8998, 0.8997 } },
    { "50m:20 (5Qmax+1x90%)", "trigger_eff_v4_zen3.root", "eff6", 25.0,
      { 1.18e-3, 2.76e-4, 2.10e-4,  1.43e-5, 2.12e-5, 1.25e-4, 0, 0 },
      { 0.509, 0.518, 0.511, 0.55, 0.792, 0.9, 0.8998, 0.8997 } },

    // ================= 75m, 56 km^2, trigger_eff_v3_zen3.root (eff6) =================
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

    // ================= 100m, 100 km^2, trigger_eff_100m_zen3.root (eff100) =================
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
// 主函数: 点源灵敏度
// ===============================
void compute_pointsource_multi_old10(double areaScale = 1.0)
{
    gStyle->SetOptStat(0);

    // 面积倍率: 1.0 = 标称面积; 0.2 = 缩到 1/5
    TString suffix;
    if (fabs(areaScale - 1.0) < 1e-9)      suffix = "";
    else if (fabs(areaScale - 0.2) < 1e-9) suffix = "_area1_5";
    else                                   suffix = TString::Format("_area%.3g", areaScale);

    const double sim_total_proton = 1.0;
    const double alpha_psf = 0.68;          // 点源: 只有 68% 信号落在搜索窗内

    const int nbin = 8;
    const double logE_min = 5.5;
    const double dlogE = 0.25;

    const int nscale = 2;
    const double scaleFactor[nscale] = { 1.0, 10.0 };
    const char* scaleName[nscale] = { "1 yr", "10 yr" };

    // 天顶角区间与 cos 因子
    const double theta_low[3]  = { 0., 20., 35. };
    const double theta_high[3] = { 20., 35., 50. };
    double cos_theta[3];
    for(int t=0; t<3; t++) {
        double mid = 0.5 * (theta_low[t] + theta_high[t]);
        cos_theta[t] = cos(mid * M_PI / 180.0);
    }

    // 角分辨 phi68 (deg), 8 个能段
    const double phi68_50[nbin]  = {0.4926, 0.3766, 0.2992, 0.2338, 0.1801, 0.1350, 0.1018, 0.0756};
    const double phi68_75[nbin]  = {0.7843, 0.5717, 0.4404, 0.3444, 0.2715, 0.2261, 0.1760, 0.1540};
    const double phi68_100[nbin] = {1.2365, 0.8581, 0.6398, 0.4862, 0.3754, 0.2991, 0.2468, 0.1984};

    // ---------- Crab 方向 1 yr 曝光 ----------
    // hZenAll 已是 1 yr 的 [seconds] 分布, 不再乘任何天数因子
    TFile *fExp = TFile::Open("crab_results_0.1bin.root");
    if (!fExp || fExp->IsZombie()) {
        cerr << "Error: Cannot open crab_results_0.1bin.root" << endl;
        return;
    }
    TH1F *htheta = (TH1F*)fExp->Get("hZenAll");
    if (!htheta) {
        cerr << "Error: crab_results_0.1bin.root has no hZenAll" << endl;
        fExp->Close();
        return;
    }
    double exposure_sec[3] = { 0., 0., 0. };
    for(int t=0; t<3; t++) {
        int bin_low  = htheta->FindBin(theta_low[t]  + 1e-6);
        int bin_high = htheta->FindBin(theta_high[t] - 1e-6);
        exposure_sec[t] = htheta->Integral(bin_low, bin_high);   // 1 yr, seconds
    }
    fExp->Close();

    // ---------- 与方案无关的量: 能段、谱积分、搜索窗立体角 ----------
    double spec_integral[nbin], Ecenter[nbin], DeltaE[nbin], logE_low[nbin], logE_high[nbin];
    double omega_psf[nbin];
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

    // ---------- 结果存储 ----------
    // res[c][s][i] = {Noff, Ns, Phi_gamma, E2dNdE}
    vector<vector<vector<vector<double> > > > res(
        ncfg, vector<vector<vector<double> > >(
            nscale, vector<vector<double> >(nbin, vector<double>(4, 0.0))));

    TString detName = TString("point_source_sensitivity_details_old10") + suffix + ".txt";
    ofstream fdet(detName.Data());
    fdet << "Point-source differential sensitivity (Crab exposure, "
         << "window = phi68, alpha = alphaFac*0.68)\n";

    // ---------- 逐个方案计算 ----------
    for (int c = 0; c < ncfg; ++c) {
        const Config &cfg = cfgs[c];
        const double geom_area_m2 = cfg.area_km2 * areaScale * 1e6;

        // 从标签解析阵列间距: "50m:40 (...)"
        int spacing = 0;
        sscanf(cfg.label, "%dm:", &spacing);
        const double *phi68 = (spacing == 50) ? phi68_50
                            : (spacing == 75) ? phi68_75 : phi68_100;
        for(int i=0; i<nbin; i++) {
            double theta_win = phi68[i] * M_PI / 180.0;
            omega_psf[i] = 2.0 * M_PI * (1.0 - cos(theta_win));
        }

        TFile *fEff = TFile::Open(cfg.effFile);
        if (!fEff || fEff->IsZombie()) {
            cerr << "Error: Cannot open " << cfg.effFile
                 << " (config " << cfg.label << ")" << endl;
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

        fdet << defaultfloat << setprecision(6);
        fdet << "\n=================================================================\n"
             << "  " << cfg.label << "   (eff: " << cfg.effFile << ":" << cfg.effPrefix
             << ", area = " << cfg.area_km2 * areaScale << " km2, phi68 for " << spacing << " m)\n"
             << "=================================================================\n";

        for (int s = 0; s < nscale; ++s) {
            double sf = scaleFactor[s];
            fdet << "--- scaleFactor = " << sf << " (" << scaleName[s] << ") ---\n";
            fdet << "Energy bin (GeV)  phi68(deg)  Noff  Ns(5sigma)  Phi_gamma  "
                    "E2dNdE[TeV cm-2 s-1]\n";

            for(int i=0; i<nbin; i++) {
                double logE_PeV = log10(Ecenter[i] / 1e6);

                // 质子背景: 点源搜索窗内, 用 Crab 曝光
                double Noff = 0.0;
                double AeffT_gamma_m2s = 0.0;
                for(int t=0; t<3; t++) {
                    double eff_proton = gEffProton[t]->Eval(logE_PeV);
                    double Aeff_proton_m2 = geom_area_m2 * eff_proton * cos_theta[t];
                    Noff += spec_integral[i] * Aeff_proton_m2
                            * exposure_sec[t] * omega_psf[i];

                    double eff_gamma = gEffGamma[t]->Eval(logE_PeV);
                    double Aeff_gamma_m2 = geom_area_m2 * eff_gamma * cos_theta[t];
                    AeffT_gamma_m2s += Aeff_gamma_m2 * exposure_sec[t];
                }
                Noff *= cfg.zsum[i] / sim_total_proton * sf;
                AeffT_gamma_m2s *= sf;

                if (cfg.zsum[i] <= 0 || Noff <= 0) {
                    fdet << setw(18) << TString::Format("10^%.2f~10^%.2f", logE_low[i], logE_high[i]).Data()
                         << "  (zsum=0, skipped)\n";
                    continue;
                }

                double Ns = SolveNs(Noff);
                if (Ns < 10) Ns = 10;

                // 点源: alpha 含 0.68 包含因子, 分母不除 omega
                double Phi = Ns / (cfg.alphaFac[i] * alpha_psf
                                   * (AeffT_gamma_m2s * 1e4)
                                   * DeltaE[i]);
                double E_TeV = Ecenter[i] / 1000.0;
                double E2dNdE = E_TeV * E_TeV * (Phi * 1000);

                res[c][s][i][0] = Noff;
                res[c][s][i][1] = Ns;
                res[c][s][i][2] = Phi;
                res[c][s][i][3] = E2dNdE;

                fdet << setw(18) << TString::Format("10^%.2f~10^%.2f", logE_low[i], logE_high[i]).Data()
                     << "  " << setw(10) << setprecision(4) << phi68[i]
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

    // ---------- 汇总对比表 ----------
    bool col_active[nbin];
    for (int i = 0; i < nbin; ++i) {
        col_active[i] = false;
        for (int c = 0; c < ncfg; ++c) if (cfgs[c].zsum[i] > 0) col_active[i] = true;
    }
    for (int s = 0; s < nscale; ++s) {
        cout << "\n==============================================================================" << endl;
        cout << " POINT-SOURCE SUMMARY (" << scaleName[s] << ", scaleFactor = " << scaleFactor[s] << ")"
             << "   E^2 dN/dE [TeV cm^-2 s^-1]  (point source, no sr^-1)" << endl;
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
    TString csvName = TString("point_source_sensitivity_old10") + suffix + ".csv";
    ofstream fout(csvName.Data());
    fout << "config,effFile,effPrefix,area_km2,scaleFactor,scale_label,"
         << "logE_low,logE_high,E_center_TeV,phi68_deg,zsum,Noff_total,Ns_5sigma,"
         << "Phi_gamma,E2dNdE_TeV_cm2_s" << endl;
    for (int c = 0; c < ncfg; ++c) {
        int spacing = 0;
        sscanf(cfgs[c].label, "%dm:", &spacing);
        const double *phi68 = (spacing == 50) ? phi68_50
                            : (spacing == 75) ? phi68_75 : phi68_100;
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
                     << phi68[i] << ","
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
