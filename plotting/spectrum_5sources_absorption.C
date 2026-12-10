#include <TROOT.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TH2F.h>
#include <TLegend.h>
#include <TGraph.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TMath.h>
#include <TColor.h>

#include <fstream>
#include <vector>
#include <cmath>
#include <string>
#include <sstream>
#include <iostream>

using namespace std;

//==========================
// sensitivity reader (通用)
//==========================
void readGraph(const char* fname, TGraph*& g, double scale=1.0, bool isLogX=false)
{
    ifstream fin(fname);
    if (!fin.is_open()) {
        cout << "Warning: Cannot open file " << fname << endl;
        g = new TGraph();
        return;
    }

    vector<double> x, y;
    string line;
    double a, b;

    while(getline(fin, line))
    {
        if(line.empty()) continue;
        for(auto& c : line) if(c == ',') c = ' ';

        stringstream ss(line);
        if(ss >> a >> b)
        {
            if (isLogX) a = TMath::Power(10.0, a);
            x.push_back(a);
            y.push_back(b * scale);
        }
    }

    g = new TGraph(x.size());
    for(size_t i = 0; i < x.size(); i++)
        g->SetPoint(i, x[i], y[i]);
}

//==========================
// absorption reader
//==========================
TGraph* readAbs(const char* fname)
{
    ifstream fin(fname);
    if (!fin.is_open()) {
        cout << "Warning: Absorption file " << fname << " not found! Defaulting to no absorption." << endl;
        return nullptr;
    }

    double E, a;
    TGraph* g = new TGraph();
    int n = 0;

    while(fin >> E >> a)
    {
        g->SetPoint(n++, E, a);
    }

    return g;
}

//==========================
// Pure Spectrum Models (E^2 dN/dE)
//==========================
double BPL_pure(double* x, double* p)
{
    double E  = x[0];
    double A  = p[0];
    double a1 = p[1];
    double a2 = p[2];
    double Eb = p[3];

    if(E < Eb)
        return A * E * E * pow(E / Eb, -a1);

    return A * E * E * pow(E / Eb, -a2);
}

double PLEC_pure(double* x, double* p)
{
    double E  = x[0];
    double N0 = p[0];
    double E0 = p[1];
    double G  = p[2];
    double Ec = p[3];

    return N0 * E * E * pow(E / E0, -G) * exp(-E / Ec);
}

double LP_pure(double* x, double* p)
{
    double E    = x[0];
    double N0   = p[0];
    double E0   = p[1];
    double a    = p[2];
    double b    = p[3];
    double logE = TMath::Log10(E / E0);

    return N0 * E * E * TMath::Power(E / E0, -(a + b * logE));
}

//==========================
// main
//==========================
void spectrum_5sources_absorption()
{
    gROOT->SetBatch();
    gStyle->SetOptStat(0);

    double Emin = 10;
    double Emax = 13000;

    TCanvas* c = new TCanvas("c", "", 2500, 1600);
    c->SetLogx();
    c->SetLogy();
    c->SetLeftMargin(0.18);
    c->SetBottomMargin(0.16);

    TH2F* frame = new TH2F("frame", "", 100, Emin, Emax, 100, 1e-15, 3e-11);
    frame->GetXaxis()->SetTitle("Energy (TeV)");
    frame->GetXaxis()->CenterTitle();
    frame->GetXaxis()->SetTitleSize(0.05);
    frame->GetXaxis()->SetLabelSize(0.04);
    frame->GetYaxis()->SetTitle("E^{2} dN/dE (TeV cm^{-2} s^{-1})");
    frame->GetYaxis()->CenterTitle();
    frame->GetYaxis()->SetTitleSize(0.05);
    frame->GetYaxis()->SetLabelSize(0.04);
    frame->Draw();

    //==========================
    // 颜色定义（灵敏度保持原色，源谱使用极淡色）
    //==========================
    Color_t c_red     = TColor::GetColor("#FF0000"); // this work 1 yr
    Color_t c_blue    = TColor::GetColor("#0050C0"); // this work 3 yr
    Color_t c_darkred = TColor::GetColor("#AA0000"); // this work 10 yr
    Color_t c_orange  = TColor::GetColor("#FF8800"); // PEPS

    // 源谱极淡色
    Color_t c_crab   = TColor::GetColor("#F0D8FF"); // 极淡紫
    Color_t c_cyg    = TColor::GetColor("#C0E8FF"); // 极淡蓝
    Color_t c_grs    = TColor::GetColor("#FFC8EE"); // 极淡洋红
    Color_t c_j1849  = TColor::GetColor("#FFD8B0"); // 极淡橙
    Color_t c_peanut = TColor::GetColor("#80E0E0"); // 极淡青

    //==========================
    // 读取灵敏度
    //==========================
    TGraph* g_sens1;
    TGraph* g_sens3;
    TGraph* g_sens10;
    TGraph* g_lhaaso;
    readGraph("Sensitivity_1yr.txt",  g_sens1);
    readGraph("Sensitivity_3yr.txt",  g_sens3);
    readGraph("Sensitivity_10yr.txt", g_sens10);
    readGraph("LHAASO_1year.txt", g_lhaaso, 0.1);

    //==========================
    // 读取 PEPS
    //==========================
    TGraph* g_peps = new TGraph();
    ifstream fin_peps("PEPS_1year.txt");
    if (fin_peps.is_open()) {
        string line;
        int n = 0;
        while (getline(fin_peps, line)) {
            if (line.empty()) continue;
            for (auto& c : line) if (c == ',') c = ' ';
            stringstream ss(line);
            double lgE, erg;
            if (ss >> lgE >> erg) {
                double E_TeV = pow(10.0, lgE) / 1e12;
                double y_TeV = erg * 0.62415;
                g_peps->SetPoint(n++, E_TeV, y_TeV);
            }
        }
        fin_peps.close();
        cout << "PEPS loaded: " << n << " points." << endl;
    } else {
        cout << "Warning: Cannot open PEPS_1year.txt" << endl;
    }

    //==========================
    // 绘制其他灵敏度曲线（细线）
    //==========================
    g_lhaaso->SetLineWidth(1);
    g_lhaaso->SetLineColor(kBlack);
    g_lhaaso->Draw("PL same");

    g_peps->SetLineWidth(1);
    g_peps->SetLineColor(c_orange);
    g_peps->Draw("PL same");

    //==========================
    // 源谱结构（现在包含五个源）
    //==========================
    struct Src {
        string name;
        TF1* fspec;
        TGraph* att;
        Color_t c;
        double E1;
        double E2;
    };
    vector<Src> S;

    // Crab
    TF1* f_crab = new TF1("f_crab", LP_pure, 1, 13000, 4);
    f_crab->SetParameters(8.2e-14, 10.0, 2.90, 0.19);
    S.push_back({"Crab", f_crab, readAbs("Crab_abs.txt"), c_crab, 25, 1600});

    // Cyg X-3
    TF1* f_cyg = new TF1("f_cyg", PLEC_pure, 1, 13000, 4);
    f_cyg->SetParameters(2.6e-17, 50.0, 2.18, 1e10);
    S.push_back({"Cyg X-3", f_cyg, readAbs("CygX3_abs.txt"), c_cyg, 25, 3000});

    // GRS 1915+105
    TF1* f_grs = new TF1("f_grs", LP_pure, 1, 13000, 4);
    f_grs->SetParameters(0.309e-14, 10.0, 2.39, 0.052);
    S.push_back({"GRS 1915+105", f_grs, readAbs("GRS1915+105_abs.txt"), c_grs, 25, 1000});

    // J1849-0002
    TF1* f_j1849 = new TF1("f_j1849", BPL_pure, 1, 13000, 4);
    f_j1849->SetParameters(9.15e-17, 2.06, 3.08, 66.0);
    S.push_back({"J1849-0002", f_j1849, readAbs("J1849_0002_abs.txt"), c_j1849, 25, 2000});

    // Peanut（新增）
    TF1* f_peanut = new TF1("f_peanut", PLEC_pure, 1, 13000, 4);
    f_peanut->SetParameters(8.1e-17, 50.0, 1.95, 250.0);
    S.push_back({"Peanut", f_peanut, readAbs("Peanut_abs.txt"), c_peanut, 25, 760});

    //==========================
    // 绘制源谱及图例
    //==========================
    TLegend* leg = new TLegend(0.59, 0.55, 0.90, 0.90);

    for (auto& s : S) {
        int n = 700;

        // 左段虚线
        TGraph* g_l = new TGraph();
        for (int i = 0; i < n; i++) {
            double E = pow(10, log10(1.0) + i * (log10(s.E1) - log10(1.0)) / (n - 1));
            g_l->SetPoint(i, E, s.fspec->Eval(E));
        }
        g_l->SetLineColor(s.c);
        g_l->SetLineWidth(1);
        g_l->SetLineStyle(2);
        g_l->Draw("L same");

        // 中段实线
        TGraph* g_s = new TGraph();
        for (int i = 0; i < n; i++) {
            double E = pow(10, log10(s.E1) + i * (log10(s.E2) - log10(s.E1)) / (n - 1));
            g_s->SetPoint(i, E, s.fspec->Eval(E));
        }
        g_s->SetLineColor(s.c);
        g_s->SetLineWidth(1);
        g_s->SetLineStyle(1);
        g_s->Draw("L same");

        // 右段虚线（吸收修正）
        double abs_E2 = (s.att) ? s.att->Eval(s.E2) : 1.0;
        if (abs_E2 <= 0) abs_E2 = 1.0;
        TGraph* g_h = new TGraph();
        for (int i = 0; i < n; i++) {
            double E = pow(10, log10(s.E2) + i * (log10(13000.0) - log10(s.E2)) / (n - 1));
            double spec = s.fspec->Eval(E);
            double abs_E = (s.att) ? s.att->Eval(E) : 1.0;
            g_h->SetPoint(i, E, (spec / abs_E2) * abs_E);
        }
        g_h->SetLineColor(s.c);
        g_h->SetLineWidth(1);
        g_h->SetLineStyle(2);
        g_h->Draw("L same");

        leg->AddEntry(g_s, s.name.c_str(), "l");
    }

    //==========================
    // 本工作灵敏度曲线画在最上层（粗线）
    //==========================
    g_sens1->SetLineWidth(3);
    g_sens1->SetLineColor(c_red);
    g_sens1->Draw("PL same");

    g_sens3->SetLineWidth(3);
    g_sens3->SetLineColor(c_blue);
    g_sens3->Draw("PL same");

    g_sens10->SetLineWidth(3);
    g_sens10->SetLineColor(c_darkred);
    g_sens10->Draw("PL same");

    // 图例添加灵敏度
    leg->AddEntry(g_sens1,  "This work 1 yr",  "PL");
    leg->AddEntry(g_sens3,  "This work 3 yr",  "PL");
    leg->AddEntry(g_sens10, "This work 10 yr", "PL");
    leg->AddEntry(g_lhaaso, "LHAASO 1 year", "PL");
    leg->AddEntry(g_peps, "PEPS 1 year", "PL");

    leg->Draw();

    c->SaveAs("../figures/spectrum_5sources_high_contrast.pdf");
    c->SaveAs("../figures/spectrum_5sources_high_contrast.png");
}