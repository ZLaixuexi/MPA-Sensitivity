# DGE 点源与弥散灵敏度（MPA-Sensitivity）

基于 ROOT 的两套 5σ 灵敏度计算，以及配套的绘图、对比研究和报告生成代码。  
分析能段为 8 个 0.25 dex 的 bin（$\log_{10}(E/\mathrm{GeV})=5.5\text{–}7.5$，其中 6 个 bin 有非零 $z_{\rm sum}$），覆盖 18 个阵列方案、2 种阵列面积和 1/3/10 年曝光。

---

## 1. 项目内容

| 路径 | 说明 |
|---|---|
| `macros/compute_pointsource_multi.C` | 点源灵敏度：18 方案 × 2 面积 × 1/3/10 年 |
| `macros/compute_sensitivity_multi.C` | 弥散灵敏度：22 个银道坐标格子，曝光加权立体角 |
| `scripts/plot_pointsource_sensitivity.py` | 读点源 CSV，画 3×3 灵敏度图 |
| `scripts/plot_sensitivity.py` | 读弥散 CSV，画灵敏度对比图 |
| `scripts/plot_ns.py` | $N_s$、$\sqrt{N_{\rm off}}$、$N_s/\sqrt{N_{\rm off}}$ 诊断图 |
| `scripts/plot_noff.py` | 背景 $N_{\rm off}$ 随能量/面积变化 |
| `scripts/plot_ratio_consistency.py` | 1 年/10 年比值一致性与散射图 |
| `scripts/plot_zsum_area.py`、`plot_zsum_sqrt_area.py` | $z_{\rm sum}$ 与面积标度关系 |
| `studies/compute_pointsource_multi_old10.C` | 旧版实现（Ns≥10 下限 + 旧求解器），仅用于对比 |
| `studies/compare_old10_vs_new.py` | 旧版 vs 新版逐 bin 对比 |
| `make_report.py` | 生成方法/结果 PDF 报告 |
| `弥散与点源灵敏度计算方法.pdf` | 方法、公式、结果表、代码位置 |
| `trigger_eff_*.root` | 触发/重建效率（质子与伽马，3 个天顶角区间） |
| `crab_results_0.1bin.root` | 点源曝光（Crab 方向，hZenAll，1 年基准） |
| `DGE_40_2_exposure/src_XX_results_0.1bin.root` | 弥散曝光（每个天区一条 hZenAll_src，1 年基准） |

---

## 2. 物理与算法

### 2.1 背景（仅质子）

$$
N_b^j=\sum_k\sum_t \Phi_p(E_j)\,\Delta E_j\,A_{\mathrm{eff},p,k}(t)\,T_k(t)\,\Omega_k\,z_{\mathrm{sum}}
$$

- $\Phi_p$：四分量参数化的质子谱，单位 $\mathrm{m^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}$；
- $\varepsilon_p$：质子触发/重建效率；$A_{\mathrm{eff}}=A_{\mathrm{geom}}\,\varepsilon_p\cos\theta$；
- $T_k(t)$：第 $k$ 个天区/搜索窗在时间 $t$ 的曝光；$\Omega_k$：立体角；
- $z_{\mathrm{sum}}=\varepsilon_p$：质子在 γ/p 判别后的**保留率**。

背景**只含质子**，没有 He、CNO、Fe、电子。若真实本底包含这些成分，$N_{\rm off}$ 会更大，当前灵敏度偏乐观。

### 2.2 信号与 Li & Ma

代码采用**能段中心近似**，把 $E_c$ 处的伽马微分通量当作能段平均值：

$$
N_s^j=\Phi_\gamma(E_j)\,\Delta E_j\,A_{\mathrm{effT},\gamma,j}
$$

显著度用 Li & Ma 形式（$B=N_{\rm off}$，$S=N_s$）：

$$
TS(S)=2\left[(S+B)\ln\frac{S+B}{B}-S\right]=25
$$

等价地：

$$
S(N_{\rm off})=\sqrt{2N_{\rm off}\left[(1+x)\ln(1+x)-x\right]},\qquad x=\frac{N_s}{N_{\rm off}}
$$

对每个能段用**二分法**求 $S=5$（200 次迭代，收敛到机器精度），**不设 $N_s\ge 10$ 的光子数下限**。低本底时 $N_s$ 可以小于 10（例：50m:40、1 年、7.5 TeV 段 $N_s=2.25$）。

### 2.3 通量换算

**点源**（总通量，分母不含立体角）：

$$
F_j=\frac{S}{\alpha_{\mathrm{Fac},j}\times0.68\times A_{\mathrm{effT},\gamma,j}\times10^4\,\Delta E_j}
$$

**弥散**（per sr，$A_{\mathrm{effT},\gamma,\Omega}$ 已含曝光加权立体角 $\sum_k T_k\Omega_k$）：

$$
F_j=\frac{S}{\alpha_{\mathrm{Fac},j}\times A_{\mathrm{effT},\gamma,\Omega,j}\times10^4\,\Delta E_j}
$$

$$
E^2\frac{dN}{dE}=\left(\frac{E_j}{1000}\right)^2 F_j\times1000
$$

其中：

- $\alpha_{\mathrm{Fac}}=\varepsilon_\gamma$：伽马在 γ/p 判别后的**保留率**；
- 0.68：点源在 φ68 窗内的信号包含比例，只乘在点源信号上，不进入背景；
- $10^4$：$\mathrm{m^2}\to\mathrm{cm^2}$；$\Delta E$ 单位 GeV；
- 点源结果 $\mathrm{TeV\,cm^{-2}\,s^{-1}}$；弥散结果加 $\mathrm{sr^{-1}}$。

### 2.4 ROI

**点源**：$\phi_{68}$ 圆锥窗口，

$$
\Omega_{\phi_{68}}=2\pi(1-\cos\phi_{68})
$$

φ68 按阵列间距取 50/75/100 m 三套数组，数值随能段变化。

**弥散**：22 个 $40^\circ\times2^\circ$ 银道坐标格子（$l=60/100/140/180^\circ$，$b=\pm1/\pm3/\pm5^\circ$），

$$
\Omega_k=\Delta l\left[\sin b_2-\sin b_1\right],\qquad \Delta l=40^\circ=0.698\ \mathrm{rad}
$$

每格约 0.0243 sr，22 格总立体角 0.5351 sr。实际可观测 20 格、有效立体角 0.4865 sr：

- `src_03/04` 被代码排除（$l=60^\circ$ 的 $b=\pm1^\circ$ 两格）；
- `src_23/24` 对应 $l=180^\circ$、$b=+3^\circ/+5^\circ$，转成赤道坐标后 $\theta>50^\circ$，超出本观测的天顶角范围，因此没有曝光文件。

信号归一化使用**曝光加权立体角**：

$$
\Omega_{\mathrm{eff}}=\frac{\sum_k T_k\Omega_k}{\sum_k T_k}=0.02432\ \mathrm{sr}
$$

> 历史修正：原实现把总曝光 $\sum_k T_k$ 与总立体角相乘，等于把立体角重复计了约 20 次（有效 ROI 格数），使弥散通量偏低约 20 倍。现改为逐格 $T_k\Omega_k$，分母不再单独乘总立体角。

### 2.5 已知近似

| 项目 | 本代码做法 |
|---|---|
| 能段积分 | 用 $E_c$ 处通量 × $\Delta E$；无谱指数、无 $(E/E_c)^\beta$ 积分 |
| 能谱迁移 | 无迁移矩阵，直接用当前能段 $E_c$ 的有效面积 |
| cosθ | 取天顶角区间中点 (10°, 27.5°, 42.5°)，不做曝光分布加权 |
| 本底组成 | 仅质子 |
| φ68 | 按间距取固定数组，同一间距下不按重建质量细分 |
| 曝光缩放 | 背景与信号的有效曝光都乘同一个 scaleFactor |

---

## 3. 输入文件

仓库已包含全部输入 ROOT 文件（约 0.2 MB），**直接在本仓库根目录运行即可**。

| 文件 | 用途 | 内容 |
|---|---|---|
| `trigger_eff_v4_zen3.root` | 50 m 方案 | `eff6_proton_*` / `eff6_gamma_*`，3 个天顶角区间 |
| `trigger_eff_v3_zen3.root` | 75 m 方案 | `eff6_proton_*` / `eff6_gamma_*` |
| `trigger_eff_100m_zen3.root` | 100 m 方案 | `eff100_proton_*` / `eff100_gamma_*` |
| `crab_results_0.1bin.root` | 点源曝光 | `hZenAll`：Crab 方向随天顶角的时间分布，1 年基准（秒） |
| `DGE_40_2_exposure/src_XX_results_0.1bin.root` | 弥散曝光 | `hZenAll_src_XX`：每个天区随天顶角的时间分布，1 年基准（秒）；磁盘上有 `src_01`–`src_22` |

天顶角分档为 `0–20°`、`20–35°`、`35–50°`，每档用中点角的 $\cos\theta$。

---

## 4. 环境依赖

- **ROOT** 6.3x（测试于 6.32.06）；需要 `TFile`、`TGraph`、`TH1F`、`TString`。
- **Python 3** + `matplotlib`（绘图脚本）；报告中文字体需要 `Noto Serif CJK SC` 与 `Noto Sans Mono CJK SC`。
- 不需要额外的 ROOT 库或网络服务。

---

## 5. 快速开始

在仓库根目录（包含 `trigger_eff_*.root` 和 `DGE_40_2_exposure/`）执行：

```bash
# 点源：标称面积（25/56/100 km²）
root -l -b -q 'macros/compute_pointsource_multi.C'

# 点源：1/5 面积（5/11.2/20 km²）
root -l -b -q 'macros/compute_pointsource_multi.C(0.2)'

# 弥散：标称面积
root -l -b -q 'macros/compute_sensitivity_multi.C'

# 弥散：1/5 面积
root -l -b -q 'macros/compute_sensitivity_multi.C(0.2)'
```

> 宏里的输入路径是相对路径（`trigger_eff_*.root`、`crab_results_0.1bin.root`、`DGE_40_2_exposure/src_XX_...`），所以**必须在包含这些文件的目录下运行**。输出也写到当前目录。

`areaScale` 语义：

- `1.0`（默认）：标称面积 25/56/100 km²；
- `0.2`：1/5 面积 5/11.2/20 km²，输出文件名带 `_area1_5`。

---

## 6. 输出文件

| 宏 | 输出 | 内容 |
|---|---|---|
| `compute_pointsource_multi.C` | `point_source_sensitivity.csv` | 逐方案、逐曝光、逐能段的结构化结果 |
| | `point_source_sensitivity_details.txt` | 人读明细 |
| `compute_sensitivity_multi.C` | `sensitivity_summary.csv` | 同上（弥散，per sr） |
| | `sensitivity_details.txt` | 人读明细 |
| 1/5 面积运行 | `*_area1_5.csv`、`*_details_area1_5.txt` | 对应 1/5 面积 |

**点源 CSV 列**：

```
config, effFile, effPrefix, area_km2, scaleFactor, scale_label,
logE_low, logE_high, E_center_TeV, phi68_deg, zsum,
Noff_total, Ns_5sigma, Phi_gamma, E2dNdE_TeV_cm2_s
```

**弥散 CSV 列**：

```
config, effFile, effPrefix, area_km2, scaleFactor, scale_label,
logE_low, logE_high, E_center_TeV, zsum,
Noff_total, Ns_5sigma, Phi_gamma, E2dNdE_TeV_cm2_s_sr
```

每个方案 × 曝光有 8 行（2 个 $z_{\rm sum}=0$ 的能段输出 0）；`scaleFactor` 为 1/3/10。

**示例**（75m:40、5Qmax+1x90%、标称面积、1 年，单位 $\mathrm{TeV\,cm^{-2}\,s^{-1}}$）：

| E (TeV) | 422 | 750 | 1334 | 2371 | 4217 | 7499 |
|---|---|---|---|---|---|---|
| 点源 $E^2dN/dE$ | 8.56e-14 | 2.87e-14 | 2.26e-14 | 1.16e-14 | 1.21e-14 | 1.94e-14 |
| 弥散 $E^2dN/dE$ (sr⁻¹) | 3.06e-12 | 1.29e-12 | 1.13e-12 | 4.24e-13 | 3.73e-13 | 9.16e-13 |

---

## 7. 绘图

先运行宏生成 CSV，再在仓库根目录执行：

```bash
python3 scripts/plot_pointsource_sensitivity.py   # -> point_source_sensitivity*.png/pdf
python3 scripts/plot_sensitivity.py               # -> sensitivity_comparison.png/pdf
python3 scripts/plot_ns.py                        # -> sensitivity_Ns_*.png/pdf
python3 scripts/plot_noff.py                      # -> noff_vs_energy.png/pdf
python3 scripts/plot_ratio_consistency.py         # -> ratio_consistency*.png/pdf
```

绘图脚本读取当前目录的 `sensitivity_summary.csv` 或 `point_source_sensitivity*.csv`，不直接读 ROOT 文件。

---

## 8. 报告

- 已生成：[`弥散与点源灵敏度计算方法.pdf`](弥散与点源灵敏度计算方法.pdf)
- 重新生成：编辑 `make_report.py` 顶部的 `WORK` 为仓库路径，先运行宏生成 CSV，然后：

```bash
python3 make_report.py
```

报告包含公式、输入量、背景、求解、点源/弥散 1/3/10 年结果表、代码行号定位与易错点。

---

## 9. 复现检查

用仓库自带输入跑上面的命令后，可对照：

- 75m:40、5Qmax+1x90%、标称面积、1 年、422 TeV：点源 $8.56\times10^{-14}$、弥散 $3.06\times10^{-12}$；
- 同一方案 1/5 面积、1 年、422 TeV：点源 $6.83\times10^{-14}$、弥散 $6.84\times10^{-12}$；
- 弥散背景/信号使用逐格 $\Omega_k$，不能用 $(\sum T_k)\Omega_{\rm total}$。

---

## 10. 版本与变更

- **2026-12**：Li & Ma 改为精确二分；移除 $N_s\ge10$ 下限；曝光扩展到 3 年；加入 1/5 面积；弥散归一化改为曝光加权立体角（修正此前约 20 倍偏低）。
- `studies/` 下的旧实现仅用于历史对比，不建议用于正式结果。

---

## 11. 说明

本仓库为内部研究代码。输入数据（效率、曝光）已随仓库提供；结果 CSV、图与中间产物不入库，运行宏可重新生成。
