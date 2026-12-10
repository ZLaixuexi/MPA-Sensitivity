# DGE 点源与弥散灵敏度（MPA-Sensitivity）

基于 ROOT 的两套 5σ 灵敏度计算。分析能段为 8 个 0.25 dex 的 bin（5.5 ≤ log<sub>10</sub>(E/GeV) ≤ 7.5，其中 6 个 bin 的 z<sub>sum</sub> 非零），覆盖 18 个阵列方案、2 种阵列面积和 1/3/10 年曝光。

---

## 1. 项目内容

| 路径 | 说明 |
|---|---|
| `macros/compute_pointsource_multi.C` | 点源灵敏度：18 方案 × 2 面积 × 1/3/10 年 |
| `macros/compute_sensitivity_multi.C` | 弥散灵敏度：22 个银道坐标格子，曝光加权立体角 |
| `scripts/plot_pointsource_sensitivity.py` | 读点源 CSV，画 3×3 灵敏度图 |
| `scripts/plot_diffuse_sensitivity.py` | 读弥散 CSV，画 3×3 灵敏度图（per sr） |
| `studies/compute_pointsource_beta3.C` | 点源伽马谱 β=-3 对照（仅 75m:40 5Qmax） |
| `studies/compute_diffuse_beta3.C` | 弥散伽马谱 β=-3 对照（仅 75m:40 5Qmax） |
| `scripts/plot_pointsource_beta3.py` | 画点源平谱 vs β=-3 对比图 |
| `scripts/plot_diffuse_beta3.py` | 画弥散平谱 vs β=-3 对比图 |
| `plotting/spectrum_5sources_absorption.C` | 五源谱 + 本工作灵敏度对比图 |
| `plotting/` | 画图所需的源谱、吸收、LHAASO/PEPS 与本工作灵敏度 txt |
| `figures/` | 现成的点源、弥散、β=-3 与五源谱对比图（PNG/PDF） |
| `弥散与点源灵敏度计算方法.pdf` | 方法、公式、结果表、代码位置 |
| `trigger_eff_*.root` | 触发/重建效率（质子与伽马，3 个天顶角区间） |
| `crab_results_0.1bin.root` | 点源曝光（Crab 方向，hZenAll，1 年基准） |
| `DGE_40_2_exposure/src_XX_results_0.1bin.root` | 弥散曝光（每个天区一条 hZenAll_src，1 年基准） |

---

## 2. 物理与算法

本节统一用公式符号，与代码变量的对应见 2.6。

### 2.1 背景（仅质子）

背景计数：

N<sub>b</sub> = Σ<sub>k</sub> Σ<sub>t</sub> Φ<sub>p</sub>(E) · ΔE · A<sub>eff,p,k</sub>(t) · T<sub>k</sub>(t) · Ω<sub>k</sub> · z

其中 A<sub>eff,p,k</sub>(t) = A<sub>0</sub> · ε<sub>p,k</sub>(t) · cos θ<sub>k</sub>；z = ε<sub>p</sub> 是质子在 γ/p 判别后的保留率。背景只含质子，没有 He、CNO、Fe、电子；若真实本底包含这些成分，N<sub>b</sub> 会更大，当前灵敏度偏乐观。

### 2.2 信号与 Li & Ma

代码采用能段中心近似，把 E 处的伽马通量当作能段平均值：

N<sub>s</sub> = Φ<sub>γ</sub>(E) · ΔE · K

K = Σ<sub>t</sub> A<sub>eff,γ</sub>(t) · T(t)

显著度用 Li & Ma 形式，记背景计数 B = N<sub>b</sub>、信号计数 S = N<sub>s</sub>：

TS(S) = 2 · [ (S + B) · ln((S + B)/B) − S ] = 25

等价地：

S(B) = √( 2B · [ (1 + x) · ln(1 + x) − x ] )，x = N<sub>s</sub> / B

对每个能段用二分法求 S = 5（200 次迭代，收敛到机器精度），不设 N<sub>s</sub> ≥ 10 的光子数下限。低本底时 N<sub>s</sub> 可以小于 10（例：50m:40、1 年、7.5 TeV 段 N<sub>s</sub> = 2.25）。

### 2.3 通量换算

点源（总通量，分母不含立体角）：

F = S / ( α · 0.68 · K · 10<sup>4</sup> · ΔE )

弥散（per sr，K<sub>Ω</sub> 已含曝光加权立体角）：

F = S / ( α · K<sub>Ω</sub> · 10<sup>4</sup> · ΔE )

K<sub>Ω</sub> = Σ<sub>t</sub> A<sub>eff,γ</sub>(t) · Σ<sub>k</sub> T<sub>k</sub>(t) · Ω<sub>k</sub>

E<sup>2</sup>dN/dE = (E/1000)<sup>2</sup> · F · 1000

其中 α = ε<sub>γ</sub> 是伽马保留率；0.68 是点源在 φ68 窗内的包含比例，只乘在点源信号上，不进入背景；10<sup>4</sup> 把 m² 换成 cm²；ΔE 单位 GeV。点源结果单位 TeV cm⁻² s⁻¹，弥散再加 sr⁻¹。

### 2.4 ROI

点源使用 φ68 圆锥窗口：

Ω<sub>φ68</sub> = 2π · (1 − cos φ68)

φ68 按阵列间距取 50/75/100 m 三套数组，数值随能段变化。

弥散使用 22 个 40° × 2° 银道坐标格子（l = 60/100/140/180°，b = ±1/±3/±5°）：

Ω<sub>k</sub> = Δl · [ sin b<sub>2</sub> − sin b<sub>1</sub> ]，Δl = 40° = 0.698 rad

每格约 0.0243 sr，22 格总立体角 0.5351 sr。实际可观测 20 格、有效立体角 0.4865 sr：

- `src_03/04` 对应 l = 60°、b = ±1° 两格；转成赤道坐标后其 dec 超出本观测的赤纬（dec）范围，因此被代码排除；
- `src_23/24` 对应 l = 180°、b = +3°/+5°，转成赤道坐标后 θ > 50°，超出本观测的天顶角范围，因此没有曝光文件。

信号归一化使用曝光加权立体角：

Ω<sub>eff</sub> = Σ<sub>k</sub> T<sub>k</sub>Ω<sub>k</sub> / Σ<sub>k</sub> T<sub>k</sub> = 0.02432 sr

> 历史修正：原实现把总曝光 Σ<sub>k</sub> T<sub>k</sub> 与总立体角相乘，等于把立体角重复计了约 20 次（有效 ROI 格数），使弥散通量偏低约 20 倍。现改为逐格 T<sub>k</sub>Ω<sub>k</sub>，分母不再单独乘总立体角。

### 2.5 已知近似

| 项目 | 本代码做法 |
|---|---|
| 能段积分 | 用 E 处通量乘 ΔE；无谱指数、无能段内幂律积分 |
| 能谱迁移 | 无迁移矩阵，直接用当前能段 E 的有效面积 |
| cos θ | 取天顶角区间中点 (10°、27.5°、42.5°)，不做曝光分布加权 |
| 本底组成 | 仅质子 |
| φ68 | 按间距取固定数组，同一间距下不按重建质量细分 |
| 曝光缩放 | 背景与信号的有效曝光都乘同一个曝光倍率 |

### 2.6 符号与代码变量

| 符号 | 代码变量 | 含义 |
|---|---|---|
| E、ΔE | `Ecenter`、`DeltaE` | 能段中心、宽度 |
| N<sub>b</sub>、N<sub>s</sub> | — | 背景、信号计数 |
| B、S | `Ns_5sigma` | Li & Ma 的背景、信号计数 |
| Φ<sub>p</sub>、Φ<sub>γ</sub> | `proton_spectrum` / 通量 | 质子、伽马微分通量 |
| A<sub>0</sub> | `geom_area_m2` | 阵列几何面积 |
| A<sub>eff</sub> | `Aeff_proton_m2`、`Aeff_gamma_m2` | 有效面积 |
| ε<sub>p</sub>、ε<sub>γ</sub> | `gEffProton`、`gEffGamma` | 质子、伽马效率 |
| T<sub>k</sub> | `exposure_sec`、`exp_per_file` | 曝光 |
| Ω<sub>k</sub> | `omega_psf`、`omega_single` | 立体角 |
| z | `cfg.zsum[i]` | 质子保留率 |
| α | `cfg.alphaFac[i]` | 伽马保留率 |
| K、K<sub>Ω</sub> | `AeffT_gamma_m2s`、`sum_AeffT_omega_m2s_sr` | 伽马有效曝光 |
| F | `Phi_gamma` | 微分通量 |

---

## 3. 输入文件

仓库已包含全部输入 ROOT 文件（约 0.2 MB），直接在本仓库根目录运行即可。

| 文件 | 用途 | 内容 |
|---|---|---|
| `trigger_eff_v4_zen3.root` | 50 m 方案 | `eff6_proton_*` / `eff6_gamma_*`，3 个天顶角区间 |
| `trigger_eff_v3_zen3.root` | 75 m 方案 | `eff6_proton_*` / `eff6_gamma_*` |
| `trigger_eff_100m_zen3.root` | 100 m 方案 | `eff100_proton_*` / `eff100_gamma_*` |
| `crab_results_0.1bin.root` | 点源曝光 | `hZenAll`：Crab 方向随天顶角的时间分布，1 年基准（秒） |
| `DGE_40_2_exposure/src_XX_results_0.1bin.root` | 弥散曝光 | `hZenAll_src_XX`：每个天区随天顶角的时间分布，1 年基准（秒）；磁盘上有 `src_01`–`src_22` |

天顶角分档为 0–20°、20–35°、35–50°，每档用中点角的 cos θ。

---

## 4. 环境依赖

- **ROOT** 6.3x（测试于 6.32.06）；需要 `TFile`、`TGraph`、`TH1F`、`TString`。
- 绘图脚本需要 **Python 3 + matplotlib**；不运行绘图时不需要 Python。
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

宏里的输入路径是相对路径（`trigger_eff_*.root`、`crab_results_0.1bin.root`、`DGE_40_2_exposure/src_XX_...`），所以必须在包含这些文件的目录下运行；输出也写到当前目录。

`areaScale` 语义：

- `1.0`（默认）：标称面积 25/56/100 km²；
- `0.2`：1/5 面积 5/11.2/20 km²，输出文件名带 `_area1_5`。

---

## 6. 输出文件

| 宏 | 输出 | 内容 |
|---|---|---|
| `compute_pointsource_multi.C` | `point_source_sensitivity.csv` | 逐方案、逐曝光、逐能段的结构化结果 |
| | `point_source_sensitivity_details.txt` |  |
| `compute_sensitivity_multi.C` | `sensitivity_summary.csv` | 同上（弥散，per sr） |
| | `sensitivity_details.txt` |  |
| 1/5 面积运行 | `*_area1_5.csv`、`*_details_area1_5.txt` | 对应 1/5 面积 |

点源 CSV 列：

```
config, effFile, effPrefix, area_km2, scaleFactor, scale_label,
logE_low, logE_high, E_center_TeV, phi68_deg, zsum,
Noff_total, Ns_5sigma, Phi_gamma, E2dNdE_TeV_cm2_s
```

弥散 CSV 列：

```
config, effFile, effPrefix, area_km2, scaleFactor, scale_label,
logE_low, logE_high, E_center_TeV, zsum,
Noff_total, Ns_5sigma, Phi_gamma, E2dNdE_TeV_cm2_s_sr
```

每个方案 × 曝光有 8 行（2 个 z<sub>sum</sub> = 0 的能段输出 0）；`scaleFactor` 为 1/3/10。

示例（75m:40、5Qmax+1x90%、标称面积、1 年，单位 TeV cm⁻² s⁻¹）：

| E (TeV) | 422 | 750 | 1334 | 2371 | 4217 | 7499 |
|---|---|---|---|---|---|---|
| 点源 E²dN/dE | 8.56e-14 | 2.87e-14 | 2.26e-14 | 1.16e-14 | 1.21e-14 | 1.94e-14 |
| 弥散 E²dN/dE (sr⁻¹) | 3.06e-12 | 1.29e-12 | 1.13e-12 | 4.24e-13 | 3.73e-13 | 9.16e-13 |

---

## 7. 绘图

先运行宏生成 CSV，再在仓库根目录执行：

```bash
# 点源（读取 point_source_sensitivity*.csv）
python3 scripts/plot_pointsource_sensitivity.py

# 弥散（读取 sensitivity_summary*.csv）
python3 scripts/plot_diffuse_sensitivity.py
```

输出：

- `point_source_sensitivity.png` / `.pdf`（标称面积）
- `point_source_sensitivity_area1_5.png` / `.pdf`（1/5 面积）
- `diffuse_sensitivity.png` / `.pdf`（标称面积，per sr）
- `diffuse_sensitivity_area1_5.png` / `.pdf`（1/5 面积，per sr）

`figures/` 里已经放了这四套图，可直接查看；重新运行宏后可以用脚本覆盖生成。

### 7.1 伽马谱 β=-3 对照

对 75m:40 (5Qmax+1x90%) 单独计算一版“伽马谱不是平的、而是 Φ<sub>γ</sub> ∝ E<sup>-3</sup>”的灵敏度；点源和弥散各一份：

```bash
root -l -b -q 'studies/compute_pointsource_beta3.C(-3.0)'
root -l -b -q 'studies/compute_diffuse_beta3.C(-3.0)'

python3 scripts/plot_pointsource_beta3.py
python3 scripts/plot_diffuse_beta3.py
```

输出：

- `point_source_beta3.csv`、`point_source_beta3.png/.pdf`
- `diffuse_beta3.csv`、`diffuse_beta3.png/.pdf`

两张图的上半部分是绝对灵敏度（实线=平谱，虚线=β=-3），下半部分是 β=-3 / 平谱 的比值。

结果：点源和弥散的比值相同，422 TeV 为 0.992，750 TeV 0.975，1334 TeV 0.963，2371 TeV 0.961，4217 TeV 0.960，7499 TeV 0.960；1/3/10 年也相同（比值只取决于能段内谱权重与有效面积）。即 β=-3 比平谱假设低约 0.4%–4%。弥散的具体数值例如 422 TeV、1 年：平谱 3.057e-12，β=-3 为 3.032e-12（sr⁻¹）。

### 7.2 五源谱与本工作灵敏度对比

`plotting/spectrum_5sources_absorption.C` 保留原来的五个源谱（Crab、Cyg X-3、GRS 1915+105、J1849-0002、Peanut）和吸收修正，但把原来的 MPA 灵敏度曲线换成本工作的 75m:40 (5Qmax+1x90%) 灵敏度，并加上 3 年：

- `plotting/Sensitivity_1yr.txt`、`Sensitivity_3yr.txt`、`Sensitivity_10yr.txt`：从 `point_source_sensitivity.csv` 的 75m:40 5Qmax 结果生成
- `plotting/LHAASO_1year.txt`、`PEPS_1year.txt`
- `plotting/Crab_abs.txt`、`CygX3_abs.txt`、`GRS1915+105_abs.txt`、`J1849_0002_abs.txt`、`Peanut_abs.txt`

运行：

```bash
cd plotting
root -l -b -q 'spectrum_5sources_absorption.C'
```

图例中 `This work 1 yr / 3 yr / 10 yr` 分别是红、蓝、深红粗线。输出写到 `figures/spectrum_5sources_high_contrast.png` 和 `.pdf`。

![五源谱与本工作灵敏度对比](figures/spectrum_5sources_high_contrast.png)

> 若重新运行点源宏更新了 CSV，可用 75m:40 (5Qmax+1x90%) 的 1/3/10 年 E²dN/dE 重新生成这三个 `Sensitivity_*.txt`。

---

## 8. 报告

`弥散与点源灵敏度计算方法.pdf` 给出公式、输入量、背景、求解、点源/弥散 1/3/10 年结果表、代码行号定位与易错点。

---

## 9. 复现检查

用仓库自带输入跑上面的命令后，可对照：

- 75m:40、5Qmax+1x90%、标称面积、1 年、422 TeV：点源 8.56e-14、弥散 3.06e-12；
- 同一方案 1/5 面积、1 年、422 TeV：点源 1.97e-13、弥散 6.84e-12；
- 弥散背景/信号使用逐格 Ω<sub>k</sub>，不能用 (Σ T<sub>k</sub>) · Ω<sub>total</sub>。

---

## 10. 版本与变更

- **2026-12**：Li & Ma 改为精确二分；移除 N<sub>s</sub> ≥ 10 下限；曝光扩展到 3 年；加入 1/5 面积；弥散归一化改为曝光加权立体角（修正此前约 20 倍偏低）。

---

## 11. 说明

本仓库为内部研究代码。输入数据（效率、曝光）已随仓库提供；结果 CSV、图与中间产物不入库，运行宏可重新生成。
