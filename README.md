# DGE 点源与弥散灵敏度

基于 ROOT 的两套 5σ 灵敏度计算：

- **点源**：`macros/compute_pointsource_multi.C`
- **弥散**：`macros/compute_sensitivity_multi.C`

18 个方案（50/75/100 m 间距 × 40/30/20 MD barrels × 2 种 Qmax）× 2 种阵列面积（标称、1/5）× 3 种曝光（1/3/10 年）。

## 方法概要

- **背景**：仅质子。\(N_b=\sum_k\sum_t \Phi_p(E_j)\Delta E_j A_{\mathrm{eff},p,k}(t)T_k(t)\Omega_k z_{\mathrm{sum}}\)，其中 \(z_{\mathrm{sum}}=\varepsilon_p\) 是质子在 γ/p 判别后的保留率。
- **信号**：能段中心近似，\(N_s=\Phi_\gamma(E_c)\Delta E A_{\mathrm{effT},\gamma}\)；没有谱指数参数，也没有能段内 \((E/E_c)^\beta\) 积分。
- **显著度**：Li & Ma，\(TS=2[(S+B)\ln((S+B)/B)-S]=25\)，二分求 \(S\)，收敛到机器精度；无 \(N_s\ge 10\) 的光子数下限。
- **点源通量**：\(F_j=S/(\alpha_{\mathrm{Fac},j}\,0.68\,A_{\mathrm{effT},\gamma,j}\times10^4\,\Delta E_j)\)，其中 \(\alpha_{\mathrm{Fac}}=\varepsilon_\gamma\)，0.68 是 φ68 窗内的信号包含比例。
- **弥散通量**：\(F_j=S/(\alpha_{\mathrm{Fac},j}\,A_{\mathrm{effT},\gamma,\Omega,j}\times10^4\,\Delta E_j)\)，\(A_{\mathrm{effT},\gamma,\Omega}\) 已含曝光加权立体角 \(\sum_k T_k\Omega_k\)，结果为 sr⁻¹。
- **弥散 ROI**：22 个 40°×2° 银道坐标格子（l=60/100/140/180°，b=±1/±3/±5°）；实际可观测 20 格（src_23/24 对应的天区转成赤道坐标后 θ>50°，超出观测范围），有效立体角 0.4865 sr。
- **已知近似**：仅质子本底；无能谱迁移矩阵；cosθ 取天顶角区间中点；φ68 按阵列间距取固定数组（数值随能段变化）。

> 弥散归一化曾把总曝光 \(\sum T_k\) 与总立体角相乘，导致通量偏低约 20 倍；现已改为逐格 \(T_k\Omega_k\)。详见报告 §4.3。

## 目录结构

```
macros/     灵敏度计算宏（点源、弥散）
scripts/    绘图与参数研究脚本（读 CSV，用 matplotlib）
studies/    旧版 10 光子下限对比（compute_pointsource_multi_old10.C + compare_old10_vs_new.py）
outputs/    结果输出目录（结果文件不在此仓库）
make_report.py         PDF 报告生成脚本（路径按本机设置）
弥散与点源灵敏度计算方法.pdf   方法、公式、结果与代码位置
```

## 依赖与输入

- ROOT 6.3x（`TFile`、`TGraph`、`TH1F` 等）
- Python 3 + `matplotlib`（绘图脚本）；PDF 生成另需 `Noto Serif/Sans CJK` 字体
- 输入文件（**未包含**，需自行准备）：
  - `trigger_eff_v4_zen3.root`、`trigger_eff_v3_zen3.root`、`trigger_eff_100m_zen3.root`
  - `crab_results_0.1bin.root`
  - `DGE_40_2_exposure/src_XX_results_0.1bin.root`（弥散，22 个天区；其中 src_23/24 无文件）

把输入文件放在运行目录，或建立同名软链接。

## 运行

在包含输入文件的目录中：

```bash
# 点源：标称面积 / 1/5 面积
root -l -b -q macros/compute_pointsource_multi.C
root -l -b -q 'macros/compute_pointsource_multi.C(0.2)'

# 弥散：标称面积 / 1/5 面积
root -l -b -q macros/compute_sensitivity_multi.C
root -l -b -q 'macros/compute_sensitivity_multi.C(0.2)'
```

输出：

- `point_source_sensitivity*.csv`、`point_source_sensitivity_details*.txt`
- `sensitivity_summary*.csv`、`sensitivity_details*.txt`

（带 `_area1_5` 的为 1/5 面积结果。）

绘图：

```bash
python3 scripts/plot_pointsource_sensitivity.py
python3 scripts/plot_sensitivity.py
```

## 报告

`弥散与点源灵敏度计算方法.pdf` 给出公式、输入量、背景、求解、点源/弥散结果表、代码位置与易错点。

`make_report.py` 可重新生成报告；脚本中的 `WORK` 路径需改成本仓库所在目录。

## 注意

- 本底只含质子；若真实本底包含 He/CNO/Fe/电子，Noff 会更大，当前灵敏度偏乐观。
- 低本底能段 \(N_s\) 可小于 10（例如 50m:40、1 yr、7.5 TeV 段 \(N_s=2.25\)）。
- 单位：A_effT 从 m²·s 到 cm²·s 乘 1e4；能量 GeV→TeV 除 1000。
- 仓库只含代码、说明与报告；MC/曝光数据、结果 CSV/图不包含在内。
