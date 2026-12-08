#!/usr/bin/env python3
"""Formal report in the style of 点源灵敏度计算方法.pdf, for this work's macros.

Two-pass build so that the table of contents can carry page numbers.
"""

import csv
import math
import re
import unicodedata
from datetime import date

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["mathtext.fontset"] = "dejavuserif"
import matplotlib.lines as mlines
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.font_manager import FontProperties

WORK = "/share02/users/z/zhanglei/work/DGE_VS_POINT/DGE_sensitivity"
PLOTDIR = "/share02/users/z/zhanglei/work/sensitivity_results"
OUT = f"{WORK}/弥散与点源灵敏度计算方法.pdf"

SERIF = FontProperties(family="Noto Serif CJK SC")
SERIF_B = FontProperties(family="Noto Serif CJK SC", weight="bold")
MONO = FontProperties(family="Noto Sans Mono CJK SC")

W, H = 8.268, 11.694
PW, PH = W * 72, H * 72
ML, MR, MT, MB = 62, 55, 46, 46

INK = "#111111"
GREY = "#444444"
LIGHT = "#777777"
RULE = "#9aa7b4"
ACCENT = "#173a5e"
BAND = "#f2f5f8"

BODY_FS = 10.0
BODY_LH = 1.55
FORM_FS = 9.6
FORM_LH = 1.55
CODE_FS = 8.2
CODE_LH = 1.45
TAB_FS = 8.3
TAB_RH = 12.6

SHORT_TITLE = "弥散与点源灵敏度计算方法"


def dwidth(s):
    return sum(2 if unicodedata.east_asian_width(c) in "WF" else 1 for c in s)


def wrap(s, width=82):
    out, cur, curw, last_space = [], "", 0, None
    for ch in s:
        w = 2 if unicodedata.east_asian_width(ch) in "WF" else 1
        if curw + w > width and cur:
            if last_space is not None:
                head = cur[:last_space].rstrip()
                cur = cur[last_space + 1:] + ch
                out.append(head)
                curw = dwidth(cur)
                last_space = cur.rfind(" ") if " " in cur else None
            else:
                out.append(cur)
                cur, curw, last_space = ch, w, None
        else:
            cur += ch
            curw += w
            if ch == " ":
                last_space = len(cur) - 1
    if cur:
        out.append(cur)
    return out


class Doc:
    def __init__(self, pdf, start_page=1):
        self.pdf = pdf
        self.page = start_page
        self.fig = None
        self.y = 0
        self.formula_no = 0
        self.sections = []

    def new_page(self):
        self.close_page()
        self.page += 1
        self.fig = plt.figure(figsize=(W, H))
        self.fig.patch.set_facecolor("white")
        self.fig.text(ML / PW, 1 - 30 / PH, SHORT_TITLE,
                      fontproperties=SERIF, fontsize=8.6, color=LIGHT, va="top")
        self.fig.text(1 - MR / PW, 1 - 30 / PH, f"{self.page}",
                      fontproperties=SERIF, fontsize=8.6, color=ACCENT,
                      ha="right", va="top")
        self.fig.add_artist(mlines.Line2D(
            [ML / PW, 1 - MR / PW], [1 - 40 / PH, 1 - 40 / PH],
            color="#d6dde4", lw=0.6))
        self.y = 62

    def close_page(self):
        if self.fig is not None:
            self.pdf.savefig(self.fig)
            plt.close(self.fig)
            self.fig = None

    def ensure(self, h):
        if self.fig is None:
            self.new_page()
        if self.y + h > PH - MB:
            self.new_page()

    def page_break(self):
        self.close_page()
        self.new_page()

    def gap(self, pt):
        self.y += pt

    def h1(self, s):
        self.ensure(60)
        self.y += 12
        self.sections.append((1, s, self.page))
        self.fig.text(ML / PW, 1 - self.y / PH, s, fontproperties=SERIF_B,
                      fontsize=15.0, color=ACCENT, va="top")
        self.y += 27
        self.fig.add_artist(mlines.Line2D(
            [ML / PW, (ML + 64) / PW], [1 - self.y / PH, 1 - self.y / PH],
            color=ACCENT, lw=2.0))
        self.y += 8

    def h2(self, s):
        self.ensure(36)
        self.sections.append((2, s, self.page))
        self.y += 8
        self.fig.text(ML / PW, 1 - self.y / PH, s, fontproperties=SERIF_B,
                      fontsize=11.3, color=ACCENT, va="top")
        self.y += 20

    def p(self, s, gap=5, indent=0):
        self.text(wrap(s), ML + indent, BODY_FS, SERIF, BODY_LH, INK, gap)

    def bullet(self, s, gap=3):
        self.text(wrap("· " + s), ML + 10, BODY_FS, SERIF, BODY_LH,
                  INK, gap)

    def text(self, lines, x, fs, fp, lh, color, gap):
        h = len(lines) * fs * lh
        self.ensure(h + gap)
        self.fig.text(x / PW, 1 - self.y / PH, "\n".join(lines),
                      fontproperties=fp, fontsize=fs, color=color,
                      va="top", linespacing=lh)
        self.y += h + gap

    def formula(self, s, gap=5, label=None):
        self.formula_no += 1
        lines = s.split("\n")
        h = len(lines) * FORM_FS * FORM_LH
        self.ensure(h + gap)
        for i, ln in enumerate(lines):
            txt = ln if ln.startswith("$") else f"${ln}$"
            self.fig.text((ML + 18) / PW,
                          1 - (self.y + i * FORM_FS * FORM_LH) / PH, txt,
                          fontproperties=SERIF, fontsize=FORM_FS,
                          color=INK, va="top")
        num = f"({self.formula_no})" if not label else \
            f"{label} ({self.formula_no})"
        self.fig.text(1 - MR / PW, 1 - (self.y + 2) / PH, num,
                      fontproperties=SERIF, fontsize=9.4,
                      color=ACCENT, ha="right", va="top")
        self.y += h + gap

    def code(self, s, gap=6):
        lines = s.split("\n")
        h = len(lines) * CODE_FS * CODE_LH
        self.ensure(h + gap)
        self.fig.text((ML + 18) / PW, 1 - self.y / PH, "\n".join(lines),
                      fontproperties=MONO, fontsize=CODE_FS, color=GREY,
                      va="top", linespacing=CODE_LH)
        self.y += h + gap

    def hrule(self, gap=8, color=RULE, lw=0.8):
        self.ensure(8)
        self.fig.add_artist(mlines.Line2D(
            [ML / PW, 1 - MR / PW], [1 - self.y / PH, 1 - self.y / PH],
            color=color, lw=lw))
        self.y += gap

    def table(self, title, header, rows, cols, note=None, fs=TAB_FS,
              align=None):
        h = 16 + 4 + 14 + 3 + len(rows) * TAB_RH + 6
        if note:
            h += 14
        self.ensure(h)
        if title:
            self.fig.text(ML / PW, 1 - self.y / PH, title,
                          fontproperties=SERIF_B, fontsize=9.1,
                          color=ACCENT, va="top")
            self.y += 15
        # top rule
        self.fig.add_artist(mlines.Line2D(
            [ML / PW, 1 - MR / PW], [1 - self.y / PH, 1 - self.y / PH],
            color=RULE, lw=1.4))
        # header band
        self.fig.add_artist(Rectangle(
            (ML / PW, 1 - (self.y + 14) / PH), (PW - ML - MR) / PW,
            14 / PH, facecolor=BAND, edgecolor="none", zorder=0))
        if align is None:
            align = ["left"] * len(cols)
        self.y += 3
        for (x, w, fp), t, al in zip(cols, header, align):
            xx = x if al == "left" else x + w
            self.fig.text(xx / PW, 1 - self.y / PH, t, fontproperties=SERIF_B,
                          fontsize=fs, color=ACCENT, ha=al, va="top")
        self.y += 10
        self.fig.add_artist(mlines.Line2D(
            [ML / PW, 1 - MR / PW], [1 - self.y / PH, 1 - self.y / PH],
            color=RULE, lw=0.7))
        self.y += 3
        for idx, row in enumerate(rows):
            self.ensure(TAB_RH)
            if idx % 2 == 1:
                self.fig.add_artist(Rectangle(
                    (ML / PW, 1 - (self.y + TAB_RH - 2) / PH),
                    (PW - ML - MR) / PW, (TAB_RH - 2) / PH,
                    facecolor="#fafbfc", edgecolor="none", zorder=0))
            for (x, w, fp), t, al in zip(cols, row, align):
                xx = x if al == "left" else x + w
                self.fig.text(xx / PW, 1 - self.y / PH, t, fontproperties=fp,
                              fontsize=fs, color=INK, ha=al, va="top")
            self.y += TAB_RH
        self.fig.add_artist(mlines.Line2D(
            [ML / PW, 1 - MR / PW], [1 - self.y / PH, 1 - self.y / PH],
            color=RULE, lw=1.4))
        self.y += 7
        if note:
            self.text(wrap(note, 88), ML, 8.4, SERIF, 1.4, GREY, 6)


# ----------------------------------------------------------------- data
CFG_ORDER = None


def cfg_key(label):
    m = re.match(r"(\d+)m:(\d+) \((\d)Qmax", label)
    sp, ba, q = int(m.group(1)), int(m.group(2)), int(m.group(3))
    return (sp, -ba, q)


def short_label(label):
    return (label.replace(" (2Qmax+4x90%)", "  2Q").replace(" (5Qmax+1x90%)", "  5Q"))


def load_sens(path, scale):
    d = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r["scale_label"].strip() != scale:
                continue
            key = "E2dNdE_TeV_cm2_s_sr" if "E2dNdE_TeV_cm2_s_sr" in r \
                else "E2dNdE_TeV_cm2_s"
            d.setdefault(r["config"], []).append(
                (float(r["E_center_TeV"]), float(r[key])))
    table = {}
    for c, v in d.items():
        v.sort()
        table[c] = [val for _, val in v if val > 0]
    order = sorted(table, key=cfg_key)
    return [(short_label(c), table[c]) for c in order]


def result_table(doc, title, data, unit, note=None):
    header = ["方案", "422", "750", "1334", "2371", "4217", "7499"]
    cols = [(ML, 128, SERIF)]
    for i in range(6):
        cols.append((196 + i * 58, 56, MONO))
    rows = [[lab] + [f"{v:.2e}" for v in vals] for lab, vals in data]
    doc.table(title, header, rows, cols,
              note=note or f"单位：{unit}；空缺能段为 zsum=0。",
              align=["left"] + ["right"] * 6)


# ----------------------------------------------------------------- pages
def cover(pdf):
    fig = plt.figure(figsize=(W, H))
    fig.patch.set_facecolor("white")
    # top accent band
    fig.add_artist(Rectangle((0, 0.990), 1, 0.010, transform=fig.transFigure,
                             facecolor=ACCENT, edgecolor="none"))
    fig.text(0.5, 0.815, "弥散与点源灵敏度计算方法与流程",
             fontproperties=SERIF_B, fontsize=22, color=INK,
             ha="center", va="top")
    fig.text(0.5, 0.752, "18 方案 × 2 种阵列面积 × 1/3/10 年，Li & Ma 5σ",
             fontproperties=SERIF, fontsize=12, color=GREY,
             ha="center", va="top")
    fig.text(0.5, 0.708, "基于 compute_pointsource_multi.C 与 "
             "compute_sensitivity_multi.C",
             fontproperties=SERIF, fontsize=10.5, color=GREY,
             ha="center", va="top")
    fig.add_artist(mlines.Line2D([0.33, 0.67], [0.682, 0.682],
                                 transform=fig.transFigure,
                                 color=ACCENT, lw=1.5))
    fig.text(0.5, 0.655, date.today().isoformat(),
             fontproperties=SERIF, fontsize=10.5, color=INK,
             ha="center", va="top")

    fig.text(ML / PW, 0.585, "摘要",
             fontproperties=SERIF_B, fontsize=11, color=ACCENT, va="top")
    fig.add_artist(mlines.Line2D(
        [ML / PW - 12 / PW, ML / PW - 12 / PW], [0.565, 0.470],
        transform=fig.transFigure, color=ACCENT, lw=2))
    body = ("本报告给出本工作两套灵敏度计算的物理定义、输入量、背景估计、"
            "Li & Ma 求解、通量换算、结果与代码位置。"
            "点源分析在 φ68 搜索窗内用 0.68 的包含因子归一；弥散分析把 ROI 拆成 22 个"
            "40°×2° 格子，并用曝光加权立体角 Σ T_k Ω_k 归一。")
    fig.text(ML / PW, 0.562, "\n".join(wrap(body, 64)),
             fontproperties=SERIF, fontsize=9.8, color=INK,
             va="top", linespacing=1.62)

    # version panel
    fig.add_artist(Rectangle((0.085, 0.255), 0.83, 0.115,
                             transform=fig.transFigure,
                             facecolor=BAND, edgecolor="none", zorder=0))
    fig.text(ML / PW, 0.352,
             "本版本的主要更新",
             fontproperties=SERIF_B, fontsize=9.6, color=ACCENT, va="top")
    fig.text(ML / PW, 0.332,
             "· Li & Ma 5σ 改为精确二分求解，移除 Ns≥10 的光子数下限\n"
             "· 曝光扩展到 1/3/10 年，两个面积倍率（标称与 1/5）\n"
             "· 弥散信号归一化修正为曝光加权立体角（修正前偏低约 20 倍）",
             fontproperties=SERIF, fontsize=9.6, color=GREY,
             va="top", linespacing=1.65)

    fig.text(ML / PW, 0.185,
             "代码目录：" + WORK + "\n绘图目录：" + PLOTDIR,
             fontproperties=SERIF, fontsize=9.0, color=LIGHT,
             va="top", linespacing=1.6)
    pdf.savefig(fig)
    plt.close(fig)


def toc_page(doc, entries):
    doc.new_page()
    doc.fig.text(ML / PW, 1 - doc.y / PH, "目录",
                 fontproperties=SERIF_B, fontsize=15, color=ACCENT, va="top")
    doc.y += 26
    doc.fig.add_artist(mlines.Line2D(
        [ML / PW, 1 - MR / PW], [1 - doc.y / PH, 1 - doc.y / PH],
        color=ACCENT, lw=1.2))
    doc.y += 10
    for lvl, title, page in entries:
        x = ML + (0 if lvl == 1 else 22)
        doc.fig.text(x / PW, 1 - doc.y / PH, title,
                     fontproperties=SERIF_B if lvl == 1 else SERIF,
                     fontsize=9.6 if lvl == 1 else 9.2,
                     color=ACCENT if lvl == 1 else GREY, va="top")
        if page is not None:
            doc.fig.text(1 - MR / PW, 1 - doc.y / PH, str(page),
                         fontproperties=SERIF, fontsize=9.2,
                         color=ACCENT if lvl == 1 else GREY,
                         ha="right", va="top")
        doc.y += 15.5 if lvl == 1 else 13.8


# ----------------------------------------------------------------- content
def build(doc):
    doc.h1("1  物理定义")

    doc.h2("1.1  灵敏度的含义")
    doc.p("对给定观测时间 T，5σ 灵敏度定义为使 Li & Ma 检验统计量达到 25 所需的"
          "最小微分通量。逐重建能段 j 求解，结果以 E²dN/dE 给出，单位 "
          "TeV cm^-2 s^-1（点源）或 TeV cm^-2 s^-1 sr^-1（弥散）。")

    doc.h2("1.2  基本关系")
    doc.p("代码把 E_c 处的伽马微分通量当作该能段的平均值，没有谱指数参数，"
          "也没有能段内 (E/E_c)^β 积分。信号与背景的期望事例数为")
    doc.formula(r"N_s^j = \Phi_\gamma(E_j)\,\Delta E_j\,A_{\mathrm{effT},\gamma,j}")
    doc.formula(r"N_b^j = \sum_k\sum_t \Phi_p(E_j)\,\Delta E_j\,A_{\mathrm{eff},p,k}(t)\,T_k(t)\,\Omega_k\,z_{\mathrm{sum}}")
    doc.p("其中 A_effT 为伽马有效面积对曝光的加权和，Ω_k 为搜索窗或弥散格子的"
          "立体角；z_sum = ε_p 是质子在 γ/p 判别后的保留率。代码只乘 E_c 处的"
          "一个通量值，不区分"
          "能段内谱形状。")
    doc.p("显著度采用 Li & Ma 形式（B=N_b，S=N_s）：")
    doc.formula(r"TS(S) = 2\left[(S+B)\ln\frac{S+B}{B}-S\right] = 25")
    doc.formula(r"S(N_{\mathrm{off}}) = \sqrt{2\left[(N_{\mathrm{off}}+S)\ln\left(1+\frac{S}{N_{\mathrm{off}}}\right)-S\right]}")
    doc.p("反推 5σ 所需信号数 S 后，微分通量为（αFac = ε_γ 是逐能段的伽马保留率，"
          "A_effT 单位 m²·s，ΔE 单位 GeV，10^4 把 m² 换成 cm²）")
    doc.formula(r"F_j = \frac{S}{\alpha_{\mathrm{Fac},j}\,0.68\,A_{\mathrm{effT},\gamma,j}\times10^4\,\Delta E_j}",
                label="点源")
    doc.formula(r"F_j = \frac{S}{\alpha_{\mathrm{Fac},j}\,A_{\mathrm{effT},\gamma,\Omega,j}\times10^4\,\Delta E_j}",
                label="弥散")
    doc.p("两式的区别：点源多乘 0.68（φ68 窗内的信号包含比例），分母不含立体角；"
          "弥散的 A_effT,γ,Ω 已含曝光加权立体角，结果按 sr^-1 归一，不乘 0.68。")
    doc.formula(r"E^2\frac{dN}{dE} = \left(\frac{E_j}{1000}\right)^2 F_j \times 1000")

    doc.h2("1.3  代码中的近似")
    doc.p("本工作的宏不包含前向折叠或能谱迁移，计算链只有以下近似：")
    doc.bullet("信号用能段中心 × 宽度：没有谱指数，也没有能段内积分；"
               "E_c 处的通量被当作整个能段的平均值。")
    doc.bullet("没有能谱迁移矩阵：每个重建能段直接使用该能段的 E_c 和有效面积，"
               "属简单估计。")
    doc.bullet("φ68 按阵列间距取一套数组，数组本身随能段变化；同一间距下"
               "不按重建质量细分。")
    doc.bullet("有效面积中的 cosθ 取天顶角区间中点，没有按曝光分布做加权。")

    doc.h2("1.4  计算流程总览")
    doc.p("两套宏的计算流程相同，只是 ROI 与归一化不同：")
    doc.bullet("读取效率图（质子与伽马）和曝光直方图 hZenAll / hZenAll_src。")
    doc.bullet("按 8 个能段计算 E_c、ΔE 和质子谱积分。")
    doc.bullet("点源：逐方案、逐能段用 φ68 窗口算背景 Noff；弥散：逐格子算 Noff，"
               "再对所有格子求和。")
    doc.bullet("对每个能段用二分法解 Li & Ma S=5，得到 Ns。")
    doc.bullet("反推通量：点源除以 αFac×0.68×A_effT×ΔE；弥散除以 "
               "αFac×A_effTΩ×ΔE。")
    doc.bullet("换算 E²dN/dE，按项目写入 CSV 和明细表。")

    # ------------------------------------------------------------ inputs
    doc.h1("2  输入量与预处理")

    doc.h2("2.1  触发与重建效率")
    doc.p("质子效率 ε_p 用于背景，伽马效率 ε_γ 用于信号有效面积；两者都按"
          "三个天顶角区间 (0–20°, 20–35°, 35–50°) 和 log10(E/PeV) 取值。")
    doc.p("效率文件：50 m 用 trigger_eff_v4_zen3.root（eff6），75 m 用 "
          "trigger_eff_v3_zen3.root（eff6），100 m 用 trigger_eff_100m_zen3.root"
          "（eff100）。")
    doc.code("点源：250-257（加载），284 与 289（取值）\n"
             "弥散：264-270（加载），286 与 319（取值）")

    doc.h2("2.2  有效面积")
    doc.p("几何面积由阵列总面积换算，效率作用后得到有效面积：")
    doc.formula(r"A_{\mathrm{geom}} = A_{\mathrm{array}}\times 10^6\ \mathrm{m^2}")
    doc.formula(r"A_{\mathrm{eff}}(E,\theta) = A_{\mathrm{geom}}\,\varepsilon(E,\theta)\cos\theta")
    doc.p("天顶角代表值取区间中点（10°、27.5°、42.5°），cosθ 分别为 "
          "0.985、0.887、0.737。代码没有对 cosθ 做曝光分布加权。")
    doc.code("点源：232（面积），285 与 290（A_eff）\n"
             "弥散：257（面积），287 与 320（A_eff）")

    doc.h2("2.3  曝光时间")
    doc.p("点源使用 Crab 方向的 hZenAll（1 年基准，约 1.907×10^7 s）；弥散使用"
          "每个格子的 hZenAll_src。scaleFactor = 1, 3, 10 分别对应 1/3/10 年，"
          "背景与信号的有效曝光都按同一倍率缩放。")
    doc.code("点源：176-192；弥散：220-242")

    doc.h2("2.4  能段与谱积分")
    doc.p("8 个能段，log10(E/GeV)=5.5+0.25 i。E_c 为几何中点，ΔE=E2−E1；"
          "质子谱积分用 5000 步中点法，单位为 m^-2 s^-1 sr^-1 GeV^-1。")
    doc.formula(r"\log_{10}(E/\mathrm{GeV}) = 5.5 + 0.25\,i,\quad i=0,\ldots,7")
    doc.formula(r"E_c = 10^{(\log E_1+\log E_2)/2},\quad \Delta E = E_2-E_1")
    doc.code("点源：152-155，197-215；弥散：152-155，192-211")

    doc.h2("2.5  角分辨与搜索窗（点源）")
    doc.p("φ68 是 68% 包含半径，按阵列间距取三套数组；搜索窗立体角为")
    doc.formula(r"\Omega_{\phi_{68}} = 2\pi(1-\cos\phi_{68})")
    doc.p("50/75/100 m 的 φ68 从低能到高能分别约为 0.49→0.076、0.78→0.154、"
          "1.24→0.198 度；Ω 相应从 1.46×10^-3 降到 3.8×10^-5 sr。")
    doc.code("φ68 数组 170-172；使用 236-238；Ω 240-241")

    doc.h2("2.6  弥散 ROI 与立体角")
    doc.p("ROI 为 22 个 40°×2° 的银道坐标格子：l=60/100/140/180°，"
          "b=±1/±3/±5°（l=60° 缺少 ±1° 两格）。球面矩形立体角为")
    doc.formula(r"\Omega_k = \Delta l\,[\sin b_2-\sin b_1],\quad \Delta l = 40^\circ = 0.698\ \mathrm{rad}")
    doc.p("每格约 0.0243 sr；22 格总立体角 Ω_total=0.5351 sr。src_23/24 对应的"
          "天区（l=180°, b=+3°/+5°）转成赤道坐标后 θ>50°，超出本观测的天顶角"
          "范围，因此没有曝光文件；实际可用 ROI 为 20 格、0.4865 sr。")
    doc.formula(r"\Omega_{\mathrm{eff}} = \frac{\sum_k T_k\Omega_k}{\sum_k T_k} = 0.02432\ \mathrm{sr}")
    doc.code("文件编号 170-174；银纬 176-181；Δl 182；Ω_k 185-189")

    doc.h2("2.7  方案参数")
    doc.p("方案共 18 个：3 种间距 × 3 种 barrel 数 × 2 种 Qmax；每个方案有"
          "8 个能段的 z_sum（质子保留率 ε_p）与 αFac（伽马保留率 ε_γ），"
          "写在宏的方案表里。以 75m:40、"
          "5Qmax+1x90% 为例，前 6 个能段的 z_sum = (1.91×10^-3, 3.345×10^-4, "
          "1.789×10^-4, 2.806×10^-5, 2.867×10^-5, 4.554×10^-4)，"
          "αFac = (0.52, 0.547, 0.502, 0.568, 0.651, 0.90)。")
    doc.table(
        "表 1：阵列面积与 φ68 范围",
        ["间距", "标称面积 [km²]", "1/5 面积 [km²]", "φ68 范围 [deg]"],
        [["50 m", "25", "5", "0.493 – 0.076"],
         ["75 m", "56", "11.2", "0.784 – 0.154"],
         ["100 m", "100", "20", "1.237 – 0.198"]],
        [(ML, 90, SERIF), (ML + 120, 110, MONO),
         (ML + 250, 110, MONO), (ML + 380, 100, MONO)],
        note="点源 φ68 按间距选取一套数组，数值随能段变化；弥散 ROI 与此无关。")
    doc.code("点源方案表 66-134；弥散方案表 67-135")

    # ------------------------------------------------------------ background
    doc.h1("3  背景估计")

    doc.h2("3.1  质子能谱")
    doc.p("背景使用四分量参数化的质子谱 Φ_p(E)（m^-2 s^-1 sr^-1 GeV^-1）：")
    doc.formula(r"\Phi_p = 4.5\times10^{-5}(E/1\,\mathrm{TeV})^{-2.90}\exp(-E/30\,\mathrm{TeV})")
    doc.formula(r"\qquad + 2.8\times10^{-5}(E/1\,\mathrm{TeV})^{-2.45}\exp(-E/4.8\,\mathrm{PeV})")
    doc.formula(r"\qquad + 2.3\times10^{-4}(E/1\,\mathrm{TeV})^{-2.77}\exp(-E/36\,\mathrm{TeV})\,\exp[-18.4/(p/4)^{0.33}]")
    doc.formula(r"\qquad + 8.0\times10^{-19}(E/1\,\mathrm{EeV})^{-2.67}\exp(-E/1\,\mathrm{EeV})/\cosh(19\,\mathrm{PeV}/E)")
    doc.p("式中 p 为核子动量，第三项的指数因子描述 π 产生造成的截断。"
          "谱积分在能段内做 5000 步中点求和。")

    doc.h2("3.2  背景事例数")
    doc.formula(r"N_b^j = \sum_k\sum_t \Phi_p(E_j)\,\Delta E_j\,A_{\mathrm{eff},p,k}(t)\,T_k(t)\,\Omega_k\,z_{\mathrm{sum}}")
    doc.p("每个格子各自乘 Ω_k 和 T_k，再对所有格子求和；这一步在点源和弥散中"
          "是相同的，区别只在 Ω 取 φ68 窗口还是弥散格子。")
    doc.code("点源：284-287 + 293；弥散：284-291 + 306-309")

    doc.h2("3.3  本底组成")
    doc.p("本工作的背景只含质子：代码没有加入 He、CNO、Si、Fe 或电子。"
          "若真实本底包含这些成分，Noff 会更大，当前灵敏度偏乐观。")
    doc.bullet("真实分析若使用全粒子本底，需同时替换谱与效率，不能只改谱名。")
    doc.bullet("z_sum = ε_p 是质子的 γ/p 保留率（来自模拟质子样本）；"
               "背景未做全粒子加权。")

    # ------------------------------------------------------------ solving
    doc.h1("4  求解与通量")

    doc.h2("4.1  Li & Ma 求解")
    doc.p("对每个能段独立求解 S=5：固定 N_off，用二分法在 [0, hi] 上求 "
          "S(N_s)=5，hi 从 5√N_off+25 开始倍增直到 S>5。二分 200 次，"
          "收敛到机器精度。")
    doc.formula(r"S(N_s) = \sqrt{2N_{\mathrm{off}}\left[(1+x)\ln(1+x)-x\right]},\quad x=N_s/N_{\mathrm{off}}")
    doc.p("高本底时 N_s≈5√N_off；低本底时 N_s 可以远小于 10，例如 "
          "50m:40、1 yr、7.5 TeV 段 N_s=2.25。代码已移除原先的 Ns≥10 下限。")
    doc.code("点源：33-39, 41-51, 302；弥散：33-39, 41-51, 325")

    doc.h2("4.2  点源通量")
    doc.formula(r"F_j = \frac{S}{\alpha_{\mathrm{Fac},j}\,0.68\,A_{\mathrm{effT},\gamma,j}\times10^4\,\Delta E_j}")
    doc.p("点源信号只有 68% 落在 φ68 窗内，因此 α=αFac×0.68（αFac=ε_γ）；"
          "0.68 只乘在信号"
          "（分母），不进入背景。")
    doc.code("α_psf 149-150；通量 305-307；E²dN/dE 309-310")

    doc.h2("4.3  弥散通量")
    doc.formula(r"F_j = \frac{S}{\alpha_{\mathrm{Fac},j}\,A_{\mathrm{effT},\gamma,\Omega,j}\,\Delta E_j\times10^4}")
    doc.p("A_effT,γ,Ω = Σ_t A_eff(t) × Σ_k T_k(t) Ω_k，即曝光加权立体角；"
          "结果单位为 sr^-1。αFac = ε_γ 不含额外的 0.68。")
    doc.p("修正历史：原实现把总曝光 Σ T_k 与总立体角相乘，等于把"
          "立体角重复计了约 20 次（有效 ROI 格数），使弥散通量偏低"
          "约 20 倍；现改为逐格 T_k×Ω_k，分母不再单独乘总立体角。")
    doc.code("加权曝光 218, 238-239；A_effT,Ω 316-323；通量 328-329")

    doc.h2("4.4  E²dN/dE")
    doc.formula(r"E^2\frac{dN}{dE} = \left(\frac{E_j}{1000}\right)^2 F_j\times 1000")
    doc.p("E_j 单位为 GeV，除以 1000 得 TeV；F_j 从 GeV^-1 到 TeV^-1 乘 1000。")
    doc.code("点源：309-310；弥散：330-331")

    # ------------------------------------------------------------ point results
    doc.h1("5  点源结果")
    doc.p("表 2–4 给出标称面积的 1/3/10 年结果；1/5 面积的 1 年结果见附录 A，"
          "其余曝光组合在 point_source_sensitivity*.csv 中。所有数值均为精确 "
          "Li & Ma 5σ、无光子数下限。")

    doc.h2("5.1  1 年")
    result_table(doc, "表 2：点源 E²dN/dE（标称面积，1 年）",
                 load_sens(f"{WORK}/point_source_sensitivity.csv", "1 yr"),
                 "TeV cm^-2 s^-1")
    doc.h2("5.2  3 年")
    result_table(doc, "表 3：点源 E²dN/dE（标称面积，3 年）",
                 load_sens(f"{WORK}/point_source_sensitivity.csv", "3 yr"),
                 "TeV cm^-2 s^-1")
    doc.h2("5.3  10 年")
    result_table(doc, "表 4：点源 E²dN/dE（标称面积，10 年）",
                 load_sens(f"{WORK}/point_source_sensitivity.csv", "10 yr"),
                 "TeV cm^-2 s^-1")
    doc.p("表注：2Q = 2Qmax+4x90%，5Q = 5Qmax+1x90%；空缺能段为 z_sum=0。"
          "低能段 N_s 很大，高能段 N_s 可降到 2–5，故数值不再被 10 截断。")

    # ------------------------------------------------------------ diffuse results
    doc.h1("6  弥散结果")
    doc.p("表 5–7 为标称面积（25/56/100 km²）的 1/3/10 年结果；1/5 面积见附录 A。"
          "ROI 为 §2.6 的 22 格，实际曝光覆盖 20 格。")

    doc.h2("6.1  1 年")
    result_table(doc, "表 5：弥散 E²dN/dE（标称面积，1 年）",
                 load_sens(f"{WORK}/sensitivity_summary.csv", "1 yr"),
                 "TeV cm^-2 s^-1 sr^-1")
    doc.h2("6.2  3 年")
    result_table(doc, "表 6：弥散 E²dN/dE（标称面积，3 年）",
                 load_sens(f"{WORK}/sensitivity_summary.csv", "3 yr"),
                 "TeV cm^-2 s^-1 sr^-1")
    doc.h2("6.3  10 年")
    result_table(doc, "表 7：弥散 E²dN/dE（标称面积，10 年）",
                 load_sens(f"{WORK}/sensitivity_summary.csv", "10 yr"),
                 "TeV cm^-2 s^-1 sr^-1")

    doc.h2("6.4  归一化与数值例子")
    doc.p("以 75m:40、5Qmax+1x90%、1 yr、422 TeV 为例，信号归一化取 "
          "Ω_eff=0.02432 sr；修正前 E²dN/dE=1.390×10^-13，修正后 "
          "3.057×10^-12（标称面积）。同方案 1/5 面积修正后为 6.842×10^-12。")
    doc.p("背景 Noff 不随修正改变：背景端本来就用逐格 Ω_k 求和。修正只影响"
          "信号分母，使弥散通量从偏乐观回到正确量级。")

    # ------------------------------------------------------------ code
    doc.h1("7  程序说明与代码位置")
    doc.h2("7.1  文件与输入")
    doc.bullet("compute_pointsource_multi.C：点源；读触发效率、Crab 曝光、"
               "方案表；输出 CSV/明细与汇总图。")
    doc.bullet("compute_sensitivity_multi.C：弥散；读 22 个格子曝光、效率、"
               "方案表；输出 CSV/明细。")
    doc.bullet("spectrum_5sources_absorption.C：绘图；读 MPA/LHAASO/PEPS "
               "灵敏度与五个源谱，做三段式吸收修正。")
    doc.p("输入文件：trigger_eff_v4_zen3.root、trigger_eff_v3_zen3.root、"
          "trigger_eff_100m_zen3.root、crab_results_0.1bin.root、"
          "DGE_40_2_exposure/src_XX_results_0.1bin.root。")

    doc.h2("7.2  输出")
    doc.table(
        "表 8：输出文件",
        ["文件", "内容"],
        [
            ["point_source_sensitivity*.csv", "点源逐方案/曝光/能段"],
            ["point_source_sensitivity_details*.txt", "点源人读明细"],
            ["sensitivity_summary*.csv", "弥散逐方案/曝光/能段"],
            ["sensitivity_details*.txt", "弥散人读明细"],
            ["spectrum_5sources_high_contrast.pdf", "五源谱 + 灵敏度图"],
        ],
        [(ML, 250, MONO), (ML + 265, 250, SERIF)],
        note="带 * 的文件分别对应标称面积与 _area1_5（1/5 面积）。")

    doc.h2("7.3  代码位置")
    doc.table(
        "表 9：物理步骤与代码行号",
        ["物理步骤", "点源", "弥散"],
        [
            ["质子谱 Φ_p(E)", "18-26", "18-26"],
            ["Li & Ma S(Ns) / 二分", "33-39, 41-51", "33-39, 41-51"],
            ["能段参数", "152-155", "152-155"],
            ["E_c / ΔE / 谱积分", "197-215", "192-211"],
            ["曝光读取", "176-192", "220-242"],
            ["效率图加载", "250-257", "264-270"],
            ["A_geom", "232", "257"],
            ["本底 Noff", "284-287, 293", "284-291, 306-309"],
            ["A_effT", "289-291, 294", "316-323"],
            ["求解与通量", "302-307", "325-329"],
            ["E²dN/dE", "309-310", "330-331"],
            ["ROI / Ω", "170-172, 236-241", "170-189"],
            ["输出", "225, 361", "251, 382"],
        ],
        [(ML, 150, SERIF), (ML + 180, 150, MONO), (ML + 340, 130, MONO)],
        note="行号为当前版本（2026-12-06）；点源与弥散分别为 "
             "compute_pointsource_multi.C 与 compute_sensitivity_multi.C。")
    doc.code("绘图程序：readGraph 24-52，readAbs 59-76，谱模型 82-119，\n"
             "灵敏度读取 164-205，源参数 210-243，绘制 245-310，输出 312")

    # ------------------------------------------------------------ pitfalls
    doc.h1("8  易错点")
    doc.bullet("αFac = ε_γ 是伽马保留率，z_sum = ε_p 是质子保留率；两者都是 "
               "γ/p 判别后的存活比例，不是立体角或其他归一化。")
    doc.bullet("0.68 只乘在点源信号（分母的 αFac×0.68）；背景不乘 0.68。"
               "把 0.68 放进背景会使 TS 偏大。")
    doc.bullet("代码没有谱指数参数。信号按能段中心 × 宽度，把 E_c 处通量当作"
               "能段平均值；代码没有做 (E/E_c)^β 积分。")
    doc.bullet("代码没有能谱迁移矩阵，直接用 E_c 处有效面积；这是简单估计，"
               "不对相邻能段的迁移做响应。")
    doc.bullet("弥散信号归一化必须是 Σ T_k Ω_k，不能写成 (Σ T_k) Ω_total；"
               "后者会把立体角重复计 N_patch 次。")
    doc.bullet("src_23/24 对应的天区（l=180°, b=+3°/+5°）转成赤道坐标后超出 "
               "θ<50° 的观测范围，没有曝光文件；实际 ROI 是 20 格、0.4865 sr。")
    doc.bullet("Noff 只含质子；若真实本底包含 He/CNO/Fe/电子，Noff 会更大，"
               "灵敏度会变差。")
    doc.bullet("N_s≥10 的光子数下限已移除；低本底能段 N_s 可小于 10。")
    doc.bullet("单位：A_effT 从 m²·s 到 cm²·s 乘 1e4；能量 GeV→TeV 除 1000；"
               "曝光必须用秒。")
    doc.bullet("多年观测：Noff 与 A_effT 都乘同一 sf；不能只缩放其中一个，"
               "也不能用 1/√T 直接外推低本底能段。")

    # ------------------------------------------------------------ appendix
    doc.page_break()
    doc.h1("附录 A  1/5 面积结果")
    doc.p("建筑面积倍率 areaScale=0.2，即 50/75/100 m 分别对应 "
          "5/11.2/20 km²。下面给出 1 年结果；3/10 年见 CSV。")
    result_table(doc, "表 A.1：点源 E²dN/dE（1/5 面积，1 年）",
                 load_sens(f"{WORK}/point_source_sensitivity_area1_5.csv", "1 yr"),
                 "TeV cm^-2 s^-1")
    result_table(doc, "表 A.2：弥散 E²dN/dE（1/5 面积，1 年）",
                 load_sens(f"{WORK}/sensitivity_summary_area1_5.csv", "1 yr"),
                 "TeV cm^-2 s^-1 sr^-1")


def make(path, toc_entries):
    sections = []
    with PdfPages(path) as pdf:
        cover(pdf)
        # TOC
        doc = Doc(pdf, start_page=1)
        toc_page(doc, toc_entries if toc_entries is not None else [])
        doc.close_page()
        # content
        doc = Doc(pdf, start_page=doc.page)
        doc.new_page()
        build(doc)
        doc.close_page()
        sections = doc.sections
        d = pdf.infodict()
        d["Title"] = "弥散与点源灵敏度计算方法"
        d["Author"] = "zhanglei"
    return sections


def main():
    # pass 1: collect section page numbers (TOC without numbers)
    dummy = [(1, "1  物理定义", None), (1, "2  输入量与预处理", None),
             (1, "3  背景估计", None), (1, "4  求解与通量", None),
             (1, "5  点源结果", None), (1, "6  弥散结果", None),
             (1, "7  程序说明与代码位置", None), (1, "8  易错点", None),
             (1, "附录 A  1/5 面积结果", None)]
    secs = make("/tmp/report_pass1.pdf", dummy)
    entries = []
    for lvl, title, page in secs:
        entries.append((lvl, title, page))
    # pass 2: final with page numbers
    make(OUT, entries)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
