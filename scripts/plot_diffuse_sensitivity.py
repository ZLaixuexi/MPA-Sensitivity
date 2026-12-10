#!/usr/bin/env python3
"""Plot diffuse differential sensitivity E^2 dN/dE (5 sigma, per sr).

Reads sensitivity_summary.csv and sensitivity_summary_area1_5.csv produced by
compute_sensitivity_multi.C.  Layout: 3x3 small multiples (rows = MD barrels,
columns = array spacing).  Each panel has 6 curves: exposure {1, 3, 10} yr x
Qmax cut {first 5, first 2}.

Outputs:
  diffuse_sensitivity.png/.pdf            nominal area (25/56/100 km^2)
  diffuse_sensitivity_area1_5.png/.pdf    area x 1/5 (5/11.2/20 km^2)
"""

import csv
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import (FixedLocator, LogLocator, NullFormatter,
                               NullLocator, ScalarFormatter)

BLUE      = "#257de0"   # 1 yr
ORANGE    = "#f47230"   # 3 yr
AQUA      = "#00b894"   # 10 yr
TEXT      = "#191919"
SECONDARY = "#666666"
GRID      = "#e7e7e7"
SURFACE   = "#ffffff"

SPACINGS = [50, 75, 100]
BARRELS  = [40, 30, 20]
SCALES   = (("1 yr", BLUE), ("3 yr", ORANGE), ("10 yr", AQUA))


def load(path):
    rows = {}
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", row["config"])
            if not m:
                continue
            e2 = float(row["E2dNdE_TeV_cm2_s_sr"])
            if e2 <= 0:
                continue
            key = (int(m.group(1)), int(m.group(2)), int(m.group(3)),
                   row["scale_label"].strip())
            rows.setdefault(key, []).append(
                (float(row["E_center_TeV"]), e2))
    area = {}
    for r in csv.DictReader(open(path, newline="")):
        m = re.match(r"(\d+)m:", r["config"])
        if m:
            area[int(m.group(1))] = float(r["area_km2"])
    for k in rows:
        rows[k].sort()
    return rows, area


def make_figure(rows, area, outname, title):
    fig, axes = plt.subplots(3, 3, figsize=(13.0, 9.6), sharex=True, sharey=True)
    fig.patch.set_facecolor(SURFACE)

    ys = [v for pts in rows.values() for _, v in pts]
    lo, hi = min(ys), max(ys)
    ylo, yhi = lo * 10 ** -0.35, hi * 10 ** 0.35

    for i, b in enumerate(BARRELS):
        for j, s in enumerate(SPACINGS):
            ax = axes[i][j]
            ax.set_facecolor(SURFACE)
            for nq, (ls, mk, mfc) in {5: ("-", "o", "full"),
                                      2: ("--", "s", "none")}.items():
                for scale, color in SCALES:
                    pts = rows.get((s, b, nq, scale), [])
                    ax.plot([p[0] for p in pts], [p[1] for p in pts],
                            ls=ls, color=color, lw=1.8, marker=mk, ms=5.5,
                            mfc=(color if mfc == "full" else "none"),
                            mec=color, mew=1.2, zorder=3)

            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(330, 1.1e4)
            ax.set_ylim(ylo, yhi)
            ax.xaxis.set_major_locator(FixedLocator([400, 1000, 3000, 10000]))
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.xaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_major_locator(LogLocator(base=10, numticks=5))
            ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(),
                                                  numticks=5))
            ax.yaxis.set_minor_formatter(NullFormatter())
            ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.9)
            ax.set_axisbelow(True)
            for spine in ax.spines.values():
                spine.set_color("#cccccc")
                spine.set_linewidth(0.8)
            ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5,
                           width=0.8)

            if i == 0:
                ax.set_title(f"{s} m spacing  ({area[s]:g} km$^2$)",
                             fontsize=12.5, color=TEXT, pad=8)
            if j == 0:
                ax.set_ylabel(f"{b} MD barrels\n"
                              r"$E^2 dN/dE$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]",
                              fontsize=10, color=TEXT)

    fig.suptitle(title, fontsize=15, color=TEXT, y=0.993, x=0.5)
    fig.text(0.5, 0.947,
             r"$E^2 dN/dE$ per sr  ·  window = 22-cell ROI  ·  "
             r"6 energy bins 10$^{5.5}$–10$^{7}$ GeV",
             ha="center", fontsize=10.5, color=SECONDARY)

    exposure_handles = [Line2D([0], [0], color=c, lw=2.2, label=n)
                        for n, c in SCALES]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, lw=1.9, ls="-", marker="o", ms=6,
               mfc=SECONDARY, label="5Qmax+1x90%"),
        Line2D([0], [0], color=SECONDARY, lw=1.9, ls="--", marker="s", ms=6,
               mfc="none", label="2Qmax+4x90%"),
    ]
    leg1 = fig.legend(handles=exposure_handles, loc="upper center",
                      bbox_to_anchor=(0.33, 0.902), ncol=3, frameon=False,
                      handlelength=2.0, columnspacing=1.8, fontsize=10.5)
    leg2 = fig.legend(handles=qmax_handles, loc="upper center",
                      bbox_to_anchor=(0.71, 0.902), ncol=2, frameon=False,
                      handlelength=2.4, columnspacing=1.6, fontsize=10.5,
                      title="Qmax cut", title_fontsize=9.5)
    for leg in (leg1, leg2):
        for txt in leg.get_texts():
            txt.set_color(TEXT)
        if leg.get_title().get_text():
            leg.get_title().set_color(SECONDARY)

    fig.subplots_adjust(left=0.09, right=0.985, bottom=0.065, top=0.815,
                        wspace=0.16, hspace=0.22)
    fig.savefig(outname + ".png", dpi=200, facecolor=SURFACE)
    fig.savefig(outname + ".pdf", facecolor=SURFACE)
    plt.close(fig)
    print("wrote", outname + ".png / .pdf")


def main():
    rows, area = load("sensitivity_summary.csv")
    make_figure(rows, area, "diffuse_sensitivity",
                r"Diffuse differential sensitivity (nominal area) — 5$\sigma$")

    rows, area = load("sensitivity_summary_area1_5.csv")
    make_figure(rows, area, "diffuse_sensitivity_area1_5",
                r"Diffuse differential sensitivity (area $\times$ 1/5) — 5$\sigma$")


if __name__ == "__main__":
    main()
