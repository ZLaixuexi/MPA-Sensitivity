#!/usr/bin/env python3
"""Plot differential sensitivity (E^2 dN/dE, 5 sigma) for all configurations.

Reads sensitivity_summary.csv produced by compute_sensitivity_multi.C.
Layout: 3x3 small multiples (rows = MD barrels, columns = array spacing).
Each panel shows 4 curves: exposure {1 yr, 10 yr} x Qmax cut {first 5, first 2}.
"""

import csv
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import (FixedLocator, LogLocator, NullFormatter,
                                NullLocator, ScalarFormatter)

# ---- palette (validated categorical slots 1-2, light surface) ----
BLUE     = "#257de0"   # 1 yr
ORANGE   = "#f47230"   # 10 yr
TEXT     = "#191919"
SECONDARY= "#666666"
GRID     = "#d9d9d9"
SURFACE  = "#ffffff"

def load(path="sensitivity_summary.csv"):
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", row["config"])
            if not m:
                continue
            rows.append({
                "spacing": int(m.group(1)),
                "barrels": int(m.group(2)),
                "nq":      int(m.group(3)),
                "scale":   row["scale_label"].strip(),
                "E":       float(row["E_center_TeV"]),
                "E2":      float(row["E2dNdE_TeV_cm2_s_sr"]),
            })
    return rows

def main():
    rows = load()

    spacings = [50, 75, 100]
    barrels  = [40, 30, 20]
    area_km2 = {50: 25, 75: 56, 100: 100}

    fig, axes = plt.subplots(3, 3, figsize=(13.0, 9.6), sharex=True, sharey=True)
    fig.patch.set_facecolor(SURFACE)

    for i, b in enumerate(barrels):
        for j, s in enumerate(spacings):
            ax = axes[i][j]
            ax.set_facecolor(SURFACE)

            for scale, color in (("1 yr", BLUE), ("10 yr", ORANGE)):
                for nq, ls, mk, mfc in ((5, "-",  "o", color), (2, "--", "s", "none")):
                    sel = [r for r in rows
                           if r["spacing"] == s and r["barrels"] == b
                           and r["nq"] == nq and r["scale"] == scale
                           and r["E2"] > 0]          # zsum=0 的能段不进图
                    sel.sort(key=lambda r: r["E"])
                    xs = [r["E"] for r in sel]
                    ys = [r["E2"] for r in sel]
                    ax.plot(xs, ys, ls=ls, color=color, lw=1.8,
                            marker=mk, ms=5.5, mfc=mfc, mec=color, mew=1.2,
                            zorder=3)

            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(330, 1.1e4)
            ax.set_ylim(2e-15, 1.2e-12)

            ax.xaxis.set_major_locator(FixedLocator([400, 1000, 3000, 10000]))
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.xaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_major_locator(LogLocator(base=10, numticks=5))
            ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=5))
            ax.yaxis.set_minor_formatter(NullFormatter())

            ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.8)
            ax.set_axisbelow(True)
            for spine in ax.spines.values():
                spine.set_color("#cccccc")
                spine.set_linewidth(0.8)
            ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)

            if i == 0:
                ax.set_title(f"{s} m spacing  ({area_km2[s]} km$^2$)",
                             fontsize=12.5, color=TEXT, pad=8)
            if j == 0:
                ax.set_ylabel(f"{b} MD barrels\n"
                              r"$E^2\mathrm{d}N/\mathrm{d}E$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]",
                              fontsize=11, color=TEXT)

    fig.suptitle("MPA differential sensitivity at 5$\\sigma$", fontsize=16,
                 color=TEXT, y=0.990, x=0.5, ha="center")
    fig.text(0.5, 0.958, "lower = more sensitive   ·   6 energy bins: 10$^{5.5}$–10$^{7}$ GeV",
             ha="center", fontsize=10.5, color=SECONDARY)

    exposure_handles = [
        Line2D([0], [0], color=BLUE,   lw=2.2, label="1 yr"),
        Line2D([0], [0], color=ORANGE, lw=2.2, label="10 yr"),
    ]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="-",
               marker="o", ms=6, mfc=SECONDARY, label="Qmax cut: first 5 bins"),
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="--",
               marker="s", ms=6, mfc="none", label="Qmax cut: first 2 bins"),
    ]
    leg_exp = fig.legend(handles=exposure_handles, loc="upper center",
                         bbox_to_anchor=(0.315, 0.921), ncol=2, frameon=False,
                         handlelength=2.0, columnspacing=1.6, fontsize=10.5)
    leg_q = fig.legend(handles=qmax_handles, loc="upper center",
                       bbox_to_anchor=(0.705, 0.921), ncol=2, frameon=False,
                       handlelength=2.4, columnspacing=1.6, fontsize=10.5)
    for leg in (leg_exp, leg_q):
        for txt in leg.get_texts():
            txt.set_color(TEXT)

    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.065, top=0.835,
                        wspace=0.16, hspace=0.22)

    fig.savefig("sensitivity_comparison.png", dpi=200, facecolor=SURFACE)
    fig.savefig("sensitivity_comparison.pdf", facecolor=SURFACE)
    print("wrote sensitivity_comparison.png / sensitivity_comparison.pdf")

if __name__ == "__main__":
    main()
