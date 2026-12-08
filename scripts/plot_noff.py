#!/usr/bin/env python3
"""Noff (total proton background counts) vs energy bin.

Reads sensitivity_summary.csv from compute_sensitivity_multi.C.
2x3 panel grid: rows = exposure (1 yr / 10 yr), columns = MD barrels (40/30/20).
Inside each panel the three layouts (50/75/100 m) are compared:
colour = spacing, line style = Qmax cut.
"""

import csv
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import (FixedLocator, LogLocator, NullFormatter,
                               NullLocator, ScalarFormatter)

BLUE      = "#257de0"
ORANGE    = "#f47230"
AQUA      = "#00b894"
TEXT      = "#191919"
SECONDARY = "#666666"
GRID      = "#d9d9d9"
SURFACE   = "#ffffff"

SPACING_COLOR = {50: BLUE, 75: ORANGE, 100: AQUA}
BARRELS = [40, 30, 20]
SCALES  = ["1 yr", "10 yr"]


def load(path="sensitivity_summary.csv"):
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", row["config"])
            if not m:
                continue
            noff = float(row["Noff_total"])
            if noff <= 0:
                continue
            rows.append({
                "spacing": int(m.group(1)),
                "barrels": int(m.group(2)),
                "nq":      int(m.group(3)),
                "scale":   row["scale_label"].strip(),
                "E":       float(row["E_center_TeV"]),
                "Noff":    noff,
            })
    return rows


def main():
    rows = load()

    fig = plt.figure(figsize=(13.0, 8.8))
    fig.patch.set_facecolor(SURFACE)
    axes = fig.subplots(2, 3, sharex=True, sharey=True)

    for i, scale in enumerate(SCALES):
        for j, b in enumerate(BARRELS):
            ax = axes[i][j]
            ax.set_facecolor(SURFACE)

            for spacing, color in SPACING_COLOR.items():
                for nq, ls, mfc in ((5, "-", "full"), (2, "--", "none")):
                    sel = [r for r in rows
                           if r["scale"] == scale and r["barrels"] == b
                           and r["spacing"] == spacing and r["nq"] == nq]
                    sel.sort(key=lambda r: r["E"])
                    x = [r["E"] for r in sel]
                    y = [r["Noff"] for r in sel]
                    ax.plot(x, y, ls=ls, color=color, lw=1.8, marker="o", ms=5.5,
                            mfc=color if mfc == "full" else "none",
                            mec=color, mew=1.2, zorder=3)

            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(330, 1.1e4)
            ax.set_ylim(5e1, 3e9)
            ax.xaxis.set_major_locator(FixedLocator([400, 1000, 3000, 10000]))
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.xaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_major_locator(LogLocator(base=10, numticks=10))
            ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=10))
            ax.yaxis.set_minor_formatter(NullFormatter())

            ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.8)
            ax.set_axisbelow(True)
            for spine in ax.spines.values():
                spine.set_color("#cccccc")
                spine.set_linewidth(0.8)
            ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)

            if i == 0:
                ax.set_title(f"{b} MD barrels", fontsize=12.5, color=TEXT, pad=8)
            if j == 0:
                ax.set_ylabel(f"{scale}\nNoff (total, 0–50°)",
                              fontsize=10.5, color=TEXT)
            if i == 1:
                ax.set_xlabel("energy [TeV]", fontsize=10.5, color=TEXT)

    fig.suptitle("Proton background counts Noff vs energy",
                 fontsize=16, color=TEXT, y=0.985, x=0.5)
    fig.text(0.5, 0.940, "colour = array spacing  ·  solid = Qmax cut first 5 bins, "
             "dashed = first 2 bins",
             ha="center", fontsize=10.5, color=SECONDARY)

    spacing_handles = [
        Line2D([0], [0], color=SPACING_COLOR[s], lw=2.2, marker="o", ms=6,
               mfc=SPACING_COLOR[s], label=f"{s} m") for s in (50, 75, 100)
    ]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="-", marker="o", ms=6,
               mfc=SECONDARY, label="Qmax cut: first 5 bins"),
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="--", marker="o", ms=6,
               mfc="none", label="Qmax cut: first 2 bins"),
    ]
    leg1 = fig.legend(handles=spacing_handles, loc="upper center",
                      bbox_to_anchor=(0.32, 0.912), ncol=3, frameon=False,
                      handlelength=2.0, columnspacing=1.6, fontsize=10.5)
    leg2 = fig.legend(handles=qmax_handles, loc="upper center",
                      bbox_to_anchor=(0.735, 0.912), ncol=2, frameon=False,
                      handlelength=2.4, columnspacing=1.6, fontsize=10.5)
    for leg in (leg1, leg2):
        for txt in leg.get_texts():
            txt.set_color(TEXT)

    fig.subplots_adjust(left=0.08, right=0.985, bottom=0.085, top=0.835,
                        wspace=0.10, hspace=0.18)
    fig.savefig("noff_vs_energy.png", dpi=200, facecolor=SURFACE)
    fig.savefig("noff_vs_energy.pdf", facecolor=SURFACE)
    print("wrote noff_vs_energy.png / noff_vs_energy.pdf")


if __name__ == "__main__":
    main()
