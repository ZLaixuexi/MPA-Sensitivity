#!/usr/bin/env python3
"""Plot Ns, sqrt(Noff) and Ns/sqrt(Noff) for 1 yr and 10 yr (5-Qmax scheme).

Reads sensitivity_summary.csv from compute_sensitivity_multi.C.
Layout matches sensitivity_comparison.png:
  rows = MD barrels (40/30/20), columns = spacing (50/75/100 m).
"""

import csv
import math
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import (FixedLocator, LogLocator, NullFormatter,
                               NullLocator, ScalarFormatter, MultipleLocator)

BLUE      = "#257de0"
ORANGE    = "#f47230"
TEXT      = "#191919"
SECONDARY = "#666666"
GRID      = "#d9d9d9"
SURFACE   = "#ffffff"

SPACINGS = [50, 75, 100]
BARRELS  = [40, 30, 20]
AREA     = {50: 25, 75: 56, 100: 100}
SCALES   = (("1 yr", BLUE), ("10 yr", ORANGE))


def load(path="sensitivity_summary.csv", nq=5):
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", row["config"])
            if not m or int(m.group(3)) != nq:
                continue
            noff = float(row["Noff_total"])
            ns = float(row["Ns_5sigma"])
            if noff <= 0 or ns <= 0:
                continue
            rows.append({
                "spacing": int(m.group(1)),
                "barrels": int(m.group(2)),
                "scale":   row["scale_label"].strip(),
                "E":       float(row["E_center_TeV"]),
                "Noff":    noff,
                "Ns":      ns,
            })
    return rows


def style_axis(ax):
    ax.set_xscale("log")
    ax.set_xlim(330, 1.1e4)
    ax.xaxis.set_major_locator(FixedLocator([400, 1000, 3000, 10000]))
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_locator(NullLocator())
    ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.8)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("#cccccc")
        spine.set_linewidth(0.8)
    ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)


def make_grid(fig, rows, ysetter, plot_panel):
    axes = fig.subplots(3, 3, sharex=True, sharey=True)
    for i, b in enumerate(BARRELS):
        for j, s in enumerate(SPACINGS):
            ax = axes[i][j]
            ax.set_facecolor(SURFACE)
            plot_panel(ax, rows, s, b)
            style_axis(ax)
            ysetter(ax, b, j)
            if i == 0:
                ax.set_title(f"{s} m spacing  ({AREA[s]} km$^2$)",
                             fontsize=12.5, color=TEXT, pad=8)
    return axes


def figure_ns_sqrtnoff(rows):
    fig = plt.figure(figsize=(13.0, 9.6))
    fig.patch.set_facecolor(SURFACE)

    def plot_panel(ax, rows, s, b):
        for scale, color in SCALES:
            for qty, ls, mk, mfc in (("Ns", "-", "o", color),
                                     ("sqrt", "--", "s", "none")):
                sel = [r for r in rows
                       if r["spacing"] == s and r["barrels"] == b
                       and r["scale"] == scale]
                sel.sort(key=lambda r: r["E"])
                x = [r["E"] for r in sel]
                y = [r["Ns"] if qty == "Ns" else math.sqrt(r["Noff"]) for r in sel]
                ax.plot(x, y, ls=ls, color=color, lw=1.8, marker=mk, ms=5.5,
                        mfc=mfc, mec=color, mew=1.2, zorder=3)

    def ysetter(ax, b, j):
        ax.set_yscale("log")
        ax.set_ylim(8, 2e5)
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=6))
        ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=6))
        ax.yaxis.set_minor_formatter(NullFormatter())
        if j == 0:
            ax.set_ylabel(f"{b} MD barrels\n"
                          r"counts  ($N_s$ or $\sqrt{N_{\mathrm{off}}}$)",
                          fontsize=10.5, color=TEXT)

    make_grid(fig, rows, ysetter, plot_panel)

    fig.suptitle(r"5$\sigma$ signal counts $N_s$ and background fluctuation $\sqrt{N_{\mathrm{off}}}$",
                 fontsize=15, color=TEXT, y=0.993, x=0.5)
    fig.text(0.5, 0.947, "Qmax cut: first 5 bins  ·  6 energy bins: 10$^{5.5}$–10$^{7}$ GeV",
             ha="center", fontsize=10.5, color=SECONDARY)

    exposure_handles = [
        Line2D([0], [0], color=BLUE, lw=2.2, label="1 yr"),
        Line2D([0], [0], color=ORANGE, lw=2.2, label="10 yr"),
    ]
    qty_handles = [
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="-",
               marker="o", ms=6, mfc=SECONDARY, label=r"$N_s$ (5$\sigma$)"),
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="--",
               marker="s", ms=6, mfc="none", label=r"$\sqrt{N_{\mathrm{off}}}$"),
    ]
    leg1 = fig.legend(handles=exposure_handles, loc="upper center",
                      bbox_to_anchor=(0.32, 0.902), ncol=2, frameon=False,
                      handlelength=2.0, columnspacing=1.6, fontsize=10.5)
    leg2 = fig.legend(handles=qty_handles, loc="upper center",
                      bbox_to_anchor=(0.68, 0.902), ncol=2, frameon=False,
                      handlelength=2.4, columnspacing=1.6, fontsize=10.5)
    for leg in (leg1, leg2):
        for txt in leg.get_texts():
            txt.set_color(TEXT)

    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.065, top=0.815,
                        wspace=0.16, hspace=0.22)
    fig.savefig("sensitivity_Ns_sqrtNoff.png", dpi=200, facecolor=SURFACE)
    fig.savefig("sensitivity_Ns_sqrtNoff.pdf", facecolor=SURFACE)
    print("wrote sensitivity_Ns_sqrtNoff.png / .pdf")


def figure_ratio(rows):
    fig = plt.figure(figsize=(13.0, 9.6))
    fig.patch.set_facecolor(SURFACE)

    def plot_panel(ax, rows, s, b):
        for scale, color in SCALES:
            sel = [r for r in rows
                   if r["spacing"] == s and r["barrels"] == b
                   and r["scale"] == scale]
            sel.sort(key=lambda r: r["E"])
            x = [r["E"] for r in sel]
            y = [r["Ns"] / math.sqrt(r["Noff"]) for r in sel]
            ax.plot(x, y, ls="-", color=color, lw=1.8, marker="o", ms=5.5,
                    mfc="none", mec=color, mew=1.3, zorder=3)

    def ysetter(ax, b, j):
        ax.set_ylim(4.5, 5.6)
        ax.yaxis.set_major_locator(MultipleLocator(0.2))
        ax.yaxis.set_minor_locator(MultipleLocator(0.05))
        ax.axhline(5.0, color=SECONDARY, lw=0.9, ls=(0, (4, 3)), zorder=1)
        if j == 0:
            ax.set_ylabel(f"{b} MD barrels\n"
                          r"$N_s\,/\,\sqrt{N_{\mathrm{off}}}$",
                          fontsize=10.5, color=TEXT)

    make_grid(fig, rows, ysetter, plot_panel)

    fig.suptitle(r"$N_s\,/\,\sqrt{N_{\mathrm{off}}}$ for 1 yr and 10 yr",
                 fontsize=15, color=TEXT, y=0.993, x=0.5)
    fig.text(0.5, 0.947, r"dashed line = 5 (Li–Ma 5$\sigma$ solution)  ·  Qmax cut: first 5 bins",
             ha="center", fontsize=10.5, color=SECONDARY)

    exposure_handles = [
        Line2D([0], [0], color=BLUE, lw=2.2, marker="o", ms=6, mfc="none",
               mec=BLUE, mew=1.3, label="1 yr"),
        Line2D([0], [0], color=ORANGE, lw=2.2, marker="o", ms=6, mfc="none",
               mec=ORANGE, mew=1.3, label="10 yr"),
    ]
    leg = fig.legend(handles=exposure_handles, loc="upper center",
                     bbox_to_anchor=(0.5, 0.902), ncol=2, frameon=False,
                     handlelength=2.2, columnspacing=2.0, fontsize=10.5)
    for txt in leg.get_texts():
        txt.set_color(TEXT)

    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.065, top=0.815,
                        wspace=0.16, hspace=0.22)
    fig.savefig("sensitivity_Ns_over_sqrtNoff.png", dpi=200, facecolor=SURFACE)
    fig.savefig("sensitivity_Ns_over_sqrtNoff.pdf", facecolor=SURFACE)
    print("wrote sensitivity_Ns_over_sqrtNoff.png / .pdf")


def main():
    rows = load()
    figure_ns_sqrtnoff(rows)
    figure_ratio(rows)


if __name__ == "__main__":
    main()
