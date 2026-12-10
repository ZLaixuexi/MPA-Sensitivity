#!/usr/bin/env python3
"""Compare point-source sensitivity for a flat gamma spectrum and beta = -3.

Reads point_source_beta3.csv (75m:40, 5Qmax+1x90%).
Top panel: E^2 dN/dE vs E for 1/3/10 yr, flat (solid) and beta=-3 (dashed).
Bottom panel: ratio beta=-3 / flat.
"""

import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import (FixedLocator, LogLocator, NullFormatter,
                               NullLocator, ScalarFormatter, MultipleLocator)

BLUE      = "#257de0"
ORANGE    = "#f47230"
AQUA      = "#00b894"
TEXT      = "#191919"
SECONDARY = "#666666"
GRID      = "#e7e7e7"
SURFACE   = "#ffffff"

SCALES = (("1 yr", BLUE), ("3 yr", ORANGE), ("10 yr", AQUA))


def load(path="point_source_beta3.csv"):
    rows = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            rows.setdefault(r["scale_label"].strip(), []).append(
                (float(r["E_TeV"]), float(r["E2_flat"]),
                 float(r["E2_beta"]), float(r["ratio_beta_flat"])))
    for k in rows:
        rows[k].sort()
    return rows


def main():
    rows = load()

    fig = plt.figure(figsize=(8.6, 10.0))
    fig.patch.set_facecolor(SURFACE)
    gs = fig.add_gridspec(2, 1, height_ratios=[2.0, 1.15], hspace=0.10,
                          left=0.13, right=0.97, top=0.87, bottom=0.09)
    ax = fig.add_subplot(gs[0])
    axr = fig.add_subplot(gs[1], sharex=ax)

    for name, color in SCALES:
        pts = rows[name]
        x = [p[0] for p in pts]
        ax.plot(x, [p[1] for p in pts], ls="-", color=color, lw=2.0,
                marker="o", ms=6, mfc=color, mec=color, zorder=3)
        ax.plot(x, [p[2] for p in pts], ls="--", color=color, lw=2.0,
                marker="s", ms=6, mfc="none", mec=color, mew=1.3, zorder=3)
        axr.plot(x, [p[3] for p in pts], ls="-", color=color, lw=2.0,
                 marker="o", ms=5.5, mfc=color, mec=color, zorder=3)

    for a in (ax, axr):
        a.set_xscale("log")
        a.set_xlim(330, 1.1e4)
        a.xaxis.set_major_locator(FixedLocator([400, 1000, 3000, 10000]))
        a.xaxis.set_major_formatter(ScalarFormatter())
        a.xaxis.set_minor_locator(NullLocator())
        a.grid(True, which="major", color=GRID, lw=0.6)
        a.set_axisbelow(True)
        for sp in a.spines.values():
            sp.set_color("#cccccc")
            sp.set_linewidth(0.8)
        a.tick_params(colors=SECONDARY, labelsize=10, length=3.5)

    ax.set_yscale("log")
    ax.set_ylim(1.5e-15, 2.5e-13)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=5))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=5))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel(r"$E^2 dN/dE$  [TeV cm$^{-2}$ s$^{-1}$]",
                  fontsize=11.5, color=TEXT)
    plt.setp(ax.get_xticklabels(), visible=False)

    axr.set_ylim(0.945, 1.006)
    axr.set_ylabel(r"ratio  $\beta=-3$ / flat", fontsize=11.5, color=TEXT)
    axr.set_xlabel("Energy [TeV]", fontsize=11.5, color=TEXT)
    axr.yaxis.set_major_locator(MultipleLocator(0.01))
    axr.yaxis.set_minor_locator(MultipleLocator(0.002))
    axr.axhline(1.0, color=SECONDARY, lw=1.0, ls=(0, (4, 3)))

    fig.suptitle(r"Point-source sensitivity: flat spectrum vs $\beta=-3$",
                 fontsize=14.5, color=TEXT, y=0.97)
    fig.text(0.5, 0.925,
             r"75m:40 (5Qmax+1x90%), nominal area  ·  "
             r"solid: flat (current code)  ·  dashed: $\Phi_\gamma \propto E^{-3}$",
             ha="center", fontsize=10, color=SECONDARY)

    exp_handles = [Line2D([0], [0], color=c, lw=2.0, marker="o", ms=5.5,
                          mfc=c, mec=c, label=n) for n, c in SCALES]
    sty_handles = [
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="-", marker="o", ms=5.5,
               mfc=SECONDARY, label="flat (current code)"),
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="--", marker="s", ms=5.5,
               mfc="none", label=r"$\beta=-3$"),
        Line2D([0], [0], color=SECONDARY, lw=1.0, ls=(0, (4, 3)),
               label="ratio = 1"),
    ]
    leg1 = fig.legend(handles=exp_handles, loc="upper center",
                      bbox_to_anchor=(0.31, 0.895), ncol=3, frameon=False,
                      handlelength=1.8, columnspacing=1.4, fontsize=9.8)
    leg2 = fig.legend(handles=sty_handles, loc="upper center",
                      bbox_to_anchor=(0.72, 0.895), ncol=3, frameon=False,
                      handlelength=2.2, columnspacing=1.3, fontsize=9.8)
    for leg in (leg1, leg2):
        for t in leg.get_texts():
            t.set_color(TEXT)

    fig.savefig("point_source_beta3.png", dpi=200, facecolor=SURFACE)
    fig.savefig("point_source_beta3.pdf", facecolor=SURFACE)
    print("wrote point_source_beta3.png / .pdf")


if __name__ == "__main__":
    main()
