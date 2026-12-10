#!/usr/bin/env python3
"""Plot point-source differential sensitivity E^2 dN/dE (5 sigma, Li & Ma).

Reads point_source_sensitivity*.csv produced by compute_pointsource_multi.C.
Two figures: nominal array area (25/56/100 km^2) and 1/5 area (5/11.2/20 km^2).
Layout: 3x3 small multiples (rows = MD barrels, columns = array spacing).
Each panel has 6 curves: exposure {1, 3, 10} yr x Qmax cut {first 5, first 2}.
"""

import csv
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import (FixedLocator, LogLocator, NullFormatter,
                               NullLocator, ScalarFormatter)

# ---- validated categorical slots 1-3 (light surface #ffffff) ----
BLUE      = "#257de0"   # 1 yr
ORANGE    = "#f47230"   # 3 yr
AQUA      = "#00b894"   # 10 yr
TEXT      = "#191919"
SECONDARY = "#666666"
GRID      = "#e7e7e7"
SURFACE   = "#ffffff"

SPACINGS = [50, 75, 100]
BARRELS  = [40, 30, 20]
# exposure -> hue, in fixed categorical order
SCALES = (("1 yr", BLUE), ("3 yr", ORANGE), ("10 yr", AQUA))


def load(path):
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", row["config"])
            if not m:
                continue
            e2 = float(row["E2dNdE_TeV_cm2_s"])
            if e2 <= 0:                       # zsum = 0 bins
                continue
            rows.append({
                "spacing": int(m.group(1)),
                "barrels": int(m.group(2)),
                "nq":      int(m.group(3)),
                "scale":   row["scale_label"].strip(),
                "area":    float(row["area_km2"]),
                "E":       float(row["E_center_TeV"]),
                "E2":      e2,
            })
    return rows


def panel_area(rows, s):
    return next(r["area"] for r in rows if r["spacing"] == s)


def style_axis(ax):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(330, 1.1e4)
    ax.xaxis.set_major_locator(FixedLocator([400, 1000, 3000, 10000]))
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=5))
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=5))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.9)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color("#cccccc")
        spine.set_linewidth(0.8)
    ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)


def plot_panel(ax, rows, s, b, label_panel=False):
    # solid = first 5 Qmax bins, dashed = first 2 (same as earlier figures)
    styles = {5: ("-", "o", 5.5, "full"),
              2: ("--", "s", 5.0, "none")}
    for scale, color in SCALES:
        for nq, (ls, mk, ms, mfc) in styles.items():
            sel = [r for r in rows
                   if r["spacing"] == s and r["barrels"] == b
                   and r["nq"] == nq and r["scale"] == scale]
            sel.sort(key=lambda r: r["E"])
            x = [r["E"] for r in sel]
            y = [r["E2"] for r in sel]
            ax.plot(x, y, ls=ls, color=color, lw=1.9, marker=mk, ms=ms,
                    mfc=(color if mfc == "full" else "none"),
                    mec=color, mew=1.3, zorder=3)

    # direct labels (contrast relief): expose the three exposures in one panel
    if label_panel:
        lift = {"1 yr": 1.60, "3 yr": 1.10, "10 yr": 1.10}   # stagger so 1 yr stays clear
        for scale, color in SCALES:
            sel = sorted([r for r in rows
                          if r["spacing"] == s and r["barrels"] == b
                          and r["nq"] == 5 and r["scale"] == scale],
                         key=lambda r: r["E"])
            ax.annotate(scale, (sel[-1]["E"] * 1.04, sel[-1]["E2"] * lift[scale]),
                        fontsize=8.5, color=SECONDARY, ha="left", va="bottom")


def make_figure(rows, title, subtitle, outname):
    fig, axes = plt.subplots(3, 3, figsize=(13.0, 9.6), sharex=True, sharey=True)
    fig.patch.set_facecolor(SURFACE)

    # shared y-range from the data
    ys = [r["E2"] for r in rows]
    lo, hi = min(ys), max(ys)
    ax_lo, ax_hi = lo * 10 ** -0.35, hi * 10 ** 0.35

    for i, b in enumerate(BARRELS):
        for j, s in enumerate(SPACINGS):
            ax = axes[i][j]
            ax.set_facecolor(SURFACE)
            plot_panel(ax, rows, s, b, label_panel=(i == 0 and j == 0))
            style_axis(ax)
            ax.set_ylim(ax_lo, ax_hi)
            if i == 0:
                ax.set_title(f"{s} m spacing  ({panel_area(rows, s):g} km$^2$)",
                             fontsize=12.5, color=TEXT, pad=8)
            if j == 0:
                ax.set_ylabel(f"{b} MD barrels\n"
                              r"$E^2\,dN/dE$  [TeV cm$^{-2}$ s$^{-1}$]",
                              fontsize=10, color=TEXT)

    fig.suptitle(title, fontsize=15, color=TEXT, y=0.993, x=0.5)
    fig.text(0.5, 0.947, subtitle, ha="center", fontsize=10.5, color=SECONDARY)

    exposure_handles = [
        Line2D([0], [0], color=c, lw=2.2, label=name) for name, c in SCALES
    ]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, lw=1.9, ls="-", marker="o", ms=6,
               mfc=SECONDARY, label="5Qmax+1x90%"),
        Line2D([0], [0], color=SECONDARY, lw=1.9, ls="--", marker="s", ms=6,
               mfc="none", label="2Qmax+4x90%"),
    ]
    leg1 = fig.legend(handles=exposure_handles, loc="upper center",
                      bbox_to_anchor=(0.34, 0.902), ncol=3, frameon=False,
                      handlelength=2.0, columnspacing=1.6, fontsize=10.5)
    leg2 = fig.legend(handles=qmax_handles, loc="upper center",
                      bbox_to_anchor=(0.72, 0.902), ncol=2, frameon=False,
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
    base = "point_source_sensitivity"
    rows = load(base + ".csv")
    make_figure(
        rows,
        r"Point-source differential sensitivity (nominal area) — 5$\sigma$ (Li & Ma)",
        r"$E^2\,dN/dE$ vs energy  ·  Crab exposure  ·  search window = $\phi_{68}$"
        r"  ·  6 energy bins 10$^{5.5}$–10$^{7}$ GeV",
        base,
    )
    rows = load(base + "_area1_5.csv")
    make_figure(
        rows,
        r"Point-source differential sensitivity (area $\times$ 1/5) — 5$\sigma$ (Li & Ma)",
        r"$E^2\,dN/dE$ vs energy  ·  Crab exposure  ·  search window = $\phi_{68}$"
        r"  ·  6 energy bins 10$^{5.5}$–10$^{7}$ GeV",
        base + "_area1_5",
    )


if __name__ == "__main__":
    main()
