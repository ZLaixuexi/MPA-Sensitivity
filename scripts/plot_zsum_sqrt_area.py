#!/usr/bin/env python3
"""sqrt(zsum) vs sqrt(geom area), from compute_sensitivity_multi.C.

Linear axes: a straight line means zsum proportional to area.
2x3 panels = the six populated energy bins.
colour = MD barrels, line style = Qmax cut.
"""

import csv
import math
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, ScalarFormatter, MaxNLocator

BLUE      = "#257de0"
ORANGE    = "#f47230"
AQUA      = "#00b894"
TEXT      = "#191919"
SECONDARY = "#666666"
GRID      = "#d9d9d9"
SURFACE   = "#ffffff"

BARREL_COLOR = {40: BLUE, 30: ORANGE, 20: AQUA}


def load(path="sensitivity_summary.csv"):
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", row["config"])
            if not m or row["scale_label"].strip() != "1 yr":
                continue
            z = float(row["zsum"])
            if z <= 0:
                continue
            rows.append({
                "barrels": int(m.group(2)),
                "nq":      int(m.group(3)),
                "logE_low":  float(row["logE_low"]),
                "logE_high": float(row["logE_high"]),
                "area":    float(row["area_km2"]),
                "zsum":    z,
            })
    return rows


def main():
    rows = load()
    bins = sorted({(r["logE_low"], r["logE_high"]) for r in rows})

    fig = plt.figure(figsize=(13.0, 8.6))
    fig.patch.set_facecolor(SURFACE)
    axes = fig.subplots(2, 3)

    for idx, (lo, hi) in enumerate(bins):
        ax = axes[idx // 3][idx % 3]
        ax.set_facecolor(SURFACE)
        sel_bin = [r for r in rows if r["logE_low"] == lo]

        # guide: zsum proportional to area  <=>  sqrt(zsum) proportional to sqrt(area)
        ref = [r for r in sel_bin if r["area"] == 25 and r["barrels"] == 40
               and r["nq"] == 5]
        if ref:
            x0 = math.sqrt(ref[0]["area"])
            y0 = math.sqrt(ref[0]["zsum"])
            ax.plot([5, 10], [y0, y0 * 10.0 / 5.0], color=SECONDARY,
                    lw=0.9, ls=(0, (2, 3)), alpha=0.6, zorder=1)

        for barrels in (40, 30, 20):
            for nq, ls, filled in ((5, "-", True), (2, "--", False)):
                sel = [r for r in sel_bin
                       if r["barrels"] == barrels and r["nq"] == nq]
                sel.sort(key=lambda r: r["area"])
                x = [math.sqrt(r["area"]) for r in sel]
                y = [math.sqrt(r["zsum"]) for r in sel]
                color = BARREL_COLOR[barrels]
                ax.plot(x, y, ls=ls, color=color, lw=1.8, marker="o", ms=5.5,
                        mfc=color if filled else "none", mec=color, mew=1.2,
                        zorder=3)

        ax.set_xlim(4.3, 10.7)
        ax.set_xticks([5, math.sqrt(56), 10])
        if idx // 3 == 1:
            ax.set_xticklabels(["5\n(25 km$^2$)", "7.5\n(56 km$^2$)", "10\n(100 km$^2$)"])
        else:
            ax.set_xticklabels([])
        ymin = min(math.sqrt(r["zsum"]) for r in sel_bin)
        ymax = max(math.sqrt(r["zsum"]) for r in sel_bin)
        pad = 0.08 * (ymax - ymin) if ymax > ymin else 0.1 * ymax
        ax.set_ylim(max(0.0, ymin - pad), ymax + pad)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
        fmt = ScalarFormatter(useMathText=True)
        fmt.set_powerlimits((-2, 2))
        ax.yaxis.set_major_formatter(fmt)
        ax.yaxis.get_offset_text().set_color(SECONDARY)
        ax.yaxis.get_offset_text().set_fontsize(9)

        ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color("#cccccc")
            spine.set_linewidth(0.8)
        ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)

        ax.set_title(f"10$^{{{lo:.2f}}}$–10$^{{{hi:.2f}}}$ GeV",
                     fontsize=12, color=TEXT, pad=7)
        if idx % 3 == 0:
            ax.set_ylabel(r"$\sqrt{\mathrm{zsum}}$", fontsize=12, color=TEXT)
        if idx // 3 == 1:
            ax.set_xlabel(r"$\sqrt{\mathrm{area}}$  [km]", fontsize=11, color=TEXT)

    fig.suptitle(r"$\sqrt{\mathrm{zsum}}$ vs $\sqrt{\mathrm{area}}$",
                 fontsize=17, color=TEXT, y=0.985, x=0.5)
    fig.text(0.5, 0.933, "grey dotted = proportional (zsum $\\propto$ area)  ·  "
             "all 18 configurations from compute_sensitivity_multi.C",
             ha="center", fontsize=10.5, color=SECONDARY)

    barrel_handles = [
        Line2D([0], [0], color=BARREL_COLOR[b], lw=2.2, marker="o", ms=6,
               mfc=BARREL_COLOR[b], label=f"{b} MD barrels") for b in (40, 30, 20)
    ]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="-", marker="o", ms=6,
               mfc=SECONDARY, label="Qmax cut: first 5 bins"),
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="--", marker="o", ms=6,
               mfc="none", label="Qmax cut: first 2 bins"),
    ]
    leg1 = fig.legend(handles=barrel_handles, loc="upper center",
                      bbox_to_anchor=(0.31, 0.905), ncol=3, frameon=False,
                      handlelength=2.0, columnspacing=1.5, fontsize=10.5)
    leg2 = fig.legend(handles=qmax_handles, loc="upper center",
                      bbox_to_anchor=(0.735, 0.905), ncol=2, frameon=False,
                      handlelength=2.4, columnspacing=1.5, fontsize=10.5)
    for leg in (leg1, leg2):
        for txt in leg.get_texts():
            txt.set_color(TEXT)

    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.10, top=0.82,
                        wspace=0.16, hspace=0.20)
    fig.savefig("zsum_sqrt_area.png", dpi=200, facecolor=SURFACE)
    fig.savefig("zsum_sqrt_area.pdf", facecolor=SURFACE)
    print("wrote zsum_sqrt_area.png / zsum_sqrt_area.pdf")


if __name__ == "__main__":
    main()
