#!/usr/bin/env python3
"""zsum (proton retention) vs geometric area, from compute_sensitivity_multi.C.

Reads sensitivity_summary.csv (zsum column added by the macro).
2x3 panels = the six populated energy bins; x = area (25/56/100 km^2),
y = zsum; colour = MD barrels, line style = Qmax scheme.
"""

import csv
import math
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, LogLocator, NullFormatter, NullLocator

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
            if not m:
                continue
            rows.append({
                "spacing": int(m.group(1)),
                "barrels": int(m.group(2)),
                "nq":      int(m.group(3)),
                "scale":   row["scale_label"].strip(),
                "logE_low":  float(row["logE_low"]),
                "logE_high": float(row["logE_high"]),
                "area":    float(row["area_km2"]),
                "zsum":    float(row["zsum"]),
            })
    # zsum does not depend on exposure: keep one scale only
    return [r for r in rows if r["scale"] == "1 yr"]


def main():
    rows = load()

    bins = sorted({(r["logE_low"], r["logE_high"]) for r in rows
                   if any(r2["zsum"] > 0 and r2["logE_low"] == r["logE_low"]
                          for r2 in rows)})

    fig = plt.figure(figsize=(13.0, 8.6))
    fig.patch.set_facecolor(SURFACE)
    axes = fig.subplots(2, 3, sharex=True)

    for idx, (lo, hi) in enumerate(bins):
        ax = axes[idx // 3][idx % 3]
        ax.set_facecolor(SURFACE)

        sel_bin = [r for r in rows if r["logE_low"] == lo and r["zsum"] > 0]

        # linear-in-area guide through the 50 m / 40 barrels / 5-Qmax point
        ref = [r for r in sel_bin if r["spacing"] == 50 and r["barrels"] == 40
               and r["nq"] == 5]
        if ref:
            x0, y0 = ref[0]["area"], ref[0]["zsum"]
            ax.plot([25, 100], [y0, y0 * 100.0 / 25.0], color=SECONDARY,
                    lw=0.9, ls=(0, (2, 3)), alpha=0.6, zorder=1)

        for barrels in (40, 30, 20):
            for nq, ls, mk, mfc in ((5, "-", "o", "full"), (2, "--", "s", "none")):
                sel = [r for r in sel_bin
                       if r["barrels"] == barrels and r["nq"] == nq]
                sel.sort(key=lambda r: r["area"])
                x = [r["area"] for r in sel]
                y = [r["zsum"] for r in sel]
                color = BARREL_COLOR[barrels]
                ax.plot(x, y, ls=ls, color=color, lw=1.8, marker=mk, ms=5.5,
                        mfc=color if mfc == "full" else "none",
                        mec=color, mew=1.2, zorder=3)

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(19, 135)
        ax.xaxis.set_major_locator(FixedLocator([25, 56, 100]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels(["25", "56", "100"])
        ax.set_ylim(min(r["zsum"] for r in sel_bin) / 2.2,
                    max(r["zsum"] for r in sel_bin) * 2.2)
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=6))
        ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=6))
        ax.yaxis.set_minor_formatter(NullFormatter())

        ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color("#cccccc")
            spine.set_linewidth(0.8)
        ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)

        ax.set_title(f"10$^{{{lo:.2f}}}$–10$^{{{hi:.2f}}}$ GeV",
                     fontsize=12, color=TEXT, pad=7)
        if idx % 3 == 0:
            ax.set_ylabel("proton retention  zsum", fontsize=10.5, color=TEXT)
        if idx // 3 == 1:
            ax.set_xlabel("geometric area [km$^2$]", fontsize=10.5, color=TEXT)

    fig.suptitle("Proton retention (zsum) vs geometric area",
                 fontsize=16, color=TEXT, y=0.985, x=0.5)
    fig.text(0.5, 0.933, "all 18 configurations from compute_sensitivity_multi.C  ·  "
             "grey dotted = linear in area",
             ha="center", fontsize=10.5, color=SECONDARY)

    barrel_handles = [
        Line2D([0], [0], color=BARREL_COLOR[b], lw=2.2, marker="o", ms=6,
               mfc=BARREL_COLOR[b], label=f"{b} MD barrels") for b in (40, 30, 20)
    ]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="-", marker="o", ms=6,
               mfc=SECONDARY, label="Qmax cut: first 5 bins"),
        Line2D([0], [0], color=SECONDARY, lw=2.0, ls="--", marker="s", ms=6,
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

    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.095, top=0.82,
                        wspace=0.14, hspace=0.22)
    fig.savefig("zsum_vs_area.png", dpi=200, facecolor=SURFACE)
    fig.savefig("zsum_vs_area.pdf", facecolor=SURFACE)
    print("wrote zsum_vs_area.png / zsum_vs_area.pdf")


if __name__ == "__main__":
    main()
