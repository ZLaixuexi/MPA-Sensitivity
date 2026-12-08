#!/usr/bin/env python3
"""Is the sensitivity ratio explained by sqrt(zsum)/sqrt(area)?

For each energy bin and Qmax scheme, take 50 m / 40 barrels as reference.
x = sqrt(zsum_cfg/zsum_ref) / sqrt(area_cfg/area_ref)   (predicted ratio)
y = E2dNdE_cfg / E2dNdE_ref                              (actual ratio)
Points on the diagonal mean the sensitivity scales exactly as sqrt(zsum)/sqrt(area).
"""

import csv
import math
import re
import statistics
import sys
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


def load(path="sensitivity_summary.csv", scale="10 yr"):
    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            if row["scale_label"].strip() != scale:
                continue
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", row["config"])
            if not m:
                continue
            z = float(row["zsum"])
            e = float(row["E2dNdE_TeV_cm2_s_sr"])
            if z <= 0 or e <= 0:
                continue
            rows.append({
                "sp": int(m.group(1)),
                "b":  int(m.group(2)),
                "q":  int(m.group(3)),
                "lo": float(row["logE_low"]),
                "hi": float(row["logE_high"]),
                "area": float(row["area_km2"]),
                "zsum": z,
                "E2":   e,
            })
    return rows


def main(scale="1 yr"):
    rows = load(scale=scale)
    bins = sorted({(r["lo"], r["hi"]) for r in rows})

    fig = plt.figure(figsize=(13.0, 8.6))
    fig.patch.set_facecolor(SURFACE)
    axes = fig.subplots(2, 3, sharex=True, sharey=True)

    lo_lim, hi_lim = 0.4, 16.0
    all_dev = []

    for idx, (lo, hi) in enumerate(bins):
        ax = axes[idx // 3][idx % 3]
        ax.set_facecolor(SURFACE)
        sel_bin = [r for r in rows if r["lo"] == lo]

        # +/-20% band and 1:1 line
        ax.fill_between([lo_lim, hi_lim], [0.8 * lo_lim, 0.8 * hi_lim],
                        [1.2 * lo_lim, 1.2 * hi_lim], color=GRID, alpha=0.55,
                        lw=0, zorder=0)
        ax.plot([lo_lim, hi_lim], [lo_lim, hi_lim], color=SECONDARY, lw=1.1,
                ls=(0, (5, 3)), zorder=1)

        devs = []
        for q in (5, 2):
            ref = [r for r in sel_bin if r["sp"] == 50 and r["b"] == 40
                   and r["q"] == q][0]
            for b in (40, 30, 20):
                pts = [r for r in sel_bin if r["q"] == q and r["b"] == b]
                xs = [math.sqrt((r["zsum"] / ref["zsum"])
                                / (r["area"] / ref["area"])) for r in pts]
                ys = [r["E2"] / ref["E2"] for r in pts]
                devs += [y / x for x, y in zip(xs, ys)]
                ax.scatter(xs, ys, s=42, zorder=3,
                           marker="o" if q == 5 else "s",
                           facecolors=BARREL_COLOR[b] if q == 5 else "none",
                           edgecolors=BARREL_COLOR[b],
                           linewidths=1.3 if q == 2 else 0.8)
        all_dev += devs

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo_lim, hi_lim)
        ax.set_ylim(lo_lim, hi_lim)
        ax.xaxis.set_major_locator(LogLocator(base=10, numticks=4))
        ax.xaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=4))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_major_locator(LogLocator(base=10, numticks=4))
        ax.yaxis.set_minor_locator(LogLocator(base=10, subs=tuple(), numticks=4))
        ax.yaxis.set_minor_formatter(NullFormatter())

        ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.8)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color("#cccccc")
            spine.set_linewidth(0.8)
        ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)

        med = statistics.median(devs)
        ax.text(0.95, 0.95, f"median y/x = {med:.2f}", transform=ax.transAxes,
                ha="right", va="top", fontsize=9.5, color=SECONDARY)

        ax.set_title(f"10$^{{{lo:.2f}}}$–10$^{{{hi:.2f}}}$ GeV",
                     fontsize=12, color=TEXT, pad=7)
        if idx % 3 == 0:
            ax.set_ylabel("actual sensitivity ratio  $\\Phi/\\Phi_{ref}$",
                          fontsize=10.5, color=TEXT)
        if idx // 3 == 1:
            ax.set_xlabel(r"predicted  $\sqrt{zsum/zsum_{ref}}\;/\;\sqrt{A/A_{ref}}$",
                          fontsize=10.5, color=TEXT)

    n = len(all_dev)
    med = statistics.median(all_dev)
    mean_abs = sum(abs(d - 1) for d in all_dev) / n
    fig.suptitle("Sensitivity ratio vs $\\sqrt{zsum}$ / $\\sqrt{area}$ scaling",
                 fontsize=16, color=TEXT, y=0.985, x=0.5)
    fig.text(0.5, 0.933,
             f"reference: 50 m / 40 barrels, same Qmax scheme and energy bin  ·  "
             f"{scale}  ·  n={n}, median y/x={med:.2f}, mean|y/x−1|={mean_abs*100:.0f}%",
             ha="center", fontsize=10.5, color=SECONDARY)

    barrel_handles = [
        Line2D([0], [0], color=BARREL_COLOR[b], marker="o", ls="none", ms=8,
               mfc=BARREL_COLOR[b], label=f"{b} MD barrels") for b in (40, 30, 20)
    ]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, marker="o", ls="none", ms=8,
               mfc=SECONDARY, label="Qmax cut: first 5 bins"),
        Line2D([0], [0], color=SECONDARY, marker="s", ls="none", ms=8,
               mfc="none", mew=1.3, label="Qmax cut: first 2 bins"),
    ]
    leg1 = fig.legend(handles=barrel_handles, loc="upper center",
                      bbox_to_anchor=(0.31, 0.905), ncol=3, frameon=False,
                      handlelength=1.0, columnspacing=1.5, fontsize=10.5)
    leg2 = fig.legend(handles=qmax_handles, loc="upper center",
                      bbox_to_anchor=(0.735, 0.905), ncol=2, frameon=False,
                      handlelength=1.0, columnspacing=1.5, fontsize=10.5)
    for leg in (leg1, leg2):
        for txt in leg.get_texts():
            txt.set_color(TEXT)

    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.10, top=0.82,
                        wspace=0.10, hspace=0.20)
    tag = "1yr" if scale == "1 yr" else "10yr"
    fig.savefig(f"ratio_consistency_{tag}.png", dpi=200, facecolor=SURFACE)
    fig.savefig(f"ratio_consistency_{tag}.pdf", facecolor=SURFACE)
    print(f"wrote ratio_consistency_{tag}.png / .pdf")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "1 yr")
