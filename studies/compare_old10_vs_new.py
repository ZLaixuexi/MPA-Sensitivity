#!/usr/bin/env python3
"""True before/after comparison: the ORIGINAL 10-photon-floor run vs the new Li & Ma 5 sigma run.

The original macro only produced 1 yr and 10 yr (nscale = 2) -- there is no
3 yr old data, so only those two exposures are compared here.
Old results are regenerated with compute_pointsource_multi_old10.C, which
keeps the original non-converging SolveNs and the Ns >= 10 floor.

Outputs (per array area):
  old10_vs_new_<area>.csv
  old10_vs_new_<area>.png/.pdf   3x3 panels, ratio old/new vs energy
"""

import csv
import re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import (FixedLocator, LogLocator, NullLocator,
                               ScalarFormatter, MultipleLocator, NullFormatter)

BLUE      = "#257de0"   # 1 yr
ORANGE    = "#f47230"   # 10 yr
TEXT      = "#191919"
SECONDARY = "#666666"
GRID      = "#e7e7e7"
SURFACE   = "#ffffff"

SPACINGS = [50, 75, 100]
BARRELS  = [40, 30, 20]
SCALES   = (("1 yr", BLUE), ("10 yr", ORANGE))


def load(path):
    rows = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            m = re.match(r"(\d+)m:(\d+) \((\d+)Qmax", r["config"])
            if not m:
                continue
            noff = float(r["Noff_total"])
            ns = float(r["Ns_5sigma"])
            e2 = float(r["E2dNdE_TeV_cm2_s"])
            if noff <= 0 or ns <= 0:
                continue
            key = (r["config"], r["scale_label"].strip(), round(float(r["E_center_TeV"]), 3))
            rows[key] = {
                "config": r["config"],
                "spacing": int(m.group(1)),
                "barrels": int(m.group(2)),
                "nq": int(m.group(3)),
                "scale": r["scale_label"].strip(),
                "area": float(r["area_km2"]),
                "E": float(r["E_center_TeV"]),
                "Noff": noff,
                "Ns": ns,
                "E2": e2,
            }
    return rows


def compare(newpath, oldpath, outcsv):
    new = load(newpath)
    old = load(oldpath)
    rows = []
    for key in sorted(new, key=lambda k: (k[0], k[1], k[2])):
        # old run only has 1 yr / 10 yr
        if key[1] not in ("1 yr", "10 yr"):
            continue
        if key not in old:
            continue
        n = new[key]; o = old[key]
        ratio = o["E2"] / n["E2"]
        rows.append({**n, "Ns_old": o["Ns"], "E2_old": o["E2"], "ratio": ratio,
                     "floored": (o["Ns"] <= 10.0001) and (n["Ns"] < 10.0)})

    with open(outcsv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["config", "area_km2", "scale_label", "E_center_TeV",
                    "Noff_total", "Ns_old_floor10_run", "Ns_new_LiMa_5sigma",
                    "E2dNdE_old10_run", "E2dNdE_new_LiMa5", "ratio_old_over_new",
                    "floored_by_10"])
        for r in rows:
            w.writerow([r["config"], f"{r['area']:g}", r["scale"], f"{r['E']:.3f}",
                        f"{r['Noff']:.6g}", f"{r['Ns_old']:.6g}", f"{r['Ns']:.6g}",
                        f"{r['E2_old']:.6g}", f"{r['E2']:.6g}",
                        f"{r['ratio']:.6g}", "yes" if r["floored"] else "no"])
    print("wrote", outcsv, f"({len(rows)} rows)")
    return rows


def rows_area(rows, s):
    return next(r["area"] for r in rows if r["spacing"] == s)


def make_figure(rows, title, subtitle, outname):
    fig, axes = plt.subplots(3, 3, figsize=(13.0, 9.6), sharex=True, sharey=True)
    fig.patch.set_facecolor(SURFACE)

    ymax = max(5.0, max(r["ratio"] for r in rows) * 1.08)
    ymin = min(0.8, min(r["ratio"] for r in rows) * 0.92)

    for i, b in enumerate(BARRELS):
        for j, s in enumerate(SPACINGS):
            ax = axes[i][j]
            ax.set_facecolor(SURFACE)
            ax.set_xscale("log")
            ax.set_xlim(330, 1.1e4)
            ax.set_ylim(ymin, ymax)
            ax.xaxis.set_major_locator(FixedLocator([400, 1000, 3000, 10000]))
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.xaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_major_locator(MultipleLocator(1))
            ax.yaxis.set_minor_locator(MultipleLocator(0.25))
            ax.grid(True, which="major", color=GRID, lw=0.6, alpha=0.9)
            ax.set_axisbelow(True)
            for spine in ax.spines.values():
                spine.set_color("#cccccc")
                spine.set_linewidth(0.8)
            ax.tick_params(colors=SECONDARY, labelsize=9.5, length=3.5, width=0.8)
            ax.axhline(1.0, color=SECONDARY, lw=1.0, ls=(0, (4, 3)), zorder=1)

            # two Qmax schemes per panel: solid = 5Qmax+1x90%, dashed = 2Qmax+4x90%
            for nq, (ls, mk, mfc) in {5: ("-", "o", "full"),
                                      2: ("--", "s", "none")}.items():
                for name, color in SCALES:
                    sel = [r for r in rows
                           if r["spacing"] == s and r["barrels"] == b
                           and r["nq"] == nq and r["scale"] == name]
                    sel.sort(key=lambda r: r["E"])
                    ax.plot([r["E"] for r in sel], [r["ratio"] for r in sel],
                            ls=ls, color=color, lw=1.8, marker=mk, ms=5.5,
                            mfc=(color if mfc == "full" else "none"),
                            mec=color, mew=1.2, zorder=3)

            if i == 0:
                ax.set_title(f"{s} m spacing  ({rows_area(rows, s):g} km$^2$)",
                             fontsize=12.5, color=TEXT, pad=8)
            if j == 0:
                ax.set_ylabel(f"{b} MD barrels\n"
                              r"$E^2 dN/dE$ ratio  old / new",
                              fontsize=10, color=TEXT)

    fig.suptitle(title, fontsize=15, color=TEXT, y=0.993, x=0.5)
    fig.text(0.5, 0.947, subtitle, ha="center", fontsize=10.5, color=SECONDARY)

    exposure_handles = [Line2D([0], [0], color=c, lw=2.0, marker="o", ms=6,
                               mfc=c, mec=c, label=n) for n, c in SCALES]
    qmax_handles = [
        Line2D([0], [0], color=SECONDARY, lw=1.9, ls="-", marker="o", ms=6,
               mfc=SECONDARY, label="5Qmax+1x90%"),
        Line2D([0], [0], color=SECONDARY, lw=1.9, ls="--", marker="s", ms=6,
               mfc="none", label="2Qmax+4x90%"),
        Line2D([0], [0], color=SECONDARY, lw=1.0, ls=(0, (4, 3)),
               label="ratio = 1 (no change)"),
    ]
    leg1 = fig.legend(handles=exposure_handles, loc="upper center",
                      bbox_to_anchor=(0.30, 0.902), ncol=2, frameon=False,
                      handlelength=2.0, columnspacing=1.6, fontsize=10.5)
    leg2 = fig.legend(handles=qmax_handles, loc="upper center",
                      bbox_to_anchor=(0.70, 0.902), ncol=3, frameon=False,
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


def summarize(rows, label):
    print(f"\n[{label}]")
    for name, _ in SCALES:
        sub = [r for r in rows if r["scale"] == name]
        flo = [r for r in sub if r["floored"]]
        non = [r for r in sub if not r["floored"]]
        dev = [abs(r["ratio"] - 1.0) for r in non]
        worst = max(sub, key=lambda r: r["ratio"])
        print(f"  {name}: {len(flo)}/{len(sub)} floored, "
              f"max ratio {worst['ratio']:.2f} ({worst['config']}, {worst['E']:.0f} TeV), "
              f"non-floored |ratio-1| median {sorted(dev)[len(dev)//2]*100:.1f}% "
              f"max {max(dev)*100:.1f}%")


def main():
    rows = compare("point_source_sensitivity.csv",
                   "point_source_sensitivity_old10.csv",
                   "old10_vs_new_nominal.csv")
    summarize(rows, "nominal area")
    make_figure(
        rows,
        r"Original 10-photon-floor run vs new Li & Ma 5$\sigma$ (nominal area)",
        r"ratio = old ($N_s \geq 10$, original solver) / new (true Li & Ma 5$\sigma$)"
        r"  ·  old run: 1 yr and 10 yr only (no 3 yr data existed)",
        "old10_vs_new_nominal",
    )

    rows = compare("point_source_sensitivity_area1_5.csv",
                   "point_source_sensitivity_old10_area1_5.csv",
                   "old10_vs_new_area1_5.csv")
    summarize(rows, "area x 1/5")
    make_figure(
        rows,
        r"Original 10-photon-floor run vs new Li & Ma 5$\sigma$ (area $\times$ 1/5)",
        r"ratio = old ($N_s \geq 10$, original solver) / new (true Li & Ma 5$\sigma$)"
        r"  ·  old run: 1 yr and 10 yr only (no 3 yr data existed)",
        "old10_vs_new_area1_5",
    )


if __name__ == "__main__":
    main()
