#!/usr/bin/env python3
# ================================
# FILE      : plot_probes.py
# PURPOSE   : TEMPERATURE HISTORY AT THE SOLVER PROBES (<case>_probes.csv,
#             WRITTEN BY PointSampler EVERY CBS3D_PROBE_DT) IN THE PAPER
#             STYLE: COMPUTER MODERN, THIN BLACK LINES, OPEN MARKERS, PERIODS
#             WITH THE HEAT SOURCES OFF (heat_scale = 0) SHADED.
# USAGE     : python3 tools/plot_probes.py RUN/output/blanket/blanket_probes.csv
#                 [--probes FW_surf_C FW_mid_C FW_corner_R S_c1c2_C C1_out]
#                 [--labels "first wall, surface" ...] [--avg 0.5] [--out pulse_probes]
#             --avg: CENTRED MOVING AVERAGE OVER THIS MANY SECONDS (DEFAULT 4 s,
#             0 = RAW). REMOVES THE ~2 s FLOW UNSTEADINESS FROM THE WATER PROBES;
#             THE STEEL PROBES (TIME CONSTANTS 40-100 s) ARE NOT CHANGED.
# OUTPUT    : <out>.pdf AND <out>.png
# ================================
import argparse
import csv

import numpy as np

DEFAULT = ["FW_surf_C", "FW_mid_C", "FW_corner_R", "S_c1c2_C", "C1_out"]
NAMES = {"FW_surf_C": "first wall, 0.5 mm below the heated face",
         "FW_mid_C": "first wall, mid-thickness",
         "FW_corner_R": "first wall, near the right corner",
         "S_c1c2_C": "steel between channels 1 and 2",
         "C1_out": "water, channel 1 outlet leg (centre)"}
MARKERS = [dict(marker="*", ms=5.5, mfc="black"), dict(marker=">", ms=4.0, mfc="white"),
           dict(marker="o", ms=3.6, mfc="white"), dict(marker="s", ms=3.4, mfc="white"),
           dict(marker="^", ms=4.0, mfc="white"), dict(marker="D", ms=3.2, mfc="white")]


def main():
    ap = argparse.ArgumentParser(description="probe temperature history")
    ap.add_argument("csv")
    ap.add_argument("--probes", nargs="+", default=DEFAULT)
    ap.add_argument("--labels", nargs="+", default=None)
    ap.add_argument("--avg", type=float, default=4.0, help="moving average window [s] (0 = raw)")
    ap.add_argument("--out", default="pulse_probes")
    args = ap.parse_args()

    # ================================
    # READ: time, heat_scale, <probe>_T
    # ================================
    with open(args.csv) as handle:
        reader = csv.reader(handle)
        head = next(reader)
        col = dict((h, i) for i, h in enumerate(head))
        need = ["time", "heat_scale"] + [p + "_T" for p in args.probes]
        missing = [n for n in need if n not in col]
        if missing:
            raise SystemExit("NOT IN THE CSV: %s" % ", ".join(missing))
        rows = [[float(r[col[n]]) for n in need] for r in reader if len(r) == len(head)]
    data = np.array(rows)
    _t, keep = np.unique(data[:, 0], return_index=True)              # A RESTART CAN REPEAT TIMES
    data = data[keep]
    t, f = data[:, 0], data[:, 1]
    print("READ   : %d samples, t = %.3f - %.3f s" % (len(t), t[0], t[-1]))

    def smooth(y):
        if args.avg <= 0 or len(t) < 3:
            return y
        n = max(1, int(round(args.avg / np.median(np.diff(t)))))
        if n < 2:
            return y
        h = n // 2
        c = np.concatenate([[0.0], np.cumsum(y)])
        i = np.arange(len(y))
        lo, hi = np.maximum(0, i - h), np.minimum(len(y), i + h + 1)   # WINDOW SHRINKS AT THE ENDS
        return (c[hi] - c[lo]) / (hi - lo)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["cmr10", "DejaVu Serif"], "font.size": 9.5,
        "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": True,
        "axes.labelsize": 10.5, "legend.fontsize": 8.0, "xtick.labelsize": 9.0, "ytick.labelsize": 9.0,
        "axes.linewidth": 0.6, "lines.linewidth": 0.8,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "legend.frameon": True, "legend.framealpha": 1.0, "legend.fancybox": False,
        "legend.edgecolor": "0.55", "patch.linewidth": 0.5,
        "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    # SHADE THE PERIODS WITH THE HEAT SOURCES OFF
    off = f < 1e-9
    i = 0
    while i < len(t):
        if off[i]:
            j = i
            while j + 1 < len(t) and off[j + 1]:
                j += 1
            ax.axvspan(t[i], t[j], color="0.93", lw=0, zorder=0)
            ax.text(0.5 * (t[i] + t[j]), 1.01, "power off", transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=7.5, color="0.4")
            i = j + 1
        else:
            i += 1
    labels = args.labels or [NAMES.get(p, p) for p in args.probes]
    every = max(1, len(t) // 16)
    for k, (p, lab) in enumerate(zip(args.probes, labels)):
        y = smooth(data[:, 2 + k])
        ax.plot(t, y, "-", color="black", lw=0.8, markevery=(k * every // len(args.probes), every),
                mec="black", mew=0.6, label=lab, **MARKERS[k % len(MARKERS)])
    ax.set_xlabel("$t$ [s]")
    ax.set_ylabel("$T$ [K]")
    ax.set_xlim(t[0], t[-1])
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)
    fig.savefig(args.out + ".pdf")
    fig.savefig(args.out + ".png")
    print("WROTE  : %s.pdf, %s.png" % (args.out, args.out))


if __name__ == "__main__":
    main()
