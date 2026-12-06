#!/usr/bin/env python3
# ================================
# FILE      : postprocess.py
# PURPOSE   : EXAMPLE 2, CYLINDER IN A CHANNEL (DFG BENCHMARK). DRAG AND LIFT
#             COEFFICIENTS FROM THE CBS3D FORCE HISTORY (<case>_forces.csv,
#             WRITTEN WITH CBS3D_FORCE_BC/CBS3D_FORCE_BOX), STROUHAL NUMBER,
#             AND COMPARISON WITH SCHAEFER AND TUREK (1996).
#
#               C_D = 2 F_x / (rho U^2 D L_z),   C_L = 2 F_y / (rho U^2 D L_z)
#               U   MEAN INLET VELOCITY (0.2 m/s AT Re = 20, 1.0 m/s AT Re = 100)
#               D   CYLINDER DIAMETER, 0.1 m
#               L_z SLAB THICKNESS = (CYLINDER FACE AREA) / (pi D), FROM THE CSV
#               St  = D f / U,  f FROM THE MEAN PERIOD OF C_L (UPWARD ZERO CROSSINGS)
#
# USAGE     : python postprocess.py FORCES_CSV [FORCES_CSV ...] --re 100 --out PREFIX
#                 [--labels "h = D/20" ...] [--window 3.0]
#             --window: LAST SECONDS OF THE RUN USED FOR min/max/mean/St (Re = 100)
#
# OUTPUT    : PREFIX_summary.csv, AND FOR Re = 100: PREFIX_cd.pdf/png, PREFIX_cl.pdf/png
# ================================

import argparse
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.environ.get("CBS3D_ROOT", os.path.join(HERE, "..", "..")), "tools"))
import cbs_plotstyle as cps  # noqa: E402

D = 0.1
U_MEAN = {20: 0.2, 100: 1.0}


def reference():
    ref = {}
    for line in open(os.path.join(HERE, "reference", "dfg_reference.csv")):
        if line.startswith("#") or line.startswith("case,"):
            continue
        case, name, value = line.strip().split(",")
        ref[(case.split()[-1], name)] = float(value)
    return ref


def coefficients(path, re_number):
    # ================================
    # TIME, C_D, C_L FROM ONE FORCE HISTORY
    # ================================
    data = np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True))
    lz = data["area"][-1] / (math.pi * D)
    scale = 2.0 / (U_MEAN[re_number] ** 2 * D * lz)
    return data["time"], data["iteration"], scale * data["Fx"], scale * data["Fy"], lz


def strouhal(t, cl, re_number):
    # MEAN PERIOD BETWEEN UPWARD ZERO CROSSINGS OF (C_L - MEAN), LINEAR INTERPOLATION
    c = cl - cl.mean()
    up = np.where((c[:-1] < 0.0) & (c[1:] >= 0.0))[0]
    if len(up) < 3:
        return float("nan")
    times = t[up] - c[up] * (t[up + 1] - t[up]) / (c[up + 1] - c[up])
    period = np.diff(times).mean()
    return D / (period * U_MEAN[re_number])


def main():
    ap = argparse.ArgumentParser(description="DFG cylinder benchmark: drag, lift, Strouhal number")
    ap.add_argument("forces", nargs="+")
    ap.add_argument("--re", type=int, required=True, choices=[20, 100])
    ap.add_argument("--out", required=True)
    ap.add_argument("--labels", nargs="+", default=None)
    ap.add_argument("--window", type=float, default=3.0)
    args = ap.parse_args()
    labels = args.labels or (["CBS3D"] if len(args.forces) == 1 else
                             ["CBS3D %d" % (k + 1) for k in range(len(args.forces))])
    ref = reference()
    key = "20" if args.re == 20 else "100"
    folder = os.path.dirname(args.out)
    if folder:
        os.makedirs(folder, exist_ok=True)

    rows = []
    series = []
    for path, label in zip(args.forces, labels):
        t, it, cd, cl, lz = coefficients(path, args.re)
        if args.re == 20:
            rows.append((label, cd[-1], cl[-1]))
            print("%-14s C_D %.4f (ref %.4f, %+.2f %%)   C_L %.4f (ref %.4f)"
                  % (label, cd[-1], ref[(key, "C_D")], 100 * (cd[-1] / ref[(key, "C_D")] - 1),
                     cl[-1], ref[(key, "C_L")]))
            continue
        w = t >= t[-1] - args.window
        st = strouhal(t[w], cl[w], args.re)
        rows.append((label, cd[w].min(), cd[w].max(), 0.5 * (cd[w].min() + cd[w].max()),
                     cl[w].min(), cl[w].max(), st))
        series.append((label, t, cd, cl))
        print("%-14s C_D %.4f-%.4f (ref %.4f-%.4f)  C_L %.4f-%.4f (ref %.4f-%.4f)  St %.4f (ref %.4f)"
              % (label, rows[-1][1], rows[-1][2], ref[(key, "C_D_min")], ref[(key, "C_D_max")],
                 rows[-1][4], rows[-1][5], ref[(key, "C_L_min")], ref[(key, "C_L_max")],
                 st, ref[(key, "St")]))

    with open(args.out + "_summary.csv", "w") as f:
        if args.re == 20:
            f.write("label,C_D,C_L\n")
            f.write("Schaefer and Turek (1996),%.5f,%.5f\n" % (ref[(key, "C_D")], ref[(key, "C_L")]))
            for r in rows:
                f.write("%s,%.5f,%.5f\n" % r)
        else:
            f.write("label,C_D_min,C_D_max,C_D_mean,C_L_min,C_L_max,St\n")
            f.write("Schaefer and Turek (1996),%.4f,%.4f,%.4f,%.4f,%.4f,%.5f\n"
                    % tuple(ref[(key, n)] for n in ("C_D_min", "C_D_max", "C_D_mean",
                                                    "C_L_min", "C_L_max", "St")))
            for r in rows:
                f.write("%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.5f\n" % r)
    if args.re == 20:
        return

    # ================================
    # C_D(t) AND C_L(t) OVER THE WINDOW, REFERENCE EXTREMES AS DASHED LINES
    # ================================
    cps.setup()
    for name, col, lo, hi, ylab in (("cd", 2, "C_D_min", "C_D_max", "C_D"),
                                    ("cl", 3, "C_L_min", "C_L_max", "C_L")):
        fig, ax = cps.figure(5.0, 3.0)
        for k, s in enumerate(series):
            t, y = s[1], s[col]
            w = t >= t[-1] - args.window
            ax.plot(t[w] - t[w][0], y[w], **cps.line(k), label=s[0])
        for v in (ref[(key, lo)], ref[(key, hi)]):
            ax.axhline(v, color="black", linewidth=0.6, linestyle=(0, (1, 1.6)))
        ax.plot([], [], color="black", linewidth=0.6, linestyle=(0, (1, 1.6)),
                label="Schaefer and Turek (1996), min and max")
        ax.set_xlabel("t, s")
        ax.set_ylabel(ylab)
        cps.legend(ax, loc="upper right" if name == "cd" else "lower right")
        cps.save(fig, args.out + "_" + name)


if __name__ == "__main__":
    main()
