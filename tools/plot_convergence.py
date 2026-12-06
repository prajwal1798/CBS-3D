#!/usr/bin/env python3
# ================================
# FILE      : plot_convergence.py
# PURPOSE   : STEADY-STATE CONVERGENCE HISTORIES OF ONE OR MORE CBS3D RUNS IN
#             THE LAYOUT OF LIU (2005) FIG. 8.4 / NITHIARASU & LIU (2006)
#             FIG. 3: VELOCITY RESIDUAL (LOG SCALE) AGAINST TIME STEPS, ONE
#             CURVE PER RUN.
#
#             THE CURVE IS velocity_rel_max OF THE RESIDUAL CSV: THE LARGEST
#             OF THE RELATIVE CHANGES OF u, v, w IN ONE ITERATION, I.E. THE
#             QUANTITY THE STOP CRITERION TESTS. LIU PLOTS THE L2 NORM OF HIS
#             VELOCITY RESIDUAL; THE NORMALISATIONS DIFFER, SO COMPARE SHAPES
#             AND ITERATION COUNTS, NOT LEVELS. --column CHOOSES ANOTHER COLUMN
#             (E.G. u_rel, sa_rel).
#
# USAGE     : python3 tools/plot_convergence.py RUN_DIR[=LABEL] [RUN_DIR[=LABEL] ...]
#                 [--out convergence] [--column velocity_rel_max]
#                 [--title "Spalart-Allmaras model"] [--target 1e-7]
#             RUN_DIR = run_<case>_<job> FOLDER, output/<case> FOLDER, OR THE
#             *_residuals.csv FILE ITSELF
#             --out IS A FILE STEM: .png AND .pdf ARE WRITTEN; INSIDE A
#             POST-PROCESSING ROOT THE FIGURE IS ALSO LISTED IN ITS INDEX.md.
#             FIGURE STYLE: tools/cbs_plotstyle.py.
# ================================

from __future__ import print_function

import argparse
import glob
import os
import sys

import numpy as np


def find_csv(path):
    if os.path.isfile(path):
        return path
    for pattern in ("output/*/*_residuals.csv", "*_residuals.csv"):
        hits = sorted(glob.glob(os.path.join(path, pattern)))
        if hits:
            return hits[0]
    sys.exit("NO *_residuals.csv UNDER %s" % path)


def read_column(path, name):
    with open(path) as f:
        head = f.readline().strip().split(",")
    if name not in head:
        sys.exit("NO COLUMN %s IN %s (HAS: %s)" % (name, path, ", ".join(head)))
    d = np.genfromtxt(path, delimiter=",", skip_header=1, usecols=(head.index("iteration"), head.index(name)))
    d = d[np.isfinite(d).all(axis=1) & (d[:, 1] > 0)]
    return d[:, 0], d[:, 1]


def tolerance_label(target):
    exp = int(np.floor(np.log10(target)))
    mant = target / 10.0 ** exp
    txt = r"10$^{%d}$" % exp if abs(mant - 1.0) < 1e-9 else r"%g x 10$^{%d}$" % (mant, exp)
    return "Convergence tolerance, " + txt


def main():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import cbs_plotstyle as ps
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--out", default="convergence", help="FILE STEM; .png AND .pdf ARE WRITTEN")
    ap.add_argument("--column", default="velocity_rel_max")
    ap.add_argument("--title", default="Spalart-Allmaras model", help="LEGEND TITLE ('' = NONE)")
    ap.add_argument("--target", type=float, default=None, help="DRAW THE STOP TOLERANCE")
    args = ap.parse_args()

    plt = ps.apply()
    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    for i, item in enumerate(args.runs):
        path, label = (item.split("=", 1) + [None])[:2]
        csv = find_csv(path)
        it, r = read_column(csv, args.column)
        label = label or os.path.basename(os.path.normpath(path))
        ax.semilogy(it, r, **ps.line(i + 1 if len(args.runs) > 1 else 1), label=label)
        print("%-40s %8d iterations, final %s = %.3e" % (label, int(it[-1]), args.column, r[-1]))

    if args.target:
        ax.axhline(args.target, color=ps.COLORS[0], lw=1.4, ls=(0, (1.5, 2)), label=tolerance_label(args.target))
    ax.set_xlabel("Time steps")
    ax.set_ylabel("Velocity residual" if args.column == "velocity_rel_max" else args.column)
    ax.set_xlim(left=0)
    ax.legend(loc="upper right", title=args.title or None, title_fontproperties={"weight": "bold"})
    ps.save(fig, args.out, source=", ".join(r.split("=", 1)[0] for r in args.runs))


if __name__ == "__main__":
    main()
