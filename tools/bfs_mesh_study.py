#!/usr/bin/env python3
# ================================
# FILE      : bfs_mesh_study.py
# PURPOSE   : GRID-INDEPENDENCE FIGURES FOR THE BACKWARD-FACING STEP: SEVERAL
#             MESHES (a, b, c, ... IN THE ORDER GIVEN, COARSE TO FINE)
#             AGAINST DENHAM ET AL. (1975).
#
#             <prefix>_profiles.png     u/U0 AT x/h = 0, 1, 2, 4, 6, 8 IN THE
#                                       LAYOUT OF LIU (2006) FIG. 4(b): DENHAM'S
#                                       DATA AND ONE CURVE PER MESH
#             <prefix>_convergence.png  VELOCITY RESIDUAL AGAINST TIME STEPS,
#                                       ONE CURVE PER MESH
#             TABLE (STDOUT)            ELEMENTS, ITERATIONS, x_r/h, RMS
#                                       AGAINST DENHAM PER STATION; FOR THREE
#                                       MESHES THE GRID CONVERGENCE INDEX OF
#                                       x_r/h (CELIK ET AL. 2008)
#
# USAGE     : python3 tools/bfs_mesh_study.py RUN_a RUN_b RUN_c [--out mesh_study]
#                 [--x-step 4] [--h 1] [--z 0.5] [--y-wall 0.02] [--target 1e-7]
#                 [--postproc ROOT]
#             RUN = THE run_<case>_<job> FOLDER OF EACH MESH
#
#             --postproc ROOT (A FOLDER MADE BY postproc_layout.py init bfs):
#               V_validation/V2_grid_independence_profiles   PROFILES
#               V_validation/V3_residual_histories           CONVERGENCE
#               V_validation/V5_reattachment_gci             x_r/h AGAINST MESH
#                                                            SIZE (THREE MESHES)
#               data/V5_mesh_study.txt                       THE TABLE
#             WITHOUT IT: <out>_profiles, <out>_convergence, <out>_reattachment.
#             FIGURE STYLE: tools/cbs_plotstyle.py. DENHAM: OPEN BLACK SQUARES;
#             FINEST MESH: SOLID RED; COARSER MESHES: BLUE DASHED, GREEN
#             DASH-DOT, ...
# ================================

from __future__ import print_function

import argparse
import glob
import os
import string
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from heat_transfer_coefficient import read_mesh  # noqa: E402
from probe_vtu import sample  # noqa: E402
from bfs_profiles import OFFSETS, read_ref  # noqa: E402
from plot_convergence import find_csv, read_column, tolerance_label  # noqa: E402
from bfs_profiles import profile_frame  # noqa: E402
import cbs_plotstyle as ps  # noqa: E402
import postproc_layout as layout  # noqa: E402

# COARSER MESHES IN THIS ORDER; THE FINEST IS ALWAYS SOLID RED
COARSE = [(ps.COLORS[2], (0, (6, 3))), (ps.COLORS[3], (0, (8, 3, 2, 3))), (ps.COLORS[4], (0, (2, 2))),
          (ps.COLORS[5], (0, (4, 2)))]


def mesh_style(i, n):
    if i == n - 1:
        return dict(color=ps.COLORS[1], ls="-", lw=0.8)
    c, d = COARSE[i % len(COARSE)]
    return dict(color=c, ls=d, lw=0.8)


def reattachment(X, U, tets, args):
    xs = args.x_step + args.h * np.linspace(0.01, 20.0, 2000)
    pts = np.c_[xs, np.full(len(xs), args.y_wall * args.h), np.full(len(xs), args.z)]
    uw = sample(X, U[:, 0:1], tets, pts)[:, 0]
    up = np.where((uw[:-1] < 0.0) & (uw[1:] >= 0.0))[0]
    if not len(up):
        return float("nan")
    i = up[-1]
    xr = xs[i] - uw[i] * (xs[i + 1] - xs[i]) / (uw[i + 1] - uw[i])
    return (xr - args.x_step) / args.h


def gci3(f, n):
    # CELIK ET AL. (2008): f, n = VALUES AND ELEMENT COUNTS, COARSE -> FINE
    from scipy.optimize import brentq
    f3, f2, f1 = f
    r21 = (n[2] / n[1]) ** (1.0 / 3.0)
    r32 = (n[1] / n[0]) ** (1.0 / 3.0)
    e32, e21 = f3 - f2, f2 - f1
    if e21 == 0.0 or e32 == 0.0:
        raise ValueError("NO CHANGE BETWEEN TWO MESHES")
    s = np.sign(e32 / e21)
    g = lambda p: p - abs(np.log(abs(e32 / e21)) + np.log((r21 ** p - s) / (r32 ** p - s))) / np.log(r21)
    p = brentq(g, 0.01, 20.0)
    fext = (r21 ** p * f1 - f2) / (r21 ** p - 1.0)
    return p, fext, 125.0 * abs((f1 - f2) / f1) / (r21 ** p - 1.0)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ref = os.path.join(here, "..", "cases", "backward_facing_step", "reference")
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--out", default="mesh_study")
    ap.add_argument("--x-step", type=float, default=4.0)
    ap.add_argument("--h", type=float, default=1.0)
    ap.add_argument("--z", type=float, default=0.5)
    ap.add_argument("--y-wall", type=float, default=0.02)
    ap.add_argument("--target", type=float, default=1.0e-7)
    ap.add_argument("--velocity", default="velocity")
    ap.add_argument("--ref", default=ref)
    ap.add_argument("--postproc", default=None, help="POST-PROCESSING ROOT (postproc_layout.py init bfs)")
    args = ap.parse_args()
    if args.postproc:
        root = os.path.abspath(args.postproc)
        out = dict(V2=layout.path("bfs", root, "V2"), V3=layout.path("bfs", root, "V3"),
                   V5=layout.path("bfs", root, "V5"), table=os.path.join(root, "data", "V5_mesh_study.txt"))
        os.makedirs(os.path.dirname(out["table"]), exist_ok=True)
    else:
        out = dict(V2=args.out + "_profiles", V3=args.out + "_convergence", V5=args.out + "_reattachment",
                   table=None)
    source = ", ".join(os.path.basename(os.path.normpath(r)) for r in args.runs)

    ke, xh_e, ys_e, us_e = read_ref(os.path.join(args.ref, "liu2006_fig4b_exp.csv"))
    stations = sorted(set(zip(ke, xh_e)))

    meshes = []
    for i, run in enumerate(args.runs):
        files = sorted(glob.glob(os.path.join(run, "output", "*", "*_step_*.pvtu")))
        path, X, _T, U, _used, tets, _m, _bt, _bc = read_mesh(files[-1] if files else run, args.velocity, None)
        it, res = read_column(find_csv(run), "velocity_rel_max")
        letter = string.ascii_lowercase[i]
        meshes.append(dict(letter=letter, n=len(tets), X=X, U=U, tets=tets, it=it, res=res,
                           label="%s = %s elements" % (letter, format(len(tets), ","))))
        print("READ   : %s  %s" % (letter, path), file=sys.stderr)

    # ================================
    # TABLE
    # ================================
    table = ["%-4s %12s %11s %8s   rms vs Denham at x/h = %s" % (
        "mesh", "elements", "iterations", "x_r/h", ", ".join("%g" % s[1] for s in stations))]
    for m in meshes:
        m["xr"] = reattachment(m["X"], m["U"], m["tets"], args)
        rms = []
        for k, xh in stations:
            me = ke == k
            inner = (ys_e[me] > ys_e[me].min() + 1e-3) & (ys_e[me] < 3.0 - 1e-3)
            pts = np.c_[np.full(me.sum(), args.x_step + args.h * max(xh, 1e-6)), args.h * ys_e[me],
                        np.full(me.sum(), args.z)]
            u = sample(m["X"], m["U"][:, 0:1], m["tets"], pts)[:, 0]
            rms.append(np.sqrt(np.nanmean((u - us_e[me])[inner] ** 2)))
        table.append("%-4s %12s %11d %8.3f   %s" % (m["letter"], format(m["n"], ","), int(m["it"][-1]), m["xr"],
                                                  "  ".join("%.4f" % r for r in rms)))
    gci = None
    if len(meshes) == 3:
        try:
            gci = gci3([m["xr"] for m in meshes], [float(m["n"]) for m in meshes])
            table.append("GCI    : x_r/h apparent order p = %.2f, extrapolated %.3f, GCI_fine = %.1f %%" % gci)
        except Exception:
            table.append("GCI    : x_r/h not monotonically convergent over the three meshes")
    print("\n".join(table))
    if out["table"]:
        with open(out["table"], "w") as f:
            f.write("# bfs_mesh_study.py %s\n" % " ".join(args.runs))
            f.write("\n".join(table) + "\n")
        print("WROTE  : %s" % out["table"])

    plt = ps.apply()
    n = len(meshes)

    # ================================
    # V2  PROFILES: DENHAM + ONE CURVE PER MESH
    # ================================
    fig, ax = plt.subplots(figsize=(10.0, 4.6))
    for j, (k, xh) in enumerate(stations):
        off = OFFSETS[k]
        me = ke == k
        ax.plot(off + us_e[me], ys_e[me], **ps.symbol(0, 6.5),
                label="Experiment, Denham et al. (1975)" if j == 0 else None, zorder=10)
        y0 = args.h * (1.0 if xh <= 0.0 else 0.0)
        y_line = np.linspace(y0, 3.0 * args.h, 301)
        pts = np.c_[np.full(len(y_line), args.x_step + args.h * max(xh, 1e-6)), y_line, np.full(len(y_line), args.z)]
        for i, m in enumerate(meshes):
            u = sample(m["X"], m["U"][:, 0:1], m["tets"], pts)[:, 0]
            ax.plot(off + u, y_line / args.h, **mesh_style(i, n), label=m["label"] if j == 0 else None,
                    zorder=3 + i)
    profile_frame(fig, ax, [xh for _k, xh in stations], n + 1)
    ps.save(fig, out["V2"], source=source)
    plt.close(fig)

    # ================================
    # V3  CONVERGENCE HISTORIES
    # ================================
    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    for i, m in enumerate(meshes):
        ax.semilogy(m["it"], m["res"], **mesh_style(i, n), label=m["label"])
    if args.target:
        ax.axhline(args.target, color=ps.COLORS[0], lw=0.8, ls=(0, (1.5, 2)), label=tolerance_label(args.target))
    ax.set_xlabel("Time steps")
    ax.set_ylabel("Velocity residual")
    ax.set_xlim(left=0)
    ax.legend(loc="upper right", title="Re = 3025, Spalart-Allmaras", title_fontproperties={"weight": "bold"})
    ps.save(fig, out["V3"], source=source)
    plt.close(fig)

    # ================================
    # V5  REATTACHMENT LENGTH AGAINST MESH SIZE (N^-1/3, N = ELEMENTS)
    # ================================
    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    hs = np.array([m["n"] ** (-1.0 / 3.0) for m in meshes]) * 1.0e3
    xr = np.array([m["xr"] for m in meshes])
    ax.plot(hs, xr, color=ps.COLORS[1], lw=0.8, marker="s", ms=4.5, mfc="none", mec=ps.COLORS[1], mew=0.7,
            label="CBS3D, SA")
    for m, hh, v in zip(meshes, hs, xr):
        ax.annotate(m["letter"], (hh, v), xytext=(0, 10), textcoords="offset points", ha="center", va="bottom")
    if gci is not None:
        p, fext, g = gci
        ax.errorbar([0.0], [fext], yerr=[[0.01 * g * abs(xr[-1])], [0.01 * g * abs(xr[-1])]], color=ps.COLORS[1],
                    marker="o", ms=4.5, mfc="none", mew=0.7, capsize=6, lw=0.8, ls="none",
                    label="Richardson extrapolation, GCI band")
    ax.axhline(6.0, color=ps.COLORS[0], lw=0.8, ls=(0, (6, 3)), label="Experiment, Denham et al. (1975), about 6")
    ax.set_xlim(left=0.0, right=1.15 * hs.max())
    ax.set_xlabel(r"N$^{-1/3}$ x 10$^3$")
    ax.set_ylabel(r"x$_\mathrm{r}$/h")
    ax.legend(loc="best")
    ps.save(fig, out["V5"], source=source)
    plt.close(fig)


if __name__ == "__main__":
    main()
