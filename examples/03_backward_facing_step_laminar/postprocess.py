#!/usr/bin/env python3
# ================================
# FILE      : postprocess.py
# PURPOSE   : EXAMPLE 3, LAMINAR BACKWARD-FACING STEP (GARTLING 1990, Re = 800).
#               - u(y) AT x = 7 AND x = 15 (MID-DEPTH)
#               - SEPARATION AND REATTACHMENT POINTS FROM THE SIGN OF u ON
#                 LINES PARALLEL TO THE WALLS, A DISTANCE d INSIDE THE FLUID:
#                   x1  REATTACHMENT ON THE LOWER WALL
#                   x2  SEPARATION ON THE UPPER WALL
#                   x3  REATTACHMENT ON THE UPPER WALL
#             REFERENCE DATA ARE READ FROM reference/*.csv WHEN PRESENT.
#
# USAGE     : python postprocess.py RESULT [RESULT ...] --out PREFIX
#                 [--labels ...] [--wall-distance 0.005]
#             RESULT: A .pvtu / .vtu FILE OR AN output/<case> FOLDER (LAST STEP)
#
# OUTPUT    : PREFIX_x7.pdf/png, PREFIX_x15.pdf/png, PREFIX_profiles.csv,
#             PREFIX_separation.csv
# ================================

import argparse
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(os.environ.get("CBS3D_ROOT", os.path.join(HERE, "..", "..")), "tools")
sys.path.insert(0, TOOLS)
import cbs_plotstyle as cps  # noqa: E402


def load_tool(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(TOOLS, name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def crossings(x, u, sign_from):
    # x WHERE u CHANGES SIGN FROM sign_from TO -sign_from (LINEAR INTERPOLATION)
    out = []
    for k in range(len(x) - 1):
        if np.isnan(u[k]) or np.isnan(u[k + 1]):
            continue
        if sign_from * u[k] > 0.0 and sign_from * u[k + 1] <= 0.0:
            out.append(x[k] - u[k] * (x[k + 1] - x[k]) / (u[k + 1] - u[k]))
    return out


def read_reference(name):
    # OPTIONAL reference/<name>.csv: COMMENT LINES (#) WITH THE SOURCE, THEN "y,u"
    path = os.path.join(HERE, "reference", name + ".csv")
    if not os.path.exists(path):
        return None
    rows = [l for l in open(path) if l.strip() and not l.startswith("#")]
    return np.array([[float(v) for v in r.split(",")] for r in rows[1:]])


def main():
    ap = argparse.ArgumentParser(description="Laminar backward-facing step, Re = 800")
    ap.add_argument("results", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--labels", nargs="+", default=None)
    ap.add_argument("--wall-distance", type=float, default=0.005)
    ap.add_argument("--samples", type=int, default=3001)
    args = ap.parse_args()
    labels = args.labels or (["CBS3D"] if len(args.results) == 1 else
                             ["CBS3D %d" % (k + 1) for k in range(len(args.results))])
    lines = load_tool("plot_ldc_centerlines")
    folder = os.path.dirname(args.out)
    if folder:
        os.makedirs(folder, exist_ok=True)

    profiles = []
    seps = []
    for path, label in zip(args.results, labels):
        pieces, used = lines.read_result(path)
        pts = np.vstack([p[0] for p in pieces])
        zc = 0.5 * (pts[:, 2].min() + pts[:, 2].max())
        ys = np.linspace(-0.5 + 1e-9, 0.5 - 1e-9, 401)
        u7 = lines.sample_line(pieces, {0: 7.0, 2: zc}, 1, ys)[:, 0]
        u15 = lines.sample_line(pieces, {0: 15.0, 2: zc}, 1, ys)[:, 0]
        profiles.append((label, ys, u7, u15))
        xs = np.linspace(0.0 + 1e-6, pts[:, 0].max() - 1e-6, args.samples)
        d = args.wall_distance
        ulow = lines.sample_line(pieces, {1: -0.5 + d, 2: zc}, 0, xs)[:, 0]
        uup = lines.sample_line(pieces, {1: 0.5 - d, 2: zc}, 0, xs)[:, 0]
        x1 = crossings(xs, ulow, -1.0)          # REVERSE FLOW -> FORWARD
        x2 = crossings(xs, uup, +1.0)           # FORWARD -> REVERSE
        x3 = crossings(xs, uup, -1.0)           # REVERSE -> FORWARD
        seps.append((label, x1[0] if x1 else np.nan, x2[0] if x2 else np.nan,
                     x3[0] if x3 else np.nan))
        print("%-14s x1 = %.3f  x2 = %.3f  x3 = %.3f   (%s)" % (seps[-1] + (used,)))

    with open(args.out + "_separation.csv", "w") as f:
        f.write("# LOWER-WALL REATTACHMENT x1, UPPER-WALL SEPARATION x2 AND REATTACHMENT x3\n")
        f.write("# FROM THE SIGN OF u AT DISTANCE %g FROM THE WALL\n" % args.wall_distance)
        f.write("label,x1,x2,x3\n")
        for s in seps:
            f.write("%s,%.4f,%.4f,%.4f\n" % s)
    with open(args.out + "_profiles.csv", "w") as f:
        f.write("label,y,u_x7,u_x15\n")
        for label, ys, u7, u15 in profiles:
            for k in range(len(ys)):
                f.write("%s,%.6e,%.6e,%.6e\n" % (label, ys[k], u7[k], u15[k]))

    cps.setup()
    for station, col in (("x7", 2), ("x15", 3)):
        fig, ax = cps.figure()
        for k, p in enumerate(profiles):
            ax.plot(p[col], p[1], **cps.line(k), label=p[0])
        ref = read_reference("gartling1990_u_" + station)
        if ref is not None:
            ax.plot(ref[:, 1], ref[:, 0], **cps.marker(1), label="Gartling (1990)")
        ax.set_xlabel("u/U")
        ax.set_ylabel("y/H")
        ax.set_ylim(-0.5, 0.5)
        cps.legend(ax, loc="lower right")
        cps.save(fig, args.out + "_" + station)


if __name__ == "__main__":
    main()
