#!/usr/bin/env python3
# ================================
# FILE      : ldc_mesh_convergence.py
# PURPOSE   : MESH CONVERGENCE OF 3D LID-DRIVEN CAVITY RUNS, NO PLOTS.
#             FOR EACH RUN (LAST .pvtu UNDER IT), ON THE MID-DEPTH PLANE z = 0.5:
#               u ALONG THE VERTICAL CENTRELINE   x = 0.5, y = 0..1
#               v ALONG THE HORIZONTAL CENTRELINE y = 0.5, x = 0..1
#             PRINTS u_min, v_max, v_min (WITH POSITIONS) AND THE LARGEST
#             DIFFERENCE OF EACH PROFILE FROM THE LAST (FINEST) RUN, IN UNITS
#             OF THE LID SPEED (1). ALSO ITERATIONS, STOP REASON AND LOOP TIME
#             FROM solver.out.
#             A MESH IS CONVERGED FOR PRACTICAL USE WHEN ITS PROFILES DIFFER
#             FROM THE NEXT FINER MESH BY LESS THAN THE CHOSEN TOLERANCE
#             (E.G. 0.005 = 0.5 % OF THE LID SPEED).
#
# USAGE     : python3 tools/ldc_mesh_convergence.py RUN_DIR [RUN_DIR ...] (FINEST LAST)
#                 [--samples 201] [--csv out.csv]
# ================================

from __future__ import print_function

import argparse
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from heat_transfer_coefficient import read_mesh  # noqa: E402
from probe_vtu import sample  # noqa: E402


def solver_info(run):
    out = {}
    path = os.path.join(run, "solver.out")
    if not os.path.exists(path):
        return out
    with open(path) as f:
        for line in f:
            m = re.match(r"^ +(mesh|iterations|stop reason|loop time) +: *(.*?)( s)?$", line.rstrip())
            if m:
                out[m.group(1)] = m.group(2)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--samples", type=int, default=201)
    ap.add_argument("--csv", default=None)
    args = ap.parse_args()

    s = np.linspace(0.0, 1.0, args.samples)
    s[0], s[-1] = 1.0e-9, 1.0 - 1.0e-9
    vert = np.c_[np.full_like(s, 0.5), s, np.full_like(s, 0.5)]     # u(y) AT x = 0.5
    horz = np.c_[s, np.full_like(s, 0.5), np.full_like(s, 0.5)]     # v(x) AT y = 0.5

    rows = []
    for run in args.runs:
        src = os.path.join(run, "output") if os.path.isdir(os.path.join(run, "output")) else run
        path, X, _T, U, _u, tets, _m, _b, _c = read_mesh(src, "velocity", None)
        u = sample(X, U[:, 0:1], tets, vert)[:, 0]
        v = sample(X, U[:, 1:2], tets, horz)[:, 0]
        info = solver_info(run)
        rows.append(dict(run=os.path.basename(os.path.normpath(run)), file=path, u=u, v=v, info=info,
                         ntet=len(tets)))
        print("READ   : %s (%d tets)" % (path, len(tets)))

    ref = rows[-1]
    print("\n%-40s %9s %8s %7s %8s %7s %8s %7s %9s %9s %8s %10s  %s"
          % ("run", "tets", "u_min", "at y", "v_max", "at x", "v_min", "at x",
             "max|du|", "max|dv|", "iters", "loop s", "stop reason"))
    for r in rows:
        iu, iv1, iv2 = np.nanargmin(r["u"]), np.nanargmax(r["v"]), np.nanargmin(r["v"])
        du = np.nanmax(np.abs(r["u"] - ref["u"]))
        dv = np.nanmax(np.abs(r["v"] - ref["v"]))
        r.update(u_min=r["u"][iu], y_umin=s[iu], v_max=r["v"][iv1], x_vmax=s[iv1],
                 v_min=r["v"][iv2], x_vmin=s[iv2], du=du, dv=dv)
        print("%-40s %9d %8.4f %7.3f %8.4f %7.3f %8.4f %7.3f %9.2e %9.2e %8s %10s  %s"
              % (r["run"][:40], r["ntet"], r["u_min"], r["y_umin"], r["v_max"], r["x_vmax"], r["v_min"],
                 r["x_vmin"], du, dv, r["info"].get("iterations", "?"), r["info"].get("loop time", "?"),
                 r["info"].get("stop reason", "?")))
    print("\nmax|du|, max|dv|: largest difference from the LAST run, in units of the lid speed")
    if len(rows) > 1:
        print("successive meshes:")
        for a, b in zip(rows[:-1], rows[1:]):
            print("  %-40s -> %-40s max|du| %.2e  max|dv| %.2e"
                  % (a["run"][:40], b["run"][:40], np.nanmax(np.abs(a["u"] - b["u"])),
                     np.nanmax(np.abs(a["v"] - b["v"]))))
    if args.csv:
        with open(args.csv, "w") as fo:
            fo.write("s," + ",".join("u_%s,v_%s" % (r["run"], r["run"]) for r in rows) + "\n")
            for i in range(len(s)):
                fo.write("%.6f," % s[i] + ",".join("%.6e,%.6e" % (r["u"][i], r["v"][i]) for r in rows) + "\n")
        print("WROTE  : %s" % args.csv)


if __name__ == "__main__":
    main()
