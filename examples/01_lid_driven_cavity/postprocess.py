#!/usr/bin/env python3
# ================================
# FILE      : postprocess.py
# PURPOSE   : EXAMPLE 1, LID-DRIVEN CAVITY. CENTRELINE PROFILES OF ONE OR
#             MORE CBS3D RESULTS AGAINST GHIA, GHIA AND SHIN (1982):
#               u ALONG THE VERTICAL LINE   x = 0.5 (MID-DEPTH)
#               v ALONG THE HORIZONTAL LINE y = 0.5 (MID-DEPTH)
#
# USAGE     : python postprocess.py RESULT [RESULT ...] --re RE --out PREFIX
#                 [--labels "h = 1/40" "h = 1/80" ...]
#             RESULT: A .pvtu / .vtu FILE OR AN output/<case> FOLDER (LAST STEP).
#             SEVERAL RESULTS (E.G. A MESH STUDY) GO INTO ONE FIGURE.
#
# OUTPUT    : PREFIX_u.pdf/.png, PREFIX_v.pdf/.png  FIGURES (tools/cbs_plotstyle.py)
#             PREFIX_profiles.csv                   SAMPLED PROFILES
#             PREFIX_errors.csv                     |CBS3D - GHIA| AT THE GHIA POINTS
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
    # ================================
    # LOAD A MODULE FROM tools/ (VTU READER AND LINE SAMPLER)
    # ================================
    spec = importlib.util.spec_from_file_location(name, os.path.join(TOOLS, name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_reference(re_number):
    # ================================
    # GHIA ET AL. (1982), TABLES I AND II, FROM reference/*.csv
    # ================================
    def column(path, name):
        rows = [l.strip() for l in open(path) if l.strip() and not l.startswith("#")]
        head = rows[0].split(",")
        data = np.array([[float(v) for v in r.split(",")] for r in rows[1:]])
        return data[:, [0, head.index(name)]]
    ref_u = column(os.path.join(HERE, "reference", "ghia1982_u_vertical_centreline.csv"),
                   "u_Re%d" % re_number)
    ref_v = column(os.path.join(HERE, "reference", "ghia1982_v_horizontal_centreline.csv"),
                   "v_Re%d" % re_number)
    return ref_u, ref_v


def main():
    ap = argparse.ArgumentParser(description="Lid-driven cavity centreline profiles")
    ap.add_argument("results", nargs="+")
    ap.add_argument("--re", type=int, required=True, choices=[100, 400, 1000])
    ap.add_argument("--out", required=True)
    ap.add_argument("--labels", nargs="+", default=None)
    ap.add_argument("--samples", type=int, default=401)
    args = ap.parse_args()

    labels = args.labels or (["CBS3D"] if len(args.results) == 1 else
                             ["CBS3D %d" % (k + 1) for k in range(len(args.results))])
    if len(labels) != len(args.results):
        sys.exit("ONE LABEL PER RESULT")

    lines = load_tool("plot_ldc_centerlines")
    ref_u, ref_v = load_reference(args.re)
    plt = cps.setup()

    # ================================
    # SAMPLE EVERY RESULT; ERRORS AT THE GHIA POINTS
    # ================================
    profiles = []
    rows = []
    for path, label in zip(args.results, labels):
        pieces, used = lines.read_result(path)
        ys, u, xs, v, _, _ = lines.profiles(pieces, None, args.samples)
        profiles.append((label, ys, u, xs, v))
        ok_u, ok_v = ~np.isnan(u), ~np.isnan(v)
        eu = np.interp(ref_u[:, 0], ys[ok_u], u[ok_u]) - ref_u[:, 1]
        ev = np.interp(ref_v[:, 0], xs[ok_v], v[ok_v]) - ref_v[:, 1]
        rows.append((label, np.abs(eu).max(), np.sqrt(np.mean(eu ** 2)),
                     np.abs(ev).max(), np.sqrt(np.mean(ev ** 2)),
                     np.nanmin(u), np.nanmax(v), np.nanmin(v)))
        print("%-16s max|du| %.4f  rms %.4f   max|dv| %.4f  rms %.4f   (%s)"
              % (label, rows[-1][1], rows[-1][2], rows[-1][3], rows[-1][4], used))

    folder = os.path.dirname(args.out)
    if folder:
        os.makedirs(folder, exist_ok=True)
    with open(args.out + "_errors.csv", "w") as f:
        f.write("# Re = %d; ERRORS AT THE GHIA ET AL. (1982) POINTS\n" % args.re)
        f.write("label,max_abs_du,rms_du,max_abs_dv,rms_dv,u_min,v_max,v_min\n")
        for r in rows:
            f.write("%s,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n" % r)
    with open(args.out + "_profiles.csv", "w") as f:
        f.write("label,y,u,x,v\n")
        for label, ys, u, xs, v in profiles:
            for k in range(len(ys)):
                f.write("%s,%.6e,%.6e,%.6e,%.6e\n" % (label, ys[k], u[k], xs[k], v[k]))

    # ================================
    # u ALONG THE VERTICAL CENTRELINE
    # ================================
    fig, ax = cps.figure()
    for k, (label, ys, u, xs, v) in enumerate(profiles):
        ax.plot(u, ys, **cps.line(k), label=label)
    ax.plot(ref_u[:, 1], ref_u[:, 0], **cps.marker(1), label="Ghia et al. (1982)")
    ax.set_xlabel("u/U")
    ax.set_ylabel("y/L")
    ax.set_ylim(0.0, 1.0)
    cps.legend(ax, loc="lower right")
    cps.save(fig, args.out + "_u")

    # ================================
    # v ALONG THE HORIZONTAL CENTRELINE
    # ================================
    fig, ax = cps.figure()
    for k, (label, ys, u, xs, v) in enumerate(profiles):
        ax.plot(xs, v, **cps.line(k), label=label)
    ax.plot(ref_v[:, 0], ref_v[:, 1], **cps.marker(1), label="Ghia et al. (1982)")
    ax.set_xlabel("x/L")
    ax.set_ylabel("v/U")
    ax.set_xlim(0.0, 1.0)
    cps.legend(ax, loc="lower left")
    cps.save(fig, args.out + "_v")
    print("WROTE  : %s_u, %s_v (.pdf/.png), %s_errors.csv, %s_profiles.csv"
          % ((args.out,) * 4))


if __name__ == "__main__":
    main()
