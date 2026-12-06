#!/usr/bin/env python3
# ================================
# FILE      : fw_paper_plots.py
# PURPOSE   : CBS3D (CFD, CHT) AGAINST THE FLUX-BALANCE PAPER, STRAIGHT FIRST-
#             WALL CHANNEL, FIGURE BY FIGURE (PAPER FIGS. 8-12), IN THE STYLE
#             OF tools/cbs_plotstyle.py:
#               FEM (ANSYS)   BLACK SOLID LINE
#               FB            BLUE OPEN SYMBOLS
#               CBS3D         RED SOLID LINE
#             PLANES / CASES ARE LABELLED ON THE PLOT. THE FB AND FEM DATA ARE
#             THE AUTHORS' DATA WORKBOOK (tools/fb_xlsx_reference.py,
#             cases/first_wall_fb/reference/xlsx/fb_fig*.csv); --ref
#             cases/first_wall_fb/reference/pdf USES THE PDF VECTOR EXTRACTION.
#
#             F08a/F08b  TOP SURFACE z = 21 mm ACROSS y AT x = 0 AND x = 1 m
#             F09a/F09b  STEEL AT z = 18 mm ACROSS y AT x = 0 AND x = 1 m
#             F10        TOP EDGE y = 0, z = 21 mm ALONG x (BOTH CASES)
#             F11        HELIUM BULK TEMPERATURE ALONG x (BOTH CASES)
#             F12        CBS3D TEMPERATURE AT THE INLET PLANE x = 0 (WITH Qv),
#                        COLOUR SCALE OF THE PAPER (599.23-799.69 K)
#             data/F*_cbs3d.csv  THE CBS3D CURVES (FOR THE AUTHORS)
#
# USAGE     : python3 tools/fw_paper_plots.py --noqv RUN_A --qv RUN_B --postproc ROOT
#             RUN = run_<case>_<job> (NEWEST .pvtu; WARNS IF THE RUN HAS NOT
#             STOPPED ON ITS CRITERIA) OR A .pvtu
#             ROOT FROM: python3 tools/postproc_layout.py init fw ROOT
# ================================

from __future__ import print_function

import argparse
import csv
import glob
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from heat_transfer_coefficient import read_mesh  # noqa: E402
from probe_vtu import sample  # noqa: E402
from fw_check import section, T_IN  # noqa: E402
import cbs_plotstyle as ps  # noqa: E402
import postproc_layout as layout  # noqa: E402

E = 1.0e-6                      # SAMPLING OFFSET INTO THE STEEL / OFF THE END PLANES
H, ZI, W, L = 0.021, 0.018, 0.021, 1.0
FEM = dict(color=ps.COLORS[0], ls="-", lw=1.3)
CBS = dict(color=ps.COLORS[1], ls="-", lw=1.6)


def fb_symbol(marker="s"):
    # OPEN MARKERS, THIN EDGES; A STAR IS DRAWN SLIGHTLY LARGER TO MATCH THE OTHERS
    return dict(ls="none", marker=marker, ms=7.5 if marker == "*" else 5.5, mfc="none",
                mec=ps.COLORS[2], mew=0.9)


def read_ref(ref_dir, fid):
    out = {}
    with open(os.path.join(ref_dir, "fb_%s.csv" % fid)) as f:
        for row in csv.reader(r for r in f if not r.startswith("#")):
            if row[0] == "series":
                continue
            out.setdefault(row[0], []).append((float(row[1]), float(row[2])))
    return {k: np.array(v) for k, v in out.items()}


def load(run):
    files = sorted(glob.glob(os.path.join(run, "output", "*", "*_step_*.pvtu")))
    path = files[-1] if files else run
    if files:
        log = os.path.join(run, "solver.out")
        text = open(log, errors="replace").read()[-200000:] if os.path.exists(log) else ""
        if not re.search(r"stop reason\s*:", text):
            print("WARNING: %s HAS NOT STOPPED ON ITS CRITERIA: %s IS A SNAPSHOT (OR THE RUN WAS CANCELLED)"
                  % (run, os.path.basename(path)), file=sys.stderr)
    if path.endswith("_step_00000000.pvtu"):
        sys.exit("REFUSED: %s IS THE INITIAL STATE" % path)
    p, X, T, U, _u, tets, mats, _b, _c = read_mesh(path, "velocity", "temperature")
    try:
        TF = read_mesh(path, "velocity", "fluid_temperature")[2]
    except Exception:
        TF = T
    print("READ   : %s (%s tets)" % (p, format(len(tets), ",")), file=sys.stderr)
    return dict(path=p, X=X, T=T, U=U, TF=TF, tets=tets, mats=mats)


def line(m, pts):
    return sample(m["X"], m["T"][:, None], m["tets"], pts)[:, 0]


def across_y(m, x, z, n=211):
    y = np.linspace(E, W - E, n)
    return y, line(m, np.c_[np.full(n, x), y, np.full(n, z)])


def write_csv(path, header, cols):
    with open(path, "w") as f:
        f.write(header + "\n")
        for row in zip(*cols):
            f.write(",".join("%.6g" % v for v in row) + "\n")


def frame(ax, xlabel, ylabel, xlim, ylim, ystep):
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_yticks(np.arange(ylim[0], ylim[1] + 0.1, ystep))


# FIGS. 10-11: BOTH CASES ON ONE AXES, TOLD APART BY LINE STYLE AND MARKER
# (NO TEXT INSIDE THE AXES): (CASE, FEM SERIES, FB SERIES, FB MARKER, LINE STYLE, LABEL)
CASE_STYLES = (("noqv", "FEM", "FB", "o", "-", "without Q$_\\mathrm{v}$"),
               ("qv", "FEM Qv", "FB Qv", "*", "--", "with Q$_\\mathrm{v}$"))


def finish_cases(ax, title):
    # SIX ENTRIES, ORDERED FEM / FB / CBS3D IN COLUMNS, CASES IN ROWS, BELOW THE AXES
    ax.set_title(title)
    h, lab = ax.get_legend_handles_labels()
    order = [0, 3, 1, 4, 2, 5]
    ax.legend([h[i] for i in order], [lab[i] for i in order], loc="upper center",
              bbox_to_anchor=(0.5, -0.15), ncol=3, columnspacing=1.2, handlelength=2.6)


def finish(ax, title):
    # TITLE ABOVE, LEGEND BELOW THE AXES IN ONE ROW: NOTHING COVERS THE DATA
    ax.set_title(title)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3, columnspacing=1.6, handlelength=2.6)


def ylimits(values, step=20.0):
    lo, hi = np.nanmin(values), np.nanmax(values)
    return np.floor((lo - 5.0) / step) * step, np.ceil((hi + 5.0) / step) * step


def planes_figure(plt, m, ref, z, title, out, data_out, legend_loc):
    # INLET AND OUTLET PLANES ACROSS y; FEM, FB, CBS3D
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    allv = []
    rows = []
    for plane, x, fem, fb, mk in (("inlet", E, "FEM inlet", "FB inlet", "s"),
                                  ("outlet", L - E, "FEM outlet", "FB outlet", "s")):
        y, t = across_y(m, x, z)
        rows.append((y, t))
        ax.plot(ref[fem][:, 0], ref[fem][:, 1], **FEM, label="FEM (Ansys)" if plane == "inlet" else None)
        ax.plot(ref[fb][:, 0], ref[fb][:, 1], **fb_symbol(mk), label="FB" if plane == "inlet" else None)
        ax.plot(y, t, **CBS, label="CBS3D (CFD, CHT)" if plane == "inlet" else None)
        allv += [ref[fem][:, 1], ref[fb][:, 1], t]
        top = max(ref[fem][:, 1].max(), t.max())
        ax.text(0.0105, top + 2.5, "x = %s" % ("0, inlet" if plane == "inlet" else "1 m, outlet"),
                ha="center", va="bottom")
    lo, hi = ylimits(np.concatenate(allv))
    frame(ax, ps.label("y", "m"), ps.label("T", "K"), (0.0, 0.025), (lo, hi + 10.0), 20.0)
    ax.set_xticks(np.arange(0.0, 0.0251, 0.005))
    finish(ax, title)
    ps.save(fig, out, source=os.path.basename(m["path"]))
    plt.close(fig)
    write_csv(data_out, "y_m,T_inlet_K,T_outlet_K", [rows[0][0], rows[0][1], rows[1][1]])


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--noqv", required=True)
    ap.add_argument("--qv", required=True)
    ap.add_argument("--postproc", required=True)
    ap.add_argument("--ref", default=os.path.join(here, "..", "cases", "first_wall_fb", "reference", "xlsx"))
    args = ap.parse_args()

    root = os.path.abspath(args.postproc)
    data = os.path.join(root, "data")
    os.makedirs(data, exist_ok=True)
    runs = {"noqv": load(args.noqv), "qv": load(args.qv)}
    plt = ps.apply()

    # ================================
    # FIGS. 8 AND 9: PLANES ACROSS y
    # ================================
    for fid, z, case, title in (("08a", H - E, "noqv", "Top surface, without Q$_\\mathrm{v}$"),
                                ("08b", H - E, "qv", "Top surface, with Q$_\\mathrm{v}$"),
                                ("09a", ZI + E, "noqv", "z = 18 mm, without Q$_\\mathrm{v}$"),
                                ("09b", ZI + E, "qv", "z = 18 mm, with Q$_\\mathrm{v}$")):
        planes_figure(plt, runs[case], read_ref(args.ref, "fig" + fid), z, title,
                      layout.path("fw", root, "F" + fid), os.path.join(data, "F%s_cbs3d.csv" % fid), "center")

    # ================================
    # FIG. 10: TOP EDGE ALONG x
    # ================================
    ref = read_ref(args.ref, "fig10")
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    xs = np.linspace(E, L - E, 401)
    cols = [xs]
    for case, fem, fb, mk, ls, tag in CASE_STYLES:
        t = line(runs[case], np.c_[xs, np.full(len(xs), E), np.full(len(xs), H - E)])
        cols.append(t)
        ax.plot(ref[fem][:, 0], ref[fem][:, 1], **dict(FEM, ls=ls), label="FEM, " + tag)
        ax.plot(ref[fb][::2, 0], ref[fb][::2, 1], **fb_symbol(mk), label="FB, " + tag)
        ax.plot(xs, t, **dict(CBS, ls=ls), label="CBS3D, " + tag)
    frame(ax, ps.label("x", "m"), ps.label("T", "K"), (0.0, 1.0), (720.0, 820.0), 20.0)
    finish_cases(ax, "Top edge (y = 0, z = 21 mm)")
    ps.save(fig, layout.path("fw", root, "F10"), source="%s, %s" % (
        os.path.basename(runs["noqv"]["path"]), os.path.basename(runs["qv"]["path"])))
    plt.close(fig)
    write_csv(os.path.join(data, "F10_cbs3d.csv"), "x_m,T_noqv_K,T_qv_K", cols)

    # ================================
    # FIG. 11: HELIUM BULK TEMPERATURE ALONG x
    # ================================
    ref = read_ref(args.ref, "fig11")
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    xb = np.r_[E, np.linspace(0.025, 0.975, 39), L - E]
    cols = [xb]
    for case, fem, fb, mk, ls, tag in CASE_STYLES:
        m = runs[case]
        F = np.c_[m["U"], m["TF"]]
        tb = np.array([section(m["X"], F, m["tets"], x, 0.003)[1] for x in xb])
        cols.append(tb)
        k = max(1, len(ref[fb]) // 14)
        ax.plot(ref[fem][:, 0], ref[fem][:, 1], **dict(FEM, ls=ls), label="FEM, " + tag)
        ax.plot(ref[fb][::k, 0], ref[fb][::k, 1], **fb_symbol(mk), label="FB, " + tag)
        ax.plot(xb, tb, **dict(CBS, ls=ls), label="CBS3D, " + tag)
    frame(ax, ps.label("x", "m"), ps.label("T$_\\mathrm{b}$", "K"), (0.0, 1.0), (570.0, 630.0), 10.0)
    finish_cases(ax, "Helium bulk temperature")
    ps.save(fig, layout.path("fw", root, "F11"), source="%s, %s" % (
        os.path.basename(runs["noqv"]["path"]), os.path.basename(runs["qv"]["path"])))
    plt.close(fig)
    write_csv(os.path.join(data, "F11_cbs3d.csv"), "x_m,Tb_noqv_K,Tb_qv_K", cols)

    # ================================
    # FIG. 12: INLET PLANE, WITH Qv, PAPER COLOUR SCALE
    # ================================
    m = runs["qv"]
    n = 421
    ys = np.linspace(E, W - E, n)
    zs = np.linspace(E, H - E, n)
    Y, Z = np.meshgrid(ys, zs)
    T = sample(m["X"], m["T"][:, None], m["tets"], np.c_[np.full(Y.size, E), Y.ravel(), Z.ravel()])[:, 0]
    T = T.reshape(n, n)
    channel = (Y > 0.003) & (Y < 0.018) & (Z > 0.008) & (Z < 0.018)
    T = np.ma.masked_where(channel | ~np.isfinite(T), T)
    levels = np.linspace(599.23, 799.69, 41)
    fig, ax = plt.subplots(figsize=(5.4, 5.2))
    cs = ax.contourf(Y * 1e3, Z * 1e3, np.clip(T, levels[0], levels[-1]), levels=levels, cmap="jet")
    ax.set_aspect("equal")
    ax.set_xlabel(ps.label("y", "mm"))
    ax.set_ylabel(ps.label("z", "mm"))
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_yticks([0, 5, 10, 15, 20])
    cb = fig.colorbar(cs, ax=ax, ticks=[599.23, 649.35, 699.46, 749.58, 799.69], format="%.2f",
                      fraction=0.046, pad=0.04)
    cb.set_label(ps.label("T", "K"))
    ax.text(10.5, 13.0, "helium", ha="center", va="center")
    ax.set_title("CBS3D, inlet plane x = 0, with Q$_\\mathrm{v}$\n(range %.1f-%.1f K)" % (T.min(), T.max()))
    ps.save(fig, layout.path("fw", root, "F12"), source=os.path.basename(m["path"]))
    plt.close(fig)
    print("DONE   : %s" % root)


if __name__ == "__main__":
    main()
