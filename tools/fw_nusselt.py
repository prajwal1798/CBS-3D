#!/usr/bin/env python3
# ================================
# FILE      : fw_nusselt.py
# PURPOSE   : HEAT-TRANSFER COEFFICIENT OF THE STRAIGHT FIRST-WALL CHANNEL
#             (cases/first_wall_fb), CBS3D AGAINST THE CONSTANT GNIELINSKI h
#             OF THE FB / FEM MODELS (NASA STYLE, tools/cbs_plotstyle.py):
#               F13  PERIMETER-MEAN Nu(x) AND h(x) ALONG THE HEATED LENGTH,
#                    BOTH RUNS (THERMAL ENTRANCE FROM x = 0)
#                      T_b(x)  HELIUM BULK (fw_check.section)
#                      q(x)    = mdot c_p dT_b/dx / PERIMETER
#                      T_w(x)  PERIMETER-MEAN STEEL SURFACE (fw_check.wall_mean)
#                      h = q / (T_w - T_b),  Nu = h D_h / k
#               F14  (a) WALL HEAT FLUX AND (b) LOCAL h AROUND THE CHANNEL
#                    PERIMETER AT x = --xp (0.8 m); h ONLY WHERE THE WALL IS
#                    HEATED (T_w - T_b >= 25 % OF ITS MAXIMUM)
#                      q_w   STEEL CONDUCTION AT THE WALL, k_s dT/dn (LEAST-SQUARES
#                            SLOPE OVER 0-1 mm INTO THE STEEL, +-0.5 mm MOVING
#                            AVERAGE ALONG THE WALL), NOT THE WALL MODEL
#                      h     = q_w / (T_w - T_b(x)); CORNERS (0.5 mm) EXCLUDED
#                      s     PERIMETER COORDINATE FROM THE BOTTOM-LEFT CHANNEL
#                            CORNER: BOTTOM 0-15, RIGHT 15-25, TOP 25-40 (UNDER
#                            THE HEATED FACE), LEFT 40-50 mm
#             DATA: <ROOT>/data/F13_cbs3d.csv, F14_cbs3d.csv
#
# USAGE     : python3 tools/fw_nusselt.py --noqv RUN --qv RUN --postproc ROOT [--xp 0.8]
#             ROOT FROM: python3 tools/postproc_layout.py init fw ROOT
# ================================

from __future__ import print_function

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_vtu import sample  # noqa: E402
from fw_check import A, B, CP, DH, H, K, MDOT, MU, T_WALL, gnielinski, section, wall_mean  # noqa: E402
from fw_paper_plots import CBS, FEM, frame, finish, load, write_csv  # noqa: E402
import cbs_plotstyle as ps  # noqa: E402
import postproc_layout as layout  # noqa: E402

K_STEEL = 28.3
PER = 2.0 * (A + B)
ZC0, ZC1 = H - T_WALL - A, H - T_WALL


def nusselt_along_x(m, xs):
    F = np.c_[m["U"], m["TF"]]
    tb = np.array([section(m["X"], F, m["tets"], x, T_WALL)[1] for x in xs])
    tw = np.array([wall_mean(m["X"], m["T"], m["tets"], x, T_WALL) for x in xs])
    q = MDOT * CP * np.gradient(tb, xs) / PER
    h = q / (tw - tb)
    return tb, tw, q, h, h * DH / K


def perimeter_points(ds=2.5e-4, corner=5.0e-4):
    # (s, WALL POINT, INWARD NORMAL INTO THE STEEL) AROUND THE CHANNEL
    out = []
    y0, y1 = T_WALL, T_WALL + B
    for s0, p0, t, n, length in ((0.0, (y0, ZC0), (1.0, 0.0), (0.0, -1.0), B),       # BOTTOM
                                 (B, (y1, ZC0), (0.0, 1.0), (1.0, 0.0), A),          # RIGHT
                                 (A + B, (y1, ZC1), (-1.0, 0.0), (0.0, 1.0), B),     # TOP
                                 (A + 2 * B, (y0, ZC1), (0.0, -1.0), (-1.0, 0.0), A)):  # LEFT
        for d in np.arange(corner, length - corner + 1e-12, ds):
            out.append((s0 + d, p0[0] + d * t[0], p0[1] + d * t[1], n[0], n[1]))
    return np.array(out)


def smooth(v, s, half=5.0e-4):
    # MOVING AVERAGE OVER +-half ALONG s, WITHIN EACH WALL (NO AVERAGING ACROSS A CORNER)
    wall = np.searchsorted(np.array([B, A + B, A + 2 * B]), s)
    out = np.empty_like(v)
    for i in range(len(v)):
        k = (np.abs(s - s[i]) <= half) & (wall == wall[i])
        out[i] = np.nanmean(v[k])
    return out


def local_h(m, x, tb):
    # STEEL-SIDE WALL FLUX: LEAST-SQUARES SLOPE OF T OVER 0-1 mm INTO THE STEEL
    # (SPANS 1-2 ELEMENTS, SO THE PIECEWISE-LINEAR P1 GRADIENT DOES NOT ZIGZAG),
    # THEN A +-0.5 mm MOVING AVERAGE ALONG THE WALL. n POINTS INTO THE STEEL:
    # FLUX INTO THE HELIUM = (-k grad T).(-n) = k dT/dn. WITH Qv THE FLUX GROWS BY
    # Qv x DEPTH INTO THE STEEL: <= 1.1 % OF q OVER THE 0.5 mm MEAN DEPTH.
    P = perimeter_points()
    depths = np.linspace(0.0, 1.0e-3, 6)
    depths[0] = 1.0e-6
    T = np.array([sample(m["X"], m["T"][:, None], m["tets"],
                         np.c_[np.full(len(P), x), P[:, 1] + d * P[:, 3], P[:, 2] + d * P[:, 4]])[:, 0]
                  for d in depths])
    slope = np.polyfit(depths, T, 1)[0]
    q = smooth(K_STEEL * slope, P[:, 0])
    tw = T[0]
    return P[:, 0], tw, q, q / (tw - tb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--noqv", required=True)
    ap.add_argument("--qv", required=True)
    ap.add_argument("--postproc", required=True)
    ap.add_argument("--xp", type=float, default=0.8, help="x of the perimeter profile (m)")
    ap.add_argument("--length", type=float, default=1.0, help="heated length (m)")
    args = ap.parse_args()
    root = os.path.abspath(args.postproc)
    data = os.path.join(root, "data")
    os.makedirs(data, exist_ok=True)
    plt = ps.apply()
    runs = {"noqv": load(args.noqv), "qv": load(args.qv)}
    re_ = MDOT * DH / (A * B * MU)
    pr = MU * CP / K
    f, nu_g = gnielinski(re_, pr)
    h_g = nu_g * K / DH
    print("GNIELINSKI: Re %.0f, Pr %.3f, f %.5f, Nu %.1f, h %.0f W/m2K" % (re_, pr, f, nu_g, h_g))

    # ================================
    # F13: Nu(x) AND h(x)
    # ================================
    L = args.length
    xs = np.unique(np.r_[np.array([0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08]) * L,
                         np.linspace(0.1, 0.95, 18) * L])
    res = {c: nusselt_along_x(m, xs) for c, m in runs.items()}
    fig, ax = plt.subplots(figsize=(7.2, 5.6))
    ax.axhline(nu_g, **FEM, label="Gnielinski (FEM, FB)")
    styles = {"noqv": dict(CBS, label="CBS3D, without Q$_\\mathrm{v}$"),
              "qv": dict(CBS, ls="--", label="CBS3D, with Q$_\\mathrm{v}$")}
    for c in ("noqv", "qv"):
        ax.plot(xs, res[c][4], **styles[c])
    nu_max = max(np.nanmax(res[c][4]) for c in res)
    top = np.ceil(max(nu_max, nu_g) * 1.05 / 50.0) * 50.0
    frame(ax, ps.label("x", "m"), "Nu", (0.0, L), (0.0, top), 50.0)
    # THE MAIN AXIS DRAWS NO RIGHT-HAND TICKS: THEY WOULD SIT AT Nu 50, 100, ...
    # NEXT TO THE h TICKS OF THE SECONDARY AXIS
    ax.tick_params(axis="y", which="both", right=False)
    sec = ax.secondary_yaxis("right", functions=(lambda nu: nu * K / DH, lambda h: h * DH / K))
    sec.set_ylabel(ps.label("h", "W/m$^2$K"))
    finish(ax, "Heat-transfer coefficient along the channel")
    stem = layout.path("fw", root, "F13")
    ps.save(fig, stem, source="%s, %s" % (os.path.basename(runs["noqv"]["path"]),
                                           os.path.basename(runs["qv"]["path"])))
    plt.close(fig)
    write_csv(os.path.join(data, "F13_cbs3d.csv"),
              "x_m,Tb_noqv_K,Tw_noqv_K,q_noqv_W_m2,h_noqv_W_m2K,Nu_noqv,Tb_qv_K,Tw_qv_K,q_qv_W_m2,h_qv_W_m2K,Nu_qv",
              [xs] + list(res["noqv"]) + list(res["qv"]))
    for c in ("noqv", "qv"):
        nu = res[c][4]
        mid = (xs >= 0.3 * L) & (xs <= 0.9 * L)
        print("F13 %-4s: Nu(x = %.4f) %.1f, Nu(0.1 L) %.1f, mean Nu over 0.3-0.9 L %.1f (%.3f x Gnielinski)"
              % (c, xs[0], nu[0], np.interp(0.1 * L, xs, nu), nu[mid].mean(), nu[mid].mean() / nu_g))

    # ================================
    # F14: LOCAL h AROUND THE PERIMETER AT x = xp
    # ================================
    # (a) WALL HEAT FLUX q_w(s): ALWAYS DEFINED
    # (b) LOCAL h = q_w / (T_w - T_b): ONLY WHERE THE WALL IS HEATED; WHERE
    #     T_w - T_b IS BELOW 25 % OF ITS PERIMETER MAXIMUM (E.G. THE BOTTOM WALL
    #     WITHOUT Qv, q_w -> 0 AND T_w -> T_b) THE RATIO IS ILL-CONDITIONED AND
    #     IS NOT DRAWN
    fig, (axq, ax) = plt.subplots(2, 1, figsize=(7.2, 9.6), sharex=True)
    cols = []
    hs = []
    for c, ls in (("noqv", "-"), ("qv", "--")):
        m = runs[c]
        tb = section(m["X"], np.c_[m["U"], m["TF"]], m["tets"], args.xp, T_WALL)[1]
        s, tw, q, h = local_h(m, args.xp, tb)
        cols += [tw, q, h] if cols else [s, tw, q, h]
        dt = tw - tb
        hm = np.where(dt >= 0.25 * np.nanmax(dt), h, np.nan)
        hs.append(hm)
        axq.plot(s * 1e3, q / 1e3, **dict(CBS, ls=ls, label=styles[c]["label"]))
        ax.plot(s * 1e3, hm, **dict(CBS, ls=ls))
        q_mean = np.trapezoid(q, s) / (s[-1] - s[0])
        print("F14 %-4s: x = %.2f m, T_b %.2f K, h %.0f..%.0f W/m2K where defined (%.0f %% of the perimeter), "
              "perimeter-mean q %.0f W/m2" % (c, args.xp, tb, np.nanmin(hm), np.nanmax(hm),
                                             100.0 * np.isfinite(hm).mean(), q_mean))
    ax.axhline(h_g, **FEM, label="Gnielinski (FEM, FB)")
    for a in (axq, ax):
        for edge in (15.0, 25.0, 40.0):
            a.axvline(edge, color="0.6", lw=0.8, ls=":")
    qmax = np.ceil(max(np.nanmax(cols[2]), np.nanmax(cols[5])) / 1e3 * 1.1 / 100.0) * 100.0
    qmin = min(0.0, np.floor(min(np.nanmin(cols[2]), np.nanmin(cols[5])) / 1e3 / 100.0) * 100.0)
    axq.set_ylim(qmin, qmax)
    axq.set_ylabel(ps.label("q$_\\mathrm{w}$", "kW/m$^2$"))
    axq.set_title("Wall heat flux and local h around the channel, x = %.2f m" % args.xp)
    hmax = np.ceil(np.nanmax([np.nanmax(hs[0]), np.nanmax(hs[1]), h_g]) * 1.1 / 1000.0) * 1000.0
    frame(ax, ps.label("s", "mm"), ps.label("h", "W/m$^2$K"), (0.0, 50.0), (0.0, hmax), 1000.0)
    for x0, name in ((7.5, "bottom"), (20.0, "side"), (32.5, "top (heated)"), (45.0, "side")):
        axq.text(x0, qmin + 0.04 * (qmax - qmin), name, ha="center", va="bottom")
    ax.set_xticks(np.arange(0.0, 50.1, 10.0))
    handles = axq.get_legend_handles_labels()[0] + ax.get_legend_handles_labels()[0]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=3,
              columnspacing=1.6, handlelength=2.6)
    ps.save(fig, layout.path("fw", root, "F14"), source="%s, %s" % (
        os.path.basename(runs["noqv"]["path"]), os.path.basename(runs["qv"]["path"])))
    plt.close(fig)
    write_csv(os.path.join(data, "F14_cbs3d.csv"),
              "s_m,Tw_noqv_K,qw_noqv_W_m2,h_noqv_W_m2K,Tw_qv_K,qw_qv_W_m2,h_qv_W_m2K", cols)
    print("DONE   : %s" % root)


if __name__ == "__main__":
    main()
