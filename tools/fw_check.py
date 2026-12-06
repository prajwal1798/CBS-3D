#!/usr/bin/env python3
# ================================
# FILE      : fw_check.py
# PURPOSE   : CHECK A FIRST-WALL RUN (cases/first_wall_fb) AGAINST THE HEAT
#             BALANCE AND THE FB PAPER (FEM / FB, TABLES 2 AND 3):
#               1. MASS FLOW AND HELIUM BULK TEMPERATURE AT SECTIONS ALONG THE
#                  CHANNEL (EACH LEG FOR THE BENT CHANNEL)
#               2. OUTLET ENTHALPY RISE AGAINST THE HEAT INPUT
#                  (q_w x HEATED AREA + Qv x SOLID VOLUME)
#               3. SOLID T_min, T_max AND WHERE, AGAINST THE PAPER
#               4. STRAIGHT CHANNEL: PERIMETER-MEAN WALL TEMPERATURE, LOCAL
#                  h = q / (T_w - T_b) AND Nu = h D_h / k AGAINST GNIELINSKI WITH
#                  COLEBROOK-WHITE f (AS THE FB PAPER; --eps ROUGHNESS, DEFAULT SMOOTH)
#                  (q FROM THE BULK ENTHALPY GRADIENT, PER UNIT PERIMETER)
#               5. STRAIGHT CHANNEL: DARCY f FROM THE MEAN PRESSURE GRADIENT
#                  (x = 0.4-0.9 m) AGAINST COLEBROOK-WHITE
#             AN UNHEATED LEAD-IN (x < 0, fw_straight_bl.geo) IS EXCLUDED FROM
#             THE HEAT INPUT AND THE SOLID EXTREMES
#
# USAGE     : python3 tools/fw_check.py RUN_DIR [--case straight|bent]
#                 [--qv 10.93e6] [--qw 5.0e5] [--eps 0] [--csv out.csv]
#             RUN_DIR = run_<case>_<job> (THE NEWEST .pvtu IS USED) OR A .pvtu
#             --qv 0 FOR THE RUNS WITHOUT VOLUMETRIC HEATING
# ================================

from __future__ import print_function

import argparse
import glob
import math
import os
import re as regex
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from heat_transfer_coefficient import read_mesh  # noqa: E402
from probe_vtu import sample  # noqa: E402

RHO, CP, K, MU = 6.60093, 5188.81, 0.24871, 3.13403e-5    # HELIUM, fw_*.matprop
MDOT, T_IN = 0.050, 573.15
A, B, T_WALL, H, L = 0.010, 0.015, 0.003, 0.021, 1.0
DH = 4.0 * A * B / (2.0 * (A + B))

# PAPER TABLES 2 AND 3: (FEM T_min, FEM T_max, FB T_min, FB T_max)
PAPER = {("straight", False): (578.10, 776.29, 578.37, 774.91),
         ("straight", True): (599.23, 799.69, 599.35, 798.27),
         ("bent", False): (584.70, 843.43, 585.67, 842.65),
         ("bent", True): (607.32, 906.37, 608.11, 904.22)}


def gnielinski(re, pr, eps=0.0):
    # AS THE FB PAPER: DARCY f FROM COLEBROOK-WHITE (ITERATED), eps = ROUGHNESS
    # (THE PAPER: "A SUFFICIENTLY SMALL VALUE"; SMOOTH = 0, WITHIN 0.1 % OF PETUKHOV)
    f = (0.79 * math.log(re) - 1.64) ** -2
    for _ in range(50):
        f = (-2.0 * math.log10(eps / DH / 3.7 + 2.51 / (re * math.sqrt(f)))) ** -2
    return f, (f / 8.0) * (re - 1000.0) * pr / (1.0 + 12.7 * math.sqrt(f / 8.0) * (pr ** (2.0 / 3.0) - 1.0))


def section(X, F, tets, x, y0, ny=61, nz=41):
    # BULK QUANTITIES OVER ONE CHANNEL SECTION (y0..y0+B, z = 8..18 mm) AT x
    zc0 = H - T_WALL - A
    ys = np.linspace(y0, y0 + B, ny)
    zs = np.linspace(zc0, zc0 + A, nz)
    Y, Z = np.meshgrid(ys, zs)
    V = sample(X, F, tets, np.c_[np.full(Y.size, x), Y.ravel(), Z.ravel()])
    u = np.nan_to_num(V[:, 0].reshape(nz, ny))
    t = np.nan_to_num(V[:, 3].reshape(nz, ny))
    q = np.trapezoid(np.trapezoid(u, ys, axis=1), zs)
    tb = np.trapezoid(np.trapezoid(u * t, ys, axis=1), zs) / q if q != 0.0 else float("nan")
    return RHO * q, tb


def wall_mean(X, Ts, tets, x, y0, n=200):
    # PERIMETER-MEAN WALL (SOLID SURFACE) TEMPERATURE: POINTS 1 um INSIDE THE SOLID
    zc0 = H - T_WALL - A
    e = 1.0e-6
    s = np.linspace(0.0, 1.0, n, endpoint=False) + 0.5 / n
    pts = np.vstack([np.c_[y0 + B * s, np.full(n, zc0 - e)], np.c_[y0 + B * s, np.full(n, zc0 + A + e)],
                     np.c_[np.full(n, y0 - e), zc0 + A * s], np.c_[np.full(n, y0 + B + e), zc0 + A * s]])
    w = np.r_[np.full(n, B), np.full(n, B), np.full(n, A), np.full(n, A)]
    T = sample(X, Ts[:, None], tets, np.c_[np.full(len(pts), x), pts])[:, 0]
    ok = np.isfinite(T)
    return np.sum(w[ok] * T[ok]) / np.sum(w[ok])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--case", choices=["straight", "bent"], default=None)
    ap.add_argument("--qv", type=float, default=10.93e6)
    ap.add_argument("--qw", type=float, default=5.0e5)
    ap.add_argument("--eps", type=float, default=0.0, help="wall roughness, m (Colebrook-White)")
    ap.add_argument("--csv", default=None)
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(args.run, "output", "*", "*_step_*.pvtu")))
    # ================================
    # GUARD: THE NEWEST VTU OF A RUNNING (OR CANCELLED) JOB IS A SNAPSHOT
    # ================================
    if files:
        log = os.path.join(args.run, "solver.out")
        text = open(log, errors="replace").read()[-200000:] if os.path.exists(log) else ""
        if not regex.search(r"stop reason\s*:", text):
            print("WARNING: THE RUN HAS NOT STOPPED ON ITS CRITERIA; %s IS A SNAPSHOT (OR THE JOB WAS CANCELLED)"
                  % os.path.basename(files[-1]))
        if files[-1].endswith("_step_00000000.pvtu"):
            sys.exit("REFUSED: ONLY THE INITIAL STATE (step 0) EXISTS YET; WAIT FOR THE NEXT VTU OR THE END OF THE RUN")
    path, X, T, U, _used, tets, mats, btri, bcid = read_mesh(files[-1] if files else args.run, "velocity",
                                                            "temperature")
    W = X[:, 1].max() - X[:, 1].min()
    case = args.case or ("bent" if W > 0.03 else "straight")
    # SPLIT CHT WALL MODEL: THE COOLANT TEMPERATURE AT THE INTERFACE NODES IS
    # fluid_temperature (THE NODAL temperature THERE IS THE STEEL SURFACE)
    try:
        TF = read_mesh(path, "velocity", "fluid_temperature")[2]
        print("COOLANT: fluid_temperature (split interface)")
    except Exception:
        TF = T
    F = np.c_[U, TF]
    print("FILE   : %s" % path)
    print("CASE   : %s, %s tetrahedra, Qv = %g W/m3, q_w = %g W/m2" % (case, format(len(tets), ","), args.qv, args.qw))

    # ================================
    # HEAT INPUT
    # ================================
    P = X[tets]
    vol = np.abs(np.einsum("ij,ij->i", P[:, 1] - P[:, 0], np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 0]))) / 6.0
    # HEATED SOLID ONLY: AN UNHEATED LEAD-IN (fw_straight_bl.geo, MATERIAL 2) LIES AT x < 0
    heated = (mats != 0) & (P[:, :, 0].mean(axis=1) > 0.0)
    lead = (mats != 0) & ~heated
    if lead.any():
        print("LEAD-IN: %s unheated solid tetrahedra at x < 0 excluded (x from %.3f m)"
              % (format(int(lead.sum()), ","), X[:, 0].min()))
    v_solid = vol[heated].sum()
    q_in = args.qw * L * W + args.qv * v_solid
    dt_bal = q_in / (MDOT * CP)
    print("HEAT   : %.1f W (surface %.1f, volumetric %.1f; solid volume %.4e m3) -> dT_b = %.2f K, T_out = %.2f K"
          % (q_in, args.qw * L * W, args.qv * v_solid, v_solid, dt_bal, T_IN + dt_bal))

    # ================================
    # SECTIONS
    # ================================
    rows = []
    if case == "straight":
        legs = [("channel", T_WALL)]
        xs = [1e-6, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, L - 1e-6]
    else:
        legs = [("inlet leg", 2.0 * T_WALL + B), ("outlet leg", T_WALL)]
        xs = [1e-6, 0.1, 0.25, 0.5, 0.75, 0.9, 0.97]
    print("\n%-10s %7s %10s %9s %10s" % ("leg", "x, m", "mdot, kg/s", "T_b, K", "Q_He, W"))
    for name, y0 in legs:
        for x in xs:
            m, tb = section(X, F, tets, x, y0)
            rows.append((name, x, abs(m), tb))
            print("%-10s %7.3f %10.5f %9.2f %10.1f" % (name, x, abs(m), tb, abs(m) * CP * (tb - T_IN)))
    out = rows[-1] if case == "straight" else [r for r in rows if r[0] == "outlet leg"][0]
    print("SAMPLED: outlet T_b = %.2f K, enthalpy rise %.1f W = %.4f of the heat input (mdot = %.5f)"
          % (out[3], out[2] * CP * (out[3] - T_IN), out[2] * CP * (out[3] - T_IN) / q_in, out[2]))
    # ================================
    # EXACT: P1 FLUXES INTEGRATED OVER THE INLET (511) AND OUTLET (520) FACE
    # TRIANGLES (THE GRID SAMPLING ABOVE MISSES PART OF THE NEAR-WALL LAYER OF
    # A STRUCTURED WALL MESH, ~1 % LOW ON fw_straight_bl*)
    # ================================
    for code, name in ((511, "INLET "), (520, "OUTLET")):
        tri = btri[bcid == code]
        if len(tri) == 0:
            continue
        pt = X[tri]
        nrm = 0.5 * np.cross(pt[:, 1] - pt[:, 0], pt[:, 2] - pt[:, 0])
        un = np.abs(np.einsum("ij,ij->i", U[tri].mean(axis=1), nrm))       # u.n x AREA, P1 MEAN
        mflux = RHO * un.sum()
        # ENTHALPY FLUX: P1 PRODUCT u T INTEGRATED EXACTLY ON EACH TRIANGLE
        ut = np.abs(np.einsum("ijk,ik->ij", U[tri], nrm / np.linalg.norm(nrm, axis=1)[:, None]))
        tt = TF[tri] - T_IN
        area = np.linalg.norm(nrm, axis=1)
        h = RHO * CP * area * (np.einsum("ij,ij->i", ut, tt) + ut.sum(1) * tt.sum(1)) / 12.0
        print("%s : EXACT mdot = %.6f kg/s, enthalpy rise %.1f W = %.4f of the heat input, T_b = %.2f K"
              % (name, mflux, h.sum(), h.sum() / q_in, T_IN + h.sum() / (mflux * CP)))

    # ================================
    # SOLID EXTREMES
    # ================================
    sol = np.unique(tets[heated])
    i0, i1 = sol[np.argmin(T[sol])], sol[np.argmax(T[sol])]
    ref = PAPER.get((case, args.qv > 0.0))
    print("\nSOLID  : T_min %.2f K at (%.4f, %.4f, %.4f)   T_max %.2f K at (%.4f, %.4f, %.4f)"
          % (T[i0], X[i0, 0], X[i0, 1], X[i0, 2], T[i1], X[i1, 0], X[i1, 1], X[i1, 2]))
    if ref:
        print("PAPER  : FEM T_min %.2f, T_max %.2f   FB T_min %.2f, T_max %.2f" % ref)
        print("CBS3D - FEM: T_min %+.2f K, T_max %+.2f K (%+.2f %% of the FEM rise above the inlet)"
              % (T[i0] - ref[0], T[i1] - ref[1], 100.0 * (T[i1] - ref[1]) / (ref[1] - T_IN)))

    # ================================
    # STRAIGHT: LOCAL h AND Nu
    # ================================
    if case == "straight":
        re = MDOT * DH / (A * B * MU)
        pr = MU * CP / K
        f, nu_g = gnielinski(re, pr, args.eps)
        print("\nNUSSELT: Re = %.0f, Pr = %.3f; Gnielinski + Colebrook (eps = %g m) f = %.5f, Nu = %.1f, h = %.0f W/m2K"
              % (re, pr, args.eps, f, nu_g, nu_g * K / DH))
        print("         Dittus-Boelter (heating) Nu = %.1f; Colburn analogy (f/8) Re Pr^(1/3) = %.1f"
              % (0.023 * re ** 0.8 * pr ** 0.4, f / 8.0 * re * pr ** (1.0 / 3.0)))
        print("%7s %9s %9s %11s %9s %8s" % ("x, m", "T_b, K", "T_w, K", "q, W/m2", "h, W/m2K", "Nu"))
        per = 2.0 * (A + B)
        xb = np.array([r[1] for r in rows])
        tb = np.array([r[3] for r in rows])
        nus = []
        for x in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9):
            j = int(np.argmin(abs(xb - x)))
            dtdx = (tb[j + 1] - tb[j - 1]) / (xb[j + 1] - xb[j - 1])
            q = MDOT * CP * dtdx / per
            tw = wall_mean(X, T, tets, x, T_WALL)
            h = q / (tw - tb[j])
            print("%7.3f %9.2f %9.2f %11.0f %9.0f %8.1f" % (x, tb[j], tw, q, h, h * DH / K))
            nus.append(h * DH / K) if x >= 0.3 else None
        print("MEAN   : Nu over x = 0.3-0.9 = %.1f (%.2f x Gnielinski)" % (np.mean(nus), np.mean(nus) / nu_g))

        # ================================
        # FRICTION FACTOR FROM THE MEAN PRESSURE GRADIENT (x = 0.4-0.9 m)
        # ================================
        try:
            PR = read_mesh(path, "velocity", "pressure")[2]
            pm = []
            for x in (0.4, 0.9):
                zc0 = H - T_WALL - A
                ys, zs = np.linspace(T_WALL, T_WALL + B, 31)[1:-1], np.linspace(zc0, zc0 + A, 21)[1:-1]
                Y, Z = np.meshgrid(ys, zs)
                v = sample(X, PR[:, None], tets, np.c_[np.full(Y.size, x), Y.ravel(), Z.ravel()])[:, 0]
                pm.append(np.nanmean(v))
            # THE VTU pressure IS KINEMATIC (p / rho: MOMENTUM IS SOLVED PER UNIT MASS)
            ub = MDOT / (RHO * A * B)
            dpdx = RHO * (pm[1] - pm[0]) / 0.5
            f_cfd = -dpdx * DH / (0.5 * RHO * ub * ub)
            print("FRICTION: dp/dx = %.1f Pa/m -> Darcy f = %.5f (Colebrook %.5f, %.3f x)"
                  % (dpdx, f_cfd, f, f_cfd / f))
        except Exception as exc:
            print("FRICTION: not evaluated (%s)" % exc)

    if args.csv:
        with open(args.csv, "w") as fo:
            fo.write("leg,x_m,mdot_kg_s,Tb_K\n")
            for r in rows:
                fo.write("%s,%.6f,%.6f,%.4f\n" % r)
        print("WROTE  : %s" % args.csv)


if __name__ == "__main__":
    main()
