#!/usr/bin/env python3
# ================================
# FILE      : fw_wall_law.py
# PURPOSE   : WALL-LAW CHECK OF A STRAIGHT FIRST-WALL RUN
#             (cases/first_wall_fb): VELOCITY AND TEMPERATURE PROFILES ALONG
#             THE NORMAL FROM THE CENTRE OF A CHANNEL WALL, IN WALL UNITS,
#             AGAINST THE LOG LAW AND KADER'S LAW.
#               u_tau : LOCAL, FROM THE LOG-LAYER SLOPE du/dln y = u_tau/kappa
#                       (y = 0.2-1 mm); ALSO THE PERIMETER MEAN FROM THE PRESSURE
#                       GRADIENT (KINEMATIC VTU pressure x rho; FORCE BALANCE OF THE
#                       DEVELOPED FLOW, tau_w = -dp/dx A / P), INDEPENDENT OF
#                       THE WALL MODEL; THE LOCAL tau_w AT THE WALL CENTRE IS A
#                       FEW PER CENT ABOVE THE PERIMETER MEAN
#               q_w   : FROM THE STEEL TEMPERATURE GRADIENT AT THAT WALL POINT
#                       (k_s dT/dn, ONE-SIDED, 0.2 AND 0.4 mm INTO THE STEEL),
#                       INDEPENDENT OF THE WALL MODEL
#               u+ = u / u_tau,  T+ = rho c_p u_tau (T_w - T) / q_w,
#               y+ = y u_tau / nu
#             PRINTS THE TABLE, WRITES CSV; PLOTTING CODE: --plot
#             THE SAMPLE NODE OF THE WALL MODEL IS THE FIRST POINT OFF THE
#             WALL; THE POINTS BEYOND IT ARE RESOLVED BY SA (MIXING LENGTH
#             kappa y IN THE LOG LAYER) AND Pr_t = 0.85.
#
# USAGE     : python3 tools/fw_wall_law.py RUN_DIR [--x 0.8] [--dx 0.1] [--wall top|bottom|side]
#                 [--csv out.csv] [--plot out.png]
# ================================

from __future__ import print_function

import argparse
import glob
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fw_check import A, B, CP, H, K, MDOT, MU, RHO, T_WALL  # noqa: E402
from heat_transfer_coefficient import read_mesh  # noqa: E402
from probe_vtu import sample  # noqa: E402

K_STEEL = 28.3
KAPPA, B_LOG, PR_T = 0.41, 5.0, 0.85


def kader(yp, pr):
    g = 0.01 * (pr * yp) ** 4 / (1.0 + 5.0 * pr ** 3 * yp)
    beta = (3.85 * pr ** (1.0 / 3.0) - 1.3) ** 2 + 2.12 * math.log(pr)
    return pr * yp * math.exp(-g) + (2.12 * math.log(1.0 + yp) + beta) * math.exp(-1.0 / max(g, 1e-300))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--x", type=float, default=0.8)
    ap.add_argument("--dx", type=float, default=0.1, help="half window for dp/dx (m)")
    ap.add_argument("--wall", choices=["top", "bottom", "side"], default="top")
    ap.add_argument("--csv", default=None)
    ap.add_argument("--plot", default=None)
    args = ap.parse_args()
    files = sorted(glob.glob(os.path.join(args.run, "output", "*", "*_step_*.pvtu")))
    path = files[-1] if files else args.run
    path, X, P, U, _u, tets, _m, _b, _c = read_mesh(path, "velocity", "pressure")
    T = read_mesh(path, "velocity", "temperature")[2]
    try:
        TF = read_mesh(path, "velocity", "fluid_temperature")[2]
    except Exception:
        TF = T
    nu = MU / RHO
    zc0, zc1 = H - T_WALL - A, H - T_WALL

    # ================================
    # u_tau FROM THE MEAN PRESSURE GRADIENT AROUND x
    # ================================
    ys, zs = np.linspace(T_WALL, T_WALL + B, 31)[1:-1], np.linspace(zc0, zc1, 21)[1:-1]
    Y, Z = np.meshgrid(ys, zs)
    pm = []
    for x in (args.x - args.dx, args.x + args.dx):
        pm.append(np.nanmean(sample(X, P[:, None], tets, np.c_[np.full(Y.size, x), Y.ravel(), Z.ravel()])[:, 0]))
    # THE VTU pressure IS KINEMATIC (p / rho: MOMENTUM IS SOLVED PER UNIT MASS)
    dpdx = RHO * (pm[1] - pm[0]) / (2.0 * args.dx)
    tau = -dpdx * (A * B) / (2.0 * (A + B))
    ut_mean = math.sqrt(max(tau, 0.0) / RHO)
    ub = MDOT / (RHO * A * B)
    f = 8.0 * tau / (RHO * ub * ub)
    print("FILE   : %s" % path)
    print("x = %.3f m: dp/dx = %.1f Pa/m, perimeter-mean tau_w = %.3f Pa, u_tau = %.4f m/s, Darcy f = %.5f"
          % (args.x, dpdx, tau, ut_mean, f))

    # ================================
    # WALL POINT, NORMAL INTO THE FLUID, PROFILE
    # ================================
    yc = T_WALL + 0.5 * B
    if args.wall == "top":
        w0, n = np.array([args.x, yc, zc1]), np.array([0.0, 0.0, -1.0])
        half = 0.5 * A
    elif args.wall == "bottom":
        w0, n = np.array([args.x, yc, zc0]), np.array([0.0, 0.0, 1.0])
        half = 0.5 * A
    else:
        w0, n = np.array([args.x, T_WALL, 0.5 * (zc0 + zc1)]), np.array([0.0, 1.0, 0.0])
        half = 0.5 * B
    # STEEL GRADIENT AT THE WALL, ONE-SIDED 2ND ORDER FROM T AT 0, 0.2, 0.4 mm INTO THE STEEL
    ts = sample(X, T[:, None], tets, np.array([w0 - 1e-6 * n, w0 - 2e-4 * n, w0 - 4e-4 * n]))[:, 0]
    tw = ts[0]
    qw = K_STEEL * (-3.0 * ts[0] + 4.0 * ts[1] - ts[2]) / (2.0 * 2e-4)
    pr = MU * CP / K
    print("WALL   : T_w = %.2f K, q_w = %.0f W/m2 (steel gradient), Pr = %.3f" % (tw, qw, pr))
    # FROM THE FIRST WALL-MODEL NODE (0.1 mm ON fw_straight_bl_1m) OUTWARD; BELOW
    # IT THE P1 FIELD ONLY JOINS THE SLIP WALL VALUE TO THE FIRST NODE
    yv = np.unique(np.r_[np.geomspace(1e-4, half, 50), 2e-4])
    pts = w0[None, :] + yv[:, None] * n[None, :]
    V = sample(X, np.c_[U, TF], tets, pts)
    ok = np.all(np.isfinite(V), axis=1)
    yv, V = yv[ok], V[ok]
    # LOCAL u_tau AT THIS WALL POINT FROM THE LOG-LAYER SLOPE du / d ln y = u_tau / kappa
    # (y = 0.2-1.0 mm, y+ ~ 100-500), INDEPENDENT OF THE WALL MODEL
    fit = (yv >= 2e-4) & (yv <= 1e-3)
    ut = KAPPA * np.polyfit(np.log(yv[fit]), V[fit, 0], 1)[0] if fit.sum() >= 3 else ut_mean
    print("LOCAL  : u_tau = %.4f m/s from the log-layer slope (%.3f x the perimeter mean)" % (ut, ut / ut_mean))
    rows = []
    print("\n%10s %9s %9s %9s %9s %9s   (LOCAL u_tau)" % ("y, mm", "y+", "u+", "log law", "T+", "Kader"))
    for y, v in zip(yv, V):
        yp = y * ut / nu
        up = v[0] / ut
        tp = RHO * CP * ut * (tw - v[3]) / qw
        ul = math.log(yp) / KAPPA + B_LOG if yp > 11.0 else yp
        tk = kader(yp, pr)
        rows.append((y, yp, up, ul, tp, tk))
        print("%10.4f %9.1f %9.2f %9.2f %9.2f %9.2f" % (y * 1e3, yp, up, ul, tp, tk))
    if args.csv:
        with open(args.csv, "w") as fo:
            fo.write("y_m,y_plus,u_plus,u_plus_log,T_plus,T_plus_kader\n")
            for r in rows:
                fo.write("%.6e,%.4f,%.4f,%.4f,%.4f,%.4f\n" % r)
        print("WROTE  : %s" % args.csv)
    if args.plot:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import cbs_plotstyle as ps
        plt = ps.apply()
        r = np.array(rows)
        fig, axs = plt.subplots(1, 2, figsize=(12.0, 4.8))
        yp = np.geomspace(1.0, r[:, 1].max(), 200)
        axs[0].semilogx(yp, [math.log(v) / KAPPA + B_LOG if v > 11.0 else v for v in yp], "k-", label="log law")
        axs[0].semilogx(r[:, 1], r[:, 2], "rs", mfc="none", label="CBS3D")
        axs[0].set_xlabel(ps.label("y$^+$", None)); axs[0].set_ylabel(ps.label("u$^+$", None))
        axs[1].semilogx(yp, [kader(v, pr) for v in yp], "k-", label="Kader")
        axs[1].semilogx(r[:, 1], r[:, 4], "rs", mfc="none", label="CBS3D")
        axs[1].set_xlabel(ps.label("y$^+$", None)); axs[1].set_ylabel(ps.label("T$^+$", None))
        for ax in axs:
            ax.legend(loc="upper left")
        fig.tight_layout()
        fig.savefig(args.plot, dpi=200)
        print("WROTE  : %s" % args.plot)


if __name__ == "__main__":
    main()
