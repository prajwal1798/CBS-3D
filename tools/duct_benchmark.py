#!/usr/bin/env python3
# ================================
# FILE      : duct_benchmark.py
# PURPOSE   : TURBULENT HEATED SQUARE DUCT (cases/turbulent_duct_cht) AGAINST
#             TEXTBOOK CORRELATIONS. READS ONE STEADY RESULT AND THE
#             <prefix>_stations.csv OF tools/channel_analysis.py FOR IT.
#
#   DEVELOPED   WINDOW s / D_h IN [--window A B] (DEFAULT 25 35 OF 40):
#     FRICTION    f = -2 D_h (dp/ds) / (rho U_b^2), dp/ds = LEAST-SQUARES SLOPE
#                 OF THE AREA-MEAN STATIC PRESSURE (BINS OF channel_analysis)
#                 REFERENCE: PETUKHOV  f = (0.790 ln Re - 1.64)^-2
#                 (INCROPERA ET AL., FUNDAMENTALS OF HEAT AND MASS TRANSFER,
#                 CH. 8, 3000 <= Re <= 5e6) (verify eq. no.)
#     WALL SHEAR  tau_w = -(dp/ds) A / P = -(dp/ds) D_h / 4 (PERIMETER MEAN,
#                 FORCE BALANCE OF A DEVELOPED SECTION); u_tau = sqrt(tau_w/rho)
#     NUSSELT     Nu = q_w D_h / (k (T_w - T_b,E)) PER BIN, MEAN OVER THE WINDOW
#                 T_w   = AREA-MEAN SOLID SURFACE TEMPERATURE (INTERFACE NODES)
#                 T_b,E = T_in + INT q' ds / (m c_p)  (ENERGY-BALANCE BULK; THE
#                 P1 MIXING-CUP INTEGRAL IS BIASED TOWARDS T_w IN THE THICK
#                 WALL-FUNCTION CELLS, SO IT IS ONLY PRINTED FOR INFORMATION)
#                 REFERENCES: GNIELINSKI (WITH PETUKHOV f), 0.5 <= Pr <= 2000,
#                 3000 <= Re <= 5e6; DITTUS-BOELTER 0.023 Re^0.8 Pr^0.4
#                 (HEATING). BOTH WITH D_h, AS FOR NON-CIRCULAR DUCTS IN
#                 INCROPERA CH. 8.
#
#   SECTION     x = --x0 (DEFAULT 30 D_h), P1 INTERPOLATION IN THE WATER:
#     PROFILE     WALL BISECTOR z = 0 FROM THE y = -D/2 WALL: u+ = u / u_tau
#                 AGAINST y+ = y u_tau / nu; LOG LAW u+ = ln(y+)/0.41 + 5.2
#                 (POPE, TURBULENT FLOWS, CH. 7; THE SAME kappa / B AS THE
#                 SPALDING WALL FUNCTION, WallTreatment.hpp). THE WALL
#                 FUNCTION PUTS THE FIRST NODE ON THE LAW BY CONSTRUCTION; THE
#                 TEST IS THE PROFILE ABOVE IT AND THE FRICTION FACTOR.
#                 BELOW THE FIRST NODE THE P1 INTERPOLATION IS NOT A PROFILE
#                 AND IS NOT PLOTTED.
#     STRESSES    -R_xy / k ON THE BISECTOR (STRUCTURE PARAMETER; ~0.3 IN A
#                 LOG LAYER, POPE CH. 7; MODEL EQUILIBRIUM 0.3055) AND
#                 R_xx, R_yy, R_zz / u_tau^2 (MODEL LOG-LAYER EQUILIBRIUM
#                 2.967 / 1.433 / 2.147, docs/theory/turbulence.md)
#     SECONDARY   max sqrt(v^2 + w^2) / U_b IN THE SECTION (ZERO FOR ANY
#                 LINEAR EDDY-VISCOSITY MODEL; A FEW PER CENT OF U_b IN
#                 EXPERIMENTS AND DNS (verify for the Re))
#     y+          WALL-FUNCTION SAMPLE HEIGHT y_P = MEDIAN ALTITUDE OF THE WATER
#                 TETRAHEDRA WITH A FACE ON THE WALL (THE DISTANCE OF THEIR
#                 FOURTH NODE, AS face.sample_height IN CHTWallModelCoupling)
#
# OUTPUT    : <out>_benchmark.csv  ONE ROW: Re, Pr, f, Nu, REFERENCES, RATIOS, y+
#             <out>_profile.csv    BISECTOR: y, y+, u+, -R_xy/k, R_ii/u_tau^2
#             <out>_{nu,uplus,stress,section}.{tex,pdf,png} + <out>_*_sN.csv:
#             PGFPLOTS FIGURES (tools/cbs_pgfplots.py): CBS3D BLACK WITH OPEN
#             MARKERS, TEXTBOOK REFERENCES RED, LEGEND ABOVE THE AXES. THE .tex
#             IS STANDALONE; ITS tikzpicture CAN BE PASTED INTO A PAPER.
#
# USAGE     : python3 tools/duct_benchmark.py RESULT.pvtu --stations PREFIX_stations.csv
#                 [--par RUN.par] [--matprop RUN.matprop] [--window 25 35] [--x0 30]
#                 [--out PREFIX] [--no-plots]
#             python3 tools/duct_benchmark.py collect A_benchmark.csv [B ...] --out PREFIX
#                 (f AND Nu OF SEVERAL RUNS AGAINST Re, WITH THE CORRELATIONS)
#
# STATUS    : NUMPY; MATPLOTLIB (+ pdflatex IF PRESENT) FOR THE PLOTS. SQUARE DUCT CENTRED ON y = z = 0,
#             FLOW +x, WATER = material 0 (duct_turb.geo).
# ================================

from __future__ import print_function

import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import channel_analysis as ca  # noqa: E402

KAPPA, B_LOG = 0.41, 5.2
MODEL_STRUCTURE = 0.3054805540029093
MODEL_NORMAL = (2.967, 1.433, 2.147)


# ================================
# TEXTBOOK CORRELATIONS
# ================================
def petukhov(re):
    return (0.790 * np.log(re) - 1.64) ** -2


def gnielinski(re, pr, f):
    return (f / 8.0) * (re - 1000.0) * pr / (1.0 + 12.7 * np.sqrt(f / 8.0) * (pr ** (2.0 / 3.0) - 1.0))


def dittus_boelter(re, pr):
    return 0.023 * re ** 0.8 * pr ** 0.4


# ================================
# INPUT
# ================================
def read_rows(path):
    with open(path) as handle:
        return list(csv.DictReader(handle))


def read_nodal(pvtu, n, name, ncomp):
    out = np.zeros((n, ncomp)) if ncomp > 1 else np.zeros(n)
    for f in ca.pieces(pvtu):
        with open(f) as handle:
            text = handle.read()
        gid = ca._array(text, "global_node_id").astype(np.int64)
        a = ca._array(text, name)
        out[gid] = a.reshape(-1, ncomp) if ncomp > 1 else a
    return out


class Locator(object):
    # ================================
    # P1 POINT LOCATION AMONG A SUBSET OF TETRAHEDRA (BARYCENTRIC)
    # ================================
    def __init__(self, X, tets):
        self.tets = tets
        P = X[tets]
        self.x3 = P[:, 3, :]
        T = np.transpose(P[:, :3, :] - P[:, 3:4, :], (0, 2, 1))           # (ne, 3, 3)
        self.Tinv = np.linalg.inv(T)

    def weights(self, p):
        lam = np.einsum("eij,ej->ei", self.Tinv, p[None, :] - self.x3)
        lam = np.concatenate([lam, 1.0 - lam.sum(axis=1, keepdims=True)], axis=1)
        e = int(np.argmax(lam.min(axis=1)))
        if lam[e].min() < -1.0e-8:
            return None, None
        return self.tets[e], lam[e]

    def sample(self, points, field):
        out = []
        for p in points:
            nodes, w = self.weights(p)
            out.append(np.nan * np.ones(field.shape[1:]) if nodes is None else np.tensordot(w, field[nodes], axes=1))
        return np.array(out)


# ================================
# ONE RUN
# ================================
def analyse(args):
    stations = read_rows(args.stations)
    par = args.par or ca.find_case_file(args.result, ".par")
    mat = args.matprop or ca.find_case_file(args.result, ".matprop")
    if not par or not mat:
        raise SystemExit("ERROR: NO .par / .matprop FOUND; PASS --par AND --matprop")
    heat = ca.read_heating(par)
    fl = ca.read_matprop(mat)[0]
    rho, mu, cp, kf = fl["rho"], fl["mu"], fl["cp"], fl["k"]
    nu = mu / rho
    pr = mu * cp / kf

    X, used, tets, mats, _btri, _bc = ca.read_mesh(args.result)
    ftets = tets[mats == 0]
    fn = np.unique(ftets)
    D = X[fn, 1].max() - X[fn, 1].min()
    L = X[fn, 0].max() - X[fn, 0].min()
    U = heat["mdot"] / (rho * D * D)
    re = U * D / nu

    # ---- DEVELOPED WINDOW
    s = np.array([float(r["s"]) for r in stations])
    win = (s >= args.window[0] * D) & (s <= args.window[1] * D)
    if win.sum() < 3:
        raise SystemExit("ERROR: FEWER THAN 3 BINS IN THE WINDOW %s D (DUCT %.1f D LONG)" % (args.window, L / D))
    p = np.array([float(r["p_Pa"]) for r in stations])
    dpds = np.polyfit(s[win], p[win], 1)[0]
    f_cbs = -2.0 * D * dpds / (rho * U * U)
    tau_w = -dpds * D / 4.0
    u_tau = np.sqrt(max(tau_w, 0.0) / rho)
    f_pet = petukhov(re)
    nu_gn = gnielinski(re, pr, f_pet)
    nu_db = dittus_boelter(re, pr)

    qw = np.array([float(r["q_w"]) for r in stations])
    Tw = np.array([float(r["T_w"]) for r in stations])
    TbE = np.array([float(r["T_b_energy"]) for r in stations])
    Tb = np.array([float(r["T_b"]) for r in stations])
    nu_s = qw * D / (kf * (Tw - TbE))
    nu_mix = qw * D / (kf * (Tw - Tb))
    nu_cbs = float(np.mean(nu_s[win]))
    nu_cbs_mix = float(np.mean(nu_mix[win]))
    nu_gn_cbsf = gnielinski(re, pr, f_cbs)

    # ---- FIRST-NODE HEIGHT
    dwall = D / 2.0 - np.maximum(np.abs(X[:, 1]), np.abs(X[:, 2]))
    dft = dwall[ftets]
    face = (dft < 1.0e-9 * D).sum(axis=1) == 3
    yP = float(np.median(dft[face].max(axis=1)))
    yP_plus = yP * u_tau / nu

    # ---- SECTION x0
    x0 = args.x0 * D
    vel = read_nodal(args.result, len(X), "velocity", 3)
    try:
        R = read_nodal(args.result, len(X), "reynolds_stress", 6)            # VTK ORDER xx yy zz xy yz xz
    except ValueError:
        R = None
    cen = X[ftets].mean(axis=1)
    h = np.cbrt(6.0 * np.abs(np.linalg.det(X[ftets[:, 1:]] - X[ftets[:, :1]])) / 6.0)
    slab = np.abs(cen[:, 0] - x0) < 3.0 * h.max()
    loc = Locator(X, ftets[slab])

    # BISECTOR z = 0 FROM THE y = -D/2 WALL TO THE CENTRE
    near = slab.copy()
    nodes_line = np.unique(ftets[near])
    nl = nodes_line[(np.abs(X[nodes_line, 2]) < 0.25 * D) & (X[nodes_line, 1] < 0.0)
                    & (np.abs(X[nodes_line, 0] - x0) < 3.0 * h.max())]
    dl = dwall[nl]
    y_first = float(dl[dl > 1.0e-9 * D].min()) if (dl > 1.0e-9 * D).any() else yP
    yw = np.unique(np.concatenate([np.geomspace(y_first, 0.5 * D, 60), [y_first]]))
    pts = np.column_stack([np.full(len(yw), x0), -D / 2.0 + yw, np.zeros(len(yw))])
    up = loc.sample(pts, vel)[:, 0] / u_tau
    yplus = yw * u_tau / nu
    prof = dict(y=yw, yplus=yplus, uplus=up)
    if R is not None:
        Rl = loc.sample(pts, R)
        k = 0.5 * (Rl[:, 0] + Rl[:, 1] + Rl[:, 2])
        prof.update(structure=-Rl[:, 3] / k, Rxx=Rl[:, 0] / u_tau ** 2,
                    Ryy=Rl[:, 1] / u_tau ** 2, Rzz=Rl[:, 2] / u_tau ** 2)
    # LOG-LAYER MEAN OF THE STRUCTURE PARAMETER: 30 < y+ AND y < 0.2 D
    log_band = (yplus > 30.0) & (yw < 0.2 * D)
    struct_log = float(np.nanmean(prof["structure"][log_band])) if R is not None and log_band.any() else np.nan
    dev_log = float(np.nanmax(np.abs(up[log_band] - (np.log(yplus[log_band]) / KAPPA + B_LOG))))\
        if log_band.any() else np.nan

    # SECONDARY FLOW ON A GRID OF THE SECTION
    g = np.linspace(-0.5 * D, 0.5 * D, args.grid)[1:-1]
    GY, GZ = np.meshgrid(g, g, indexing="ij")
    gp = np.column_stack([np.full(GY.size, x0), GY.ravel(), GZ.ravel()])
    gv = loc.sample(gp, vel).reshape(GY.shape + (3,))
    sec = np.sqrt(gv[..., 1] ** 2 + gv[..., 2] ** 2)
    sec_max = float(np.nanmax(sec) / U)

    out = args.out or os.path.splitext(args.stations)[0].replace("_stations", "")
    row = dict(Re=re, Pr=pr, U_b=U, D_h=D, length_D=L / D, window_D="%g-%g" % tuple(args.window),
               f_cbs=f_cbs, f_petukhov=f_pet, f_ratio=f_cbs / f_pet,
               Nu_cbs=nu_cbs, Nu_cbs_mixing_cup=nu_cbs_mix, Nu_gnielinski=nu_gn, Nu_ratio_gnielinski=nu_cbs / nu_gn,
               Nu_gnielinski_cbs_f=nu_gn_cbsf, Nu_dittus_boelter=nu_db, Nu_ratio_dittus_boelter=nu_cbs / nu_db,
               tau_w=tau_w, u_tau=u_tau, y_P=yP, y_P_plus=yP_plus, y_first_bisector_plus=y_first * u_tau / nu,
               structure_log=struct_log, uplus_max_dev_log_law=dev_log, secondary_max_over_Ub=sec_max,
               q_w_mean=float(np.mean(qw[win])), dT_wall_bulk_mean=float(np.mean((Tw - TbE)[win])))
    with open(out + "_benchmark.csv", "w") as handle:
        w = csv.DictWriter(handle, fieldnames=list(row.keys()))
        w.writeheader()
        w.writerow(row)
    keys = list(prof.keys())
    with open(out + "_profile.csv", "w") as handle:
        w = csv.writer(handle)
        w.writerow(keys)
        for i in range(len(yw)):
            w.writerow([prof[k_][i] for k_ in keys])

    def band(x, ref, tol):
        return "INSIDE" if abs(x / ref - 1.0) <= tol else "OUTSIDE"

    print("DUCT   : D_h %.4g m, L %.1f D, U_b %.4g m/s, Re %.0f, Pr %.3f, window %s D, section x = %.1f D"
          % (D, L / D, U, re, pr, row["window_D"], args.x0))
    print("FRICTION: f %.5f | PETUKHOV %.5f | RATIO %.3f (%s +-10 %%)"
          % (f_cbs, f_pet, f_cbs / f_pet, band(f_cbs, f_pet, 0.10)))
    print("WALL   : tau_w %.4g Pa, u_tau %.4g m/s, first-node y_P %.3g mm -> y+ %.0f (bisector first node y+ %.0f)"
          % (tau_w, u_tau, 1e3 * yP, yP_plus, row["y_first_bisector_plus"]))
    print("NUSSELT: Nu %.1f (mixing-cup T_b: %.1f) | GNIELINSKI %.1f, RATIO %.3f (%s +-10 %%)"
          " | DITTUS-BOELTER %.1f, RATIO %.3f (%s +-25 %%) | GNIELINSKI WITH CBS3D f %.1f"
          % (nu_cbs, nu_cbs_mix, nu_gn, nu_cbs / nu_gn, band(nu_cbs, nu_gn, 0.10), nu_db, nu_cbs / nu_db,
             band(nu_cbs, nu_db, 0.25), nu_gn_cbsf))
    print("PROFILE: max |u+ - LOG LAW| FOR y+ > 30, y < 0.2 D: %.2f | -R_xy/k IN THAT BAND %.3f (MODEL 0.3055)"
          % (dev_log, struct_log))
    print("SECONDARY: max |v,w| / U_b = %.4f" % sec_max)
    print("WROTE  : %s_benchmark.csv, %s_profile.csv" % (out, out))

    if not args.no_plots:
        plot_run(out, s / D, nu_s, win, nu_gn, nu_db, prof, (GY / D, GZ / D, gv / U), re)


# ================================
# FIGURES (PGFPLOTS + MATPLOTLIB PREVIEW, tools/cbs_pgfplots.py):
# CBS3D BLACK WITH OPEN MARKERS, TEXTBOOK REFERENCES RED, LEGEND ABOVE
# ================================
def plot_run(out, sD, nu_s, win, nu_gn, nu_db, prof, section, re):
    import cbs_pgfplots as pgf
    ok = np.isfinite(nu_s)
    xr = np.linspace(0.0, max(40.0, float(np.nanmax(sD))), 21)
    pgf.render(dict(
        xlabel=r"$x/D_h$", ylabel=r"$\mathrm{Nu}$", xmin=0.0, xmax=float(xr[-1]),
        ymin=0.0, ymax=1.6 * max(nu_gn, nu_db),
        hbands=[(0.9 * nu_gn, 1.1 * nu_gn, "red")], vbands=[(float(sD[win].min()), float(sD[win].max()))],
        series=[dict(kind="cbs", k=0, x=sD[ok], y=nu_s[ok], label="CBS3D", every=2),
                dict(kind="ref", k=0, x=xr, y=np.full(len(xr), nu_gn), label=r"Gnielinski ($\pm$10\,\%)", every=2),
                dict(kind="ref", k=1, x=xr, y=np.full(len(xr), nu_db), label="Dittus--Boelter", every=2)]),
        out + "_nu")

    yp = prof["yplus"]
    ymax = float(np.nanmax(yp)) * 1.3
    yl = np.geomspace(11.0, ymax, 40)
    yv = np.geomspace(1.0, 11.0, 20)
    pgf.render(dict(
        xlabel=r"$y^+$", ylabel=r"$u^+$", xmode="log", xmin=1.0, xmax=ymax, ymin=0.0,
        series=[dict(kind="cbs", k=0, x=yp, y=prof["uplus"], label="CBS3D, wall bisector", every=2),
                dict(kind="ref", k=0, x=yl, y=np.log(yl) / KAPPA + B_LOG,
                     label=r"Log law, $\kappa=0.41$, $B=5.2$", marks=False),
                dict(kind="ref", k=1, x=yv, y=yv, label=r"$u^+=y^+$", marks=False)]),
        out + "_uplus")

    if "structure" in prof:
        xe = np.array([yp.min(), yp.max()])
        ser = [dict(kind="cbs", k=0, x=yp, y=prof["structure"], label=r"$-\overline{u'v'}/k$", every=2),
               dict(kind="cbs", k=1, x=yp, y=prof["Rxx"], label=r"$\overline{u'u'}/u_\tau^2$", every=2),
               dict(kind="cbs", k=2, x=yp, y=prof["Ryy"], label=r"$\overline{v'v'}/u_\tau^2$", every=2),
               dict(kind="cbs", k=3, x=yp, y=prof["Rzz"], label=r"$\overline{w'w'}/u_\tau^2$", every=2)]
        for i, v in enumerate((MODEL_STRUCTURE,) + MODEL_NORMAL):
            ser.append(dict(kind="ref", k=0, x=xe, y=[v, v], marks=False,
                            label="Model equilibrium" if i == 0 else None))
        pgf.render(dict(xlabel=r"$y^+$", ylabel="Stress ratio", xmode="log", ymin=0.0,
                        ymax=1.15 * max(MODEL_NORMAL), legend_columns=3, series=ser), out + "_stress")

    plot_section(out, section, re)
    print("FIGURES: %s_{nu,uplus,stress,section}.{tex,pdf,png} (+ _sN.csv DATA)" % out)


def plot_section(out, section, re):
    # ================================
    # u/U_b CONTOURS (BLACK, LABELLED) AND SECONDARY-FLOW VECTORS
    # ================================
    import cbs_pgfplots as pgf
    plt = pgf.mpl_setup()
    GYn, GZn, V = section
    levels = np.round(np.arange(0.5, 1.25, 0.1), 2)
    fig0, ax0 = plt.subplots()
    cs = ax0.contour(GZn, GYn, V[..., 0], levels=levels)
    xs, ys, labels = [], [], []
    for lev, segs in zip(cs.levels, cs.allsegs):
        for seg in segs:
            if len(seg) < 4:
                continue
            xs += list(seg[:, 0]) + [None]
            ys += list(seg[:, 1]) + [None]
            # LABEL ONLY LONG CONTOURS, AWAY FROM THE WALLS AND FROM OTHER LABELS (NO CLUTTER IN CORNERS)
            if np.sum(np.hypot(*np.diff(seg, axis=0).T)) < 0.25:
                continue
            inner = seg[np.max(np.abs(seg), axis=1) < 0.40]
            if len(inner) == 0:
                continue
            m = inner[len(inner) // 2]
            if any(np.hypot(m[0] - a, m[1] - b) < 0.15 for a, b, _ in labels):
                continue
            labels.append((float(m[0]), float(m[1]), float(lev)))
    plt.close(fig0)
    st = max(1, GYn.shape[0] // 14)
    qz, qy = GZn[::st, ::st].ravel(), GYn[::st, ::st].ravel()
    qw, qv = V[::st, ::st, 2].ravel(), V[::st, ::st, 1].ravel()
    good = np.isfinite(qw) & np.isfinite(qv)
    vmax = float(np.nanmax(np.hypot(qw, qv))) if good.any() else 1.0
    scale = 0.06 / vmax
    qfile = os.path.basename(out) + "_quiver.csv"
    with open(os.path.join(os.path.dirname(os.path.abspath(out)), qfile), "w") as handle:
        handle.write("z,y,u,v\n")
        for a, b, c, d in zip(qz[good], qy[good], qw[good] * scale, qv[good] * scale):
            handle.write("%.6g,%.6g,%.6g,%.6g\n" % (a, b, c, d))
    tex = [r"\addplot[black, line width=0.4pt, -{Stealth[length=2.2pt]}, quiver={u=\thisrow{u}, v=\thisrow{v}}]"
           r" table[x=z, y=y, col sep=comma] {%s};" % qfile]
    tex += [r"\node[font=\scriptsize, fill=white, inner sep=0.5pt] at (axis cs:%.4f,%.4f) {%.1f};" % l for l in labels]

    def extra(ax):
        ax.quiver(qz[good], qy[good], qw[good] * scale, qv[good] * scale, angles="xy", scale_units="xy", scale=1.0,
                  width=0.003, color="black")
        for x, y, lev in labels:
            ax.text(x, y, "%.1f" % lev, fontsize=6, ha="center", va="center",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.3))
        ax.set_aspect("equal")

    pgf.render(dict(
        xlabel=r"$z/D_h$", ylabel=r"$y/D_h$", xmin=-0.5, xmax=0.5, ymin=-0.5, ymax=0.5, width_cm=7.0, height_cm=7.0,
        axis_keys=["title={$u/U_b$ contours and in-plane velocity, $\\mathrm{Re}=%s$, peak $%.2f\\,\\%%$ of $U_b$}"
                   % ("{:,}".format(int(round(re))).replace(",", "\\,"), 100.0 * vmax)],
        series=[dict(kind="cbs", k=0, x=xs, y=ys, marks=False)], extra_tex=tex, extra_mpl=extra),
        out + "_section")


# ================================
# SEVERAL RUNS AGAINST Re
# ================================
def collect(argv):
    ap = argparse.ArgumentParser(prog="duct_benchmark.py collect")
    ap.add_argument("files", nargs="+")
    ap.add_argument("--labels", nargs="+", default=None)
    ap.add_argument("--out", default="duct_benchmark")
    a = ap.parse_args(argv)
    rows = [read_rows(f)[0] for f in a.files]
    labels = a.labels or [os.path.basename(f).replace("_benchmark.csv", "") for f in a.files]
    print("%-24s %9s %7s %8s %8s %6s %7s %7s %6s %6s %7s" % (
        "RUN", "Re", "y+", "f", "f_Pet", "ratio", "Nu", "Nu_Gn", "ratio", "-Rxy/k", "sec/Ub"))
    for lab, r in zip(labels, rows):
        print("%-24s %9.0f %7.0f %8.5f %8.5f %6.3f %7.1f %7.1f %6.3f %6.3f %7.4f" % (
            lab, float(r["Re"]), float(r["y_P_plus"]), float(r["f_cbs"]), float(r["f_petukhov"]),
            float(r["f_ratio"]), float(r["Nu_cbs"]), float(r["Nu_gnielinski"]), float(r["Nu_ratio_gnielinski"]),
            float(r["structure_log"]), float(r["secondary_max_over_Ub"])))
    with open(a.out + "_collect.csv", "w") as handle:
        w = csv.DictWriter(handle, fieldnames=["run"] + list(rows[0].keys()))
        w.writeheader()
        for lab, r in zip(labels, rows):
            w.writerow(dict(run=lab, **r))

    import cbs_pgfplots as pgf
    pr = float(rows[0]["Pr"])
    re = np.geomspace(1.0e4, 3.0e5, 60)
    runs = [dict(kind="cbs", k=k_, x=[float(r["Re"])], y=None, label=lab.replace("_", r"\_"), line=False)
            for k_, (lab, r) in enumerate(zip(labels, rows))]
    fser = [dict(kind="ref", k=0, x=re, y=petukhov(re), label="Petukhov", marks=False)]
    nser = [dict(kind="ref", k=0, x=re, y=gnielinski(re, pr, petukhov(re)), label="Gnielinski", marks=False),
            dict(kind="ref", k=1, x=re, y=dittus_boelter(re, pr), label="Dittus--Boelter", every=6)]
    for r_, r in zip(runs, rows):
        fser.append(dict(r_, y=[float(r["f_cbs"])]))
        nser.append(dict(r_, y=[float(r["Nu_cbs"])]))
    pgf.render(dict(xlabel=r"$\mathrm{Re}_{D_h}$", ylabel=r"Darcy friction factor $f$", xmode="log", ymode="log",
                    xmin=1.0e4, xmax=3.0e5, series=fser), a.out + "_f")
    pgf.render(dict(xlabel=r"$\mathrm{Re}_{D_h}$", ylabel=r"$\mathrm{Nu}$", xmode="log", ymode="log",
                    xmin=1.0e4, xmax=3.0e5, series=nser), a.out + "_Nu")
    print("WROTE  : %s_collect.csv, %s_f.*, %s_Nu.*" % (a.out, a.out, a.out))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "collect":
        collect(sys.argv[2:])
        return
    ap = argparse.ArgumentParser()
    ap.add_argument("result")
    ap.add_argument("--stations", required=True)
    ap.add_argument("--par", default=None)
    ap.add_argument("--matprop", default=None)
    ap.add_argument("--window", type=float, nargs=2, default=[25.0, 35.0], help="developed window, in D_h")
    ap.add_argument("--x0", type=float, default=30.0, help="section for profiles, in D_h")
    ap.add_argument("--grid", type=int, default=41)
    ap.add_argument("--out", default=None)
    ap.add_argument("--no-plots", action="store_true")
    analyse(ap.parse_args())


if __name__ == "__main__":
    main()
