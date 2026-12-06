#!/usr/bin/env python3
# ================================
# FILE      : channel_analysis.py
# PURPOSE   : PRESSURE DROP, WALL HEAT FLUX, BULK TEMPERATURE, HEAT TRANSFER
#             COEFFICIENT AND NUSSELT NUMBER ALONG EVERY COOLANT CHANNEL OF A
#             CBS3D CONJUGATE (WATER + STEEL) RESULT. ONE STEADY RESULT, OR
#             A WINDOW OF SNAPSHOTS OF A TRANSIENT RUN (TIME MEANS).
#
#   SNAPSHOTS   N >= 1 .pvtu FILES. TIMES FROM THE RUN'S .pvd (OR --times).
#               MEANS: <T>, <u>, <p>; NODAL PRODUCTS <u T>, <u K>, K = p + |u|^2/2.
#               STORAGE: dT/dt AT EVERY NODE = LEAST-SQUARES SLOPE OF T(t)
#               OVER THE WINDOW (0 FOR ONE SNAPSHOT, OR WITH --no-storage).
#
#   CHANNELS    CONNECTED WATER REGIONS (material 0), NUMBERED BY DECREASING
#               MAXIMUM y (BLANKET: 1 = NEXT TO THE FIRST WALL).
#
#   COORDINATE  ALONG EACH CHANNEL: HARMONIC FUNCTION phi, LAPLACE(phi) = 0 IN
#               THE WATER, phi = 0 ON ITS INLET (BC 511), 1 ON ITS OUTLET
#               (BC 520), ZERO NORMAL GRADIENT ON THE WALLS. ITS LEVEL SETS
#               ARE CROSS-SECTIONS THAT FOLLOW THE BENDS. STATIONS: --stations
#               LEVELS phi = c; ON EACH, EXACT P1 CUT OF EVERY TETRAHEDRON
#               (TRIANGLE OR QUADRILATERAL), n = grad(phi)/|grad(phi)|:
#                 AREA      A        = INT dA
#                 MASS      m        = rho INT <u>.n dA      (CHECK = PORT m)
#                 BULK T    T_b      = INT <u.n T> dA / INT <u>.n dA
#                           (<u.n T> = <u>.n <T> EXACT QUADRATIC + COVARIANCE)
#                 PRESSURE  p_A      = rho INT <p> dA / A    (STORED p IS p/rho)
#               s = PATH LENGTH THROUGH THE AREA CENTROIDS OF THE STATIONS.
#
#   WALL FLUX   CONSISTENT FLUX OF THE STEEL'S OWN DISCRETE EQUATION AT EVERY
#               WATER-STEEL INTERFACE NODE a (STEEL IS GALERKIN CONDUCTION;
#               AFC ACTS ON WATER ELEMENTS ONLY):
#                 F_a = SUM_steel [ f Q V/4 - k V grad N_a . grad<T>
#                                   - rho_s c_s V/4 d<T_a>/dt ]  +  f q'' A_532/3
#               [W, POSITIVE INTO THE WATER]. EXACT: SUM_a F_a = f Q_in - dE_s/dt.
#               A_a = LUMPED INTERFACE AREA, q_w = F_a / A_a.
#   CHECKS      STEEL NODES OFF THE INTERFACE: SUM |F| ~ 0 (EQUATION SATISFIED)
#               SUM F_a = f Q_in - STORAGE;  m(STATION) = m(PORT);
#               T_b(STATION) AGAINST T_b,E = T_in + INT q' ds / (m c_p).
#
#   h           PER BIN OF s (WIDTH --bin x D_h), ALL WALLS OF THE CHANNEL:
#                 q'  = SUM F_a / ds,  T_w = SUM A_a T_a / SUM A_a,
#                 h   = SUM F_a / (SUM A_a (T_w - T_b(s)))     Nu = h D_h / k_f
#               AND PER WALL (NORMAL FROM STEEL INTO WATER):
#                 ceil = -y (STEEL TOWARDS THE FIRST WALL), floor = +y,
#                 side_x = +-x, side_z = +-z.
#               CHANNEL MEAN h = Q_ch / SUM A_a (T_a - T_b(s_a)).
#
#   PRESSURE    PORTS: AREA- AND MASS-WEIGHTED <p> AND MASS-WEIGHTED TOTAL
#               PRESSURE <p + |u|^2/2>, TIMES rho [Pa]. dp = INLET - OUTLET.
#               DARCY f_app = 2 dp D_h / (rho U^2 L), U = m / (rho A), L = s_max;
#               LAMINAR FULLY DEVELOPED SQUARE DUCT: f Re = 56.91 (SHAH & LONDON).
#               PUMPING POWER = m dp_total / rho.
#
# OUTPUT    : <out>_summary.csv     PER CHANNEL: m, dp, f, Q, h, Nu, CHECKS
#             <out>_stations.csv    PER BIN: s, T_b, T_b,E, T_w, q', h, Nu, PER WALL h, p
#             <out>_interface.vtu   INTERFACE TRIANGLES: q_w, T_w, T_b, h, Nu, s, channel
#             <out>_*.png / .pdf    T, h, Nu, q', p ALONG s (UNLESS --no-plots)
#
# USAGE     : python3 tools/channel_analysis.py R1.pvtu [R2.pvtu ...]
#                 [--par RUN.par] [--matprop RUN.matprop] [--pvd RUN.pvd | --times t1 t2 ...]
#                 [--heat-scale f] [--stations 300] [--bin 0.5] [--out PREFIX]
#                 [--no-storage] [--no-plots]
#             DEFAULTS: .par AND .matprop FROM <run>/partitions/rank_0000,
#             .pvd NEXT TO THE FIRST RESULT.
#
# STATUS    : NUMPY + SCIPY (SPARSE CG). MATPLOTLIB FOR THE PLOTS ONLY.
#             CBS3D ASCII VTU (global_node_id, global_element_id, material_id,
#             bc_id, vtkGhostType).
# ================================

from __future__ import print_function

import argparse
import csv
import os
import re
import sys

import numpy as np

FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])          # FACE OPPOSITE NODE i
EDGES = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
WALLS = ("ceil", "floor", "side_x", "side_z")


# ================================
# ASCII VTU READER
# ================================
def _block(text, name):
    m = re.search(r'<DataArray[^>]*Name="%s"[^>]*>(.*?)</DataArray>' % name, text, re.S)
    if m is None:
        raise ValueError("NO DataArray '%s'" % name)
    return m.group(1)


def _array(text, name):
    return np.array(_block(text, name).split(), dtype=float)


def pieces(pvtu):
    with open(pvtu) as handle:
        sources = re.findall(r'<Piece\s+Source="([^"]+)"', handle.read())
    if not sources:
        return [pvtu]
    return [os.path.join(os.path.dirname(pvtu), s) for s in sources]


def read_mesh(pvtu):
    # ================================
    # GLOBAL MESH FROM ALL PIECES: TETRAHEDRA UNIQUE BY global_element_id
    # (GHOSTS DROPPED), BOUNDARY TRIANGLES UNIQUE BY THEIR SORTED NODES
    # ================================
    xs, gids, tets, eids, mats, tris, bcs = [], [], [], [], [], [], []
    for f in pieces(pvtu):
        with open(f) as handle:
            text = handle.read()
        m = re.search(r"<Points>\s*<DataArray[^>]*>(.*?)</DataArray>", text, re.S)
        x = np.array(m.group(1).split(), dtype=float).reshape(-1, 3)
        gid = _array(text, "global_node_id").astype(np.int64)
        conn = _array(text, "connectivity").astype(np.int64)
        offsets = _array(text, "offsets").astype(np.int64)
        types = _array(text, "types").astype(np.int64)
        mat = _array(text, "material_id").astype(np.int64)
        try:
            eid = _array(text, "global_element_id").astype(np.int64)
        except ValueError:
            eid = np.full(len(types), -1, np.int64)
        try:
            ghost = _array(text, "vtkGhostType").astype(np.int64)
            ghost = ghost if len(ghost) == len(types) else np.zeros(len(types), np.int64)
        except ValueError:
            ghost = np.zeros(len(types), np.int64)
        tet = (types == 10) & (ghost == 0)
        tets.append(gid[conn[(offsets[tet] - 4)[:, None] + np.arange(4)[None, :]]])
        eids.append(eid[tet])
        mats.append(mat[tet])
        tri = types == 5
        if tri.any():
            tris.append(gid[conn[(offsets[tri] - 3)[:, None] + np.arange(3)[None, :]]])
            bcs.append(_array(text, "bc_id").astype(np.int64)[tri])
        xs.append(x)
        gids.append(gid)
    gid = np.concatenate(gids)
    n = gid.max() + 1
    X = np.zeros((n, 3))
    X[gid] = np.concatenate(xs)
    used = np.zeros(n, bool)
    used[gid] = True
    tets = np.concatenate(tets)
    eids = np.concatenate(eids)
    mats = np.concatenate(mats)
    if (eids >= 0).all():
        _u, keep = np.unique(eids, return_index=True)
    else:
        _u, keep = np.unique(np.sort(tets, axis=1), axis=0, return_index=True)
    tets, mats = tets[keep], mats[keep]
    btri = np.concatenate(tris) if tris else np.zeros((0, 3), np.int64)
    bc = np.concatenate(bcs) if bcs else np.zeros(0, np.int64)
    _u, keep = np.unique(np.sort(btri, axis=1), axis=0, return_index=True)
    return X, used, tets, mats, btri[keep], bc[keep]


def read_fields(pvtu, n):
    # ================================
    # NODAL T, u, p OF ONE SNAPSHOT
    # ================================
    T = np.zeros(n)
    U = np.zeros((n, 3))
    P = np.zeros(n)
    for f in pieces(pvtu):
        with open(f) as handle:
            text = handle.read()
        gid = _array(text, "global_node_id").astype(np.int64)
        T[gid] = _array(text, "temperature")
        U[gid] = _array(text, "velocity").reshape(-1, 3)
        P[gid] = _array(text, "pressure")
    return T, U, P


def pvd_times(pvd):
    out = {}
    if pvd and os.path.exists(pvd):
        for t, f in re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', open(pvd).read()):
            out[os.path.basename(f)] = float(t)
    return out


# ================================
# CASE FILES: HEATING (.par) AND MATERIALS (.matprop)
# ================================
def run_dir_of(result):
    return os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(result))))


def find_case_file(result, ext):
    folder = os.path.join(run_dir_of(result), "partitions", "rank_0000")
    if os.path.isdir(folder):
        for f in sorted(os.listdir(folder)):
            if f.endswith(ext):
                return os.path.join(folder, f)
    return None


def read_heating(par):
    heat = dict(flux=0.0, source_solid=0.0, nuclear_on=0, origin=(0.0, 0.0, 0.0),
                normal=(0.0, -1.0, 0.0), profiles=[], t_in=298.15, mdot=None)
    lines = [l.rstrip("\n") for l in open(par) if not l.lstrip().startswith("#")]
    for i, l in enumerate(lines):
        if l.startswith("alpha_sf k_ratio source_solid heat_flux_bc"):
            v = lines[i + 1].split()
            heat["source_solid"], heat["flux"] = float(v[2]), float(v[3])
        if l.startswith("Reference and inlet/outlet data"):
            v = lines[i + 1].split()
            heat["mdot"], heat["t_in"] = float(v[2]), float(v[4])
        if l.startswith("Nuclear heating: nuclear_heating_on"):
            v = lines[i + 1].split()
            heat["nuclear_on"] = int(v[0])
            heat["origin"] = tuple(map(float, v[1:4]))
            heat["normal"] = tuple(map(float, v[4:7]))
            heat["profiles"] = [tuple(float(z) for z in lines[i + 3 + k].split()[:3]) for k in range(int(v[7]))]
    return heat


def read_matprop(path):
    props = {}
    rows = [l.split() for l in open(path) if l.strip() and not l.lstrip().startswith("#")]
    for r in rows[1:]:
        props[int(r[0])] = dict(rho=float(r[3]), cp=float(r[4]), k=float(r[5]),
                                mu=float(r[6]) if len(r) > 6 else 0.0)
    return props


# ================================
# P1 GEOMETRY
# ================================
def shape_gradients(X, tets):
    M = np.concatenate([np.ones((len(tets), 4, 1)), X[tets]], axis=2)
    G = np.linalg.inv(M)[:, 1:, :]                                      # (ne, 3, 4) dN_a/dx_j
    V = np.abs(np.linalg.det(M)) / 6.0
    return G, V


def face_keys(tri, n):
    s = np.sort(tri, axis=1)
    return (s[:, 0] * n + s[:, 1]) * n + s[:, 2]


# ================================
# EXACT P1 CUT OF TETRAHEDRA BY phi = c, WITH INTEGRALS OVER THE CUT
# ================================
def cut_integrals(X, phi, tets, c, lin, quad):
    """EXACT P1 CUT OF THE TETRAHEDRA BY phi = c (TRIANGLE OR QUADRILATERAL PER TET).
       lin : name -> nodal field, INTEGRATED LINEARLY (A VECTOR FIELD IS DOTTED WITH n)
       quad: name -> (vector a, scalar b), INTEGRAND (a.n) b, EXACT (QUADRATIC)"""
    f = phi[tets]
    hit = (f.min(axis=1) < c) & (f.max(axis=1) > c)
    t, f = tets[hit], f[hit]
    out = dict(area=0.0, centroid=np.zeros(3), ntet=len(t))
    for k in list(lin) + list(quad):
        out[k] = 0.0
    if len(t) == 0:
        return out
    G, _V = shape_gradients(X, t)
    gphi = np.einsum("eja,ea->ej", G, f)
    nrm = gphi / np.linalg.norm(gphi, axis=1)[:, None]                  # UNIT NORMAL, TOWARDS phi = 1
    fa, fb = f[:, EDGES[:, 0]], f[:, EDGES[:, 1]]
    cross = (fa - c) * (fb - c) < 0                                     # EDGES CUT BY THE LEVEL SET
    w = np.where(cross, (c - fa) / np.where(cross, fb - fa, 1.0), 0.0)
    ia, ib = t[:, EDGES[:, 0]], t[:, EDGES[:, 1]]
    npts = cross.sum(axis=1)                                            # 3 OR 4
    # SORT THE CUT EDGES FIRST, THEN BY ANGLE AROUND THE VERTEX MEAN IN THE PLANE
    P = X[ia] * (1 - w[..., None]) + X[ib] * w[..., None]
    m = (P * cross[..., None]).sum(axis=1) / npts[:, None]
    ref = np.where(np.abs(nrm[:, :1]) < 0.9, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
    e1 = np.cross(nrm, ref)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(nrm, e1)
    d = P - m[:, None, :]
    ang = np.where(cross, np.arctan2(np.einsum("ekj,ej->ek", d, e2), np.einsum("ekj,ej->ek", d, e1)), np.inf)
    order = np.argsort(ang, axis=1)[:, :4]
    rows = np.arange(len(t))
    P = np.take_along_axis(P, order[..., None], axis=1)                 # (m, 4, 3), FIRST npts VALID
    wo = np.take_along_axis(w, order, axis=1)
    iao = np.take_along_axis(ia, order, axis=1)
    ibo = np.take_along_axis(ib, order, axis=1)
    valid = np.arange(4)[None, :] < npts[:, None]
    nxt = np.where(np.arange(4)[None, :] + 1 < npts[:, None], np.arange(4)[None, :] + 1, 0)

    def pts(field):
        if field.ndim == 1:
            v = field[iao] * (1 - wo) + field[ibo] * wo
            vm = (v * valid).sum(axis=1) / npts
        else:
            v = field[iao] * (1 - wo[..., None]) + field[ibo] * wo[..., None]
            v = np.einsum("ekj,ej->ek", v, nrm)
            vm = (v * valid).sum(axis=1) / npts
        return v, vm

    # FAN TRIANGLES (m, P_k, P_next(k)); A LINEAR FIELD IS LINEAR IN THE PLANE,
    # SO ITS VALUE AT m IS THE MEAN OF THE VERTEX VALUES
    tri_A = np.zeros((len(t), 4))
    for k in range(4):
        pk, pn = P[:, k], P[rows, nxt[:, k]]
        tri_A[:, k] = np.where(valid[:, k], 0.5 * np.abs(np.einsum("ej,ej->e", np.cross(pk - m, pn - m), nrm)), 0.0)
    out["area"] = tri_A.sum()
    cen = np.zeros(3)
    for k in range(4):
        cen += ((m + P[:, k] + P[rows, nxt[:, k]]) / 3.0 * tri_A[:, k:k + 1]).sum(axis=0)
    out["centroid"] = cen / out["area"]
    for name, field in lin.items():
        v, vm = pts(field)
        out[name] = sum((tri_A[:, k] * (vm + v[:, k] + v[rows, nxt[:, k]]) / 3.0).sum() for k in range(4))
    for name, (fa_v, fb_s) in quad.items():
        va, vam = pts(fa_v)
        vb, vbm = pts(fb_s)
        tot = 0.0
        for k in range(4):
            a0, a1, a2 = vam, va[:, k], va[rows, nxt[:, k]]
            b0, b1, b2 = vbm, vb[:, k], vb[rows, nxt[:, k]]
            # EDGE-MIDPOINT RULE: EXACT FOR A QUADRATIC ON A TRIANGLE
            q = (0.25 * (a0 + a1) * (b0 + b1) + 0.25 * (a1 + a2) * (b1 + b2) + 0.25 * (a2 + a0) * (b2 + b0)) / 3.0
            tot += (tri_A[:, k] * q).sum()
        out[name] = tot
    return out


def tri_integrals(X, tri, lin, quad, n_out):
    """INTEGRALS OVER BOUNDARY TRIANGLES WITH OUTWARD NORMALS n_out (PORTS)."""
    a, b, c = X[tri[:, 0]], X[tri[:, 1]], X[tri[:, 2]]
    A = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    out = dict(area=A.sum(), centroid=((a + b + c) / 3.0 * A[:, None]).sum(axis=0) / A.sum())
    for name, field in lin.items():
        v = field[tri]
        if field.ndim == 2:
            v = np.einsum("ekj,ej->ek", v, n_out)
        out[name] = (A * v.mean(axis=1)).sum()
    for name, (fa_v, fb_s) in quad.items():
        va = np.einsum("ekj,ej->ek", fa_v[tri], n_out)
        vb = fb_s[tri]
        s = sum((0.5 * (va[:, i] + va[:, j])) * (0.5 * (vb[:, i] + vb[:, j])) for i, j in ((0, 1), (1, 2), (2, 0)))
        out[name] = (A * s / 3.0).sum()
    return out


# ================================
# MAIN
# ================================
def main():
    ap = argparse.ArgumentParser(description="CBS3D channel pressure drop, wall heat flux and h")
    ap.add_argument("results", nargs="+")
    ap.add_argument("--par", default=None)
    ap.add_argument("--matprop", default=None)
    ap.add_argument("--pvd", default=None)
    ap.add_argument("--times", type=float, nargs="+", default=None)
    ap.add_argument("--heat-scale", type=float, default=1.0, help="pulse factor f(t) in the window")
    ap.add_argument("--dh", type=float, nargs="+", default=None, help="hydraulic diameters [m] by channel")
    ap.add_argument("--stations", type=int, default=300)
    ap.add_argument("--bin", type=float, default=1.0, help="bin width along s in units of D_h")
    ap.add_argument("--out", default=None)
    ap.add_argument("--no-storage", action="store_true")
    ap.add_argument("--no-plots", action="store_true")
    args = ap.parse_args()

    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import cg

    first = args.results[0]
    par = args.par or find_case_file(first, ".par")
    matp = args.matprop or find_case_file(first, ".matprop")
    if par is None or matp is None:
        sys.exit("ERROR: GIVE --par AND --matprop (NOT FOUND NEXT TO THE RUN)")
    heat = read_heating(par)
    props = read_matprop(matp)
    fl, so = props[0], props[min(k for k in props if k != 0)]
    out = args.out or os.path.splitext(first)[0] + "_channels"
    print("CASE   : par %s | matprop %s" % (par, matp))
    print("WATER  : rho %g cp %g k %g mu %g | STEEL: rho %g cp %g k %g"
          % (fl["rho"], fl["cp"], fl["k"], fl["mu"], so["rho"], so["cp"], so["k"]))

    # ================================
    # MESH, SNAPSHOTS, TIME MEANS AND STORAGE SLOPE
    # ================================
    X, used, tets, mats, btri, bc = read_mesh(first)
    n = len(X)
    print("MESH   : %d tetrahedra (%d water), %d nodes, %d boundary triangles"
          % (len(tets), (mats == 0).sum(), used.sum(), len(btri)))
    tmap = pvd_times(args.pvd or os.path.join(os.path.dirname(first),
                                              [f for f in os.listdir(os.path.dirname(os.path.abspath(first)))
                                               if f.endswith(".pvd")][0])
                     if any(f.endswith(".pvd") for f in os.listdir(os.path.dirname(os.path.abspath(first))))
                     else None)
    times = args.times or [tmap.get(os.path.basename(r), np.nan) for r in args.results]
    if len(args.results) > 1 and (len(times) != len(args.results) or np.isnan(times).any()):
        sys.exit("ERROR: SNAPSHOT TIMES UNKNOWN; GIVE --pvd OR --times")
    ns = len(args.results)
    Tm = np.zeros(n); Um = np.zeros((n, 3)); Pm = np.zeros(n)
    UTm = np.zeros((n, 3)); UKm = np.zeros((n, 3)); Km = np.zeros(n)
    tT = np.zeros(n)
    tbar = float(np.mean(times)) if ns > 1 else 0.0
    for r, t in zip(args.results, times):
        T, U, P = read_fields(r, n)
        K = P + 0.5 * (U * U).sum(axis=1)
        Tm += T / ns; Um += U / ns; Pm += P / ns
        UTm += U * T[:, None] / ns; UKm += U * K[:, None] / ns; Km += K / ns
        if ns > 1:
            tT += (t - tbar) * T
        print("READ   : %s  t = %s" % (r, t))
    dTdt = np.zeros(n)
    if ns > 1 and not args.no_storage:
        dTdt = tT / np.sum((np.array(times) - tbar) ** 2)
    covUT = UTm - Um * Tm[:, None]
    covUK = UKm - Um * Km[:, None]

    # ================================
    # FACES, CHANNELS, INTERFACE
    # ================================
    nt = len(tets)
    faces = np.sort(tets[:, FACES].reshape(-1, 3), axis=1)
    owner = np.repeat(np.arange(nt), 4)
    opposite = tets.reshape(-1)
    order = np.lexsort((faces[:, 2], faces[:, 1], faces[:, 0]))
    fs = faces[order]
    same = np.all(fs[1:] == fs[:-1], axis=1)
    i1, i2 = order[:-1][same], order[1:][same]
    t1, t2 = owner[i1], owner[i2]
    fluid = mats == 0
    both = fluid[t1] & fluid[t2]
    adj = coo_matrix((np.ones(both.sum()), (t1[both], t2[both])), shape=(nt, nt))
    _nc, comp = connected_components(adj, directed=False)
    fcomp = np.unique(comp[fluid])
    ymax = np.array([X[tets[comp == c_]].reshape(-1, 3)[:, 1].max() for c_ in fcomp])
    rank = fcomp[np.argsort(-ymax)]
    nch = len(rank)
    ch_tet = np.zeros(nt, np.int64)
    for k, c_ in enumerate(rank):
        ch_tet[(comp == c_) & fluid] = k + 1
    ch_node = np.zeros(n, np.int64)
    for k in range(4):
        sel = ch_tet > 0
        ch_node[tets[sel, k]] = ch_tet[sel]
    # INTERFACE: ONE WATER AND ONE STEEL TET; NORMAL FROM STEEL INTO WATER
    mixed = fluid[t1] != fluid[t2]
    fi = np.where(fluid[t1[mixed]], i1[mixed], i2[mixed])
    si = np.where(fluid[t1[mixed]], i2[mixed], i1[mixed])
    itri = faces[si]
    a, b, c3 = X[itri[:, 0]], X[itri[:, 1]], X[itri[:, 2]]
    nrm = np.cross(b - a, c3 - a)
    iarea = 0.5 * np.linalg.norm(nrm, axis=1)
    nrm /= (2.0 * iarea)[:, None]
    flip = np.einsum("ij,ij->i", nrm, X[opposite[si]] - a) > 0
    nrm[flip] *= -1.0
    ich = ch_tet[owner[fi]]
    # BOUNDARY FACES OF WATER TETS: OUTWARD NORMALS FOR THE PORTS
    single = np.ones(len(faces), bool)
    single[i1] = False
    single[i2] = False
    bidx = np.where(single & fluid[owner])[0]
    bkeys = face_keys(faces[bidx], n)
    so_ = np.argsort(bkeys)
    bkeys, bidx = bkeys[so_], bidx[so_]

    def port_faces(bcid, k):
        tri = btri[bc == bcid]
        if len(tri) == 0:
            return tri, np.zeros((0, 3))
        pos = np.searchsorted(bkeys, face_keys(tri, n))
        pos = np.clip(pos, 0, len(bkeys) - 1)
        ok = bkeys[pos] == face_keys(tri, n)
        tri, pos = tri[ok], pos[ok]
        mine = ch_node[tri[:, 0]] == k
        tri, pos = tri[mine], pos[mine]
        p0, p1, p2 = X[tri[:, 0]], X[tri[:, 1]], X[tri[:, 2]]
        nn = np.cross(p1 - p0, p2 - p0)
        nn /= np.linalg.norm(nn, axis=1)[:, None]
        inward = np.einsum("ij,ij->i", nn, X[opposite[bidx[pos]]] - p0) > 0
        nn[inward] *= -1.0
        return tri, nn

    # ================================
    # CONSISTENT STEEL FLUX AT EVERY NODE
    # ================================
    st = tets[~fluid]
    Gs, Vs = shape_gradients(X, st)
    gT = np.einsum("eja,ea->ej", Gs, Tm[st])
    cond = so["k"] * Vs[:, None] * np.einsum("eja,ej->ea", Gs, gT)
    Qe = np.full(len(st), heat["source_solid"])
    if heat["nuclear_on"]:
        nn_ = np.array(heat["normal"]) / np.linalg.norm(heat["normal"])
        depth = np.maximum(0.0, (X[st].mean(axis=1) - np.array(heat["origin"])) @ nn_)
        smat = mats[~fluid]
        for mid, A_, lam in heat["profiles"]:
            Qe = np.where(smat == int(mid), A_ * np.exp(-depth / lam), Qe)
    F = np.zeros(n)
    for k in range(4):
        np.add.at(F, st[:, k], args.heat_scale * Qe * Vs / 4.0 - cond[:, k]
                  - so["rho"] * so["cp"] * Vs / 4.0 * dTdt[st[:, k]])
    hot = btri[bc == 532]
    Q532 = 0.0
    if len(hot):
        ha = 0.5 * np.linalg.norm(np.cross(X[hot[:, 1]] - X[hot[:, 0]], X[hot[:, 2]] - X[hot[:, 0]]), axis=1)
        Q532 = (heat["flux"] * ha).sum()
        for k in range(3):
            np.add.at(F, hot[:, k], args.heat_scale * heat["flux"] * ha / 3.0)
    Qnuc = (Qe * Vs).sum()
    Qin = args.heat_scale * (Qnuc + Q532)
    store = (so["rho"] * so["cp"] * Vs * dTdt[st].mean(axis=1)).sum()
    on_if = np.zeros(n, bool)
    on_if[itri.reshape(-1)] = True
    snode = np.zeros(n, bool)
    snode[st.reshape(-1)] = True
    resid = np.abs(F[snode & ~on_if]).sum()
    A_node = np.zeros(n)
    for k in range(3):
        np.add.at(A_node, itri[:, k], iarea / 3.0)
    Fsum = F[on_if].sum()
    print("HEAT   : Q_in = f (%.6g nuclear + %.6g wall) = %.6g W | steel storage %.6g W"
          % (Qnuc, Q532, Qin, store))
    print("CHECK  : interface flux %.6g W vs Q_in - storage %.6g W (ratio %.6f) | "
          "off-interface steel residual %.3g W (%.2e of Q_in)"
          % (Fsum, Qin - store, Fsum / (Qin - store), resid, resid / max(Qin, 1e-300)))

    # ================================
    # PER CHANNEL
    # ================================
    dh = args.dh
    summary, station_rows, segment_rows = [], [], []
    bend_ranges = {}
    s_node = np.full(n, np.nan)
    Tb_node = np.full(n, np.nan)
    for k in range(1, nch + 1):
        tk = tets[ch_tet == k]
        nodes = np.unique(tk)
        tin, nin = port_faces(511, k)
        tout, nout = port_faces(520, k)
        if len(tin) == 0 or len(tout) == 0:
            print("CHANNEL %d: NO INLET OR OUTLET FACES, SKIPPED" % k)
            continue
        # ---- HARMONIC COORDINATE phi
        G, V = shape_gradients(X, tk)
        Ke = V[:, None, None] * np.einsum("eja,ejb->eab", G, G)
        loc = -np.ones(n, np.int64)
        loc[nodes] = np.arange(len(nodes))
        li = loc[tk]
        K = coo_matrix((Ke.reshape(-1), (np.repeat(li, 4, axis=1).reshape(-1), np.tile(li, (1, 4)).reshape(-1))),
                       shape=(len(nodes), len(nodes))).tocsr()
        fixed = np.zeros(len(nodes), bool)
        val = np.zeros(len(nodes))
        fixed[loc[np.unique(tin)]] = True
        fixed[loc[np.unique(tout)]] = True
        val[loc[np.unique(tout)]] = 1.0
        free = ~fixed
        Kff = K[free][:, free]
        rhs = -K[free][:, fixed] @ val[fixed]
        dia = Kff.diagonal()
        from scipy.sparse.linalg import LinearOperator
        Mpre = LinearOperator(Kff.shape, matvec=lambda v: v / dia)
        try:
            sol, info = cg(Kff, rhs, M=Mpre, rtol=1e-11, maxiter=50000)
        except TypeError:
            sol, info = cg(Kff, rhs, M=Mpre, tol=1e-11, maxiter=50000)
        phi_l = val.copy()
        phi_l[free] = sol
        phi = np.full(n, np.nan)
        phi[nodes] = phi_l
        # ---- PORTS
        lin = dict(q=Um, p=Pm, uT=covUT, uK=covUK, one=np.ones(n))
        quad = dict(qT=(Um, Tm), qK=(Um, Km))
        pin = tri_integrals(X, tin, lin, quad, nin)
        pout = tri_integrals(X, tout, lin, quad, nout)
        mdot = -fl["rho"] * pin["q"]
        mdot_out = fl["rho"] * pout["q"]
        T_in = (pin["qT"] + pin["uT"]) / pin["q"]
        T_out = (pout["qT"] + pout["uT"]) / pout["q"]
        p_in_A, p_out_A = pin["p"] / pin["area"], pout["p"] / pout["area"]
        K_in = (pin["qK"] + pin["uK"]) / pin["q"]
        K_out = (pout["qK"] + pout["uK"]) / pout["q"]
        # ---- STATIONS
        cs = np.linspace(0.0, 1.0, args.stations + 2)[1:-1]
        st_rows = [dict(phi=0.0, area=pin["area"], cen=pin["centroid"], q=-pin["q"], T_b=T_in, H=0.0, p_A=p_in_A)]
        for cval in cs:
            r = cut_integrals(X, phi, tk, cval, dict(q=Um, p=Pm, uT=covUT), dict(qT=(Um, Tm)))
            if r["area"] <= 0 or abs(r["q"]) <= 1e-9 * r["area"]:
                continue                                                # NO CUT, OR NO FLOW (BLOCKED)
            st_rows.append(dict(phi=cval, area=r["area"], cen=r["centroid"], q=r["q"],
                                T_b=(r["qT"] + r["uT"]) / r["q"], H=r["qT"] + r["uT"] - T_in * r["q"],
                                p_A=r["p"] / r["area"]))
        st_rows.append(dict(phi=1.0, area=pout["area"], cen=pout["centroid"], q=pout["q"], T_b=T_out,
                            H=pout["qT"] + pout["uT"] - T_in * pout["q"], p_A=p_out_A))
        cen = np.array([r_["cen"] for r_ in st_rows])
        s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(cen, axis=0), axis=1))])
        phis = np.array([r_["phi"] for r_ in st_rows])
        # BULK TEMPERATURES AT THE STATIONS:
        #   T_b,mix = INT u.n T / INT u.n                    (MIXING CUP)
        #   T_b     = T_in + rho INT u.n (T - T_in) / m_port  (ENTHALPY FLUX OVER THE EXACT
        #             PORT MASS FLOW: USED FOR h; EQUALS T_b,mix WHEN MASS IS CONSERVED
        #             EXACTLY ON THE CUT, AND IS NOT BIASED BY A SMALL DISCRETE MASS ERROR)
        Tb_mix = np.array([r_["T_b"] for r_ in st_rows])
        Tb = T_in + fl["rho"] * np.array([r_["H"] for r_ in st_rows]) / mdot
        mflux = fl["rho"] * np.array([r_["q"] for r_ in st_rows])
        L = s[-1]
        area_ch = np.median([r_["area"] for r_ in st_rows[1:-1]]) if len(st_rows) > 2 else pin["area"]
        D = dh[k - 1] if dh else 4.0 * area_ch / (4.0 * np.sqrt(area_ch))
        # ---- WALL NODES OF THIS CHANNEL: s, T_b, FLUX
        wn = np.unique(itri[ich == k])
        s_w = np.interp(phi[wn], phis, s)
        s_node[wn] = s_w
        Tb_w = np.interp(s_w, s, Tb)
        Tb_node[wn] = Tb_w
        Qch = F[wn].sum()
        h_ch = Qch / (A_node[wn] * (Tm[wn] - Tb_w)).sum()
        # ENERGY-BASED BULK TEMPERATURE AT THE STATIONS
        srt = np.argsort(s_w)
        cumF = np.concatenate([[0.0], np.cumsum(F[wn][srt])])
        TbE = T_in + np.interp(s, np.concatenate([[0.0], s_w[srt]]), cumF) / (mdot * fl["cp"])
        # ---- BENDS: TURNING ANGLE OF THE CENTROID PATH OVER s +- D_h
        tang = np.gradient(cen, s, axis=0)
        tang /= np.maximum(np.linalg.norm(tang, axis=1), 1e-300)[:, None]

        def direction(x):
            v = np.array([np.interp(x, s, tang[:, j]) for j in range(3)])
            return v / max(np.linalg.norm(v), 1e-300)

        turn = np.array([np.degrees(np.arccos(np.clip(direction(x - D) @ direction(x + D), -1.0, 1.0)))
                         for x in s])
        in_bend = turn > 10.0
        # ---- BINS ALONG s (WIDTH --bin x D_h)
        width = args.bin * D
        nb = max(1, int(round(L / width)))
        edges = np.linspace(0.0, L, nb + 1)
        edges[-1] += 1e-12
        bidx_ = np.clip(np.digitize(s_w, edges) - 1, 0, nb - 1)
        # WALL CLASS OF EACH NODE FROM ITS FACE NORMALS (AREA-WEIGHTED)
        nsum = np.zeros((n, 3))
        sel = ich == k
        for j in range(3):
            np.add.at(nsum, itri[sel, j], nrm[sel] * iarea[sel, None])
        nn_w = nsum[wn]
        dom = np.argmax(np.abs(nn_w), axis=1)
        wall = np.where(dom == 0, 2, np.where(dom == 2, 3, np.where(nn_w[:, 1] < 0, 0, 1)))
        Aw, Fw, Tw_n = A_node[wn], F[wn], Tm[wn]
        # SMOOTH q'(s): LEAST-SQUARES SLOPE OF THE CUMULATIVE WALL HEAT W(s) = SUM_{s_a < s} F_a
        # OVER s +- width (ALL NODES IN THE WINDOW). THE NODE-TO-NODE SCATTER OF THE
        # CONSISTENT FLUX CANCELS IN W; THE TOTAL HEAT IS UNCHANGED.
        o_ = np.argsort(s_w)
        s_sorted = s_w[o_]
        W_sorted = np.cumsum(Fw[o_])

        def q_slope(x0, half):
            m_ = (s_sorted >= x0 - half) & (s_sorted <= x0 + half)
            if m_.sum() < 8:
                return np.nan
            xs, ws = s_sorted[m_], W_sorted[m_]
            xm = xs.mean()
            return float(((xs - xm) * (ws - ws.mean())).sum() / ((xs - xm) ** 2).sum())

        rows_k = []
        for bi in range(nb):
            mb = bidx_ == bi
            if mb.sum() < 8:
                continue
            ds = edges[bi + 1] - edges[bi]
            sc = 0.5 * (edges[bi] + edges[bi + 1])
            Ab, Fb = Aw[mb], Fw[mb]
            Tw = (Ab * Tw_n[mb]).sum() / Ab.sum()
            dTb = (Ab * (Tw_n[mb] - Tb_w[mb])).sum() / Ab.sum()            # PERIMETER-MEAN T_w - T_b
            qs = q_slope(sc, width)                                          # SMOOTH q' [W/m]
            Pb = Ab.sum() / ds                                               # WETTED PERIMETER [m]
            bend = bool(np.interp(sc, s, in_bend.astype(float)) > 0.0)
            row = dict(channel=k, s=sc, bend=int(bend), nodes=int(mb.sum()), perimeter=Ab.sum() / ds,
                       T_b=float(np.interp(sc, s, Tb)), T_b_mix=float(np.interp(sc, s, Tb_mix)),
                       T_b_energy=float(np.interp(sc, s, TbE)), T_w=Tw, dT=dTb,
                       q_line=qs, q_line_bin=Fb.sum() / ds, q_w=qs / Pb,
                       h_raw=qs / (Pb * dTb) if dTb != 0 else np.nan,
                       p_Pa=fl["rho"] * float(np.interp(sc, s, [r_["p_A"] for r_ in st_rows])))
            # PER WALL (STRAIGHT PARTS ONLY; IN A BEND THE WALL CLASSES ROTATE)
            for wi, wname in enumerate(WALLS):
                mw = mb & (wall == wi)
                row["q_" + wname] = np.nan
                row["dT_" + wname] = np.nan
                row["h_raw_" + wname] = np.nan
                if bend or mw.sum() < 4 or A_node[wn][mw].sum() < 0.5 * D * ds:
                    continue
                Am = Aw[mw]
                row["q_" + wname] = Fw[mw].sum() / Am.sum()
                row["dT_" + wname] = (Am * (Tw_n[mw] - Tb_w[mw])).sum() / Am.sum()
                row["h_raw_" + wname] = row["q_" + wname] / row["dT_" + wname] if row["dT_" + wname] != 0 else np.nan
            rows_k.append(row)
        # ---- h ONLY WHERE IT IS DEFINED: HEAT INTO THE WATER AND A WALL-BULK
        #      DIFFERENCE ABOVE 5 % OF THE CHANNEL'S LARGEST (AND >= 0.5 K).
        #      ELSEWHERE h = q / (T_w - T_b) IS A RATIO OF TWO SMALL NUMBERS.
        dmax = max([r_["dT"] for r_ in rows_k] + [0.0])
        thr = max(0.5, 0.05 * dmax)
        for r_ in rows_k:
            ok = r_["q_line"] > 0 and r_["dT"] > thr
            r_["h"] = r_["h_raw"] if ok else np.nan
            r_["Nu"] = r_["h"] * D / fl["k"]
            for wname in WALLS:
                okw = (np.isfinite(r_["q_" + wname]) and r_["q_" + wname] > 0 and r_["dT_" + wname] > thr)
                r_["h_" + wname] = r_["h_raw_" + wname] if okw else np.nan
                r_["Nu_" + wname] = r_["h_" + wname] * D / fl["k"]
        station_rows.extend(rows_k)
        bends = []
        for i in range(len(s)):
            if in_bend[i] and (i == 0 or not in_bend[i - 1]):
                j = i
                while j + 1 < len(s) and in_bend[j + 1]:
                    j += 1
                bends.append((s[i], s[j]))
        bend_ranges[k] = bends
        dT_mean = (A_node[wn] * (Tm[wn] - Tb_w)).sum() / A_node[wn].sum()
        # ---- ONE h PER SEGMENT (STRAIGHT PARTS AND BENDS): Q / (A <T_w - T_b>_A)
        cuts = [0.0] + [x for b_ in bends for x in b_] + [L + 1e-12]
        names = (["inlet leg", "bend 1", "front run", "bend 2", "outlet leg"] if len(bends) == 2
                 else ["segment %d" % (i + 1) for i in range(len(cuts) - 1)])
        p_st = fl["rho"] * np.array([r_["p_A"] for r_ in st_rows])
        for i in range(len(cuts) - 1):
            a0, a1 = cuts[i], cuts[i + 1]
            ms = (s_w >= a0) & (s_w < a1)
            if ms.sum() < 8 or a1 - a0 <= 0:
                continue
            Q_ = Fw[ms].sum()
            A_ = Aw[ms].sum()
            dT_ = (Aw[ms] * (Tw_n[ms] - Tb_w[ms])).sum() / A_
            h_ = Q_ / (A_ * dT_) if (Q_ > 0 and dT_ > thr) else np.nan
            segment_rows.append(dict(channel=k, segment=names[i], s_start=a0, s_end=min(a1, L), length=min(a1, L) - a0,
                                     Q=Q_, wall_area=A_, q_w_mean=Q_ / A_, T_w_mean=(Aw[ms] * Tw_n[ms]).sum() / A_,
                                     T_w_max=float(Tw_n[ms].max()), T_b_start=float(np.interp(a0, s, Tb)),
                                     T_b_end=float(np.interp(min(a1, L), s, Tb)), dT_wall_bulk=dT_, h=h_,
                                     Nu=h_ * D / fl["k"],
                                     dp=float(np.interp(a0, s, p_st) - np.interp(min(a1, L), s, p_st))))
        # ---- PRESSURE DROP AND SUMMARY
        U = mdot / (fl["rho"] * area_ch)
        Re = fl["rho"] * U * D / fl["mu"] if fl["mu"] > 0 else np.nan
        dp_A = fl["rho"] * (p_in_A - p_out_A)
        p_in_m = (tri_integrals(X, tin, {}, dict(qp=(Um, Pm)), nin)["qp"]) / pin["q"]
        p_out_m = (tri_integrals(X, tout, {}, dict(qp=(Um, Pm)), nout)["qp"]) / pout["q"]
        dp_m = fl["rho"] * (p_in_m - p_out_m)
        dp_0 = fl["rho"] * (K_in - K_out)
        f_app = 2.0 * dp_0 * D / (fl["rho"] * U * U * L)
        devm = np.max(np.abs(mflux[1:-1] / mdot - 1.0)) if len(mflux) > 2 else np.nan
        row = dict(channel=k, D_h=D, length=L, area=area_ch, mdot=mdot, mdot_out=mdot_out, U=U, Re=Re,
                   T_in=T_in, T_out=T_out, Q_wall=Qch,
                   Q_enthalpy=fl["rho"] * fl["cp"] * ((pout["qT"] + pout["uT"] - T_in * pout["q"])
                                                      + (pin["qT"] + pin["uT"] - T_in * pin["q"])),
                   dp_static_area=dp_A, dp_static_mass=dp_m, dp_total=dp_0,
                   f_app=f_app, fRe_app=f_app * Re, fRe_ratio_to_56_91=f_app * Re / 56.91,
                   pumping_W=mdot * dp_0 / fl["rho"], h_mean=h_ch, Nu_mean=h_ch * D / fl["k"],
                   dT_wall_bulk_mean=dT_mean, h_threshold_K=thr,
                   wall_area=A_node[wn].sum(), station_mass_dev_max=devm,
                   Tb_minus_energy_max=float(np.max(np.abs(Tb - TbE))),
                   Tb_mix_minus_energy_max=float(np.max(np.abs(Tb_mix - TbE))), phi_cg_info=info)
        row["blocked"] = int(not np.isfinite(devm) or devm > 0.5)
        if row["blocked"]:
            print("WARNING: CHANNEL %d CARRIES (ALMOST) NO FLOW THROUGH ITS CROSS-SECTIONS (MESH TOO COARSE?);"
                  " LEFT OUT OF THE PLOTS" % k)
        summary.append(row)
        print("CH %d  : L %.4f m, D_h %.4g m, m %.6g kg/s (out %.6g), U %.4g m/s, Re %.0f, max station m dev %.2e"
              % (k, L, D, mdot, mdot_out, U, Re, devm))
        print("        T_in %.3f K, T_out %.3f K | Q_wall %.5g W, enthalpy rise rho c_p INT u.n (T - T_in) %.5g W"
              " | max |T_b - T_b,E| %.3f K (mixing cup %.3f K)"
              % (T_in, T_out, Qch, row["Q_enthalpy"], row["Tb_minus_energy_max"], row["Tb_mix_minus_energy_max"]))
        print("        dp static (area) %.4g Pa, (mass) %.4g Pa, total %.4g Pa | f_app Re %.4g (%.3g x 56.91)"
              " | pumping %.4g W" % (dp_A, dp_m, dp_0, row["fRe_app"], row["fRe_ratio_to_56_91"], row["pumping_W"]))
        print("        channel mean: h %.5g W/m2K, Nu %.4g, mean T_w - T_b %.3f K (h shown where T_w - T_b > %.2f K"
              " and q > 0)" % (h_ch, row["Nu_mean"], dT_mean, thr))

    # ================================
    # FILES
    # ================================
    with open(out + "_summary.csv", "w") as handle:
        w = csv.DictWriter(handle, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
    keys = list(station_rows[0].keys())
    for r_ in station_rows:
        for k_ in r_:
            if k_ not in keys:
                keys.append(k_)
    blocked = set(r_["channel"] for r_ in summary if r_.get("blocked"))
    segment_rows = [r_ for r_ in segment_rows if r_["channel"] not in blocked]
    if segment_rows:
        with open(out + "_segments.csv", "w") as handle:
            w = csv.DictWriter(handle, fieldnames=list(segment_rows[0].keys()))
            w.writeheader()
            w.writerows(segment_rows)
        print("SEGMENTS (h = Q / (A <T_w - T_b>), dp = STATIC, AREA-WEIGHTED):")
        print("  ch  segment       L [mm]   Q [W]  q_w [W/m2]  T_w max [K]  T_w-T_b [K]  h [W/m2K]    Nu   dp [Pa]")
        for r_ in segment_rows:
            print("  %2d  %-12s %7.1f %8.2f %10.0f %11.2f %11.2f %10.1f %7.2f %8.2f"
                  % (r_["channel"], r_["segment"], 1e3 * r_["length"], r_["Q"], r_["q_w_mean"], r_["T_w_max"],
                     r_["dT_wall_bulk"], r_["h"], r_["Nu"], r_["dp"]))
    with open(out + "_stations.csv", "w") as handle:
        w = csv.DictWriter(handle, fieldnames=keys)
        w.writeheader()
        w.writerows(station_rows)
    # INTERFACE TRIANGLES
    q_face = np.where(A_node[itri] > 0, F[itri] / np.where(A_node[itri] > 0, A_node[itri], 1.0), 0.0).mean(axis=1)
    Tw_face = Tm[itri].mean(axis=1)
    Tb_face = np.nanmean(Tb_node[itri], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        h_face = q_face / (Tw_face - Tb_face)
    Dface = np.array([summary[c_ - 1]["D_h"] if 0 < c_ <= len(summary) else np.nan for c_ in ich])
    fields = dict(q_w=q_face, T_w=Tw_face, T_b=Tb_face, h=h_face, Nu=h_face * Dface / fl["k"],
                  s=np.nanmean(s_node[itri], axis=1), channel=ich.astype(float))
    nodes, inv = np.unique(itri.reshape(-1), return_inverse=True)
    nf = len(itri)
    with open(out + "_interface.vtu", "w") as v:
        v.write('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">\n'
                '<UnstructuredGrid><Piece NumberOfPoints="%d" NumberOfCells="%d">\n' % (len(nodes), nf))
        v.write('<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">\n')
        np.savetxt(v, X[nodes], fmt="%.9g")
        v.write('</DataArray></Points>\n<Cells>\n<DataArray type="Int64" Name="connectivity" format="ascii">\n')
        np.savetxt(v, inv.reshape(-1, 3), fmt="%d")
        v.write('</DataArray>\n<DataArray type="Int64" Name="offsets" format="ascii">\n')
        np.savetxt(v, 3 * np.arange(1, nf + 1), fmt="%d")
        v.write('</DataArray>\n<DataArray type="UInt8" Name="types" format="ascii">\n')
        np.savetxt(v, np.full(nf, 5), fmt="%d")
        v.write('</DataArray>\n</Cells>\n<CellData Scalars="h">\n')
        for name, val in fields.items():
            v.write('<DataArray type="Float64" Name="%s" format="ascii">\n' % name)
            np.savetxt(v, np.nan_to_num(val, nan=0.0, posinf=0.0, neginf=0.0), fmt="%.7g")
            v.write("</DataArray>\n")
        v.write("</CellData>\n</Piece></UnstructuredGrid></VTKFile>\n")
    print("WROTE  : %s_summary.csv, %s_stations.csv, %s_segments.csv, %s_interface.vtu" % (out, out, out, out))
    if not args.no_plots:
        plot_all(station_rows, summary, bend_ranges, out)


def plot_all(rows, summary, bends, out):
    # ================================
    # PUBLICATION STYLE (BASE: tools/plot_flatplate_paper_tmr_py36.py)
    #   COMPUTER MODERN TEXT AND MATHS (cmr10 + cm), TICKS INSIDE ON ALL SIDES
    #   THIN BLACK LINES WITH OPEN ACADEMIC MARKERS (NO COLOUR), REGULAR WEIGHT
    #   EVERYWHERE, OPAQUE LEGEND BOX WITH A THIN GREY FRAME, BENDS SHADED.
    #   h AND Nu ONLY WHERE DEFINED (SEE THE MASK IN main).
    # ================================
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["cmr10", "DejaVu Serif"], "font.size": 9.5,
        "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": True,
        "font.weight": "normal", "axes.labelweight": "normal", "axes.titleweight": "normal",
        "axes.labelsize": 10.5, "legend.fontsize": 8.5, "xtick.labelsize": 9.0, "ytick.labelsize": 9.0,
        "axes.linewidth": 0.6, "lines.linewidth": 0.8, "lines.markersize": 4.0,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.minor.width": 0.45, "ytick.minor.width": 0.45,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "legend.frameon": True, "legend.framealpha": 1.0, "legend.fancybox": False,
        "legend.edgecolor": "0.55", "legend.facecolor": "white", "patch.linewidth": 0.5,
        "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.03, "pdf.fonttype": 42,
        "figure.facecolor": "white", "axes.facecolor": "white"})
    # MARKER PER CHANNEL / CURVE: STAR, RIGHT TRIANGLE, OPEN CIRCLE, OPEN SQUARE
    MK = {1: dict(marker="*", ms=5.5, mfc="black"), 2: dict(marker=">", ms=4.0, mfc="white"),
          3: dict(marker="o", ms=3.6, mfc="white"), 4: dict(marker="s", ms=3.4, mfc="white")}
    bad = set(r_["channel"] for r_ in summary if r_.get("blocked"))
    chans = sorted(set(r["channel"] for r in rows) - bad)
    meta = dict((r_["channel"], r_) for r_ in summary)

    def series(k, key):
        R = [r for r in rows if r["channel"] == k]
        return np.array([r["s"] for r in R]) * 1e3, np.array([r.get(key, np.nan) for r in R], float)

    def curve(ax, x, y, mk, label=None, ls="-"):
        every = max(1, int(round(len(x) / 18.0)))                        # ABOUT 18 MARKERS PER CURVE
        ax.plot(x, y, linestyle=ls, color="black", lw=0.8, markevery=every if ls != "none" else 1,
                mec="black", mew=0.6, label=label, **mk)

    def shade(ax, k, label=False):
        for a0, a1 in bends.get(k, []):
            ax.axvspan(a0 * 1e3, a1 * 1e3, color="0.93", lw=0, zorder=0)
            if label:
                ax.text(0.5 * (a0 + a1) * 1e3, 1.01, "bend", transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontsize=7.5, color="0.4")

    def logscale(ax, vals):
        v = vals[np.isfinite(vals) & (vals > 0)]
        if len(v):
            ax.set_yscale("log")
            ax.set_ylim(10 ** np.floor(np.log10(v.min())), 10 ** np.ceil(np.log10(v.max())))

    def save(fig, name):
        fig.savefig(out + "_" + name + ".png")
        fig.savefig(out + "_" + name + ".pdf")
        plt.close(fig)

    # ---- ONE FIGURE PER CHANNEL: T, q', Nu, p ALONG s
    for k in chans:
        m = meta[k]
        fig, axs = plt.subplots(4, 1, figsize=(6.0, 7.6), sharex=True)
        s_, Tw = series(k, "T_w")
        _, Tb = series(k, "T_b")
        curve(axs[0], s_, Tw, MK[1], "wall, $T_w$ (perimeter mean)")
        curve(axs[0], s_, Tb, MK[2], "bulk, $T_b$", ls="--")
        axs[0].set_ylabel("$T$ [K]")
        axs[0].legend(loc="upper left")
        _, q = series(k, "q_line")
        axs[1].axhline(0.0, color="0.6", lw=0.5)
        curve(axs[1], s_, q, MK[1])
        axs[1].set_ylabel("$q'$ [W m$^{-1}$]")
        _, Nu = series(k, "Nu")
        _, Nuc = series(k, "Nu_ceil")
        curve(axs[2], s_, Nu, MK[1], "perimeter mean")
        if np.isfinite(Nuc).any():
            curve(axs[2], s_, Nuc, MK[2], "wall facing the first wall", ls="none")
        logscale(axs[2], np.concatenate([Nu, Nuc]))
        axs[2].set_ylabel("$Nu$")
        axs[2].legend(loc="upper right")
        _, p = series(k, "p_Pa")
        curve(axs[3], s_, p, MK[1])
        axs[3].set_ylabel(r"$\bar{p}$ [Pa]")
        axs[3].set_xlabel("$s$ [mm]")
        for i, ax in enumerate(axs):
            shade(ax, k, label=(i == 0))
            ax.text(-0.135, 1.0, "(%s)" % "abcd"[i], transform=ax.transAxes, va="top", ha="left")
            ax.margins(x=0.0)
        fig.suptitle("Channel %d:  $D_h$ = %.0f mm,  $Re$ = %.0f,  $\\dot m$ = %.4f kg s$^{-1}$"
                     % (k, m["D_h"] * 1e3, m["Re"], m["mdot"]), y=0.995, fontsize=10)
        fig.align_ylabels(axs)
        fig.tight_layout(h_pad=0.4)
        save(fig, "channel%d" % k)

    # ---- ALL CHANNELS: Nu, T_w, PRESSURE
    for name, key, ylab, log in (("Nu", "Nu", "$Nu$", True),
                                 ("wall_temperature", "T_w", "$T_w$ [K]", False),
                                 ("pressure", "p_Pa", r"$\bar{p}$ [Pa]", False)):
        fig, ax = plt.subplots(figsize=(6.0, 3.4))
        allv = []
        for k in chans:
            x, v = series(k, key)
            curve(ax, x, v, MK.get(k, MK[1]), "channel %d" % k)
            allv.append(v)
        if log:
            logscale(ax, np.concatenate(allv))
        ax.set_xlabel("$s$ [mm]")
        ax.set_ylabel(ylab)
        ax.legend(loc="best", ncol=2)
        ax.margins(x=0.0)
        save(fig, name)
    print("WROTE  : %s_channel{%s}, _Nu, _wall_temperature, _pressure (.png, .pdf)"
          % (out, ",".join(str(k) for k in chans)))


if __name__ == "__main__":
    main()
