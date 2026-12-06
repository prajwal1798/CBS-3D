#!/usr/bin/env python3
# ================================
# FILE      : probe_vtu.py
# PURPOSE   : TEMPERATURE (AND SPEED) AT THE PROBE POINTS OF A PROBE FILE,
#             READ FROM SAVED CBS3D RESULTS, ONE COLUMN PER RESULT. COMPARES
#             RUNS THAT HAD NO IN-SOLVER PROBES (E.G. STEADY ENERGY RUNS)
#             WITH THE PROBE TRACES OF A TRANSIENT RUN.
#
#             EACH POINT IS LOCATED IN ITS TETRAHEDRON AND THE NODAL VALUES
#             ARE INTERPOLATED WITH THE BARYCENTRIC (P1) WEIGHTS, THE SAME
#             RULE AS THE SOLVER'S PointSampler.
#
# USAGE     : python3 tools/probe_vtu.py RESULT [RESULT ...]
#                 [--probes cases/blanket_slice/blanket_probes.txt]
#                 [--velocity velocity] [--csv out.csv]
#             RESULT = .pvtu / .vtu / FOLDER (LATEST FILE UNDER IT)
#             RESULT:mean  READS mean_temperature AND mean_velocity (THE TIME
#                          AVERAGES OF A RUN WITH CBS3D_AVERAGE_START_TIME)
#                          INSTEAD OF THE INSTANTANEOUS FIELDS
#
# STATUS    : NUMPY ONLY (READER SHARED WITH heat_transfer_coefficient.py).
# ================================

from __future__ import print_function

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from heat_transfer_coefficient import read_mesh  # noqa: E402


def read_probes(path):
    names, xyz = [], []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        p = s.split()
        names.append(p[0])
        xyz.append([float(v) for v in p[1:4]])
    return names, np.array(xyz)


# ================================
# POINT LOCATION: A k-d TREE OF ELEMENT CENTROIDS GIVES THE k NEAREST
# CANDIDATES; THE BARYCENTRIC TEST PICKS THE CONTAINING ONE. A POINT NOT
# FOUND AMONG THEM (RARE: VERY ELONGATED ELEMENTS) FALLS BACK TO THE
# BRUTE-FORCE BOUNDING-BOX SEARCH. THE TREE IS BUILT ONCE PER MESH.
# ================================
_CACHE = {}


def _locator(X, tets):
    key = (id(X), id(tets), len(tets))
    if key not in _CACHE:
        P = X[tets]
        try:
            from scipy.spatial import cKDTree
            tree = cKDTree(P.mean(axis=1))
        except ImportError:
            tree = None
            print("NOTE   : scipy NOT INSTALLED (python3 -m pip install scipy); "
                  "BRUTE-FORCE POINT LOCATION, SLOW ON LARGE MESHES", file=sys.stderr)
        _CACHE.clear()
        _CACHE[key] = (tree, P.min(axis=1), P.max(axis=1))
    return _CACHE[key]


def _weights(X, tet, p):
    A = np.vstack([np.ones(4), X[tet].T])
    return np.linalg.solve(A, np.r_[1.0, p])


def locate_weights(X, tets, p, k=48):
    # (ELEMENT INDEX, BARYCENTRIC WEIGHTS) OF THE TETRAHEDRON CONTAINING p, OR (None, None)
    tree, lo, hi = _locator(X, tets)
    if tree is not None:
        _d, cand = tree.query(p, k=min(k, len(tets)))
        for e in np.atleast_1d(cand):
            w = _weights(X, tets[e], p)
            if w.min() >= -1e-9:
                return e, w
    size = (hi - lo).max(axis=1)
    tol = 1e-9 * size
    for e in np.where(np.all(lo <= p + tol[:, None], axis=1) & np.all(hi >= p - tol[:, None], axis=1))[0]:
        w = _weights(X, tets[e], p)
        if w.min() >= -1e-9:
            return e, w
    return None, None


def _batch_locate(X, tets, points, cand):
    # BARYCENTRIC WEIGHTS OF EVERY (POINT, CANDIDATE TET) PAIR AT ONCE; FIRST
    # CANDIDATE THAT CONTAINS THE POINT (ALL WEIGHTS >= -1e-9), ELSE -1
    n, k = cand.shape
    a = X[tets[cand, 0]]
    M = np.stack([X[tets[cand, 1]] - a, X[tets[cand, 2]] - a, X[tets[cand, 3]] - a], axis=-1)
    rhs = points[:, None, :] - a
    det = np.linalg.det(M)
    good = np.abs(det) > 0.0
    lam = np.zeros((n, k, 3))
    lam[good] = np.linalg.solve(M[good], rhs[good][..., None])[..., 0]
    w = np.concatenate([1.0 - lam.sum(axis=-1, keepdims=True), lam], axis=-1)
    inside = good & (w.min(axis=-1) >= -1e-9)
    hit = inside.any(axis=1)
    first = np.argmax(inside, axis=1)
    rows = np.arange(n)
    elem = np.where(hit, cand[rows, first], -1)
    return elem, w[rows, first]


def sample(X, field, tets, points):
    # VECTORISED: NEAREST-CENTROID CANDIDATES (k = 64, THEN 1024 FOR THE
    # MISSES: STRETCHED WALL-LAYER CELLS), BRUTE FORCE ONLY FOR THE REST
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    out = np.full((len(points),) + field.shape[1:], np.nan)
    tree, _lo, _hi = _locator(X, tets)
    todo = np.arange(len(points))
    if tree is not None:
        for k in (64, 1024):
            if len(todo) == 0:
                break
            kk = min(k, len(tets))
            for c0 in range(0, len(todo), max(1, 200000 // kk)):
                idx = todo[c0:c0 + max(1, 200000 // kk)]
                _d, cand = tree.query(points[idx], k=kk)
                cand = np.asarray(cand).reshape(len(idx), -1)
                elem, w = _batch_locate(X, tets, points[idx], cand)
                ok = elem >= 0
                out[idx[ok]] = np.einsum("ij,ij...->i...", w[ok], field[tets[elem[ok]]])
            todo = todo[np.isnan(out[todo].reshape(len(todo), -1)[:, 0])]
    for i in todo:
        e, w = locate_weights(X, tets, points[i])
        if e is not None:
            out[i] = np.tensordot(w, field[tets[e]], axes=1)
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("results", nargs="+")
    ap.add_argument("--probes", default=os.path.join(here, "..", "cases", "blanket_slice", "blanket_probes.txt"))
    ap.add_argument("--velocity", default="velocity")
    ap.add_argument("--csv", default=None)
    args = ap.parse_args()

    names, pts = read_probes(args.probes)
    cols = []
    label = []
    for r in args.results:
        tname, vname, tag = "temperature", args.velocity, ""
        if r.endswith(":mean"):
            r, tname, vname, tag = r[:-5], "mean_temperature", "mean_velocity", "_mean"
        path, X, T, U, _used, tets, _mats, _bt, _bc = read_mesh(r, vname, tname)
        both = np.c_[T, np.linalg.norm(U, axis=1)]
        cols.append((path, sample(X, both, tets, pts)))
        label.append((os.path.basename(os.path.dirname(os.path.dirname(os.path.dirname(path)))) or path) + tag)
        print("READ  : %s (%s, %s)" % (path, tname, vname), file=sys.stderr)

    print("%-16s" % "probe" + "".join("%22s" % ("T [K] " + l[-14:]) for l in label)
          + "".join("%20s" % ("|u| " + l[-14:]) for l in label))
    for i, n in enumerate(names):
        print("%-16s" % n + "".join("%22.3f" % c[1][i, 0] for c in cols)
              + "".join("%20.5f" % c[1][i, 1] for c in cols))
    if args.csv:
        with open(args.csv, "w") as f:
            f.write("probe," + ",".join("T_%s,speed_%s" % (l, l) for l in label) + "\n")
            for i, n in enumerate(names):
                f.write(n + "," + ",".join("%.6f,%.6f" % (c[1][i, 0], c[1][i, 1]) for c in cols) + "\n")


if __name__ == "__main__":
    main()
