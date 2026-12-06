#!/usr/bin/env python3
# ================================
# FILE      : plot_contours.py
# PURPOSE   : FILLED CONTOUR PLOT OF ONE FIELD ON A MESH PLANE z = z0 OF A
#             CBS3D RESULT (SERIAL .vtu OR DISTRIBUTED .pvtu). THE PLANE MUST
#             BE A PLANE OF MESH NODES (E.G. THE SYMMETRY FACE OF A SLAB, OR AN
#             EXTRUSION LAYER); ITS TRIANGLES ARE THE TETRAHEDRON FACES LYING
#             IN IT, SO HOLES (A CYLINDER, A STEP) STAY HOLES.
#
# USAGE     : python3 tools/plot_contours.py RESULT --field FIELD [OPTIONS]
#   RESULT    A .pvtu/.vtu FILE, OR A FOLDER (ITS NEWEST .pvtu IS USED)
#   --field   velocity_magnitude | u | v | w | pressure | temperature |
#             nu_t | ANY POINT ARRAY OF THE FILE
#   --z       PLANE z0 (DEFAULT: THE LOWEST NODE PLANE)
#   --levels  NUMBER OF CONTOUR LEVELS (DEFAULT 32)
#   --range   LO HI   FIXED COLOUR RANGE (DEFAULT: DATA RANGE)
#   --xlim, --ylim    PLOT WINDOW
#   --lines   ADD THIN BLACK ISOLINES
#   --cmap    MATPLOTLIB COLOUR MAP (DEFAULT viridis; gray FOR PRINT)
#   --label   COLOUR-BAR LABEL (DEFAULT: THE FIELD NAME)
#   --width   FIGURE WIDTH IN INCHES (DEFAULT 6.5)
#   --out     OUTPUT STEM (DEFAULT: <RESULT FOLDER>/<field>_z<z0>), .png + .pdf
#
# EXAMPLE   : python3 tools/plot_contours.py run/output/cyl --field velocity_magnitude \
#                 --xlim 0 1.2 --lines
# ================================
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cbs_plotstyle as ps  # noqa: E402
from heat_transfer_coefficient import _load, latest  # noqa: E402

COMPONENTS = {"u": 0, "v": 1, "w": 2}


def field_values(path, name):
    # ================================
    # NODAL VALUES OF THE REQUESTED FIELD ON THE MERGED GLOBAL MESH
    # ================================
    base = "velocity" if name in COMPONENTS or name == "velocity_magnitude" else name
    data = _load(path) if "f_" + base in _load(path) else _load(path, extra=(base,))
    if "f_" + base not in data:
        raise SystemExit("NO POINT ARRAY '%s' IN %s" % (base, path))
    values = data["f_" + base]
    if name in COMPONENTS:
        values = values.reshape(len(data["X"]), -1)[:, COMPONENTS[name]]
    elif name == "velocity_magnitude":
        values = np.linalg.norm(values.reshape(len(data["X"]), -1), axis=1)
    return data, values


def plane_triangles(data, z0, tol):
    # ================================
    # TETRAHEDRON FACES WHOSE THREE NODES LIE ON z = z0, EACH FACE ONCE
    # ================================
    X, tets = data["X"], data["tets"]
    on = np.abs(X[:, 2] - z0) <= tol
    faces = np.concatenate([tets[:, [0, 1, 2]], tets[:, [0, 1, 3]],
                            tets[:, [0, 2, 3]], tets[:, [1, 2, 3]]])
    faces = faces[on[faces].all(axis=1)]
    return np.unique(np.sort(faces, axis=1), axis=0)


def node_planes(data):
    z = data["X"][data["used"], 2]
    values, counts = np.unique(np.round(z, 9), return_counts=True)
    order = np.argsort(-counts)[:8]
    return ", ".join("%.6g (%d nodes)" % (values[i], counts[i]) for i in sorted(order))


def main():
    p = argparse.ArgumentParser(description="Contour plot of a CBS3D field on a mesh plane.")
    p.add_argument("result")
    p.add_argument("--field", required=True)
    p.add_argument("--z", type=float)
    p.add_argument("--levels", type=int, default=32)
    p.add_argument("--range", type=float, nargs=2)
    p.add_argument("--xlim", type=float, nargs=2)
    p.add_argument("--ylim", type=float, nargs=2)
    p.add_argument("--lines", action="store_true")
    p.add_argument("--cmap", default="viridis")
    p.add_argument("--label")
    p.add_argument("--width", type=float, default=6.5)
    p.add_argument("--out")
    a = p.parse_args()

    path = latest(a.result)
    data, values = field_values(path, a.field)
    X = data["X"]
    z0 = a.z if a.z is not None else float(X[data["used"], 2].min())
    span = float(np.ptp(X[data["used"]], axis=0).max())
    tri = plane_triangles(data, z0, 1.0e-9 * max(span, 1.0))
    if len(tri) == 0:
        raise SystemExit("NO MESH PLANE AT z = %g. NODE PLANES: %s" % (z0, node_planes(data)))

    import matplotlib.tri as mtri
    ps.setup()
    xy = X[:, :2]
    used = np.unique(tri)
    lo, hi = a.range if a.range else (values[used].min(), values[used].max())
    if hi <= lo:
        hi = lo + 1.0e-12
    levels = np.linspace(lo, hi, a.levels + 1)

    x0, x1 = a.xlim if a.xlim else (xy[used, 0].min(), xy[used, 0].max())
    y0, y1 = a.ylim if a.ylim else (xy[used, 1].min(), xy[used, 1].max())
    aspect = (y1 - y0) / max(x1 - x0, 1.0e-30)
    fig, ax = ps.figure(a.width, max(1.6, min(a.width * aspect + 0.9, 9.0)))
    triang = mtri.Triangulation(xy[:, 0], xy[:, 1], tri)
    filled = ax.tricontourf(triang, np.clip(values, lo, hi), levels=levels, cmap=a.cmap, extend="neither")
    if a.lines:
        ax.tricontour(triang, values, levels=levels[::2], colors="black", linewidths=0.3)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    bar = fig.colorbar(filled, ax=ax, orientation="horizontal" if aspect < 0.6 else "vertical",
                       fraction=0.05, pad=0.18 if aspect < 0.6 else 0.03)
    from matplotlib.ticker import MaxNLocator
    bar.locator = MaxNLocator(6)
    bar.update_ticks()
    bar.set_label(a.label or a.field.replace("_", " "))
    bar.ax.tick_params(direction="in")
    fig.tight_layout()

    stem = a.out or os.path.join(os.path.dirname(path), "%s_z%g" % (a.field, z0))
    ps.save(fig, stem, source=path)


if __name__ == "__main__":
    main()
