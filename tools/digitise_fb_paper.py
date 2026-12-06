#!/usr/bin/env python3
# ================================
# FILE      : digitise_fb_paper.py
# PURPOSE   : EXACT EXTRACTION OF THE FB AND FEM CURVES OF THE FLUX-BALANCE
#             PAPER (STRAIGHT FIRST-WALL CHANNEL, FIGS. 8-11) FROM THE VECTOR
#             PATHS OF THE PDF; NO PIXEL READING.
#               - AXES: LINEAR FIT OF THE NUMERIC TICK LABELS (WORD CENTRES)
#               - FEM CURVES: STROKED PATHS (ALL ITEM END POINTS)
#               - FB MARKERS: SMALL FILLED SHAPES, CENTRE OF THE BOUNDING BOX;
#                 SHAPE FROM THE PATH ('re' SQUARE, 4 LINES DIAMOND, 3 LINES
#                 TRIANGLE)
#               - FB DASHED LINES (FIG. 11): FILLED DASH OUTLINES, CENTRE LINE
#                 BY AVERAGING THE OUTLINE POINTS IN 0.5 pt BINS OF x
#               - LEGEND SAMPLES (SHORT LINES, MARKERS NEXT TO THE LEGEND
#                 TEXT) ARE EXCLUDED
#             WRITES cases/first_wall_fb/reference/pdf/fb_figNN[a|b].csv:
#               series,x,T   (x OR y IN m AS ON THE PLOT, T IN K)
#
# USAGE     : python3 tools/digitise_fb_paper.py PAPER.pdf [--out DIR]
# ================================

from __future__ import print_function

import argparse
import os
import re

import numpy as np

BLUE = (0.03, 0.11, 0.84)
BLACK = (0.0, 0.0, 0.0)
RED = (1.0, 0.0, 0.0)
PURPLE = (0.63, 0.17, 0.58)

# FIGURE, PAGE (0-BASED), FRAME (x0, y0, x1, y1) IN pt, SERIES:
#   (NAME, KIND, COLOUR, SHAPE)   KIND: line | marker | dashfill
FIGURES = [
    ("fig08a", 7, (365.8, 61.3, 512.4, 180.4), [
        ("FEM inlet", "line", BLUE, None), ("FEM outlet", "line", BLACK, None),
        ("FB inlet", "marker", RED, "diamond"), ("FB outlet", "marker", RED, "square")]),
    ("fig08b", 7, (366.9, 230.1, 510.8, 350.2), [
        ("FEM inlet", "line", BLUE, None), ("FEM outlet", "line", BLACK, None),
        ("FB inlet", "marker", RED, "diamond"), ("FB outlet", "marker", RED, "square")]),
    ("fig09a", 8, (110.5, 193.1, 257.1, 312.3), [
        ("FEM inlet", "line", BLUE, None), ("FEM outlet", "line", BLACK, None),
        ("FB inlet", "marker", RED, "diamond"), ("FB outlet", "marker", RED, "square")]),
    ("fig09b", 8, (110.7, 362.0, 256.6, 481.7), [
        ("FEM inlet", "line", BLUE, None), ("FEM outlet", "line", BLACK, None),
        ("FB inlet", "marker", RED, "diamond"), ("FB outlet", "marker", RED, "square")]),
    ("fig10", 8, (365.9, 193.1, 515.7, 312.2), [
        ("FEM", "line", BLUE, None), ("FEM Qv", "line", BLACK, None),
        ("FB", "marker", RED, "square"), ("FB Qv", "marker", PURPLE, "triangle")]),
    ("fig11", 8, (360.7, 388.2, 511.1, 507.4), [
        ("FEM", "line", RED, None), ("FEM Qv", "line", BLACK, None),
        ("FB", "dashfill", PURPLE, None), ("FB Qv", "dashfill", RED, None)]),
]


def same(c, ref, tol=0.03):
    return c is not None and len(c) == 3 and all(abs(a - b) <= tol for a, b in zip(c, ref))


def points(dr):
    out = []
    for it in dr["items"]:
        if it[0] == "l":
            out += [it[1], it[2]]
        elif it[0] == "c":
            out += [it[1], it[4]]
        elif it[0] == "re":
            r = it[1]
            out += [r.tl, r.br]
    return np.array([(p.x, p.y) for p in out])


def shape(dr):
    kinds = [it[0] for it in dr["items"]]
    if kinds == ["re"]:
        return "square"
    if kinds.count("l") == 4:
        return "diamond"
    if kinds.count("l") == 3:
        return "triangle"
    return "other"


def calibrate(words, frame):
    x0, y0, x1, y1 = frame
    num = re.compile(r"^-?\d+(\.\d+)?$")
    ys = [((w[1] + w[3]) / 2, float(w[4])) for w in words
          if num.match(w[4]) and w[2] < x0 + 1 and x0 - 40 < w[0] and y0 - 6 < (w[1] + w[3]) / 2 < y1 + 6]
    xs = [((w[0] + w[2]) / 2, float(w[4])) for w in words
          if num.match(w[4]) and y1 < w[1] < y1 + 14 and x0 - 8 < (w[0] + w[2]) / 2 < x1 + 8]
    ay = np.polyfit([p for p, _ in ys], [v for _, v in ys], 1)
    ax = np.polyfit([p for p, _ in xs], [v for _, v in xs], 1)
    ry = np.max(np.abs(np.polyval(ay, [p for p, _ in ys]) - [v for _, v in ys]))
    rx = np.max(np.abs(np.polyval(ax, [p for p, _ in xs]) - [v for _, v in xs]))
    return ax, ay, rx, ry, len(xs), len(ys)


def legend_box(words, frame):
    x0, y0, x1, y1 = frame
    lw = [w for w in words if w[4] in ("FEM", "FB") and x0 < w[0] < x1 and y0 < w[1] < y1]
    return (min(w[0] for w in lw) - 20.0, min(w[1] for w in lw) - 3.0, x1, max(w[3] for w in lw) + 3.0)


def extract(page, frame, series):
    words = page.get_text("words")
    ax, ay, rx, ry, nx, ny = calibrate(words, frame)
    lb = legend_box(words, frame)
    x0, y0, x1, y1 = frame
    in_frame = lambda r: r.x0 >= x0 - 3.0 and r.x1 <= x1 + 3.0 and r.y0 >= y0 - 3.0 and r.y1 <= y1 + 3.0
    in_legend = lambda cx, cy: lb[0] <= cx <= lb[2] and lb[1] <= cy <= lb[3]
    out = {}
    drawings = page.get_drawings()
    for name, kind, colour, shp in series:
        pts = []
        for dr in drawings:
            r = dr["rect"]
            if not in_frame(r):
                continue
            stroke, fill = dr.get("color"), dr.get("fill")
            # DATA CURVES HAVE VERTICAL EXTENT; TICK ROWS AND AXES LIE FLAT ON
            # THE FRAME EDGES (HEIGHT < 2.5 pt)
            if kind == "line" and same(stroke, colour) and not fill and r.width > 20.0 \
                    and r.height > 2.5 and not any(it[0] == "re" for it in dr["items"]):
                pts.append(points(dr))
            elif kind == "marker" and same(fill, colour) and r.width < 5.0 and r.height < 5.0 \
                    and shape(dr) == shp and not in_legend(r.x0 + r.width / 2, r.y0 + r.height / 2):
                pts.append(np.array([[r.x0 + r.width / 2, r.y0 + r.height / 2]]))
            elif kind == "dashfill" and same(fill, colour) and not stroke and r.width > 20.0:
                p = points(dr)
                b = np.round(p[:, 0] / 0.5)
                pts.append(np.array([[p[b == k, 0].mean(), p[b == k, 1].mean()] for k in np.unique(b)]))
        if not pts:
            raise SystemExit("NO DATA FOR %s" % name)
        p = np.vstack(pts)
        p = p[np.argsort(p[:, 0])]
        _, keep = np.unique(np.round(p[:, 0], 3), return_index=True)
        p = p[np.sort(keep)]
        out[name] = np.c_[np.polyval(ax, p[:, 0]), np.polyval(ay, p[:, 1])]
    return out, (rx, ry, nx, ny)


def main():
    import pymupdf
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf")
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--out", default=os.path.join(here, "..", "cases", "first_wall_fb", "reference", "pdf"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    doc = pymupdf.open(args.pdf)
    for fid, pno, frame, series in FIGURES:
        data, (rx, ry, nx, ny) = extract(doc[pno], frame, series)
        path = os.path.join(args.out, "fb_%s.csv" % fid)
        with open(path, "w") as f:
            f.write("# FB PAPER %s, PAGE %d, VECTOR EXTRACTION (tools/digitise_fb_paper.py)\n" % (fid, pno + 1))
            f.write("# AXIS FIT: %d x LABELS max dev %.2e, %d y LABELS max dev %.2e\n" % (nx, rx, ny, ry))
            f.write("series,x,T\n")
            for name, xy in data.items():
                for x, t in xy:
                    f.write("%s,%.6g,%.4f\n" % (name, x, t))
        print("%-7s %s" % (fid, "  ".join("%s %d pts [%.2f..%.2f K]" % (n, len(v), v[:, 1].min(), v[:, 1].max())
                                          for n, v in data.items())))
    print("WROTE  : %s/fb_fig*.csv" % os.path.abspath(args.out))


if __name__ == "__main__":
    main()
