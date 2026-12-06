#!/usr/bin/env python3
# ================================
# FILE      : fb_xlsx_reference.py
# PURPOSE   : CONVERT THE AUTHORS' DATA WORKBOOK OF THE FLUX-BALANCE PAPER
#             (FB_vs_FEM_Final_study_3D_FW.xlsx, Y. KRISHNAN) INTO THE
#             REFERENCE CSV FILES OF cases/first_wall_fb/reference/xlsx/.
#             EVERY CURVE IS TAKEN FROM AN EXPLICIT CELL RANGE (THE RANGES THE
#             WORKBOOK'S OWN CHARTS PLOT), SO NOTHING IS GUESSED FROM LAYOUT.
#             CONSISTENCY CHECKS ARE PRINTED:
#               1. PROFILE END POINTS AGAINST THE EDGE CURVES (SAME POINT, TWO
#                  SHEETS)
#               2. CURVE MAXIMA AGAINST THE T_min / T_max TABLES
#               3. DUPLICATED COLUMNS, UNIT CHANGES, NORMALISED x
#               4. NUMBERS OUTSIDE EVERY MAPPED RANGE (UNLABELLED CELLS)
#               5. AGREEMENT WITH THE PDF VECTOR EXTRACTION (reference/pdf)
#             OUTPUT FORMAT  series,x,T  (AS tools/digitise_fb_paper.py), x IN m
#             (y FOR THE PLANE PROFILES, PATH LENGTH FOR THE HELIUM), T IN K.
#
# USAGE     : python3 tools/fb_xlsx_reference.py WORKBOOK.xlsx [--out DIR]
# ================================

from __future__ import print_function

import argparse
import csv
import os
import re

import numpy as np

ST, SQ = "Straight channel_tempProfile", "Straight channel_withQ"
SH = "Straight channel_helium path"
BT, BQ = "Bend channel temp_profile", "Bend channel temp_with Q"
BH = "Bend channel_helium path"
PE, PW = "Eurofer with Q with peak heat", "Tungsten with Q with peak heat"
MF, MW = "mass_flow vs Max temp", "mass_flow vs Max temp(Tungsten)"
PATH_BENT = 1.983

# ================================
# CURVES: FILE -> [(SERIES, SHEET, x COLUMN, y COLUMN, FIRST ROW, LAST ROW, OPTIONS)]
# OPTIONS: "C" = y IN DEGREES CELSIUS; ("xscale", s) = x MULTIPLIED BY s
# ================================
CURVES = {
    # STRAIGHT CHANNEL (PAPER FIGS. 8-11)
    "fb_fig08a": [("FEM inlet", ST, "C", "D", 5, 53, ()), ("FEM outlet", ST, "G", "H", 5, 53, ()),
                  ("FB inlet", ST, "A", "B", 5, 13, ()), ("FB outlet", ST, "E", "F", 5, 13, ())],
    "fb_fig08b": [("FEM inlet", SQ, "C", "D", 5, 53, ()), ("FEM outlet", SQ, "G", "H", 5, 53, ()),
                  ("FB inlet", SQ, "A", "B", 5, 13, ()), ("FB outlet", SQ, "E", "F", 5, 13, ())],
    "fb_fig09a": [("FEM inlet", ST, "K", "L", 5, 53, ()), ("FEM outlet", ST, "O", "P", 5, 53, ()),
                  ("FB inlet", ST, "I", "J", 5, 13, ()), ("FB outlet", ST, "M", "N", 5, 13, ())],
    "fb_fig09b": [("FEM inlet", SQ, "K", "L", 5, 53, ()), ("FEM outlet", SQ, "O", "P", 5, 53, ()),
                  ("FB inlet", SQ, "I", "J", 5, 13, ()), ("FB outlet", SQ, "M", "N", 5, 13, ())],
    "fb_fig10": [("FEM", ST, "S", "T", 5, 53, ()), ("FEM Qv", SQ, "S", "T", 5, 53, ()),
                 ("FB", ST, "Q", "R", 5, 45, ()), ("FB Qv", SQ, "Q", "R", 5, 45, ())],
    "fb_fig11": [("FEM", SH, "G", "H", 4, 204, ()), ("FEM Qv", SH, "P", "Q", 5, 205, ()),
                 ("FB", SH, "A", "B", 4, 45, ()), ("FB Qv", SH, "M", "N", 5, 46, ()),
                 ("FEM upwind-linear", SH, "D", "E", 4, 204, ("C",))],
    # BENT CHANNEL: y PROFILES AT x = 0 (y = 0 IS THE OUTLET-LEG SIDE) AND x = 1 m
    "fb_bent_top_inlet": [("FEM", BT, "D", "E", 5, 53, ()), ("FB", BT, "B", "C", 5, 20, ()),
                          ("FEM Qv", BQ, "D", "E", 4, 52, ()), ("FB Qv", BQ, "B", "C", 4, 19, ())],
    "fb_bent_interface_inlet": [("FEM", BT, "L", "M", 5, 53, ()), ("FB", BT, "J", "K", 5, 20, ()),
                                ("FEM Qv", BQ, "L", "M", 4, 52, ()), ("FB Qv", BQ, "J", "K", 4, 19, ())],
    "fb_bent_top_back": [("FEM", BT, "H", "I", 5, 53, ()), ("FB", BT, "F", "G", 5, 20, ()),
                         ("FEM Qv", BQ, "H", "I", 4, 52, ()), ("FB Qv", BQ, "F", "G", 4, 19, ())],
    # BENT CHANNEL: TOP EDGES ALONG x; LEFT y = 0 (OUTLET LEG), RIGHT y = 39 mm (INLET LEG)
    # (THE WORKBOOK CHARTS USE THE RIGHT-EDGE x COLUMNS R/T FOR BOTH EDGES; N/P ARE IDENTICAL)
    "fb_bent_left_edge": [("FEM", BT, "P", "Q", 5, 53, ()), ("FB", BT, "N", "O", 5, 47, ()),
                          ("FEM Qv", BQ, "P", "Q", 4, 52, ()), ("FB Qv", BQ, "N", "O", 4, 46, ())],
    "fb_bent_right_edge": [("FEM", BT, "T", "U", 5, 53, ()), ("FB", BT, "R", "S", 5, 47, ()),
                           ("FEM Qv", BQ, "T", "U", 4, 52, ()), ("FB Qv", BQ, "R", "S", 4, 46, ())],
    # BENT CHANNEL HELIUM ALONG THE PATH (0-1.983 m); "FEM" = THE FINE FEM ("more elements",
    # PLOTTED IN THE WORKBOOK), "FEM coarse" = THE 663-POINT FEM
    "fb_bent_helium": [("FEM", BH, "U", "V", 6, 999, ()), ("FEM Qv", BH, "Y", "Z", 6, 999, ()),
                       ("FB", BH, "A", "B", 4, 88, ()), ("FB Qv", BH, "N", "O", 6, 90, ()),
                       ("FEM coarse", BH, "F", "G", 4, 666, ()), ("FEM coarse Qv", BH, "Q", "R", 6, 668, ())],
    # BENT CHANNEL, Qv, PEAK FLUX 2 MW/m2: EUROFER ONLY AND WITH 2 mm TUNGSTEN
    "fb_peak_eurofer_right_edge": [("FEM", PE, "B", "C", 4, 205, ()), ("FB", PE, "D", "E", 4, 166, ())],
    "fb_peak_eurofer_left_edge": [("FEM", PE, "G", "H", 4, 205, ()), ("FB", PE, "I", "J", 4, 166, ())],
    "fb_peak_eurofer_helium": [("FEM", PE, "L", "M", 4, 666, ())],
    "fb_peak_tungsten_right_edge": [("FEM", PW, "B", "C", 4, 205, ()), ("FB", PW, "D", "E", 4, 166, ())],
    "fb_peak_tungsten_left_edge": [("FEM", PW, "G", "H", 4, 205, ()), ("FB", PW, "I", "J", 4, 166, ())],
    "fb_peak_tungsten_helium": [("FEM", PW, "L", "M", 4, 666, ()),
                                ("FB", PW, "N", "O", 4, 328, (("xscale", PATH_BENT),))],
}

# ================================
# MASS-FLOW STUDY (Qv, q_w = 0.5 MW/m2): (CASE, D_h, SHEET, ROW0, ROW1,
#   COLUMNS T_max FB, T_max FEM, T_out FB, T_out FEM)
# ================================
MASSFLOW = [("straight", 0.0095, MF, 6, 13, "C", "D", "E", "F"),
            ("straight", 0.0120, MF, 6, 13, "G", "H", "I", "J"),
            ("straight", 0.0139, MF, 6, 13, "L", "M", "N", "O"),
            ("bent", 0.0095, MF, 6, 13, "Q", "R", "S", "T"),
            ("bent", 0.0120, MF, 6, 13, "U", "V", "W", "X"),
            ("bent", 0.0139, MF, 6, 13, "Y", "Z", "AA", "AB"),
            ("bent_tungsten", 0.0095, MW, 5, 12, "P", "Q", "R", "S"),
            ("bent_tungsten", 0.0120, MW, 5, 12, "T", "U", "V", "W"),
            ("bent_tungsten", 0.0139, MW, 5, 12, "X", "Y", "Z", "AA")]

# T_min / T_max TABLES: (CASE, SHEET, CELLS FB T_min, FB T_max, FEM T_min, FEM T_max)
TABLES = [("straight", "Max temperature_single pipe", "D6", "E6", "D7", "E7"),
          ("straight Qv", "Max temperature_single pipe", "H6", "I6", "H7", "I7"),
          ("bent", "max temp _bend pipe", "E6", "F6", "E7", "F7"),
          ("bent Qv", "max temp _bend pipe", "I6", "J6", "I7", "J7")]

# SIDE TABLE WITHOUT LABEL OR CHART (BOTH MASS-FLOW SHEETS): mdot -> VALUE
SIDE_TABLE = (MF, "I", "J", 19, 26)


def num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def column(ws, col, r0, r1):
    return [ws["%s%d" % (col, r)].value for r in range(r0, r1 + 1)]


def curve(wb, sheet, cx, cy, r0, r1, opts):
    ws = wb[sheet]
    xs, ys = column(ws, cx, r0, r1), column(ws, cy, r0, r1)
    p = np.array([(x, y) for x, y in zip(xs, ys) if num(x) and num(y)], float)
    if "C" in opts:
        p[:, 1] += 273.15
    for o in opts:
        if isinstance(o, tuple) and o[0] == "xscale":
            p[:, 0] *= o[1]
    return p


def write(path, head, rows):
    with open(path, "w") as f:
        for h in head:
            f.write("# %s\n" % h)
        for r in rows:
            f.write(r + "\n")


def mark(used, sheet, cols, r0, r1):
    for c in cols:
        for r in range(r0, r1 + 1):
            used.add((sheet, "%s%d" % (c, r)))


def pdf_reference(path):
    out = {}
    with open(path) as f:
        for row in csv.reader(r for r in f if not r.startswith("#")):
            if row[0] != "series":
                out.setdefault(row[0], []).append((float(row[1]), float(row[2])))
    return {k: np.array(v) for k, v in out.items()}


def main():
    import openpyxl
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("xlsx")
    ap.add_argument("--out", default=os.path.join(here, "..", "cases", "first_wall_fb", "reference", "xlsx"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    wb = openpyxl.load_workbook(args.xlsx, data_only=True)
    src = os.path.basename(args.xlsx)
    used = set()
    data = {}

    # ================================
    # CURVES
    # ================================
    for fid, series in CURVES.items():
        rows = ["series,x,T"]
        data[fid] = {}
        info = []
        for name, sheet, cx, cy, r0, r1, opts in series:
            p = curve(wb, sheet, cx, cy, r0, r1, opts)
            mark(used, sheet, (cx, cy), r0, r1)
            data[fid][name] = p
            rows += ["%s,%.8g,%.6f" % (name, x, t) for x, t in p]
            info.append("%s: '%s'!%s%d:%s%d%s" % (name, sheet, cx, r0, cy, r1,
                                                 " (deg C -> K)" if "C" in opts else
                                                 " (x normalised, x %.3f m)" % PATH_BENT if opts else ""))
        write(os.path.join(args.out, "%s.csv" % fid), ["FB PAPER DATA WORKBOOK %s (tools/fb_xlsx_reference.py)" % src]
              + info, rows)
        print("%-28s %s" % (fid, "  ".join("%s %d [%.2f-%.2f K]" % (n, len(p), p[:, 1].min(), p[:, 1].max())
                                            for n, p in data[fid].items())))

    # ================================
    # MASS-FLOW STUDY, TABLES, SIDE TABLE
    # ================================
    rows = ["case,Dh_m,mdot_kg_s,Tmax_FB_K,Tmax_FEM_K,Tout_FB_K,Tout_FEM_K"]
    for case, dh, sheet, r0, r1, a, b, c, d in MASSFLOW:
        ws = wb[sheet]
        m = column(ws, "A", r0, r1)
        mark(used, sheet, ("A", a, b, c, d), r0, r1)
        for i, md in enumerate(m):
            v = [column(ws, k, r0, r1)[i] for k in (a, b, c, d)]
            rows.append("%s,%.4f,%.3f,%s" % (case, dh, md, ",".join("%.4f" % x for x in v)))
    write(os.path.join(args.out, "fb_massflow.csv"),
          ["FB PAPER DATA WORKBOOK %s: '%s' AND '%s' (Qv, q_w = 0.5 MW/m2)" % (src, MF, MW),
           "THE STRAIGHT-CHANNEL COLUMNS OF '%s' ARE EMPTY (NO STRAIGHT TUNGSTEN DATA)" % MW], rows)

    rows = ["case,Tmin_FB_K,Tmax_FB_K,Tmin_FEM_K,Tmax_FEM_K"]
    tables = {}
    for case, sheet, *cells in TABLES:
        v = [wb[sheet][c].value for c in cells]
        tables[case] = v
        rows.append("%s,%s" % (case, ",".join("%.4f" % x for x in v)))
        for c in cells:
            used.add((sheet, c))
    write(os.path.join(args.out, "fb_tables.csv"), ["FB PAPER DATA WORKBOOK %s: T_min / T_max TABLES" % src], rows)

    sheet, cx, cy, r0, r1 = SIDE_TABLE
    side = curve(wb, sheet, cx, cy, r0, r1, ())
    mark(used, sheet, (cx, cy), r0, r1)
    mark(used, MW, (cx, cy), r0, r1)
    write(os.path.join(args.out, "fb_side_table_I19_J26.csv"),
          ["'%s'!%s%d:%s%d (SAME IN '%s'); NO LABEL, NOT PLOTTED BY ANY CHART" % (sheet, cx, r0, cy, r1, MW),
           "MATCHES GNIELINSKI + SMOOTH COLEBROOK h (W/m2K) FOR D_h = 13.9 mm WITH b = 15 mm, a = 12.95 mm"
           " TO 0.4 % (tools/fb_xlsx_reference.py); NOT CONFIRMED BY THE AUTHORS"],
          ["mdot_kg_s,value"] + ["%.3f,%.4f" % (a, b) for a, b in side])

    # ================================
    # CHECKS
    # ================================
    print("\nCHECK 1: PROFILE END POINTS AGAINST EDGE CURVES (SAME POINT)")
    pairs = [("straight top inlet y=0 / edge x=0", "fb_fig08a", "inlet", 0, "fb_fig10", "", 0),
             ("straight top outlet y=0 / edge x=1", "fb_fig08a", "outlet", 0, "fb_fig10", "", -1),
             ("straight Qv top outlet y=0 / edge x=1", "fb_fig08b", "outlet", 0, "fb_fig10", " Qv", -1),
             ("bent top inlet y=0 / left edge x=0", "fb_bent_top_inlet", "", 0, "fb_bent_left_edge", "", 0),
             ("bent top inlet y=39 / right edge x=0", "fb_bent_top_inlet", "", -1, "fb_bent_right_edge", "", 0),
             ("bent top back y=0 / left edge x=1", "fb_bent_top_back", "", 0, "fb_bent_left_edge", "", -1),
             ("bent top back y=39 / right edge x=1", "fb_bent_top_back", "", -1, "fb_bent_right_edge", "", -1),
             ("bent Qv top back y=0 / left edge x=1", "fb_bent_top_back", " Qv", 0, "fb_bent_left_edge", " Qv", -1)]
    for label, f1, s1, i1, f2, s2, i2 in pairs:
        out = []
        for model in ("FEM", "FB"):
            n1 = ("%s %s" % (model, s1.strip())).strip() if s1 in ("inlet", "outlet") else model + s1
            n2 = model + s2
            a, b = data[f1][n1][i1, 1], data[f2][n2][i2, 1]
            out.append("%s %.2f / %.2f (%+.2f)" % (model, a, b, a - b))
        print("  %-40s %s" % (label, "   ".join(out)))

    print("\nCHECK 2: CURVE MAXIMA AGAINST THE TABLES (FB T_max, FEM T_max)")
    bent = ("fb_bent_top_back", "fb_bent_left_edge", "fb_bent_right_edge")
    for case, fids, model, series, col in (
            ("straight", ("fb_fig08a",), "FB", ("FB outlet",), 1), ("straight", ("fb_fig08a",), "FEM", ("FEM outlet",), 3),
            ("straight Qv", ("fb_fig08b",), "FB", ("FB outlet",), 1),
            ("straight Qv", ("fb_fig08b",), "FEM", ("FEM outlet",), 3),
            ("bent", bent, "FB", ("FB",), 1), ("bent", bent, "FEM", ("FEM",), 3),
            ("bent Qv", bent, "FB", ("FB Qv",), 1), ("bent Qv", bent, "FEM", ("FEM Qv",), 3)):
        ref = tables[case][col]
        for fid in fids:
            v = max(data[fid][s][:, 1].max() for s in series)
            print("  %-12s %-20s %-3s curve max %.2f  table T_max %.2f  (%+.2f)" % (case, fid, model, v, ref, v - ref))

    print("\nCHECK 3: DUPLICATES, UNITS, NORMALISED x")
    ws = wb[PE]
    fem, fb = column(ws, "M", 4, 666), column(ws, "O", 4, 666)
    print("  '%s' FB helium (N:O) identical to FEM (L:M): %s -> FB helium NOT WRITTEN" % (PE, fem == fb))
    mark(used, PE, ("N", "O"), 4, 666)
    for sh in (SH, BH):
        ws = wb[sh]
        print("  '%s' upwind/linear column in deg C (max %.2f), upwind/exponential in K (max %.2f)"
              % (sh, max(v for v in column(ws, "E" if sh == SH else "D", 4, 666) if num(v)),
                 max(v for v in column(ws, "H" if sh == SH else "G", 4, 666) if num(v))))
    mark(used, BH, ("C", "D"), 4, 666)
    print("  '%s' FB helium x runs 0-1 (normalised path), FEM 0-1.983 m: FB x scaled by %.3f" % (PW, PATH_BENT))
    p = data["fb_peak_tungsten_helium"]
    print("    after scaling: FB end %.2f K at %.3f m, FEM end %.2f K at %.3f m"
          % (p["FB"][-1, 1], p["FB"][-1, 0], p["FEM"][-1, 1], p["FEM"][-1, 0]))

    print("\nCHECK 4: NUMBERS OUTSIDE EVERY MAPPED RANGE")
    for ws in wb:
        for row in ws.iter_rows():
            for c in row:
                if num(c.value) and (ws.title, c.coordinate) not in used and ws.title != "CPU time ":
                    m = re.match(r"([A-Z]+)(\d+)", c.coordinate)
                    if ws.title in (SH, BH) and m.group(1) in ("K", "J", "Q") and m.group(2) == "4":
                        continue     # SPACING NOTES (1/41, 1.983/84, ...)
                    if ws.title in ("Max temperature_single pipe", "max temp _bend pipe"):
                        continue     # RELATIVE ERRORS AND THE DUPLICATE TABLE BELOW
                    if ws.title in (MF, MW) and (int(m.group(2)) >= 19 or m.group(1) == "A"):
                        continue     # COPIES OF THE EUROFER BEND DATA FOR THE TUNGSTEN CHART
                    print("  '%s'!%s = %s" % (ws.title, c.coordinate, c.value))

    print("\nCHECK 5: AGAINST THE PDF VECTOR EXTRACTION (reference/pdf)")
    pdf_dir = os.path.join(os.path.dirname(os.path.abspath(args.out)), "pdf")
    for fid in ("fb_fig08a", "fb_fig08b", "fb_fig09a", "fb_fig09b", "fb_fig10", "fb_fig11"):
        path = os.path.join(pdf_dir, fid + ".csv")
        if not os.path.exists(path):
            continue
        ref = pdf_reference(path)
        out = []
        for name, p in ref.items():
            q = data[fid][name]
            out.append("%s %.2f" % (name, np.abs(p[:, 1] - np.interp(p[:, 0], q[:, 0], q[:, 1])).max()))
        print("  %-10s max |PDF - xlsx|, K: %s" % (fid, ", ".join(out)))
    print("\nWROTE  : %s" % os.path.abspath(args.out))


if __name__ == "__main__":
    main()
