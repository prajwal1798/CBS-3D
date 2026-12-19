#!/usr/bin/env python3
# ================================
# FILE      : wcll_nuclear_table.py
# PURPOSE   : TABULATED NUCLEAR-HEATING PROFILE (.par "material_id table N"
#             BLOCK) FROM THE PUBLISHED EU-DEMO WCLL OUTBOARD RADIAL FITS.
#
# SOURCE    : MELCHIORRI, ARENA, GIANNETTI, SIRIANO, TASSONE, "CFD ANALYSIS
#             AND OPTIMIZATION OF THE DEMO WCLL CENTRAL OUTBOARD SEGMENT
#             BOTTOM-CAP ELEMENTARY CELL", J. NUCL. ENG. 3 (2022) 409-420,
#             APPENDIX A, TABLES A1 (W, EUROFER) AND A2 (PbLi). THE FITS ARE
#             FOR THE EQUATORIAL OUTBOARD CELL (OB4); THE PAPER SCALES THEM BY
#             NWL_OB7/NWL_OB4 FOR ITS BOTTOM CELL (--nwl-ratio HERE).
#             COEFFICIENTS READ FROM THE HTML VERSION (verify AGAINST THE PDF);
#             THE PIECES JOIN CONTINUOUSLY AT EVERY BREAKPOINT BELOW (CHECKED
#             BY --check), WHICH CONFIRMS THE TRANSCRIPTION.
#
# COORDINATE: y [m] OF THE SOURCE. y = +0.027 PLASMA SURFACE OF THE 2 mm W
#             ARMOUR, y = +0.025 W / EUROFER FIRST-WALL INTERFACE, y = 0
#             FIRST WALL / BREEDING ZONE, y < 0 INTO THE BREEDING ZONE.
#             Q [W/m3] = POLYNOMIAL(y) * 1e6 * nwl_ratio.
#
#   W        y in [0.025, 0.027]   9185.7 y - 221.25
#   EUROFER  y in [-0.125, 0.025]  1483.1 y^3 + 574.96 y^2 + 85.614 y + 5.8757
#            y in [-0.325, -0.125] 253.5 y^4 + 296.81 y^3 + 142.72 y^2
#                                  + 35.202 y + 3.9488
#            y in [-0.475, -0.325] 14.777 y^3 + 22.088 y^2 + 11.52 y + 2.1412
#            y in [-0.585, -0.475] 3.3608 y^3 + 6.6985 y^2 + 4.5994 y + 1.1026
#   PbLi     y in [-0.05, 0]       98.962 y + 9.5968
#            y in [-0.40, -0.05]   365.35 y^4 + 443.1 y^3 + 215 y^2
#                                  + 54.376 y + 6.8797
#            y in [-0.60, -0.40]   -24.012 y^4 - 44.926 y^3 - 26.442 y^2
#                                  - 3.0862 y + 1.2574
#
# MAPPING   : CBS3D DEPTH d = (x - x0) . n FROM THE .par ORIGIN PLANE.
#             --origin steel   : THE ORIGIN IS THE STEEL PLASMA-FACING SURFACE
#                                (ARMOUR NOT MESHED): y = 0.025 - d. THE W
#                                ARMOUR HEAT IS THEN PRINTED AS AN EXTRA
#                                SURFACE FLUX TO ADD TO BC 532.
#             --origin armour  : THE ORIGIN IS THE W PLASMA SURFACE (ARMOUR
#                                MESHED): y = 0.027 - d.
#
# USAGE     : python3 tools/wcll_nuclear_table.py --material 1 --fit eurofer
#                 --depth 0.28 [--step 0.001] [--origin steel] [--nwl-ratio 1]
#                 [--fw-flux 0.32e6] [--check]
#             PRINTS THE PROFILE LINE AND N DATA LINES TO PASTE UNDER
#             "Nuclear heating profiles:" (OR -o FILE).
# ================================
import argparse
import sys

# ================================
# PIECEWISE FITS: (y_low, y_high, COEFFICIENTS HIGHEST POWER FIRST), MW/m3
# ================================
FITS = {
    "w": [
        (0.025, 0.027, [9185.7, -221.25]),
    ],
    "eurofer": [
        (-0.125, 0.025, [1483.1, 574.96, 85.614, 5.8757]),
        (-0.325, -0.125, [253.5, 296.81, 142.72, 35.202, 3.9488]),
        (-0.475, -0.325, [14.777, 22.088, 11.52, 2.1412]),
        (-0.585, -0.475, [3.3608, 6.6985, 4.5994, 1.1026]),
    ],
    "pbli": [
        (-0.05, 0.0, [98.962, 9.5968]),
        (-0.40, -0.05, [365.35, 443.1, 215.0, 54.376, 6.8797]),
        (-0.60, -0.40, [-24.012, -44.926, -26.442, -3.0862, 1.2574]),
    ],
}

Y_W_SURFACE = 0.027
Y_STEEL_SURFACE = 0.025


def poly(c, y):
    v = 0.0
    for a in c:
        v = v * y + a
    return v


def q_fit(fit, y, extend_top=False):
    # VOLUMETRIC SOURCE [MW/m3] OF ONE FIT AT y. THE TOP PIECE MAY BE
    # EXTENDED UPWARDS (extend_top) SO A TABLE CAN START AT d = 0 WHEN THE
    # MATERIAL ITSELF BEGINS DEEPER (EUROFER BEHIND A MESHED ARMOUR).
    pieces = FITS[fit]
    top = max(p[1] for p in pieces)
    bottom = min(p[0] for p in pieces)
    if y > top + 1e-12:
        if not extend_top:
            raise ValueError(f"y = {y} m above the {fit} fit range (top {top} m)")
        piece = max(pieces, key=lambda p: p[1])
        return poly(piece[2], y)
    if y < bottom - 1e-12:
        raise ValueError(f"y = {y} m below the {fit} fit range (bottom {bottom} m)")
    for lo, hi, c in pieces:
        if lo - 1e-12 <= y <= hi + 1e-12:
            return poly(c, y)
    raise ValueError(f"y = {y} m not covered by the {fit} fit")


def check_continuity():
    ok = True
    for fit, pieces in FITS.items():
        ordered = sorted(pieces, key=lambda p: p[1], reverse=True)
        for upper, lower in zip(ordered, ordered[1:]):
            y = upper[0]
            a = poly(upper[2], y)
            b = poly(lower[2], y)
            rel = abs(a - b) / max(abs(a), abs(b))
            flag = "OK" if rel < 0.01 else "JUMP"
            ok &= rel < 0.01
            print(f"  {fit:8s} y = {y:+.3f} m : {a:.4f} / {b:.4f} MW/m3  ({100 * rel:.2f} %) {flag}")
    a = poly(FITS["w"][0][2], Y_STEEL_SURFACE)
    b = poly(FITS["eurofer"][0][2], Y_STEEL_SURFACE)
    rel = abs(a - b) / max(a, b)
    ok &= rel < 0.01
    print(f"  W/EUROFER y = +0.025 m : {a:.4f} / {b:.4f} MW/m3  ({100 * rel:.2f} %)")
    return ok


def armour_flux(nwl_ratio):
    # INTEGRAL OF THE W FIT OVER THE 2 mm ARMOUR [W/m2]
    c = FITS["w"][0][2]
    y0, y1 = Y_STEEL_SURFACE, Y_W_SURFACE
    integral = 0.5 * c[0] * (y1 * y1 - y0 * y0) + c[1] * (y1 - y0)
    return integral * 1e6 * nwl_ratio


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--material", type=int, default=1)
    ap.add_argument("--fit", choices=sorted(FITS), default="eurofer")
    ap.add_argument("--depth", type=float, default=0.28, help="TABLE DEPTH [m] (>= MESH DEPTH)")
    ap.add_argument("--step", type=float, default=0.001, help="TABLE SPACING [m]")
    ap.add_argument("--origin", choices=["steel", "armour"], default="steel")
    ap.add_argument("--nwl-ratio", type=float, default=1.0)
    ap.add_argument("--fw-flux", type=float, default=None,
                    help="INCIDENT FIRST-WALL FLUX [W/m2]; PRINTS THE BC 532 VALUE")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("-o", "--output", default=None)
    args = ap.parse_args()

    if args.check:
        print("CONTINUITY OF THE PIECEWISE FITS AT THEIR BREAKPOINTS:")
        if not check_continuity():
            print("RESULT: FAIL")
            return 1
        print("RESULT: PASS")

    y_origin = Y_STEEL_SURFACE if args.origin == "steel" else Y_W_SURFACE
    n = int(round(args.depth / args.step))
    if abs(n * args.step - args.depth) > 1e-9 * max(1.0, args.depth) or n < 1:
        raise SystemExit("--depth MUST BE A WHOLE NUMBER OF --step")

    lines = [f"{args.material}  table  {n + 1}"]
    for k in range(n + 1):
        d = k * args.step
        y = y_origin - d
        try:
            q = q_fit(args.fit, y, extend_top=(args.fit == "eurofer")) * 1e6 * args.nwl_ratio
        except ValueError as exc:
            raise SystemExit(f"ERROR: {exc} (d = {d} m, --origin {args.origin})")
        if q < 0.0:
            raise SystemExit(f"NEGATIVE SOURCE AT d = {d} m (y = {y} m)")
        lines.append(f"{d:.6f}  {q:.6e}")

    text = "\n".join(lines) + "\n"
    if args.output:
        with open(args.output, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)

    info = sys.stderr
    q0 = q_fit(args.fit, y_origin, extend_top=True) * 1e6 * args.nwl_ratio
    print(f"# {args.fit.upper()} : Q(d=0) = {q0:.4e} W/m3, Q(d={args.depth}) = "
          f"{q_fit(args.fit, y_origin - args.depth) * 1e6 * args.nwl_ratio:.4e} W/m3", file=info)
    if args.origin == "steel":
        qa = armour_flux(args.nwl_ratio)
        print(f"# W ARMOUR (2 mm, NOT MESHED) NUCLEAR HEAT = {qa:.5e} W/m2", file=info)
        if args.fw_flux is not None:
            print(f"# BC 532 FLUX = INCIDENT {args.fw_flux:.5e} + ARMOUR {qa:.5e} = "
                  f"{args.fw_flux + qa:.5e} W/m2", file=info)
    return 0


if __name__ == "__main__":
    sys.exit(main())
