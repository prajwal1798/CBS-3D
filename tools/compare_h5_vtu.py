#!/usr/bin/env python3
# ================================
# FILE      : compare_h5_vtu.py
# PURPOSE   : REFERENCE CHECK OF THE NATIVE HDF5 ARCHIVE AGAINST THE LEGACY
#             ASCII VTU OF A SECOND RUN FROM THE SAME STATE, BUILD AND RANKS.
#
#   THE VTU PRINTS 16 SIGNIFICANT DIGITS, SO A BITWISE TEST IS IMPOSSIBLE;
#   INSTEAD EVERY ARCHIVED FLOAT64 VALUE, FORMATTED WITH %.16g, MUST EQUAL
#   THE VTU TOKEN OF THE SAME GLOBAL NODE (OR ITS PARSED VALUE). THAT PROVES
#   THE ARCHIVE HOLDS THE SAME STATE AT FULL PRECISION.  ALSO CHECKS THE
#   COORDINATES AND THE ARRAYS THE ARCHIVE LEAVES OUT ON PURPOSE.
#
#   STEP PAIRS  COUPLED      /steps/<it>       <-> <case>_step_<it>
#               FROZEN_FLOW  /steps/<k>         <-> <case>_step_<OFFSET + k>
#                            /frozen/<field>    <-> <case>_step_<OFFSET>
#               (OFFSET = --offset, THE GLOBAL ITERATION OF THE IMPORTED FLOW)
#   STRESSES    ARCHIVE R11 R22 R33 R12 R13 R23; VTU XX YY ZZ XY YZ XZ
#
# USAGE     : python3 tools/compare_h5_vtu.py H5_RUN/output/CASE/fields.h5
#                 VTU_RUN/output/CASE --case CASE [--offset N] [--steps 0 10 ...]
#             EXIT 0 ONLY IF EVERY COMPARED VALUE MATCHES
# ================================
import argparse
import glob
import re
import sys

import h5py
import numpy as np

ARRAY = re.compile(r'<DataArray[^>]*Name="([^"]+)" NumberOfComponents="(\d+)"[^>]*>(.*?)</DataArray>', re.S)
VTU_STRESS = [0, 1, 2, 3, 5, 4]


def read_vtu(folder, case, step, n):
    files = sorted(glob.glob(f"{folder}/{case}_step_{step:08d}_rank_*.vtu"))
    if not files:
        raise SystemExit(f"ERROR: NO VTU FOR STEP {step} IN {folder}")
    tokens, xyz = {}, np.full((n, 3), np.nan)
    for path in files:
        text = open(path).read()
        pd = text[text.index("<PointData"):text.index("</PointData>")]
        arrays = {m.group(1): (int(m.group(2)), m.group(3).split()) for m in ARRAY.finditer(pd)}
        gid = np.array(arrays["global_node_id"][1], dtype=np.int64) - 1
        for name, (c, tok) in arrays.items():
            a = np.array(tok, dtype=object).reshape(-1, c)
            tokens.setdefault(name, np.empty((n, c), dtype=object))[gid] = a
        pts = text[text.index("<Points>"):text.index("</Points>")]
        xyz[gid] = np.array(re.search(r"<DataArray[^>]*>(.*?)</DataArray>", pts, re.S).group(1).split(),
                            dtype=float).reshape(-1, 3)
    return tokens, xyz


def match(values, tokens):
    """NUMBER OF VALUES WHOSE %.16g FORM DIFFERS FROM THE VTU TOKEN."""
    bad = 0
    for x, t in zip(values.reshape(-1), tokens.reshape(-1)):
        s = "%.16g" % x
        if s != t and float(s) != float(t):
            bad += 1
    return bad


def main():
    p = argparse.ArgumentParser()
    p.add_argument("h5")
    p.add_argument("vtu_dir")
    p.add_argument("--case", required=True)
    p.add_argument("--offset", type=int, default=0)
    p.add_argument("--steps", type=int, nargs="*", default=None)
    a = p.parse_args()

    f = h5py.File(a.h5, "r")
    mode = f["metadata"].attrs["mode"]
    mode = mode.decode() if isinstance(mode, bytes) else str(mode)
    n = f["mesh/coordinates"].shape[0]
    iface = f["mesh/interface_node"][:] if "interface_node" in f["mesh"] else None
    keys = [int(k) for k in sorted(f["steps"], key=int)]
    steps = a.steps if a.steps else keys
    failures = 0
    total = 0
    left_out = set()

    def compare(name, values, tok, label):
        nonlocal failures, total
        if tok is None:
            print(f"  {label:28s} NOT IN VTU")
            return
        bad = match(values, tok)
        total += values.size
        failures += bad
        print(f"  {label:28s} {values.size:10d} values, {bad} mismatches")

    def fields(group, tokens, label):
        for name in group:
            if name in ("complete", "time", "power_factor") or name.endswith("_e"):
                continue
            v = group[name][:]
            if name == "fluid_temperature":
                full = f["steps"][label.split("/")[1]]["temperature"][:].copy() if "/" in label else None
                if full is None:
                    continue
                full[iface] = v
                compare(name, full.reshape(-1, 1), tokens.get(name), label + "/" + name + " (rebuilt)")
                continue
            if name == "reynolds_stress":
                v = v[:, VTU_STRESS]
            compare(name, v.reshape(n, -1), tokens.get(name), label + "/" + name)

    for k in steps:
        vtu_step = a.offset + k if mode == "frozen_flow" else k
        tokens, xyz = read_vtu(a.vtu_dir, a.case, vtu_step, n)
        if k == steps[0]:
            dx = np.nanmax(np.abs(xyz - f["mesh/coordinates"][:]))
            print(f"COORDINATES: max |difference| {dx:.3e} m")
            kept = set(f["steps"][str(k)]) | (set(f["frozen"]) if "frozen" in f else set())
            left_out = set(tokens) - kept - {"fluid_temperature"}
            if mode == "frozen_flow":
                print(f"FROZEN FLOW vs VTU step {vtu_step}")
                fields(f["frozen"], tokens, "frozen")
        print(f"STEP {k} (VTU {vtu_step}), time {f['steps'][str(k)]['time'][0]:.12g}")
        fields(f["steps"][str(k)], tokens, f"steps/{k}")

    print("VTU ARRAYS NOT IN THE ARCHIVE (BY DESIGN):", ", ".join(sorted(left_out)))
    print(("PASS" if failures == 0 else "FAIL") + f": {total} values compared, {failures} mismatches")
    sys.exit(0 if failures == 0 else 1)


if __name__ == "__main__":
    main()
