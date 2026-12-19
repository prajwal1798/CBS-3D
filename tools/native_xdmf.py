#!/usr/bin/env python3
# ================================
# FILE      : native_xdmf.py
# PURPOSE   : VALIDATE A NATIVE FEM ARCHIVE (fields.h5, SCHEMA 1 OR 2; SEE
#             include/cbs/io/NativeArchive.hpp) AND WRITE fields.xdmf BESIDE IT
#             FOR PARAVIEW (OPEN THE .xdmf WITH THE XDMF3 READER T).
#
#   CHECKS    EVERY STEP HAS complete = 1, A FINITE STRICTLY INCREASING time,
#             EVERY FIELD HAS THE RIGHT SHAPE, FLOAT64, SHUFFLE + DEFLATE +
#             FLETCHER32, AND FINITE VALUES; MESH INDICES IN RANGE; GLOBAL IDS
#             CONTIGUOUS.  ANY FAILURE STOPS WITH AN ERROR (NO XDMF WRITTEN).
#   XDMF      PER TIME A SPATIAL COLLECTION OF
#               volume    TETRAHEDRA: NODAL FIELDS OF THE STEP, THE FROZEN FLOW
#                         FIELDS (FROZEN_FLOW MODE), reynolds_stress AS SIX
#                         NAMED SCALARS R11 R22 R33 R12 R13 R23, material_id
#               boundary  TRIANGLES WITH bc_id
#               interface POLYVERTEX AT /mesh/interface_node WITH
#                         fluid_temperature (SPLIT CHT WALL TREATMENT)
#             fluid_temperature_full(h5, step) BELOW REBUILDS THE FULL NODAL T_f
#             (T WITH THE INTERFACE VALUES REPLACED) FOR ANALYSIS / ML.
#
# USAGE     : python3 tools/native_xdmf.py RUN/output/CASE/fields.h5 [--summary]
#             (h5py + numpy; THE .h5 AND .xdmf MUST STAY IN THE SAME FOLDER)
# ================================
import argparse
from pathlib import Path
import xml.etree.ElementTree as E

import h5py
import numpy as np

CHUNK = 65536
STRESS = ("R11", "R22", "R33", "R12", "R13", "R23")


def fluid_temperature_full(h5, step):
    """FULL NODAL FLUID TEMPERATURE OF ONE STEP (T WHERE NO SPLIT)."""
    s = h5["steps"][str(step)]
    t = s["temperature"][:]
    if "fluid_temperature" in s:
        t = t.copy()
        t[h5["mesh/interface_node"][:]] = s["fluid_temperature"][:]
    return t


def check_dataset(d, shape, name):
    if d.shape != shape:
        raise ValueError(f"{name}: shape {d.shape}, expected {shape}")
    if d.dtype != np.dtype("<f8"):
        raise ValueError(f"{name}: dtype {d.dtype}, expected float64")
    if not (d.compression == "gzip" and d.shuffle and d.fletcher32):
        raise ValueError(f"{name}: filters are not shuffle + deflate + fletcher32")
    for j in range(0, shape[0], CHUNK):
        if not np.isfinite(d[j:j + CHUNK]).all():
            raise ValueError(f"{name}: non-finite values")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("--summary", action="store_true", help="print the field list and sizes")
    a = p.parse_args()
    dst = a.archive.with_suffix(".xdmf")
    ref = a.archive.name

    root = E.Element("Xdmf", Version="3.0")
    domain = E.SubElement(root, "Domain")
    series = E.SubElement(domain, "Grid", Name="cbs3d", GridType="Collection", CollectionType="Temporal")

    def item(parent, path, shape, kind="Float"):
        q = E.SubElement(parent, "DataItem", Dimensions=" ".join(map(str, shape)), NumberType=kind,
                         Precision="8", Format="HDF")
        q.text = f"{ref}:{path}"
        return q

    def attr(grid, name, path, shape, center="Node", kind="Float"):
        typ = "Vector" if len(shape) == 2 and shape[1] == 3 else "Scalar"
        item(E.SubElement(grid, "Attribute", Name=name, Center=center, AttributeType=typ), path, shape, kind)

    def component(grid, name, path, n, ncomp, k):
        a_ = E.SubElement(grid, "Attribute", Name=name, Center="Node", AttributeType="Scalar")
        h = E.SubElement(a_, "DataItem", ItemType="HyperSlab", Dimensions=f"{n} 1", Type="HyperSlab")
        sel = E.SubElement(h, "DataItem", Dimensions="3 2", Format="XML", NumberType="Int")
        sel.text = f"0 {k} 1 1 {n} 1"
        item(h, path, (n, ncomp))

    with h5py.File(a.archive, "r") as h:
        meta = dict(h["metadata"].attrs) if "metadata" in h else {}
        schema = int(meta.get("schema_version", 1))
        mode = meta.get("mode", b"coupled")
        mode = mode.decode() if isinstance(mode, bytes) else str(mode)
        m = h["mesh"]
        n = m["coordinates"].shape[0]
        e = m["tetrahedra"].shape[0]
        b = m["boundary_triangles"].shape[0]
        if m["coordinates"].shape != (n, 3) or m["tetrahedra"].shape != (e, 4):
            raise ValueError("mesh shapes")
        if not np.array_equal(m["global_node_id"][:], np.arange(1, n + 1)):
            raise ValueError("global node ids are not 1..N")
        if not np.array_equal(m["global_element_id"][:], np.arange(1, e + 1)):
            raise ValueError("global element ids are not 1..E")
        for name, k in (("tetrahedra", e), ("boundary_triangles", b)):
            d = m[name]
            for j in range(0, k, CHUNK):
                x = d[j:j + CHUNK]
                if x.size and (x.min() < 0 or x.max() >= n):
                    raise ValueError(f"{name}: node index out of range")
        iface = m["interface_node"][:] if "interface_node" in m else None
        if iface is not None and (np.any(np.diff(iface) <= 0) or iface.min() < 0 or iface.max() >= n):
            raise ValueError("interface_node must be strictly increasing rows in range")

        frozen = {}
        if "frozen" in h:
            for name, d in h["frozen"].items():
                shape = (e,) if name.endswith("_e") else ((n,) + d.shape[1:])
                check_dataset(d, shape, "frozen/" + name)
                frozen[name] = d.shape

        # STEADY PSEUDO-TIME RUN (transient_on = 0, COUPLED): time IS NOT
        # PHYSICAL; THE XDMF TIME IS THE ITERATION
        pseudo = mode == "coupled" and int(meta.get("transient_on", 1)) == 0
        previous = -np.inf
        count = 0
        fields_seen = None
        for key in sorted(h["steps"], key=int):
            s = h["steps"][key]
            if "complete" not in s or int(s["complete"][0]) != 1:
                raise ValueError(f"step {key} is not complete")
            t = float(key) if pseudo else float(s["time"][0])
            if not (np.isfinite(t) and t > previous):
                raise ValueError(f"step {key}: time {t} not finite or not increasing")
            previous = t
            count += 1
            fields = {}
            for name, d in s.items():
                if name in ("complete", "time", "power_factor"):
                    continue
                if name == "fluid_temperature":
                    if iface is None:
                        raise ValueError("fluid_temperature without /mesh/interface_node")
                    check_dataset(d, (iface.size,), f"steps/{key}/{name}")
                else:
                    check_dataset(d, (n,) + d.shape[1:], f"steps/{key}/{name}")
                fields[name] = d.shape
            fields_seen = fields

            grid = E.SubElement(series, "Grid", Name=key, GridType="Collection", CollectionType="Spatial")
            E.SubElement(grid, "Time", Value=repr(t))
            vol = E.SubElement(grid, "Grid", Name="volume", GridType="Uniform")
            item(E.SubElement(vol, "Topology", TopologyType="Tetrahedron", NumberOfElements=str(e)),
                 "/mesh/tetrahedra", (e, 4), "Int")
            item(E.SubElement(vol, "Geometry", GeometryType="XYZ"), "/mesh/coordinates", (n, 3))
            attr(vol, "material_id", "/mesh/material_id", (e,), "Cell", "Int")
            attr(vol, "node_domain_kind", "/mesh/node_domain_kind", (n,), kind="Int")
            sources = [(f"/steps/{key}/{name}", name, shape) for name, shape in fields.items()
                       if name != "fluid_temperature"]
            sources += [(f"/frozen/{name}", name, shape) for name, shape in frozen.items()]
            for path, name, shape in sources:
                if name == "reynolds_stress":
                    for k, c in enumerate(STRESS):
                        component(vol, c, path, n, 6, k)
                elif name.endswith("_e"):
                    attr(vol, name, path, shape, "Cell")
                else:
                    attr(vol, name, path, shape)
            bnd = E.SubElement(grid, "Grid", Name="boundary", GridType="Uniform")
            item(E.SubElement(bnd, "Topology", TopologyType="Triangle", NumberOfElements=str(b)),
                 "/mesh/boundary_triangles", (b, 3), "Int")
            item(E.SubElement(bnd, "Geometry", GeometryType="XYZ"), "/mesh/coordinates", (n, 3))
            attr(bnd, "bc_id", "/mesh/boundary_bc_id", (b,), "Cell", "Int")
            if "fluid_temperature" in fields:
                ig = E.SubElement(grid, "Grid", Name="interface", GridType="Uniform")
                item(E.SubElement(ig, "Topology", TopologyType="Polyvertex", NumberOfElements=str(iface.size),
                                  NodesPerElement="1"), "/mesh/interface_node", (iface.size,), "Int")
                item(E.SubElement(ig, "Geometry", GeometryType="XYZ"), "/mesh/coordinates", (n, 3))
                attr(ig, "fluid_temperature", f"/steps/{key}/fluid_temperature", (iface.size,))
        if count == 0:
            raise ValueError("no steps")

    E.indent(root)
    E.ElementTree(root).write(dst, encoding="utf-8", xml_declaration=True)
    if pseudo:
        print("NOTE: steady pseudo-time run (transient_on = 0): XDMF time = iteration")
    print(f"PASS schema {schema}, mode {mode}: {count} snapshots, last time {previous:.17g} s, "
          f"{n} nodes, {e} tetrahedra, {b} boundary triangles -> {dst}")
    if a.summary:
        print("  per-step fields :", ", ".join(f"{k}{list(v)}" for k, v in (fields_seen or {}).items()))
        print("  frozen fields   :", ", ".join(f"{k}{list(v)}" for k, v in frozen.items()) or "none")
        print("  interface nodes :", 0 if iface is None else iface.size)


if __name__ == "__main__":
    main()
