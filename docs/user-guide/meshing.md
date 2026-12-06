# Meshing with Gmsh

CBS3D uses linear tetrahedra. Any mesh Gmsh can make is accepted, provided the physical groups
follow the rules on this page. The [Gmsh manual](https://gmsh.info/doc/texinfo/gmsh.html) covers
the geometry language in full; this page covers what CBS3D needs.

## Physical groups are the interface to the solver

Gmsh writes only the elements that belong to a physical group. CBS3D reads two kinds:

**Physical Surface**: one per boundary condition. Its number is the CBS3D boundary code:

```text
Physical Surface("inlet_507", 507)  = {12};      // velocity profile from a table
Physical Surface("outlet_520", 520) = {13};      // pressure outlet, p = 0
Physical Surface("walls_530", 530)  = {10, 11};  // no-slip, adiabatic
Physical Surface("sym_506", 506)    = {1, 14};   // symmetry plane
```

The name is free (it is shown in Gmsh and kept in the `.msh`), except that a few names are
recognised on their own (`wall`, `inlet`, `outlet`, `heat_flux`, ...); see
[Boundary codes](../reference/boundary-codes.md). Every outer face of the domain must be in a
group.

**Physical Volume**: one per material region:

```text
Physical Volume("fluid", 10) = {1};
Physical Volume("solid", 20) = {2, 3};
```

A name containing `fluid` (or the number 10) makes the elements fluid, material 0; a name containing
`solid` (or 20) makes them solid, material 1. The material numbers point to the rows of the
`.matprop` file.

## Mesh size

Control the element size with a parameter so the same file gives every mesh of a refinement study:

```text
If (!Exists(lc))
    lc = 0.0125;
EndIf
```

```console
$ gmsh -3 -setnumber lc 0.00625 cavity.geo -format msh22 -o cavity_fine.msh
```

`cbs_case.sh --clscale S` multiplies every size by `S` without editing the file (2 halves the
resolution, 0.5 doubles it). Local refinement uses Gmsh size fields: `Distance` + `Threshold`
around walls or bodies, `Box` for wakes (see `examples/02_cylinder_re100/geometry`).

## Quasi-two-dimensional problems

Benchmarks defined in 2D are run as a thin slab: mesh the plane, extrude it a few layers in $z$,
and put symmetry (506) on both $z$ faces. Without `Recombine`, the extruded prisms are split
into tetrahedra:

```text
out[] = Extrude {0, 0, Lz} { Surface{1}; Layers{2}; };
Physical Surface("sym_506", 506) = {1, out[0]};
Physical Volume("fluid", 1) = {out[1]};
```

The 3D solution then equals the 2D one. Examples 1–4 all use this construction.

## Fluid and solid in one mesh

For conjugate heat transfer, fluid and solid volumes must share their interface surfaces so that
the mesh is **conformal**: the same nodes on both sides. With the OpenCASCADE kernel:

```text
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 0.06, 0.05, 0.01};          // solid block
Box(2) = {0.01, 0, 0.0025, 0.005, 0.04, 0.005}; // coolant channel
BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; }
```

`BooleanFragments` cuts the volumes against each other and merges the common faces. The interface
needs **no** physical surface: CBS3D finds it from the materials of the two neighbouring elements
and couples the temperature there automatically. A complete example is
`cases/cht_uchannel_check/uchannel.geo`.

## Mesh format and algorithms

CBS3D's converter reads any Gmsh format; the examples write MSH 2.2
(`Mesh.MshFileVersion = 2.2;` or `-format msh22`) because it is readable by most other tools.
Recommended algorithms are `Mesh.Algorithm = 6` (2D frontal-Delaunay) and `Mesh.Algorithm3D = 1`
(Delaunay) or `4` (frontal, needs the pip Gmsh). Always set `Mesh.Optimize = 1`.

## Check the mesh

`cbs_case.sh` runs `tools/mesh_summary.py` on every case it writes and stops with `RESULT: FAIL`
if a tetrahedron has zero or negative volume, a face is shared by more than two elements, a
boundary face does not match a face of its parent element, or the boundary codes in the `.plt`
and `.bco` files disagree. It also writes `mesh_summary.json` with the counts of elements, nodes
and boundary faces, the total volume, the bounding box, the number of faces of each boundary code
and the number of elements of each material: compare these with the geometry before running.
