# Getting started

CBS3D is a command-line program. A calculation always follows the same four stages:

```{list-table}
:header-rows: 1
:widths: 18 42 40

* - Stage
  - What happens
  - Tool
* - 1. Geometry and mesh
  - The domain is described in a Gmsh `.geo` file. Every boundary surface and every volume is put in
    a *physical group* whose number is a CBS3D boundary code or material.
  - `gmsh`
* - 2. Case files
  - The mesh is converted to the CBS3D text files (`.plt`, `.bco`, `.material`) and placed next to
    the control file (`.par`) and the material table (`.matprop`). For a parallel run the case is
    also split into one folder per MPI rank (each with a `.mpi` file).
  - `tools/cbs_case.sh`
* - 3. Solution
  - The solver reads the case and iterates the CBS steps until the run reaches its end time or a
    steady state.
  - `cbs3d_serial` or `cbs3d_parallel`
* - 4. Results
  - Fields are written as VTU/PVD files for ParaView; residual, force and probe histories as CSV.
  - ParaView, Python scripts
```

The two programs are:

`cbs3d_parallel`
: the production program. MPI domain decomposition across the cores of a laptop, a workstation
  or many nodes of SUNBIRD2, with the PETSc/hypre pressure solver and every feature: local time
  stepping, restarts and checkpoints, probes, time averaging, wall functions, algebraic flux
  correction and the implicit steady energy solver.

`cbs3d_serial`
: one process, with the built-in conjugate-gradient or the PETSc pressure solver. It runs the CBS
  steps with laminar or Spalart–Allmaras flow, heat transfer and wall-force monitoring. Good for
  small cases, for learning and for checking a new case before a parallel run.

Both read the same case files; where both apply, they give the same results to round-off. The
table in [Running a case](../user-guide/running.md) lists which features each program has.

```{toctree}
:maxdepth: 1

quickstart
```
