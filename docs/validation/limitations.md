# Known limitations

These are the current limits of CBS3D. Each is a deliberate scope decision or an open development
item, not a hidden defect.

**No buoyancy.** The momentum equation has no body force. Natural and mixed convection (Boussinesq
buoyancy) are therefore not modelled; the `Ra`, `Ri` and `convection_type` entries of the `.par`
file are read but do not add a force. Forced convection with heat transfer is fully supported.

**Constant properties.** Density, viscosity, specific heat and conductivity are constant within
each material; they do not depend on temperature.

**Semi-implicit scheme only.** `cbs_scheme` must be 1. The fully explicit (artificial
compressibility) CBS variant is not implemented.

**Linear tetrahedra only.** Meshes must consist of four-node tetrahedra; hexahedra, prisms and
higher-order elements are not supported (Gmsh splits extruded prisms into tetrahedra automatically).

**Native restarts need the same partition.** A checkpoint can only be continued with the same
mesh, partition set and number of ranks, and needs at least two ranks.

**Feature set of the serial program.** Local time stepping, restarts, probes, averaging, heat
pulses, flux correction, the steady energy solver and the wall functions exist only in
`cbs3d_parallel` (see [Running a case](../user-guide/running.md)).

**Steady implicit flux correction is diffusive.** The bounded steady energy solve
(`CBS3D_STEADY_ENERGY=1` with `CBS3D_TEMPERATURE_AFC=1`) over-predicts heat transfer on
convection-dominated channel flows: in a square-duct test the Nusselt number was 41 % high at a
Péclet number of 307 and about four times too high at 3070. Use the explicit transient scheme, or
the unlimited steady solve, for quantitative heat transfer in such flows.

**Split interface temperature.** The thermal wall function with a split interface
temperature is intended for steady runs.

**Windows native.** The native Windows build is serial (OpenMP); MPI runs on Windows use WSL2.
