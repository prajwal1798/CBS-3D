# Troubleshooting

## Build

`CBS3D_ENABLE_PETSC=ON requires PETSC_DIR to point to PETSc`, or `petscconf.h not found`
: `PETSC_DIR` is unset or wrong. On Ubuntu use the real folder, not a placeholder:
  `export PETSC_DIR=$(ls -d /usr/lib/petscdir/petsc*/x86_64-linux-gnu-real | head -1)`.
  For a source build set `PETSC_DIR` to the `--prefix` folder. Then **delete the build folder**
  (`rm -rf build/<preset>`) and configure again: CMake keeps the old value in its cache.

`Could NOT find MPI`
: Install `libopenmpi-dev` (Ubuntu) or load the MPI module (cluster). A serial build with an
  MPI-based PETSc also needs MPI, because the PETSc headers include `mpi.h`.

`Could NOT find OpenMP`
: The compiler has no OpenMP runtime. Install `libomp-dev` for Clang, or configure with
  `-DCBS3D_ENABLE_OPENMP=OFF`.

Errors after switching compiler, generator or MPI
: A build folder belongs to one toolchain. Delete it and configure again.

## Running

`error while loading shared libraries: libpetsc...` or `libHYPRE...`
: The run-time environment differs from the build environment. Load the same modules or
  `~/cbs3d_env.sh`, and add `$PETSC_DIR/lib` to `LD_LIBRARY_PATH` for a source-built PETSc.
  `ldd $CBS3D_MPI_EXE` shows which library is missing.

`cannot open parameter file`, `cannot open mesh file`
: The solver takes the case **base name** and reads `<name>.par`, `<name>.plt`, ... from the
  current folder. Run it from the case folder as `cbs3d_serial ldc`, not `cbs3d_serial ldc.par`.

`mpirun` refuses to start, or reports "not enough slots"
: Open MPI limits the ranks to the number of physical cores. Use fewer ranks, or add
  `--oversubscribe` (via `MPIRUN_FLAGS="--oversubscribe"` for the example scripts) for small
  tests only; an oversubscribed run is slow.

`mpirun` complains about running as root
: Only in containers. Use a normal user account, or set
  `OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1`.

The number of ranks does not match the partitions
: `mpirun -np N` must equal the number of `rank_XXXX` folders in the partition folder
  (`partitions_N`). Make a new partition set for a different rank count.

`Spalart-Allmaras requires dimensional_mode and material_properties_enabled`
: The turbulence model takes the molecular viscosity $\nu = \mu/\rho$ from the `.matprop` file.
  Set line 34 of the `.par` file to `1 1 0` and give $\rho$ and $\mu$ in the `.matprop` file.

## Meshing

`Cannot map physical surface ... to a CBS3D BC`
: Every boundary surface must belong to a physical group whose number (or name) is a CBS3D
  boundary code; see [Boundary codes](../reference/boundary-codes.md).

`Cannot map physical volume ... to a material`
: Volumes must be in a physical group named `fluid...` or `solid...`, or numbered 10 (fluid) or
  20 (solid).

3D meshing fails with `Algorithm3D = 4` or "Netgen not available"
: The `gmsh` program is the Ubuntu package without Netgen. Use the pip package from the CBS3D
  Python environment (`which gmsh` must point into `~/venvs/cbs`).

`python -m gmsh` does nothing
: The Python module has no command-line entry point. Use the `gmsh` program from the same
  environment.

## Solution

The run diverges in the first steps
: Check the mesh (inverted or extremely flat elements are reported by `mesh_summary.py`), the
  boundary codes in the boundary-debug output (set `write_boundary_debug_arrays` to 1 on line 44)
  and the time-step safety factor `csafm` (line 12; smaller is safer).

The pressure solver needs very many iterations
: A closed domain (no pressure boundary) needs a reference node, `pnode` on line 20. With PETSc
  (`solver_opt = 3`) the multigrid solver is far faster than the built-in conjugate gradient on
  large meshes.

Relative residuals level off around $10^{-5}$ near steady state
: Expected: the change per iteration becomes comparable to round-off of the pressure solve. Judge
  convergence with the monitored quantities (forces, probes) and the steady-state criteria on
  line 26.

## Reporting a problem

Send the `.par` file, the first 100 and the last 100 lines of the solver output, the output of
`git rev-parse --short HEAD`, the build preset, and the operating system or cluster.
