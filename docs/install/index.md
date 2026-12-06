# Installation

CBS3D is built from source with CMake. Pick the guide for your machine; each one starts from a
clean system and ends with a tested build.

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fab}`ubuntu` Ubuntu and other Linux
:link: ubuntu
:link-type: doc
All dependencies from the package manager. The quickest route; recommended for laptops and
workstations.
:::

:::{grid-item-card} {fab}`windows` Windows with WSL2
:link: windows-wsl2
:link-type: doc
Ubuntu inside Windows. Full serial and MPI functionality; recommended for Windows users.
:::

:::{grid-item-card} {fab}`windows` Windows, native
:link: windows-native
:link-type: doc
MSYS2 UCRT64 toolchain. Serial solver with OpenMP and PETSc; no MPI.
:::

:::{grid-item-card} {fas}`server` SUNBIRD2 cluster
:link: sunbird2
:link-type: doc
Swansea/SA2C supercomputer: modules, a private PETSc build and the Slurm job scripts.
:::
::::

## What gets installed

```{list-table}
:header-rows: 1
:widths: 22 18 60

* - Component
  - Version
  - Purpose
* - C++ compiler
  - GCC ≥ 11 or Clang ≥ 14
  - The solver is written in C++20.
* - CMake
  - ≥ 3.16
  - Build system; the presets in `CMakePresets.json` need ≥ 3.21.
* - MPI
  - Open MPI ≥ 4 or MPICH ≥ 4
  - Parallel runs (`cbs3d_parallel`). PETSc also needs it.
* - PETSc
  - ≥ 3.18, with hypre
  - Pressure solver: conjugate gradient preconditioned by hypre BoomerAMG algebraic multigrid.
* - hypre
  - ≥ 2.25
  - Algebraic multigrid, used through PETSc.
* - Gmsh
  - ≥ 4.11, the Python package
  - Geometry, meshing and METIS partitioning. The pip package is used because it includes every
    3D mesh algorithm.
* - Python
  - ≥ 3.8 with NumPy, Matplotlib
  - Case preparation, partitioning and post-processing scripts.
* - ParaView
  - any recent
  - Viewing VTU/PVD results (optional, on your desktop).
```

## The two programs

| Program | CMake preset | Build folder | Needs |
|---|---|---|---|
| `cbs3d_serial` | `serial-petsc-release` | `build/serial-petsc-release/` | compiler, OpenMP, PETSc (optional) |
| `cbs3d_parallel` | `mpi-release` | `build/mpi-release/` | compiler, MPI, PETSc with hypre |

Other presets (`serial-release` without PETSc, `hybrid-release` with MPI and OpenMP) are listed
with `cmake --list-presets`.

```{toctree}
:maxdepth: 1
:hidden:

ubuntu
windows-wsl2
windows-native
sunbird2
from-source
verify
troubleshooting
```
