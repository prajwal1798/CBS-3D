<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/_static/cbs3d-logo-dark.svg">
    <img src="docs/_static/cbs3d-logo-light.svg" alt="CBS3D" width="420">
  </picture>
</p>

<p align="center">
  <b>Multiphysics finite-element flow solver</b><br>
  <a href="https://prajwal1798.github.io/CBS-3D/">Documentation</a> ·
  <a href="https://prajwal1798.github.io/CBS-3D/install/index.html">Installation</a> ·
  <a href="https://prajwal1798.github.io/CBS-3D/getting-started/quickstart.html">Quick start</a> ·
  <a href="https://prajwal1798.github.io/CBS-3D/examples/index.html">Examples</a> ·
  <a href="https://prajwal1798.github.io/CBS-3D/theory/index.html">Theory</a>
</p>

---

CBS3D solves the three-dimensional incompressible Navier–Stokes equations, coupled to the energy
equation, with the semi-implicit **Characteristic-Based Split (CBS)** finite-element method on
unstructured tetrahedral meshes. It is developed at the Zienkiewicz Institute for Modelling, Data
and AI, Swansea University.

- **Flow**: laminar and turbulent (Spalart–Allmaras, with Spalding wall function), steady with
  local time stepping or time-accurate.
- **Heat transfer**: conjugate heat transfer between fluids and solids in one mesh, wall heat
  fluxes, uniform and depth-dependent (nuclear) volumetric heating, time-dependent heat pulses,
  bounded transport by algebraic flux correction, implicit steady energy solve.
- **Parallel**: MPI domain decomposition (Gmsh/METIS partitions), PETSc conjugate gradient with
  hypre BoomerAMG; from a laptop to the SUNBIRD2 cluster.
- **Workflow**: Gmsh geometry → one-command case set-up → ParaView output, with restarts, probes,
  force monitors and time averaging.

## Install

On Ubuntu (other systems: see the [installation guide](https://prajwal1798.github.io/CBS-3D/install/index.html)):

```bash
sudo apt install build-essential cmake git openmpi-bin libopenmpi-dev petsc-dev libhypre-dev python3-venv
python3 -m venv ~/venvs/cbs && ~/venvs/cbs/bin/pip install gmsh numpy matplotlib

git clone https://github.com/prajwal1798/CBS-3D.git ~/CBS3D && cd ~/CBS3D
export PETSC_DIR=$(ls -d /usr/lib/petscdir/petsc*/x86_64-linux-gnu-real | head -1)
cmake --preset serial-petsc-release && cmake --build build/serial-petsc-release -j 8
cmake --preset mpi-release          && cmake --build build/mpi-release -j 8
```

## Run

```bash
source ~/venvs/cbs/bin/activate
export CBS3D_ROOT=~/CBS3D
export CBS3D_SERIAL_EXE=$CBS3D_ROOT/build/serial-petsc-release/cbs3d_serial
export CBS3D_MPI_EXE=$CBS3D_ROOT/build/mpi-release/cbs3d_parallel

cd $CBS3D_ROOT/examples/01_lid_driven_cavity
bash run_example.sh 100 0.025 4 ~/cbs3d_runs/ldc_re100   # mesh, case, 4-rank run, plots against Ghia et al.
```

## Examples

| | Case | Reference |
|---|---|---|
| 1 | Lid-driven cavity, Re = 100–1000 | Ghia, Ghia & Shin (1982) |
| 2 | Cylinder in a channel, Re = 20 and 100 | Schäfer & Turek (1996) |
| 3 | Laminar backward-facing step, Re = 800 | Gartling (1990) |
| 4 | Turbulent backward-facing step, Spalart–Allmaras, Re = 3025 | Nithiarasu & Liu (2006), Denham et al. (1975) |

## Repository

| Folder | Content |
|---|---|
| `apps/`, `include/cbs/`, `src/` | the solver: `cbs3d_serial` and `cbs3d_parallel` |
| `tests/` | verification tests (`ctest`) |
| `tools/` | case preparation, monitoring and post-processing scripts |
| `examples/` | the four benchmark cases |
| `cases/` | research cases |
| `jobs/sunbird/templates/` | Slurm scripts for SUNBIRD2 |
| `docs/` | the documentation website |

## Citing

See [Cite](https://prajwal1798.github.io/CBS-3D/citing.html) and `CITATION.cff`.

## Licence

The licence is being finalised. Until it is published here, contact the developers before
redistributing the code.
