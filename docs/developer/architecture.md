# Code architecture

## Repository layout

```text
CBS3D/
├── apps/
│   ├── serial/main.cpp        cbs3d_serial: reads the case, runs Solver::run()
│   └── parallel/main.cpp      cbs3d_parallel: MPI start-up, Solver::runDistributedProductionLoop()
├── include/cbs/<module>/      headers, one class per file
├── src/<module>/              implementations
├── tests/                     verification tests (ctest)
├── tools/                     case preparation, monitoring and post-processing scripts
├── examples/                  the four benchmark cases
├── cases/                     research cases (blanket slice, first wall, CHT checks)
├── jobs/sunbird/templates/    Slurm scripts for SUNBIRD2
├── docs/                      this documentation (Sphinx)
├── CMakeLists.txt, CMakePresets.json
└── README.md, CITATION.cff, CONTRIBUTING.md
```

## Modules

| Module | Responsibility |
|---|---|
| `core` | `CBSStateSI` (the complete solver state), `RunConfig` (the `.par` controls), one-based array containers, case file names |
| `io` | `MeshIO` (all input files), `Post`/`DistributedPost` (VTU, PVD, residual CSV), `RestartIO`, `PointSampler` (probes, grids), `TimeAverage`, `WallForce` |
| `preprocess` | element geometry, shape-function gradients, masses, boundary-face data, node classification, nuclear heating |
| `timestep` | stable element and nodal time steps, lumped time diagonals |
| `assembly` | element residuals of Steps 1–4 and of the turbulence equation, pressure matrix, flux correction, heat pulses |
| `solver` | `Solver` (iteration loops), `Steps` (the CBS step sequence), distributed Steps 2 and 3, convergence measures, steady energy solve |
| `linalg` | matrix-free conjugate gradient, PETSc pressure solvers |
| `boundary` | strong velocity, pressure and temperature conditions, symmetry, turbulence boundaries, inlet tables |
| `turbulence` | Spalart–Allmaras functions, wall distance, wall functions and their coupling to momentum and energy |
| `parallel` | partition metadata (`.mpi`), owner–ghost halo exchange, element colouring for OpenMP |
| `utils` | profiling |

The [Source reference](../api/index.md) lists every class and function with its documentation.

## The solver state

All data of a run live in one structure, `cbs::CBSStateSI`, passed by reference to every routine.
Its main members:

| Member | Content |
|---|---|
| `cfg` | `RunConfig`: every `.par` control and the derived constants |
| `coord(i, I)` | node coordinates, $i = 1..3$ |
| `intma(a, e)` | element connectivity, local node $a = 1..4$ |
| `iside(k, f)` | boundary faces: 3 nodes, local face, parent element, code |
| `mat_elem(e)` | material number (0 fluid) |
| `unkno(i, I)`, `unkn1(i, I)` | velocity: current, and at the start of the iteration |
| `pres(I)`, `temperature(I)` | pressure and temperature (`pres1`, `temperature1` at the start) |
| `dNkdx`, `detJ(e)` | shape-function gradients and $6V_e$ |
| `delte(e)`, `deltp(I)` | element and nodal time steps |
| `elcoe2(I)`, `elcoe2p(I)` | $1/D_{u,I}$ and $1/D_{T,I}$ of {eq}`eq-lumped` |
| `rhs(i, I)`, `rhs1(I)` | work residuals: momentum (Steps 1, 3) and scalar (Steps 2, 4) |
| `rho_e`, `cp_e`, `k_e`, `mu_e`, `Qvol_e` | element material properties |
| `nu_tilde`, `nu_t_e`, `mu_eff_e`, `k_eff_e` | turbulence variables and effective properties |
| `partition_metadata` | owned and ghost nodes, neighbour lists (MPI) |

Arrays are `Array1D/2D/3D` with **one-based indexing**, matching the mathematical notation:
`coord(1, I)` is $x_I$. Storage is contiguous and column-major.

## Control flow of one parallel iteration

`Solver::runDistributedProductionLoop()` (in `src/solver/SolverDistributedProductionLoop.cpp`):

```text
time step         compute_communicator_timestep()      TimeStep + min-reduction for LTS
Step 1            MomentumAssembly::assembleStep1Rhs   + WallModelHooks (wall function)
                  reverse sum → owner update → boundary conditions → forward copy
Step 2            PressureAssembly + persistent PETSc system (SolverDistributedStep2)
Step 3            VelocityCorrectionAssembly (SolverDistributedStep3)
SA                SpalartAllmarasAssembly
Step 4            EnergyAssembly (+ TemperatureAFC, or the split CHT interface assembly)
monitoring        Convergence, PointSampler, WallForce, TimeAverage, DistributedPost, RestartIO
```

`Solver::run()` in `Solver.cpp` is the serial loop with the same steps (through `Steps`), without
exchanges.
