# Lid-driven cavity cases

| Case | Geometry | Use |
|---|---|---|
| `ldc3d` | unit cube, no-slip side walls, lid y = 1 moving in +x | 3D cavity (side walls weaken the mid-plane vortex; not comparable 1:1 with 2D data) |
| `ldc_slab2d` | 1 x 1 x 2h slab, symmetry (BC 506) on z = 0 and z = 2h | 2D-equivalent cavity: compare directly with Ghia et al. (1982) |

Both: Re = 100, energy off, fixed dt = 1e-3 (dt = 2e-3 is unstable on
these meshes), steady-state stop when the largest relative velocity change
per step is below 1e-5 (the Ghia verification below was run with 1e-7).

Verification of `ldc_slab2d` (30 Oct 2026, 2 MPI ranks, steady state reached
in ~13,300 steps; profiles at mid-depth, `tools/plot_ldc_centerlines.py`):

| Mesh | dt | u min | v max | v min | RMS vs Ghia (u / v) |
|---|---|---|---|---|---|
| h = 1/64 | 1e-3 | -0.1979 | 0.1673 | -0.2287 | 0.0089 / 0.0073 |
| h = 0.0125 | 1e-3 | -0.2000 | 0.1689 | -0.2316 | 0.0084 / 0.0058 |
| h = 0.0125 | 5e-4 | -0.2000 | 0.1689 | -0.2317 | 0.0085 / 0.0057 |
| Ghia et al. (1982), 129 x 129 | | -0.2109 | 0.1753 | -0.2453 | |

The time step does not change the steady answer; the remaining few-percent
gap shrinks with mesh refinement (spatial error of linear tetrahedra).

```bash
bash tools/cbs_case.sh cases/lid_driven_cavity/ldc_slab2d.geo \
    cases/lid_driven_cavity/ldc_slab2d.par cases/lid_driven_cavity/ldc_slab2d.matprop \
    $CBS3D_SCRATCH/cases/ldc_slab2d --parts 8
```

## Re sweep on the 3D mesh: Re = 5, 10, 50, timed to steady state

`ldc3d_re5.par`, `ldc3d_re10.par`, `ldc3d_re50.par` are `ldc3d.par` (Re 100) with

| Re | dt | stop tolerance (relative change per step) |
|---|---|---|
| 5 | 5e-5 | 1e-5 |
| 10 | 1e-4 | 1e-5 |
| 50 | 5e-4 | 1e-5 |
| 100 (`ldc3d.par`) | 1e-3 | 1e-5 |

- dt = 1e-3 x Re/100: the explicit viscous limit h^2 Re/2 scales with Re, so every
  run keeps the margin of the stable Re = 100 run (dt = 2e-3 was unstable there).
- tolerance 1e-5 for all three (owner's choice). The test is the relative change
  per step, ||du||/||u|| = dt ||du/dt||/||u||, so with dt proportional to Re the
  same 1e-5 stops the low-Re runs at a larger ||du/dt||/||u|| (Re 5: 0.2,
  Re 10: 0.1, Re 50: 0.02).
- VTU only at the start and the end, so no output inside the timed loop.

All three run at the same time in one job, each on its own whole node(s), on the
partitions of the Re = 100 case:

```bash
bash $CBS3D_CODE/jobs/sunbird/run_ldc3d_re_sweep.sh --dry-run     # shows the choice
bash $CBS3D_CODE/jobs/sunbird/run_ldc3d_re_sweep.sh               # largest partition set
bash $CBS3D_CODE/jobs/sunbird/run_ldc3d_re_sweep.sh 128           # 128 ranks per run, 3 nodes
```

The job writes `timing_ldc3d_<JOB>.txt` / `.csv` in the case folder: iterations,
stop reason, physical time, solver setup time, solver loop time (= time to steady
state, max over ranks, MPI_Wtime), srun wall time and loop time per iteration.

## Coarse 3D meshes: fast runs and a mesh study

| Wrapper | Elements per edge | Tets | Nodes | Ranks |
|---|---|---|---|---|
| `ldc3d_h20.geo` | 20 | 37,171 | 7,441 | 4 |
| `ldc3d_h30.geo` | 30 | 123,442 | 23,012 | 8 |
| `ldc3d_h40.geo` | 40 | 289,571 | 51,893 | 16 |
| `ldc3d.geo` (default) | 80 | ~2.3 M | | 128 |

(gmsh 4.15, counts checked 10 Nov 2026.) The wrappers set `lc` and include
`ldc3d.geo`, which keeps lc = 0.0125 when no wrapper sets it.

`ldc3d_auto_re5/10/50.par`: automatic stable global dt (dtfixed 0, csafm 0.5:
each mesh runs at its own largest stable step, which grows with h^2 on coarse
meshes), stop at 1e-5, at least 100 iterations, VTU at start and end only.

```bash
bash $CBS3D_CODE/jobs/sunbird/run_ldc3d_coarse.sh 5          # builds missing cases, runs h20 h30 h40 together
python3 $CBS3D_CODE/tools/ldc_mesh_convergence.py RUN_h20 RUN_h30 RUN_h40   # finest last, no plots
```
The coarsest mesh whose centreline profiles differ from the next finer one by
less than the chosen tolerance (e.g. 0.005 of the lid speed) is converged for use.
