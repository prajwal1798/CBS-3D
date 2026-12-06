# Running a case

## Serial

Run from the folder that holds the case files and give the **base name** only:

```console
$ cd ~/runs/duct/serial
$ $CBS3D_SERIAL_EXE duct | tee run.log
```

OpenMP threads speed up the element loops: `OMP_NUM_THREADS=4 $CBS3D_SERIAL_EXE duct`.

## Parallel (MPI)

Run from an empty run folder; give the base name and the partition folder:

```console
$ mkdir -p ~/runs/duct/run_np8 && cd ~/runs/duct/run_np8
$ OMP_NUM_THREADS=1 mpirun -np 8 $CBS3D_MPI_EXE duct ../partitions_8 | tee run.log
```

The number of ranks must equal the number of partitions. Use one rank per physical core and
`OMP_NUM_THREADS=1`. Keep each run in its own folder: the output goes to `output/<case>/` below the
folder the run was started from, so two runs started in one folder overwrite each other.

## Which program

```{list-table}
:header-rows: 1
:widths: 52 16 16

* - Feature
  - `cbs3d_serial`
  - `cbs3d_parallel`
* - CBS steps, laminar flow, all boundary codes
  - ✓
  - ✓
* - Energy equation, conjugate heat transfer, heat sources, nuclear heating
  - ✓
  - ✓
* - Spalart–Allmaras turbulence
  - ✓
  - ✓
* - Wall-force monitor (`CBS3D_FORCE_BC`)
  - ✓
  - ✓
* - Pressure solver
  - CG or PETSc (`solver_opt`)
  - PETSc
* - Local time stepping for steady runs
  -
  - ✓
* - Checkpoints and restarts
  -
  - ✓ (≥ 2 ranks)
* - Probes, grid sampling, time averaging
  -
  - ✓
* - Heat pulses, flux correction, steady energy solve
  -
  - ✓
* - Wall functions (velocity and thermal)
  -
  - ✓
```

For production runs use `cbs3d_parallel`, also on a laptop: two to eight ranks on a laptop are
already several times faster than the serial program.

## Choosing the number of ranks

Each rank should hold at least about 20 000 tetrahedra; below that the exchange of interface data
costs more than the computation it saves. As a guide:

| Mesh | Ranks |
|---|---|
| < 100 000 tetrahedra | 2–4 |
| 0.1–1 million | 8–32 |
| 1–10 million | 32–256 (one to two SUNBIRD2 nodes) |
| > 10 million | 256 and more |

## What the solver prints

At start-up the solver prints the case summary (mesh size, materials, boundary codes and their
face counts, the physics switched on, the pressure solver) and then one progress line every
`console_log_every` iterations with the time step, the residuals and the pressure-solver
iterations. It ends with the reason for stopping: steady state reached, `ntime` reached or
`end_rtime` reached. Read the case summary of every new case: wrong boundary codes and wrong units
show up there first.
