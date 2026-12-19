# Run-time options

Features that do not change the case itself are switched on with environment variables when the
solver starts, so the same case can be run with and without them:

```console
$ CBS3D_PROBE_FILE=probes.txt CBS3D_CHECKPOINT_EVERY=5000 \
      mpirun -np 8 $CBS3D_MPI_EXE duct ../partitions_8
```

In a Slurm script, `export` them before `srun`/`mpirun`. A switch marked "flag" is on for `1`
and off when unset or `0`. Options marked † are read only by `cbs3d_parallel`.

## Restarts and checkpoints

| Variable | Default | Meaning |
|---|---|---|
| `CBS3D_CHECKPOINT_EVERY` † | `0` | Write a checkpoint every `n` iterations (`0` none). |
| `CBS3D_CHECKPOINT_ROOT` † | `output/<case>/restart` | Folder for checkpoints. |
| `CBS3D_RESTART` † | off | Flag: start from a checkpoint (same as `restart_opt` = 1). |
| `CBS3D_RESTART_ROOT` † | — | Required for a restart: the checkpoint folder (`output/<case>/restart/step_XXXXXXXX`) or, for `legacy_vtu`, the folder with the VTU results. |
| `CBS3D_RESTART_FORMAT` † | `native` | `native` (checkpoint, exact continuation) or `legacy_vtu` (start from a VTU result). |
| `CBS3D_RESTART_ITERATION` † | — | Iteration of the VTU to read; required for `legacy_vtu`. |
| `CBS3D_RESTART_VELOCITY_ARRAY` † | `velocity` | VTU array taken as velocity, e.g. `mean_velocity` of an averaged run. |
| `CBS3D_RESTART_AS_INITIAL_CONDITION` † | off | Flag: use the VTU as the initial field of a new transient run ($t = 0$). |
| `CBS3D_CONTINUATION_ITERATIONS` † | — | Replace `ntime` by this number of iterations for the restarted run. |

See [Restarts](../user-guide/restart.md).

## Monitoring

| Variable | Default | Meaning |
|---|---|---|
| `CBS3D_PROBE_FILE` † | — | Point probes: a file with lines `NAME x y z`. Writes `<case>_probes.csv`. |
| `CBS3D_PROBE_DT`, `CBS3D_PROBE_EVERY` † | `0.01`, `100` | Sampling interval in simulated time (transient runs) or in iterations (steady runs). |
| `CBS3D_GRID_DIMS` † | — | `nx ny nz`: sample $T$, $\mathbf{u}$, $p$ and vorticity on a regular grid, written as binary arrays with a JSON description to `fno_grid/` (e.g. training data for neural operators). |
| `CBS3D_GRID_BOUNDS` † | mesh box | `x0 x1 y0 y1 z0 z1` of the grid. |
| `CBS3D_GRID_DT`, `CBS3D_GRID_EVERY` † | `0.1`, `1000` | Grid sampling interval in simulated time or iterations. |
| `CBS3D_FORCE_BC` | — | Boundary code whose force (pressure and viscous) is integrated each step; writes `<case>_forces.csv`. |
| `CBS3D_FORCE_BOX` | — | `x0 x1 y0 y1 z0 z1`: only faces with their centroid in this box. |
| `CBS3D_FORCE_EVERY` | `1` | Write the force every `n` iterations. |
| `CBS3D_AVERAGE_START_TIME` † | — | Start time-averaging (mean and r.m.s. fields) at this simulated time. |
| `CBS3D_AVERAGE_START_ITERATION` † | — | Or at this iteration. |
| `CBS3D_VERBOSE` † | off | Flag: detailed per-iteration output. |
| `CBS3D_ALL_RANK_OUTPUT` † | off | Flag: every MPI rank prints (normally rank 0 only). |

## Heat transfer

| Variable | Default | Meaning |
|---|---|---|
| `CBS3D_HEAT_PULSE_FILE` † | — | Two-column table `t f`: all prescribed heating is multiplied by $f(t)$, linear between points. |
| `CBS3D_HEAT_PULSE_PERIOD` † | — | Repeat the table with this period. |
| `CBS3D_TEMPERATURE_AFC` † | off | Flag: algebraic flux correction of the energy equation; keeps temperatures within physical bounds on coarse meshes ([theory](../theory/afc.md)). |
| `CBS3D_AFC_SOLID` † | off | Flag: apply the correction in solids too (normally fluid only). |
| `CBS3D_AFC_MIN_TEMPERATURE` † | — | Lower physical bound of the temperature. |
| `CBS3D_AFC_LOG_EVERY` † | `1000` | Print the correction statistics every `n` steps. |
| `CBS3D_STEADY_ENERGY` † | off | Flag: solve the steady energy equation implicitly for the current (frozen) velocity field, write the result and stop. |
| `CBS3D_STEADY_ENERGY_TOL`, `_MAXIT`, `_RELAX` † | `1e-6`, `300`, `0.5` | Tolerance, iteration limit and under-relaxation of the flux-corrected steady solve (with `CBS3D_TEMPERATURE_AFC`). |
| `CBS3D_TRANSIENT_ENERGY` † | off | Flag: implicit transient energy on the frozen (restarted) velocity and eddy-viscosity field instead of the iteration loop. Supports the split CHT wall treatment; not with `CBS3D_TEMPERATURE_AFC`. Writes `transient_energy.csv` in the run folder, with the undershoot below the inlet temperature and the overshoot above the steady full-power maximum at every step. |
| `CBS3D_TRANSIENT_ENERGY_DT` † | `0.1` | Time step [s]. |
| `CBS3D_TRANSIENT_ENERGY_END` † | `end_rtime` | End time [s]. |
| `CBS3D_TRANSIENT_ENERGY_THETA` † | `1` | `1` backward Euler, `0.5` Crank-Nicolson. |
| `CBS3D_TRANSIENT_ENERGY_INITIAL` † | `steady` | `steady`: the implicit steady state at $f(0)$; `restart`: the loaded temperature ($T_f = T$). |
| `CBS3D_TRANSIENT_ENERGY_PRINT` † | `10` | Console line every `n` steps. |
| `CBS3D_TRANSIENT_ENERGY_LOW_ORDER` † | `0` | `1`: discrete upwinding of the energy operator (enforces the discrete maximum principle, first order; a safeguard, see [Heat transfer](../theory/heat-transfer.md)). |
| `CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY` † | `0` | Field output every `n` transient steps (VTU or `fields.h5`); `0` keeps `vtu_output_every_sim_time`, else every 50 steps. |
| `CBS3D_H5_OUTPUT` | off | `1`: write the native HDF5 archive `fields.h5` instead of VTU (build with `CBS3D_ENABLE_HDF5=ON`; see [Native HDF5 archive](../user-guide/native-h5.md)). |
| `CBS3D_H5_VERIFY` | off | `1`: read every archived dataset back and compare its bytes. |

## Wall treatment

| Variable | Default | Meaning |
|---|---|---|
| `CBS3D_SA_WALL_TREATMENT` † | off | Flag: Spalding wall function for the turbulent wall shear stress. |
| `CBS3D_CHT_WALL_TREATMENT` † | off | Flag: matching thermal wall function at fluid–solid interfaces. |
| `CBS3D_CHT_WALL_SPLIT` † | on | `0` disables the split interface energy assembly used with the thermal wall function. |
| `CBS3D_CHT_ADIABATIC_MATERIALS` † | — | Material numbers whose interfaces are treated as adiabatic by the wall function. |
| `CBS3D_WALL_KAPPA`, `CBS3D_WALL_B` † | `0.41`, `5.2` | Von Kármán constant and log-law intercept. |

## Local time stepping (steady runs)

| Variable | Default | Meaning |
|---|---|---|
| `CBS3D_LTS_MAX_RATIO` † | — | Cap the ratio between the largest and smallest local step (≥ 1). Smaller values make the pseudo-transient closer to a true transient and more robust. |
| `CBS3D_LTS_MONOTONE` † | off | Flag: the frozen local steps may only decrease at a refresh. |
| `CBS3D_LTS_REFRESH_MARGIN` † | `0.8` | Refresh the frozen step field when a step exceeds this fraction of its stable value. |

## Inlet profile

| Variable | Default | Meaning |
|---|---|---|
| `CBS3D_INLET_PROFILE` | built-in polynomial | Table `y u` for boundary 507: linear between rows, zero outside. The older name `CBS3D_BFS_INLET_PROFILE` is also accepted. |
