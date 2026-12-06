# Output files

Every run writes into `output/<case>/` below the folder it was started from.

## `cbs3d_parallel`

| File | Content |
|---|---|
| `<case>_distributed.pvd` | Time series of all written fields: **open this in ParaView**. |
| `<case>_step_XXXXXXXX.pvtu` | One output step: an index of the rank files. |
| `<case>_step_XXXXXXXX_rank_XXXX.vtu` | The field data of one rank at that step. |
| `<case>_distributed_residuals.csv` | Residual history (columns below). |
| `<case>_forces.csv` | Force on the monitored boundary (`CBS3D_FORCE_BC`): `iteration, time, Fx, Fy, Fz, Fpx, Fpy, Fpz, area`; `Fp` is the pressure part. |
| `<case>_probes.csv` | Probe signals (`CBS3D_PROBE_FILE`). |
| `fno_grid/` | Regular-grid samples (`CBS3D_GRID_DIMS`). |
| `restart/` | Checkpoints (`CBS3D_CHECKPOINT_EVERY`). |

## `cbs3d_serial`

| File | Content |
|---|---|
| `<case>.pvd`, `<case>_step_XXXXXXXX.vtu` | Field time series and steps. |
| `<case>_residuals.csv` | Residual history. |
| `<case>_forces.csv` | As above. |

## Fields in the VTU files

| Array | On | Meaning |
|---|---|---|
| `velocity`, `velocity_magnitude` | nodes | $\mathbf{u}$ and $\lvert\mathbf{u}\rvert$ |
| `pressure` | nodes | kinematic pressure $p/\rho$ |
| `temperature` | nodes | $T$ (energy runs) |
| `fluid_temperature` | nodes | fluid-side temperature at interfaces (thermal wall function) |
| `mean_velocity`, `rms_velocity`, `mean_pressure`, `mean_temperature`, `rms_temperature`, `max_temperature`, `covariance_velocity_temperature` | nodes | time statistics (`CBS3D_AVERAGE_START_*`) |
| `nu_tilde`, `nu_t`, `mu_t_over_mu`, `wall_distance` | nodes | turbulence variables |
| `material_id` | cells | material number |
| `owner_rank`, `vtkGhostType` | nodes/cells | partition information |
| `bc_id`, `velocity_bc_type`, `pressure_fixed`, ... | nodes | boundary classification (`write_boundary_debug_arrays` = 1) |

## Residual history

The CSV has one row every `residual_log_every` iterations. The main columns:

| Column | Meaning |
|---|---|
| `iteration`, `time`, `dt` | iteration, simulated time, time step |
| `u_rel`, `v_rel`, `w_rel`, `p_rel`, `T_rel` | relative change per iteration, $\lVert\phi^{n+1}-\phi^n\rVert_2/\lVert\phi^{n+1}\rVert_2$; used by the steady-state test |
| `u_norm`, ..., `T_norm` | $\lVert\phi^{n+1}\rVert_2$ |
| `u_abs`, ..., `T_abs` | residual on the scale of the assembled equations |
| `continuity_rms`, `continuity_max` | discrete divergence of the corrected velocity |
| `maximum_velocity` | $\max\lvert\mathbf{u}\rvert$ |
| `cg_iterations`, `cg_relative_l2` | iterations and final relative residual of the pressure solve |
| `iteration_wall_seconds` | wall-clock time of the iteration |
| `sa_rel`, `sa_nu_tilde_max`, `sa_mu_t_max`, ... | turbulence statistics |

`tools/plot_residuals_pub.py` plots it; `tools/watch_run.py` follows it while the solver runs.
