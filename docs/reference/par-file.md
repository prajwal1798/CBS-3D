# The `.par` file

The `.par` file holds every solver control. It is plain text and alternates a **label line** with a
**value line**: the solver skips the label and reads the values from the next line, separated by
spaces. The labels are free text, but keep them: they document the file. The 46 core lines are
compulsory and in a fixed order; three optional blocks may follow.

Copy the `.par` file of the example closest to your problem and change the values you need.

```{contents}
:local:
:depth: 1
```

## Core lines

The line numbers count from 1 in a file without blank or comment lines (the solver skips those);
each entry gives the value line.

### Lines 2–8: problem type

| Line | Values | Meaning |
|---|---|---|
| 2 | `solver_opt` | Pressure solver of `cbs3d_serial`: `1` built-in conjugate gradient (Jacobi-preconditioned, matrix-free); `3` PETSc conjugate gradient with hypre BoomerAMG (or PETSc GAMG when hypre is absent). `cbs3d_parallel` always uses PETSc; keep `1` for its local time stepping. |
| 4 | `restart_opt` | `1` restarts from a checkpoint (see [Restarts](../user-guide/restart.md)); `0` starts from the free-stream values. |
| 6 | `temp_calc` | `1` solves the energy equation (heat transfer); `0` flow only. |
| 8 | `Ux Uy Uz P T` | Initial (free-stream) velocity, pressure and temperature in the whole domain. |

### Lines 10–14: iterations and time step

| Line | Values | Meaning |
|---|---|---|
| 10 | `ntime` | Maximum number of iterations (time steps). |
| | `transient_on` | `0` steady problem (pseudo-time marching to a steady state); `1` time-accurate run with one global time step, ending at `end_rtime` (line 22). |
| | `dtfixed` | `1` uses the fixed step `dtfix` everywhere; `0` computes the step from the stability limit. |
| | `dtfix` | The fixed time step (used when `dtfixed` = 1, when `ilots` ≤ −1, and during the first `dtfix_end` iterations). |
| | `iwrite` | Read for compatibility; output is controlled on line 44. |
| 12 | `csafm` | Safety factor on the stable step $\Delta t_e = c\,\min(h_e/\lvert u_e\rvert,\;h_e^2/2\nu_e)$. Typical 0.5–1; reduce it if a run diverges. |
| | `theta1` | Read and checked (0.5–1); reserved. |
| 14 | `cbs_scheme` | `1` semi-implicit CBS (the only scheme implemented). |
| | `ilots` | `1` local time stepping: every element advances with its own stable step, which reaches a steady state much faster; `2` the same with an extra cap `deltr`; `0` one global step, the smallest stable one; ≤ −1 the fixed `dtfix`. Local stepping applies only to steady runs (`transient_on` = 0, `dtfixed` = 0). |
| | `htype` | Element length $h_e$ in the step: `1` geometric length; `2` length along the flow (streamline); `3` geometric length with the velocity at the element centroid. |
| | `step2_check` | `1` adds a pressure-based limit to the step (serial program only); normally `0`. |
| | `rem_deltp` | `1` lets the nodal step only decrease from one iteration to the next. |
| | `beta_opt` | `1` blends the nodal step between its convective and diffusive limits. |
| | `dtfix_end` | Use `dtfix` for the first `dtfix_end` iterations, then the computed step. `0` off. |
| | `csafm2 epsilon1` | Coefficients of the pressure-based limit of `step2_check`. |
| | `deltr` | Upper bound on the step for `ilots` = 2; `1.0e20` means no bound. |

### Lines 16–20: flow parameters

| Line | Values | Meaning |
|---|---|---|
| 16 | `Re Pr Ra Ri` | Reynolds number: in non-dimensional mode the kinematic viscosity is $\nu = 1/Re$. `Pr`, `Ra`, `Ri` are read and stored; buoyancy forces are **not** implemented (see [Limitations](../validation/limitations.md)). |
| 18 | `convection_type` | `0` forced convection. `1` is reserved for natural convection and only changes the viscosity scale ($\nu = Pr$); do not use it until buoyancy is implemented. |
| 20 | `pnode` | Node whose pressure is fixed to zero when the domain has no pressure boundary (504/520). |

### Lines 22–30: output and convergence

| Line | Values | Meaning |
|---|---|---|
| 22 | `write_output write_time_output time_output_interval` | Read for compatibility; output is controlled on line 44. |
| | `end_rtime` | End time of a transient run (`transient_on` = 1). |
| 24 | `relToler absToler` | Stopping tolerances of the pressure solver: relative residual reduction and absolute residual. |
| 26 | `vel_check l2norm_vel temp_check l2norm_temp [sa_check l2norm_sa]` | Steady-state stop: with `vel_check` = 1 the run stops when the relative velocity change per iteration falls below `l2norm_vel` (and, with `temp_check` = 1, the temperature change below `l2norm_temp`). The optional pair adds the turbulence variable. |
| 28 | `paraview_output tecplot_output nusselt_calc nusselt_flag` | Read for compatibility; no effect. |
| 30 | `runtime_mod` | Read for compatibility; no effect. |

### Lines 32–40: heat sources, materials and inlets

| Line | Values | Meaning |
|---|---|---|
| 32 | `alpha_sf k_ratio` | Read for compatibility; no effect. Solid properties come from the `.matprop` file. |
| | `source_solid` | Uniform volumetric heat source in every solid element [W/m³]. `0` leaves the per-material value of the `.matprop` file. |
| | `heat_flux_bc` | Heat flux on boundary 532 [W/m²], positive into the domain. |
| 34 | `dimensional_mode material_properties_enabled` | `1 1` = **material mode**: density, viscosity, specific heat and conductivity of every element come from the `.matprop` and `.material` files. Needed for conjugate heat transfer, for turbulence and for any heat-transfer case. `0 0` = non-dimensional flow with $\nu = 1/Re$. |
| | `mass_flow_inlet_enabled` | `1` scales the velocity on boundary 511 to the mass flow on line 36. |
| 36 | `p_ref model_depth` | Read for compatibility; no effect. |
| | `inlet_mass_flow_rate inlet_density` | Mass flow [kg/s] and density [kg/m³] for boundary 511: $U = \dot m / (\rho A)$. |
| | `inlet_temperature` | Inlet temperature of boundaries 510 and 511. |
| | `outlet_pressure_gauge` | Pressure imposed on boundaries 504 and 520. |
| 38 | `inlet_u inlet_v inlet_w` | Velocity of boundaries 500 and 510 (and of 511 without mass flow). |
| 40 | `nusselt_Tinf nusselt_Tref nusselt_diameter` | Read for compatibility; no effect. |

### Lines 42–46: solver and output controls

| Line | Values | Meaning |
|---|---|---|
| 42 | `cg_preconditioner` | Built-in solver: `1` Jacobi preconditioner, `0` none. |
| | `cg_conv_test` | Stop test of the pressure solve: `1` absolute, `2` relative, `3` either (recommended). |
| | `cg_max_iter` | Iteration limit of the pressure solve. |
| | `l2norm_pres_tolerance` | Steady-state tolerance on the pressure change; `0` ignores pressure in the stop test. |
| 44 | `residual_log_enabled residual_log_every` | Write the residual history CSV, every `n` iterations. |
| | `console_log_every` | Print a progress line every `n` iterations. |
| | `live_residual_plot` | `1` updates a residual plot image during the run (serial program). |
| | `vtu_output_enabled vtu_output_every_iterations vtu_output_every_sim_time` | Write VTU fields every `n` iterations, and in transient runs every given simulated time (`0` off). |
| | `write_boundary_debug_arrays` | `1` adds the boundary codes and node classifications to the VTU output: use it to check a new case. |
| | `steady_min_iterations` | Never stop on the steady-state test before this many iterations. |
| 46 | `art_diff` | Read for compatibility; no effect. |

## Optional blocks

The optional blocks follow line 46, in any order, each at most once. A label line containing
`nuclear_heating` starts the heating block, a label containing `reynolds_stress` starts the
Reynolds-stress block, and any other label starts the turbulence block. A file
that ends after line 46 uses the defaults (laminar flow, no depth-dependent heating). Lines that
start with `#` or `!` are comments and may appear anywhere.

(par-sa-block)=
### Spalart–Allmaras turbulence (8 lines)

```text
Spalart-Allmaras controls: turbulence_on turbulence_model turbulent_thermal_diffusivity_on
1  0  0
Spalart-Allmaras inlet and thermal controls: sa_inlet_ratio sa_prandtl_t
3.0  0.90
Spalart-Allmaras numerical floors: sa_min_wall_distance sa_min_stilde sa_nu_tilde_floor
1.0e-14  1.0e-14  0.0
Spalart-Allmaras switches: sa_use_stilde_limiter sa_implicit_destruction [sa_nu_tilde_ceiling_ratio]
1  1
```

| Value | Meaning |
|---|---|
| `turbulence_on` | `1` solves the Spalart–Allmaras equation; needs material mode (line 34 `1 1`). |
| `turbulence_model` | `0` standard model (fully turbulent form without the trip term); `1` the SA-neg variant, which tolerates negative $\tilde\nu$; `2` the SSG/LRR-ω Reynolds-stress model, which also needs the [Reynolds-stress block](par-rsm-block) (`cbs3d_parallel` only). |
| `turbulent_thermal_diffusivity_on` | `1` adds the turbulent conductivity $\rho c_p \nu_t / Pr_t$ to the fluid. |
| `sa_inlet_ratio` | Inflow value of the working variable, $\tilde\nu_{in} = r\,\nu$. 3–5 for a fully turbulent inflow. |
| `sa_prandtl_t` | Turbulent Prandtl number $Pr_t$. |
| `sa_min_wall_distance sa_min_stilde sa_nu_tilde_floor` | Numerical floors that protect divisions; keep the defaults. |
| `sa_use_stilde_limiter sa_implicit_destruction` | Read for compatibility. |
| `sa_nu_tilde_ceiling_ratio` | Optional: stop with an error if $\tilde\nu/\nu$ exceeds this value (a diverging run); default $10^6$, `0` off. |

(par-rsm-block)=
### SSG/LRR-ω Reynolds-stress model (6 lines)

Required when `turbulence_model` = 2, after the Spalart–Allmaras block, and rejected otherwise.
The Spalart–Allmaras block is still read: `turbulence_on`, `turbulent_thermal_diffusivity_on`,
`sa_prandtl_t` and `sa_min_wall_distance` keep their meaning; the other SA values are unused.

```text
Reynolds_stress: rsm_diffusion rsm_momentum_split rsm_split_theta
0  0  0.5
Reynolds_stress inlet: turbulence_intensity eddy_viscosity_ratio reference_velocity
0.05  10.0  1.0
Reynolds_stress limits: k_min omega_min wall_treatment realizability
1.0e-12  1.0e-4  0  1
```

| Value | Meaning |
|---|---|
| `rsm_diffusion` | `0` simple gradient diffusion (TMR SSG/LRR-RSM-w2012-SD); `1` generalised gradient diffusion (Daly–Harlow, TMR w2012). |
| `rsm_momentum_split` | `0`: momentum diffuses with $\nu$ and $-\nabla\cdot R$; $\nu_t = k/\omega$ only bounds the time step. `1`: relaxed Boussinesq split, $\tau = 2(\nu+\nu_t)S^* - R - 2\nu_t\bar S^*$, which vanishes at a steady state. |
| `rsm_split_theta` | Relaxation factor $0 < \theta \le 1$ of $\bar S^*$ for split 1. |
| `turbulence_intensity eddy_viscosity_ratio reference_velocity` | Inlet state: $k = \tfrac32 (Tu\,U_{ref})^2$, $R_{ij} = \tfrac23 k\,\delta_{ij}$, $\omega = k/(r_\mu \nu)$. Also the initial field. No defaults. |
| `k_min omega_min` | Positive floors of $k$ (below it a node has no anisotropy and only production and transport act) and of $\omega$. |
| `wall_treatment` | `0` integrate to the wall ($y^+_1 \le 1$): $R_{ij} = 0$, $\omega = 60\nu/(\beta_1 d_1^2)$. `1` log-layer wall function on fluid/solid (CHT) interface faces; requires `CBS3D_CHT_WALL_TREATMENT=1` and the energy equation, first-node $y^+$ about 30 to 300. Wall nodes not on an interface face keep condition `0`. |
| `realizability` | `0` the TMR component conditions; `1` these followed by the positive semi-definite eigenvalue projection. |

(par-heating-block)=
### Depth-dependent volumetric heating (2 + n lines)

```text
Nuclear heating: nuclear_heating_on x0 y0 z0 nx ny nz nprofiles
1  0.0 0.05 0.0  0.0 -1.0 0.0  1
Nuclear heating profiles: material_id A_W_per_m3 lambda_m
1  1.6e6  0.02
```

The source in every element of a listed material is

$$
Q(\mathbf{x}) = A\,\exp\!\left(-\frac{d(\mathbf{x})}{\lambda}\right),\qquad
d(\mathbf{x}) = \max\bigl(0,\;(\mathbf{x}-\mathbf{x}_0)\cdot\mathbf{n}\bigr),
$$

evaluated at the element centroid, where $\mathbf{x}_0$ is any point on the heated (plasma-facing)
plane, $\mathbf{n}$ the unit normal from that plane into the material, $A$ the peak source [W/m³]
and $\lambda$ the decay length [m]. One profile line per material. Needs material mode.

A tabulated profile replaces `A lambda` by the word `table` and a point count $N \ge 2$, followed by
$N$ lines `d_m Q_W_per_m3` (first depth 0, depths strictly increasing, $Q \ge 0$):

```text
Nuclear heating profiles: material_id table N, THEN N LINES d_m Q_W_per_m3
1  table  3
0.000  8.40e6
0.100  2.09e6
0.280  4.03e5
```

$Q$ is interpolated linearly at the element-centroid depth. A centroid deeper than the last point
stops the run. `tools/wcll_nuclear_table.py` writes the table of the published EU-DEMO WCLL
outboard fits (W, EUROFER, PbLi).

## Units

In non-dimensional mode all values are non-dimensional. In material mode use SI units throughout:
m, s, kg, K, W. Pressures are kinematic, $p/\rho$ [m²/s²].
