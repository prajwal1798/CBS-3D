# Setting up the physics

This page shows which settings switch each kind of physics on. Line numbers refer to the
[`.par` file](../reference/par-file.md).

## Laminar flow, non-dimensional

The simplest set-up, used by examples 1–3. All lengths and velocities are scaled by a reference
length and velocity, and $\nu = 1/Re$.

| Line | Setting |
|---|---|
| 6 | `0` (no energy equation) |
| 16 | `Re Pr Ra Ri` with the Reynolds number of the problem |
| 34 | `0 0 0` (non-dimensional) |
| 38 | the velocity of moving walls and 510 inlets |

## Heat transfer and conjugate heat transfer

Heat transfer uses **material mode**: every element takes $\rho$, $c_p$, $k$ and $\mu$ from the
[`.matprop` file](../reference/matprop.md).

| Line | Setting |
|---|---|
| 6 | `1` (energy equation on) |
| 8 | initial temperature in the 5th value |
| 34 | `1 1 0` (material mode), or `1 1 1` with a 511 mass-flow inlet |
| 36 | `inlet_temperature` and, for 511, `inlet_mass_flow_rate inlet_density` |
| 32 | `heat_flux_bc` for walls with code 532 |

For **conjugate heat transfer** add solid volumes to the geometry (Physical Volume `solid`,
conformal with the fluid, see [Meshing](meshing.md)) and a `solid` line in the `.matprop` file.
The solver then

- solves the energy equation in fluid and solid together, with one temperature per interface
  node, so the heat flux is continuous across the interface;
- keeps the velocity zero in the solid and at the interface;
- solves the pressure only in the fluid.

Steady conjugate problems converge slowly when the solid's heat capacity is large: the solid
temperature follows its own, much longer, time scale. Two remedies: reduce the solid $c_p$ for the
steady run only (the steady temperature does not depend on it), or converge the flow first and
then restart from it with `CBS3D_STEADY_ENERGY=1`, which computes the steady temperature for that
frozen velocity field in one implicit solve and stops (see [Restarts](restart.md)).

## Heat sources

| Source | How |
|---|---|
| Uniform, per material | column 8 of the `.matprop` file [W/m³] |
| Uniform in all solids | `source_solid` on line 32 |
| Decaying with depth (nuclear heating) | the optional heating block of the `.par` file |
| Wall heat flux | boundary code 532 with `heat_flux_bc` on line 32 [W/m²] |
| Time-dependent (pulses) | `CBS3D_HEAT_PULSE_FILE`: a table $t$, $f(t)$ multiplying all of the above |

## Turbulence

The Spalart–Allmaras model is switched on by the optional turbulence block at the end of the
`.par` file (see the [`.par` reference](par-sa-block))
and needs material mode (line 34 `1 1 x`), because it takes the molecular viscosity from the
`.matprop` file.

Two ways to treat the walls:

**Resolved walls** (default)
: The first node off the wall must be inside the viscous sublayer, $y^+ \lesssim 1$. Accurate,
  but the mesh must be very fine near walls.

**Wall function** (`CBS3D_SA_WALL_TREATMENT=1`)
: The wall shear stress follows Spalding's law of the wall, which is valid from the sublayer to
  the log layer, so the first node may sit at $y^+$ of order 30–100. With heat transfer, add
  `CBS3D_CHT_WALL_TREATMENT=1` for the matching thermal wall function at fluid–solid interfaces.

`sa_inlet_ratio` sets the inflow turbulence ($\tilde\nu = r\,\nu$, typically 3–5). With
`turbulent_thermal_diffusivity_on` = 1 the turbulence also enhances the heat transfer through the
turbulent conductivity $\rho c_p \nu_t / Pr_t$.

## Steady or transient

**Steady** (`transient_on` = 0)
: The equations are marched in pseudo-time until nothing changes. Local time stepping
  (`ilots` = 1, `dtfixed` = 0) lets every element use its own stable step and is usually the
  fastest. The run stops when the relative change per iteration falls below the tolerances of
  line 26.

**Transient** (`transient_on` = 1)
: One global time step, set by `csafm` and the smallest element, or fixed (`dtfixed` = 1,
  `dtfix`). The run ends at `end_rtime` (line 22). Write fields at fixed simulated times with
  `vtu_output_every_sim_time` (line 44).

## Temperature bounds

Convection-dominated heat transfer on a coarse mesh can produce small temperature over- and
undershoots near steep fronts. `CBS3D_TEMPERATURE_AFC=1` applies algebraic flux correction, which
keeps the temperature within the range of its neighbours while leaving smooth regions second-order
accurate ([theory](../theory/afc.md)).
