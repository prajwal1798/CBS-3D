# Boundary codes

The number of a Gmsh `Physical Surface` selects the boundary condition. Velocities and
temperatures marked "strong" are imposed at the nodes after every update; "natural" means the
condition enters through the weak form (no value is imposed).

```{list-table}
:header-rows: 1
:widths: 8 22 30 22 18

* - Code
  - Name
  - Velocity
  - Temperature
  - Pressure
* - 500
  - Moving wall / prescribed velocity
  - strong, $(u, v, w)$ = `inlet_u inlet_v inlet_w` (`.par` line 38)
  - natural, adiabatic
  - natural
* - 501
  - Hot wall
  - no-slip
  - strong, $T = 1$
  - natural
* - 502
  - Cold wall
  - no-slip
  - strong, $T = 0$
  - natural
* - 503
  - Unit inlet
  - strong, $(1, 0, 0)$
  - strong, $T = 0$
  - natural
* - 504
  - Pressure boundary
  - free
  - natural
  - strong, $p$ = `outlet_pressure_gauge` (line 36)
* - 506
  - Symmetry
  - normal component zero, tangential free
  - natural, no flux
  - natural
* - 507
  - Inlet profile from a table
  - strong, $u(y)$ from the file in `CBS3D_INLET_PROFILE`, $v = w = 0$
  - natural
  - natural
* - 508
  - Parabolic channel inlet
  - strong, $u = 6y(1-y)$, $v = w = 0$
  - strong, $T = 0$
  - natural
* - 510
  - Velocity inlet with temperature
  - strong, `inlet_u inlet_v inlet_w`
  - strong, $T$ = `inlet_temperature` (line 36)
  - natural
* - 511
  - Mass-flow inlet with temperature
  - strong, normal to the face, scaled to `inlet_mass_flow_rate` (line 36) when
    `mass_flow_inlet_enabled` = 1; otherwise `inlet_u inlet_v inlet_w`
  - strong, `inlet_temperature`
  - natural
* - 520
  - Pressure outlet
  - free, with backflow control
  - natural
  - strong, $p$ = `outlet_pressure_gauge`
* - 530
  - Wall
  - no-slip
  - natural, adiabatic
  - natural
* - 532
  - Heated wall
  - no-slip
  - natural, heat flux $q''$ = `heat_flux_bc` (line 32), positive into the domain
  - natural
* - 901
  - Fluid–solid interface (optional label)
  - no-slip
  - continuous, coupled
  - natural
* - 902
  - Heat-flux marker
  - unchanged
  - heat flux `heat_flux_bc`
  - natural
```

## Notes

**Priority.** A node on two surfaces takes the stronger condition: a solid or interface node
always has zero velocity, then moving walls, then fixed walls, then prescribed inflow. A node on
the edge between an inlet and a wall therefore has zero velocity, as it must.

**Fluid–solid interfaces** need no physical surface. The interface is detected from the materials
of the two elements that share each face. Code 901 can be given to label it in the output but
changes nothing.

**Pressure level.** A domain without a 504 or 520 boundary has pressure defined only up to a
constant. The pressure at node `pnode` (line 20) is then fixed to zero.

**Units.** In non-dimensional cases the values are non-dimensional; in material mode (line 34)
velocities are in m/s, temperatures in K, heat fluxes in W/m² and pressures in Pa divided by the
density (CBS3D stores the kinematic pressure $p/\rho$).

**Names.** Instead of the number, these group names are recognised by the case converter:
`lid`, `moving_lid`, `moving_wall` → 500; `wall`, `walls`, `fixed_wall`, `adiabatic_wall` → 530;
`inlet`, `mass_flow_inlet` → 511; `velocity_inlet` → 510; `outlet`, `pressure_outlet` → 520;
`interface`, `cht_interface`, `fluid_solid_interface` → 901; `heat_flux`, `heat_flux_wall`,
`heat_flux_top` → 532.
