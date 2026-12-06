# The `.matprop` file

Material properties, one line per material. The first line is the number of materials:

```text
2
0 Water_298K     fluid  997.0  4182.0  0.606  0.00089  0.0
1 RAFM_EUROFER97 solid  7850.0  500.0  28.3   0.0      0.0
```

| Column | Symbol | Unit (material mode) | Meaning |
|---|---|---|---|
| 1 | — | — | Material number: `0` fluid, `1` solid; further solids `2, 3, ...` |
| 2 | — | — | Name, one word (shown in the solver output) |
| 3 | — | — | `fluid` or `solid` |
| 4 | $\rho$ | kg/m³ | Density |
| 5 | $c_p$ | J/(kg K) | Specific heat capacity |
| 6 | $k$ | W/(m K) | Thermal conductivity |
| 7 | $\mu$ | Pa s | Dynamic viscosity; the kinematic viscosity is $\nu = \mu/\rho$. Ignored in solids (write 0). |
| 8 | $Q$ | W/m³ | Uniform volumetric heat source in this material |

The material number of every element comes from the `.material` file, which the case converter
writes from the Gmsh physical volumes (`fluid` → 0, `solid` → 1). Every material number used in
the mesh must have a line here.

## When the file is used

The properties are used only in **material mode** (`.par` line 34 `1 1`). In non-dimensional mode
(`0 0`) every element is fluid with $\nu = 1/Re$ and the file is not read for properties.

A non-dimensional heat-transfer problem is run in material mode with non-dimensional properties:
$\rho = c_p = 1$, $\mu = 1/Re$ and $k = 1/(Re\,Pr)$ reproduce the usual scaling, in which the
energy equation reads $\partial T/\partial t + \mathbf{u}\cdot\nabla T = \nabla^2 T/(Re\,Pr)$.

## Heat sources

The volumetric source $Q$ of an element is defined in exactly one of three ways:

1. column 8 of this file, per material (fluid elements always use this);
2. `source_solid` on `.par` line 32, the same value in every solid element. It is used when it is
   not zero; giving a non-zero value both here and in column 8 of a solid is an error;
3. the depth-dependent heating block of the `.par` file, which sets the source of the materials it
   lists from their position.

All prescribed heating (volumetric sources and the 532 wall flux) can be multiplied by one
time-dependent factor $f(t)$; see `CBS3D_HEAT_PULSE_FILE` in
[Run-time options](runtime-options.md).
