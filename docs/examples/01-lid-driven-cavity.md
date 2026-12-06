# 1. Lid-driven cavity

A square cavity filled with fluid, closed on three sides; the top wall (the lid) slides at unit
speed. The flow forms a primary vortex and, as $Re$ grows, secondary vortices in the corners. It is
the standard first test of an incompressible solver: closed domain, pressure defined up to a
constant, strong velocity gradients at the lid corners.

## Problem

| Item | Value |
|---|---|
| Domain | $[0,1]\times[0,1]$, extruded to a slab of thickness $2\,lc$ in $z$ |
| Reynolds number | $Re = U L/\nu$ = 100, 400, 1000 ($\nu = 1/Re$, non-dimensional) |
| Lid ($y = 1$) | code 500, $\mathbf{u} = (1, 0, 0)$ |
| Other walls | code 530, no-slip |
| $z$ faces | code 506, symmetry: the 3D solution equals the 2D one |
| Pressure level | node `pnode` = 1 fixed (no pressure boundary) |
| Solution | steady, fixed pseudo-time step $10^{-3}$, stop at relative velocity change $10^{-7}$ |
| Reference | Ghia, Ghia & Shin (1982): $u$ on the vertical and $v$ on the horizontal centreline |

## Files

| File | Content |
|---|---|
| `geometry/ldc_slab.geo` | geometry; element size `lc` (0.025, 0.0125, 0.00625 → 40, 80, 160 elements per side) |
| `input/ldc_re{100,400,1000}.par` | controls for each $Re$ |
| `input/ldc.matprop` | one fluid (properties unused in non-dimensional mode) |
| `reference/ghia1982_*.csv` | Ghia et al., Table I and II |

## Run

```console
$ cd $CBS3D_ROOT/examples/01_lid_driven_cavity
$ bash run_example.sh 100 0.025 4 ~/cbs3d_runs/ldc_re100_h40
```

Arguments: $Re$, element size, MPI ranks (1 = serial), run folder. On SUNBIRD2 the array job
`run_sunbird2.slurm` runs all three $Re$ on all three meshes with 32 ranks each.

## Results

Centreline velocities at $Re = 100$ on the coarse mesh (40 × 40), against Ghia et al.:

::::{grid} 1 2 2 2
:::{grid-item}
```{image} img/ldc_re100_h40_u.png
:alt: u along the vertical centreline
```
:::
:::{grid-item}
```{image} img/ldc_re100_h40_v.png
:alt: v along the horizontal centreline
```
:::
::::

| Quantity | CBS3D, 40 × 40 | Ghia et al. (129 × 129) |
|---|---|---|
| $u_{min}$ on $x = 0.5$ | −0.1918 | −0.2109 |
| $v_{max}$ on $y = 0.5$ | 0.1633 | 0.1753 |
| $v_{min}$ on $y = 0.5$ | −0.2244 | −0.2453 |
| largest difference at the reference points, $u$ / $v$ | 0.020 / 0.021 | — |

On this coarse mesh the profiles lie within 2 % of the lid speed everywhere; the extrema, where
the gradients are steepest, are 7–9 % low. The mesh study (80 × 80 and 160 × 160, $Re$ = 400 and
1000) in the validation campaign quantifies the convergence towards the reference.

## What to look at

- The pressure has singular peaks at the two upper corners, where the moving lid meets the fixed
  walls. They are a property of the problem, not an error.
- At $Re = 1000$ the corner vortices at the bottom appear only on the finer meshes.
- `write_boundary_debug_arrays` = 1 in the `.par` file shows the boundary codes in ParaView.
