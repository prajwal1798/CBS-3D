# 4. Backward-facing step, turbulent

The turbulent step of Denham, Briard & Patrick (1975), computed by Nithiarasu & Liu (2006) with the
CBS method and the Spalart–Allmaras model. It tests the turbulence model in separated flow: the
reattachment length depends directly on the eddy viscosity produced in the shear layer.

## Problem

| Item | Value |
|---|---|
| Domain | inlet at $x = 0$, step at $x = 4$ (four step heights upstream), outlet at $x = 40$; channel $2h$ before and $3h$ after the step; span $z \in [0, 1]$ |
| Reynolds number | $Re = U_0 h/\nu = 3025$, $U_0$ the mean upstream velocity, $h = 1$ the step height |
| Fluid | material mode with $\rho = 1$, $\mu = 1/3025$ (`bfs3d_liu.matprop`) |
| Inlet (507) | Denham's measured profile, `reference/inlet_denham_station0.txt` through `CBS3D_INLET_PROFILE` |
| Turbulence | Spalart–Allmaras, inflow $\tilde\nu = 0.05$ (`sa_inlet_ratio` = 151.25) |
| Walls | 530, no-slip, $\tilde\nu = 0$ (resolved walls) |
| Outlet | 520, $p = 0$; side faces 506 |
| Solution | steady, local time stepping; stop when the velocity change is below $10^{-7}$ and the $\tilde\nu$ change below $10^{-6}$ |

## Run

```console
$ cd $CBS3D_ROOT/examples/04_backward_facing_step_sa
$ bash run_example.sh 1.75 16 ~/cbs3d_runs/bfs_sa_c175
```

The first argument scales all mesh sizes: 1.75 gives about 281 000 tetrahedra (first cell
$y^+ \approx 4$–5, the size used by Liu), 1.25 and 1.0 refine towards $y^+ \approx 2$.

## Reference data

`reference/liu2006_fig4b_sa.csv` (Liu's SA solution) and `liu2006_fig4b_exp.csv` (Denham's
measurements) hold $u/U_0$ at $x/h$ = 0, 1, 2, 4, 6, 8 downstream of the step. They were extracted
from the vector paths of the published figure (`tools/digitise_liu2006_bfs.py`), not by reading
pixels; the mass flux of every extracted profile agrees with the inflow to 0.6 %.

## Results

To be added from the validation campaign. `tools/bfs_profiles.py` draws the six profiles against
both references and `tools/bfs_mesh_study.py` the mesh study.

The folder's `README.md` documents the set-up decisions in detail, including the mesh-size field
needed to keep the first cell height uniform along the 40 step-heights of wall.
