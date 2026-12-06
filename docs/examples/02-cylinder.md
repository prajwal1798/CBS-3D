# 2. Cylinder in a channel

The DFG benchmark of Schäfer & Turek (1996): a circular cylinder placed slightly off the axis of a
channel. At $Re = 20$ the flow is steady with two attached eddies behind the cylinder; at
$Re = 100$ it sheds a periodic von Kármán vortex street. The benchmark quantities are the drag and
lift coefficients and, for the periodic case, the Strouhal number.

## Problem

| Item | Value |
|---|---|
| Channel | $x \in [0, 2.2]$, $y \in [0, 0.41]$ m |
| Cylinder | centre $(0.2, 0.2)$, diameter $D = 0.1$ m |
| Fluid | $\nu = 10^{-3}$ m²/s (`.par` $Re$ = 1000, the inverse of $\nu$) |
| Inlet (507) | $u(y) = 4 U_m y (H - y)/H^2$ from a table; $U_m$ = 0.3 ($Re$ = 20) or 1.5 m/s ($Re$ = 100) |
| Reynolds number | $Re = \bar U D/\nu$ with the mean inlet velocity $\bar U = 2U_m/3$ |
| Walls and cylinder | 530, no-slip |
| Outlet | 520, $p = 0$ |
| $z$ faces | 506, symmetry |
| Solution | $Re = 20$: steady, local time stepping. $Re = 100$: transient to $t = 12$ s, $\Delta t = 0.04\,h_c$ |
| Forces | `CBS3D_FORCE_BC=530` with a box around the cylinder |

The force coefficients are

$$
C_D = \frac{2F_x}{\rho\,\bar U^2 D L_z},\qquad C_L = \frac{2F_y}{\rho\,\bar U^2 D L_z},\qquad
St = \frac{f D}{\bar U},
$$

where $F_x$, $F_y$ are the forces on the cylinder, $L_z$ the slab thickness and $f$ the shedding
frequency, from the period of $C_L$.

## Run

```console
$ cd $CBS3D_ROOT/examples/02_cylinder_re100
$ bash run_example.sh 20  0.005 4 ~/cbs3d_runs/cyl_re20_D20      # steady
$ bash run_example.sh 100 0.005 4 ~/cbs3d_runs/cyl_re100_D20     # vortex shedding
```

The second argument is the element size on the cylinder: 0.005 = $D/20$, 0.0025 = $D/40$,
0.00125 = $D/80$.

## Reference values

| Case | Quantity | Schäfer & Turek |
|---|---|---|
| $Re = 20$ | $C_D$ | 5.5795 |
| | $C_L$ | 0.0106 |
| | $\Delta p$ (front–back of the cylinder) | 0.1175 |
| $Re = 100$ | $C_D$ min / mean / max | 3.1569 / 3.1884 / 3.2200 |
| | $C_L$ min / max | −1.0206 / 0.9859 |
| | $St$ | 0.3019 |

## Results

At $Re = 20$ on the $D/20$ mesh CBS3D gives $C_D = 5.582$, 0.04 % from the reference. The
periodic case and the mesh study are part of the validation campaign; their figures will be added
here.
