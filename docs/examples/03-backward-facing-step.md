# 3. Backward-facing step, laminar

The test problem of Gartling (1990): a channel that suddenly doubles in height. The flow separates
at the step corner and reattaches downstream on the lower wall; at $Re = 800$ a second separation
bubble forms on the upper wall. Its positions are sensitive to the discretisation, which makes the
case a demanding check of a steady laminar solver.

## Problem

| Item | Value |
|---|---|
| Channel | $x \in [0, 30]$, $y \in [-0.5, 0.5]$; the step is the lower half of the inlet plane |
| Inlet (507) | upper half of $x = 0$: $u(y) = 24y(0.5 - y)$, mean 1, from a table |
| Reynolds number | $Re = \bar U H/\nu = 800$, $H = 1$ the outlet channel height |
| Walls and step face | 530, no-slip |
| Outlet | 520, $p = 0$ at $x = 30$ |
| $z$ faces | 506, symmetry |
| Solution | steady, local time stepping |

## Run

```console
$ cd $CBS3D_ROOT/examples/03_backward_facing_step_laminar
$ bash run_example.sh 800 0.05 4 ~/cbs3d_runs/bfs_re800_h20
```

Element sizes: 0.05 ($H/20$), 0.025 ($H/40$), 0.0125 ($H/80$). `postprocess.py` extracts the
velocity profiles at $x = 7$ and $x = 15$ and the separation and reattachment points from the sign
of $u$ just inside the walls.

## Reference values

| Quantity | Symbol | Gartling (1990) |
|---|---|---|
| Lower-wall reattachment | $x_1$ | 6.10 |
| Upper-wall separation | $x_2$ | 4.85 |
| Upper-wall reattachment | $x_3$ | 10.48 |

Lengths in units of $H$, measured from the step. Gartling also tabulates $u(y)$ at $x = 7$ and
$x = 15$; these tables are being added to `reference/`.

## Results

To be added from the validation campaign.
