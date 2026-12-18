# Square duct: smoke test of the SSG/LRR-omega Reynolds-stress model

Straight square duct at Re = 10,000 (based on the side D and the bulk
velocity), meshed so that the first node off the wall sits at about y+ = 0.8.
It exercises every part of `turbulence_model 2`: the seven transport
equations, the wall boundary value of omega, the inlet state, the Reynolds-stress
traction in Step 1, the realizability limiter and the residual/VTU output.

This case is a SMOKE TEST ONLY. The duct is 2 D long, so the flow is not
fully developed and nothing here is compared with data. The validation case for
the secondary flow (V2, square duct at Re_tau = 600 or 1100 against DNS) needs a
duct of at least 20 D or periodic streamwise boundaries.

| | |
|---|---|
| Geometry | `square_duct_rsm.geo`: D = 1, L = 2, flow +x |
| Mesh | nC = 33 nodes per side, bump 0.012 (first spacing 1.32e-3 D), nX = 16 layers: 98,304 tetrahedra, 18,513 nodes |
| Material | `square_duct_rsm.matprop`: rho = 1, mu = 1e-4 (Re = 1e4 with U_b = 1) |
| Flow | BC 511 mass flow 1.0 (U_b = 1), BC 520 p = 0, BC 530 no slip |
| Model | `turbulence_model 2`, simple-gradient diffusion, momentum split 0, Tu = 5 %, nu_t/nu = 10 at the inlet, realizability on |

y+ estimate: Blasius c_f = 0.079 Re^-0.25 = 7.9e-3, u_tau = U_b sqrt(c_f/2)
= 0.063, y+ = 1.32e-3 x 0.063 / 1e-4 = 0.83.

## Commands

```bash
cd cases/square_duct_rsm
gmsh square_duct_rsm.geo -3 -format msh22 -o duct.msh
bash ../../tools/cbs_case.sh duct.msh square_duct_rsm.par square_duct_rsm.matprop case --name duct --parts 2
mkdir -p case/run && cd case/run
OMP_NUM_THREADS=1 mpirun -np 2 <mpi-build>/cbs3d_parallel duct ../partitions_2
```

For a longer run, set `ntime` (and the VTU interval) in the rank `.par` files
under `case/partitions_2/rank_*/`, or edit `square_duct_rsm.par` before
`cbs_case.sh`.

Things to check in the console and in `output/duct/duct_distributed_residuals.csv`:

- `omega=[min,max]`: the minimum must stay well above `omega_min` (1e-4);
  the maximum is the wall value 60 nu / (beta_1 d1^2).
- `clips=a/b/c/d`: a negative normal stress, b shear bound, c eigenvalue
  projection, d omega floor. d must stay 0 on a mesh with y+ <= 1.
- `k=[min,max]` grows from the inlet level 1.5 (Tu U_b)^2 = 3.75e-3 as the
  wall layers produce turbulence.

## Results (18 Dec 2026, 2 ranks, Ubuntu 24.04, GCC 13.3, PETSc 3.19)

3000 iterations with LTS, 1100 s loop time on 2 cores (shared machine).

| Iteration | RelU | RelRSM | k max | omega min | clips a/b/c/d (cumulative) |
|---|---|---|---|---|---|
| 300 | 6.5e-4 | 7.7e-4 | 3.92e-3 | 2.345 | 49/58/3/0 |
| 1000 | 9.5e-5 | 6.7e-4 | 4.78e-3 | 2.361 | 228/237/5/0 |
| 2000 | 5.1e-6 | 4.0e-5 | 6.79e-3 | 2.364 | 349/365/7/0 |
| 3000 | 2.9e-7 | 1.7e-6 | 6.82e-3 | 2.364 | 390/406/7/0 |

The run is stable and converges; omega never reaches its floor (d = 0); the
wall value of omega is 4.61e4. The stress clips occur on a few nodes per
hundred iterations at the start and die out (7 in the last 500 iterations).
nu_t max stays at about 10 nu (the inlet ratio): over 2 D the core is still the
inlet stream, so this run says nothing about the accuracy of the model.
