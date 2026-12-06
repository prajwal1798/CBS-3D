# Square duct: verification of the heat transfer coefficient

Laminar water flow in a heated square duct with a conducting steel wall. It
checks the CBS3D energy solution near a heated wall and the post-processing in
`tools/channel_analysis.py` (wall heat flux, bulk temperature, h, Nu, pressure
drop) against the textbook laminar result, with and without the temperature
limiter (AFC).

| | |
|---|---|
| Geometry | `SquareDuct_CHT.geo`: water 10 x 10 mm, steel wall t = 2 mm, L = 0.25 m, flow +x |
| Mesh | lcF = 1.0 mm (water), lcS = 1.6 mm (steel): 161,974 tetrahedra, about 10 cells across the water |
| Materials | `duct.matprop`: water 298 K, EUROFER97 |
| Flow | BC 511 mass flow (4.45e-4 kg/s: Re = 50; 4.45e-3 kg/s: Re = 500), BC 520 0 Pa |
| Heating | BC 532 = the 4 outer steel faces, q'' = 1000 W/m2 (14 W); steel end faces BC 530 |
| Wall | k_s t / (k_f D) = 9.3: close to the H1 condition (axially uniform flux, peripherally uniform wall temperature) |

Reference, fully developed laminar square duct (Shah & London 1978):
Nu_H1 = 3.608, Nu_H2 = 3.091, Nu_T = 2.976; f Re = 56.91 (Darcy).
Thermal entrance: x* = x / (D Re Pr); fully developed for x* > about 0.05.

## Commands

```bash
gmsh SquareDuct_CHT.geo -3 -o duct.msh
bash tools/cbs_case.sh duct.msh duct_flow_re50.par duct.matprop case --name duct --parts 2
# 1. STEADY FLOW (LTS)
mkdir case/run_f && cp -r case/partitions_2 case/run_f/partitions && cd case/run_f
CBS3D_LTS_MONOTONE=1 mpirun -np 2 cbs3d_parallel duct partitions
# 2. STEADY ENERGY ON THAT FLOW (COPY duct_energy_re50.par OVER THE RANK .par FILES)
CBS3D_TEMPERATURE_AFC=0|1 CBS3D_STEADY_ENERGY=1 CBS3D_RESTART=1 CBS3D_RESTART_FORMAT=legacy_vtu \
CBS3D_RESTART_ROOT=<run_f>/output/duct CBS3D_RESTART_ITERATION=2000 CBS3D_RESTART_VELOCITY_ARRAY=velocity \
mpirun -np 2 cbs3d_parallel duct partitions
# 3. h, Nu, PRESSURE DROP
python3 tools/channel_analysis.py <run>/output/duct/duct_step_00002001.pvtu --dh 0.010
```

## Results (13 Nov 2026, 2 ranks)

Checks (both Re, both energy variants): interface heat / Q_in = 1.000000,
steel nodal residual 1e-10 Q_in.

Re = 50, steady energy, Nu (perimeter mean) along the duct:

| x* | 0.011 | 0.021 | 0.031 | 0.041 | 0.051 | 0.060 | 0.070 | 0.080 |
|---|---|---|---|---|---|---|---|---|
| no AFC | 5.65 | 4.73 | 4.30 | 4.02 | 3.94 | 3.80 | 3.72 | **3.61** |
| AFC | 6.57 | 5.57 | 5.28 | 5.06 | 5.15 | 5.29 | 5.03 | **5.08** |

Without AFC the fully developed value is reached: 3.61 against Nu_H1 = 3.608.
Pressure: apparent f Re = 60.5 (1.06 x 56.91, the excess is the entrance region).

Re = 500 (Pe = 3070), steady energy:

| x* | 0.0011 | 0.0021 | 0.0031 | 0.0041 | 0.0060 | 0.0080 |
|---|---|---|---|---|---|---|
| no AFC: Nu | 17.2 | 12.5 | 10.2 | 8.8 | 7.1 | 6.8 |
| AFC: Nu | 42.2 | 31.3 | 28.0 | 26.6 | 26.2 | 26.6 |
| no AFC: T_w - T_b [K] | 1.29 | 1.84 | 2.27 | 2.59 | 3.08 | 3.36 |
| AFC: T_w - T_b [K] | 0.54 | 0.72 | 0.81 | 0.85 | 0.89 | 0.87 |

Re = 500, **explicit** energy with one global time step (as the pulse run
31157), 8000 steps from the steady flow (steel c_p = 200 J/kg K so that the
steel settles sooner; the steel storage, 3.0-3.3 W of 14 W, is taken out of
the wall flux from the trend of the last three snapshots; interface flux /
(Q_in - storage) = 0.99991):

| x* | 0.0008 | 0.0018 | 0.0028 | 0.0037 | 0.0047 | 0.0057 | 0.0067 | 0.0077 |
|---|---|---|---|---|---|---|---|---|
| no AFC: Nu | 18.6 | 12.1 | 10.4 | 9.6 | 8.7 | 8.9 | 8.6 | 8.3 |
| explicit AFC: Nu | 28.0 | 15.1 | 11.8 | 10.3 | 9.1 | 9.2 | 8.9 | 8.5 |

(The field is still warming, so these differ from the steady values; the
comparison is at the same instant.) 95,581 of 484,488 edges limited.

**Conclusion.** CBS3D without the limiter reproduces the laminar heat transfer.
The two AFC variants differ strongly:
- steady implicit AFC (`CBS3D_STEADY_ENERGY=1`, defect correction): h too high
  by 41 % at Pe = 307 and by a factor of about 4 at Pe = 3070;
- explicit AFC (global time step): +3 % downstream, up to +50 % in the first
  millimetres of the thermal entrance.
The graph viscosity d_ij = max(0, -a_ij, -a_ji) is left in wherever the
antidiffusive flux is limited, which adds cross-stream diffusion; the steady
limiter limits far more. In the blanket slice (Pe = Re Pr = 3800-11500), h and
the wall-to-coolant temperature difference from the steady AFC runs
(30040, 30102) are not physical, and the steady first wall is too cold:
a likely cause of the 40 K gap to the explicit pulse run 31157.
