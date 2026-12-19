# Turbulent heated square duct: SSG/LRR-omega with the CHT wall function

Validation case V1 of the Reynolds-stress model at the conditions of the blanket
slice: WCLL water at 1.65 m/s in a 10 mm duct with a conducting EUROFER wall, the
CHT wall function on the water-steel interface and an all-tetrahedral mesh
built in the same way as the blanket mesh. The fully developed friction factor,
Nusselt number, mean-velocity profile and Reynolds-stress structure are compared
with the textbook correlations, and the secondary flow is reported. A linear
eddy-viscosity model cannot produce that secondary flow.

It is the turbulent counterpart of `square_duct_htc`, which verifies the laminar
Nusselt number of the same duct.

| | |
|---|---|
| Geometry | `duct_turb.geo`: water 10 x 10 mm (D_h = 10 mm), EUROFER wall 2 mm, L = 0.40 m = 40 D_h, flow +x |
| Materials | `duct_wcll.matprop`: water at 15.5 MPa and 311.5 C, constant properties (IAPWS-97: rho 701.3, c_p 5795, k 0.5448, mu 8.3946e-5, Pr 0.893); EUROFER97 |
| Flow | BC 511, uniform mass-flow inlet at 568.15 K; BC 520, 0 Pa |
| Heating | q'' = 1e5 W/m2 on the four outer steel faces (BC 532), giving 1.4e5 W/m2 at the interface; steel end faces adiabatic (BC 530) |
| Model | `turbulence_model 2`, wall_treatment 1 (needs `CBS3D_CHT_WALL_TREATMENT=1`, no AFC), Pr_t 0.9, inlet Tu 5 %, nu_t/nu 10 |
| Solution | Steady, local time stepping, flow and energy together, as stage W2 of the blanket |

## Cases and meshes

| Case | `.par` | U_b, m/s | Re_Dh | Re_tau | u_tau, m/s (Petukhov) |
|---|---|---|---|---|---|
| R138 | `duct_R138.par` | 1.650 | 1.378e5 | 3161 | 0.0757 |
| R30 | `duct_R30.par` | 0.359 | 3.0e4 | 815 | 0.0195 |

The wall size lcW sets the wall-function sample height. That height is the
altitude of a water tetrahedron with a face on the wall, measured on 5 D_h long
meshes. The core size is lcF = 0.6 mm.

| Mesh | lcW, mm | Tets (40 D_h) | Sample height (median), mm | y+ at R138 | y+ at R30 | Blanket equivalent |
|---|---|---|---|---|---|---|
| M1 | 0.60 | about 1.1 M | 0.64 | 405 | 104 | h5 default (y+ 363-417) |
| M2 | 0.30 | about 2.8 M | 0.41 | 259 | 67 | hWallR 0.02 (y+ 242-278, recommended) |
| M3 | 0.15 | about 10 M | 0.21 | 133 | 34 | hWallR 0.012 (y+ 145-167) |

Recommended runs:

1. **R138-M2.** This is the blanket operating point on the recommended blanket mesh.
2. **R138-M1 and R138-M3.** These test y+ independence of the wall function.
3. **R30-M1.** This tests the Re trend, with the log layer still at y+ ~ 100.

## Textbook references (tools/duct_benchmark.py)

These references are evaluated with D_h. Incropera et al. (Fundamentals of Heat
and Mass Transfer, Ch. 8) recommend D_h for turbulent flow in non-circular
ducts. The equation numbers and the error bands below are still to be checked
against the book (verify).

| | Formula | R138 | R30 |
|---|---|---|---|
| Petukhov, Darcy f | (0.790 ln Re - 1.64)^-2 | 0.01683 | 0.02364 |
| Gnielinski Nu (about +-10 %) | (f/8)(Re - 1000) Pr / (1 + 12.7 (f/8)^0.5 (Pr^(2/3) - 1)) | 268.4 | 80.6 |
| Dittus-Boelter Nu (about +-25 %) | 0.023 Re^0.8 Pr^0.4 | 284.2 | 83.9 |
| h (Gnielinski), W/m2K | Nu k / D_h | 14 620 | 4 390 |
| T_w - T_b, K | q_w / h | 9.6 | 31.9 |
| dp/dx, Pa/m | f rho U^2 / (2 D_h) | 1606 | 107 |
| Bulk temperature rise over 40 D_h, K | Q / (m c_p) | 3.3 | 15.4 |
| Log law (Pope, Turbulent Flows, Ch. 7) | u+ = ln(y+)/0.41 + 5.2 | | |
| Structure parameter (log layer) | -<u'v'>/k ~ 0.3 (model equilibrium 0.3055) | | |

How to read the comparison:

- **u+ at the first node.** The wall function puts the first node on the log
  law by construction. The independent tests are the friction factor (the
  whole cross-section), the profile above the first node and the Nusselt
  number.
- **Bulk temperature.** Nu uses the energy-balance bulk temperature
  T_b,E = T_in + INT q' ds / (m c_p). The P1 mixing-cup integral through the
  thick wall-function cells mixes in the solid surface temperature of the wall
  nodes. On the smoke run it overestimated the enthalpy rise by a factor of 2,
  so it is only printed for information.
- **Square duct versus pipe.** A square duct is not a pipe. With D_h the
  turbulent f and Nu of a square duct are close to the circular values, so
  differences of several per cent are expected even from an exact model
  (verify the magnitude for square ducts).
- **Property variation.** Properties are constant, so the correlation
  property-ratio corrections are 1.

## Commands (SUNBIRD2)

The driver `jobs/sunbird/templates/duct_rsm.sh` does every step. Run it from
the login node; the heavy steps go to SLURM.

```bash
bash $T/duct_rsm.sh setup M2                 # MESH + CONVERSION + PARTITIONS 64, 128
bash $T/duct_rsm.sh smoke M2 R138            # 300 ITERATIONS, 30 MIN
bash $T/duct_rsm.sh run M2 R138              # STEADY, UNTIL RelU < 2e-5 (ABOVE THE RSM v,w NOISE FLOOR) AND RelT < 1e-9
bash $T/duct_rsm.sh status
bash $T/duct_rsm.sh energy <RUN_DIR>         # OPTIONAL: IMPLICIT STEADY ENERGY ON THE FROZEN FLOW
bash $T/duct_rsm.sh analyse <RUN_DIR>        # -> <RUN_DIR>/post/duct_*
bash $T/duct_rsm.sh collect                  # ALL ANALYSED RUNS AGAINST Re
```

`energy` uses the implicit solver of `blanket.sh pulse-implicit`. Its Nu should
match the coupled run. If the temperature residual of the coupled run stalls
after the flow has converged, its result is the steady energy solution.

## Smoke test (18 Dec 2026, cloud, 4 ranks)

The smoke test used a 10 D_h long duct, lcF 0.8 mm (110 k tets) and R138. In
300 iterations it took 31 s with no error, and omega never reached its floor
(clips d = 0). The implicit steady energy on that flow gave a matrix check
of 1.2e-11. Interface flux / Q_in was 1.000000 and the off-interface steel
residual was 6e-12 Q_in.

The analysis chain (`channel_analysis.py`, then `duct_benchmark.py`, then
`collect`) runs end to end. The flow after 300 iterations is far from
converged and the duct is short, so these smoke numbers are not results.
