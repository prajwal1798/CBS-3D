# Blanket slice: tapered plate, first wall, 4 nested U-channels

`BlanketSlice_CHT.geo` follows the design drawing (mm, x from the left back
corner):

| | Front-run top edge | Width | Left-leg outer edge at y = 0 | Fillet (both edges) |
|---|---|---|---|---|
| Plate | 280 | 350 (back), 301 (front), sides 85 deg | 0 | R6 |
| Channel 1 | 270 (first wall 10) | 15 | 20 | R10 |
| Channel 2 | 220 | 10 | 65 | R5 |
| Channel 3 | 150 | 10 | 105 | R5 |
| Channel 4 | 100 | 5 | 135 | R3.5 |

Channel legs are parallel to the plate sides; widths are true (perpendicular)
widths; the plate is symmetric about x = 175 mm. Through the thickness each
channel is square and centred in a 30 mm slice (7.5 mm walls either side of
channel 1). All values are `DefineConstant` parameters (Gmsh Parameters panel
or `-setnumber`).

IDs: volumes 10 fluid, 20 solid (21 armour if `tArm` > 0); surfaces 511
inlets (4 left legs), 520 outlets (4 right legs), 532 heated first wall (front
face + R6 fillets), 530 all other external faces.

Checked on the built CAD (`gmsh -0`, no mesh): every edge position, width and
fillet radius above is reproduced exactly; fluid 2.809e-4 m3, solid
2.453e-3 m3; inlet area 451.7 mm2 = (225 + 100 + 100 + 25) mm2 / sin 85 deg.

## Laminar study (stages L0, L1, L2)

| File | Content |
|---|---|
| `blanket_L0.par` | flow only (energy off) |
| `blanket_L1.par` | flow + energy, first-wall flux 1.0e5 W/m2 on BC 532 |
| `blanket_L2.par` | L1 + nuclear heating in the EUROFER, 1.6e6 exp(-d/0.15 m) W/m3, d = 0.28 m - y |
| `blanket_L1T.par` | L1 in physical time (global step, 60 s) for an unsteady flow; time averages via `CBS3D_AVERAGE_START_TIME` (runbook 6.4b) |
| `blanket.matprop` | 0 water at 298 K (997, 4182, 0.606, 8.9e-4), 1 EUROFER97 (7850, 500, 28.3) |

All stages: dimensional SI, mass-flow inlet BC 511 with 0.050 kg/s in total
at 298.15 K (the solver gives every inlet face the same normal speed, so
Re = 1870 / 1250 / 1250 / 620 in channels 1-4), outlets BC 520 at 0 Pa gauge,
steady stop on RelU,V,W < 1e-8 and RelT < 1e-9 after 20000 iterations. The
loads are one fifth of EU-DEMO nominal (0.5 MW/m2, ~8 MW/m3 at the first
wall): the largest that keep a laminar water wall below saturation in a
pressurised loop and EUROFER below 550 C. Expected: Q_in ~ 2.7 kW, coolant
rise ~ 12 K.

On Sunbird2 the whole chain is `jobs/sunbird/templates/blanket.sh`:

```bash
T=$CBS3D_CODE/jobs/sunbird/templates
bash $T/blanket.sh update ~/cbs3d-nuclear-heating.patch   # apply, build, self-check
bash $T/blanket.sh setup $CBS3D_SCRATCH/meshes/slice_h5.msh  # convert + partitions 40 80 128 256
bash $T/blanket.sh smoke L1                                # 300 iterations on 40 ranks
bash $T/blanket.sh run L1 --time 48:00:00                  # largest set that fits the free cores
bash $T/blanket.sh status
bash $T/blanket.sh check                                   # Q_out / Q_in, ports, residual plot
```

`blanket.sh` turns on the temperature limiter (`CBS3D_TEMPERATURE_AFC=1`,
algebraic flux correction, MPI runs only): with water (Pr ~ 6) the cell Peclet
number is several hundred, and on the check case below the unlimited scheme
undershot the 298.15 K inlet temperature by 21 K; with the limiter the minimum
stays at 298.15 K.

`CP_SCALE=5 bash $T/blanket.sh run L1` divides the EUROFER c_p by 5 for that
run only. The steady answer does not depend on the solid c_p; the solid then
reaches it about 5 times sooner in pseudo-time (the transient is not
physical). Converged = residuals flat AND `blanket.sh check` reports
Q_out / Q_in within 2 %.

## WCLL turbulent stage (W2)

`blanket_W2.par` is stage L2 at EU-DEMO WCLL coolant conditions: water at
15.5 MPa entering at 295 C (568.15 K), constant properties at the mean
311.5 C (`blanket_wcll.matprop`, IAPWS-97: rho 701.3 kg/m3, cp 5795 J/kg K,
k 0.5448 W/m K, mu 8.3946e-5 Pa s, Pr 0.89; saturation 344.8 C), EUROFER97
at 600 K (327 C, the middle of the expected steel range 568 to about 620 K):
rho 7750 kg/m3 (measured at room temperature, Mergia & Boukos, J. Nucl. Mater.
2008; with the cold geometry this keeps the steel mass right), c_p 552.4 J/kg K
(their fit c_p = 2.696 T - 4.96e-3 T^2 + 3.335e-6 T^3, 300-900 K), k 29.85 W/m K
(Tavassoli et al., J. Nucl. Mater. 329-333 (2004), fit 5.4308 + 0.13565 T
- 2.3862e-4 T^2 + 1.3393e-7 T^3, as quoted by the UKAEA PROCESS code (verify
against the EUROfusion Material Property Handbook)). Over 568-650 K c_p changes
by +-3 % and k by 1 %. The laminar `blanket.matprop` keeps 7850 / 500 / 28.3.
Velocity 1.65 m/s in every channel (0.5227 kg/s in total), the outlet velocity of the
10-channel WCLL first-wall layout (Edemetti et al. 2020, Table 11; the WCLL
first-wall channels run at about 1 to 4.5 m/s). Re = 2.1e5 / 1.4e5 / 1.4e5 /
6.9e4 in channels 1-4. Heating: the WCLL loads below (since 19 Dec 2026;
before that as L2, one fifth of nominal).

Turbulence: SSG/LRR-omega (`turbulence_model 2`) with the log-layer wall
function on the fluid/solid interface (`wall_treatment 1`, see
`docs/theory/turbulence.md`). It needs `CBS3D_CHT_WALL_TREATMENT=1` and
cannot run with the temperature limiter; `blanket.sh` sets both for any stage
whose name starts with W and uses `blanket_wcll.matprop`.

First-node y+ (sample height 0.816 h, Blasius u_tau, 1.65 m/s):

| Mesh | Interface size h | y+ ch1 / ch2-3 / ch4 | Tetrahedra |
|---|---|---|---|
| `-setnumber hScale 5` (h5) | 0.75 mm | 363 / 382 / 417 | 3.2 M |
| `-setnumber hScale 5 -setnumber hWallR 0.02` | 0.50 mm | 242 / 255 / 278 | 7.1 M |
| `-setnumber hScale 5 -setnumber hWallR 0.012` | 0.30 mm | 145 / 153 / 167 | 19.4 M |

The wall function assumes the first node lies in the log layer (y+ about 30
to 300, and y below about 0.2 of the half-width). On h5 channel 4 has
Re_tau ~ 1700, so y+ = 417 is at 0.25 of the half-width: use a finer
interface size.

```bash
gmsh BlanketSlice_CHT.geo -3 -setnumber hScale 5 -setnumber hWallR 0.02 -format msh2 -o slice_w2.msh
T=$CBS3D_CODE/jobs/sunbird/templates
export BLANKET_DIR=$CBS3D_SCRATCH/cases/blanket_wcll   # KEEPS THE LAMINAR h5 CASE UNTOUCHED
bash $T/blanket.sh setup $CBS3D_SCRATCH/meshes/slice_w2.msh
bash $T/blanket.sh smoke W2
bash $T/blanket.sh run W2 --time 48:00:00
```

Restart works for W2 (native checkpoints and VTU import carry the Reynolds
stresses and omega).

### WCLL loads (W2, W2P, pulse-implicit)

Central outboard equatorial module of the EU-DEMO WCLL blanket:

| Quantity | Value | Source |
|---|---|---|
| Incident first-wall flux | 0.32 MW/m2 on the straight first wall | Arena et al., Appl. Sci. 11 (2021) 11592, Sec. 3.2.1; Edemetti et al. 2020 (same value) |
| W armour nuclear heat (2 mm, not meshed) | 3.5156e4 W/m2, added to BC 532 | integral of the W fit below over 0.025 <= y <= 0.027 m |
| BC 532 flux | 3.55156e5 W/m2 | sum of the two rows above |
| EUROFER nuclear heating | outboard radial fit, 8.40 MW/m3 at the plasma-facing steel, 2.09 at 0.1 m, 0.40 at 0.28 m | Melchiorri et al., J. Nucl. Eng. 3 (2022) 409, Appendix A, Table A1 (OB4 fit; coefficients from the HTML version, verify against the PDF) |
| Water nuclear heating | none | neglected in the WCLL CFD (Martelli et al., Fusion Eng. Des. 2018) |
| Coolant | 15.5 MPa, 295 C in, 328 C mean outlet | Arena et al. 2021, Sec. 2 |
| Limits | EUROFER 550 C; W 1300 C; water wall below T_sat = 344.8 C | Arena et al. 2021 Sec. 2.1; Edemetti et al. 2020 |

The fit is piecewise in the source coordinate y (+0.027 W surface, +0.025
W/steel, 0 first wall/breeding zone); its pieces join to within 0.4 % at every
breakpoint (`python3 tools/wcll_nuclear_table.py --check`), and the W and
steel pieces agree at y = 0.025 m (8.39 / 8.40 MW/m3), which confirms the
transcription. Peak values agree with the single-module nuclear analysis
(Noce et al., EUROfusion WPBB-PR(18) 21090: 26.8 W/cm3 in the W armour and
8.40 W/cm3 in the first-wall EUROFER, outboard). The `.par` uses a tabulated
profile (`1 table 281`, 1 mm spacing, linear interpolation at the element
centroid) with d = 0 at the steel front face y = 0.28 m (source y = 0.025 m),
generated by

```bash
python3 tools/wcll_nuclear_table.py --material 1 --fit eurofer --depth 0.28 --step 0.001 --fw-flux 0.32e6 --check
```

Heat input on the slice: 5.13 kW nuclear + 3.28 kW surface = 8.41 kW (the
laminar-study loads gave 2.64 kW); bulk coolant rise 2.8 K at 0.5227 kg/s.

What the slice does not reproduce (the loads above are exact, the geometry is
the design drawing): no PbLi (the solid is EUROFER throughout, so the steel
fit is used at every depth; in the WCLL most of the breeding-zone heat is
deposited in PbLi, 9.6 MW/m3 at y = 0); the W armour is represented by its
heat only (its conduction drop is about 5 K, `tArm` in the .geo meshes it);
first-wall steel 10 mm in front of a 15 mm channel (WCLL: 7 x 7 mm channels
3 mm behind the armour); 1.65 m/s in every channel (WCLL first-wall channels
up to about 5 m/s); a 0.6 m flow path, so the coolant rises 2.8 K instead of
33 K: the slice is the module inlet region.

### 600 s pulse at WCLL conditions

The explicit time step at 1.65 m/s is about 1e-5 s (5e7 steps for 600 s), so
the pulse is run as an implicit transient energy solve on the frozen W2 flow
and eddy viscosity (`CBS3D_TRANSIENT_ENERGY`, see
`docs/theory/heat-transfer.md`). It keeps the split CHT wall treatment, starts
from the implicit steady state at f(0) and prints a matrix check against the
production split assembly.

```bash
bash $T/blanket.sh pulse-implicit <W2_RUN_DIR>              # dt 0.1 s, 600 s
TE_DT=0.05 bash $T/blanket.sh pulse-implicit <W2_RUN_DIR>   # TIME-STEP CHECK
```

Output: `transient_energy.csv` (time, f, heat input, stored and removed
power, temperature range, coolant maximum) in the run folder, VTU every 50
steps, probes. On the WCLL U-channel check case the 600 s pulse took 6 s on
2 ranks.

The coupled explicit stage W2P (`PULSE_STAGE=W2P blanket.sh pulse`) remains
available for short windows; it needs `CBS3D_CHT_WALL_SPLIT=0`. Not yet done: validation of the wall function
against turbulent duct data.
