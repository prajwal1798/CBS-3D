# First wall, helium CHT: CBS3D against the flux-balance (FB) paper

Turbulent conjugate heat transfer (Spalart–Allmaras + CHT wall model) for the
three first-wall cases of the FB verification paper (FBSolve against an Ansys
thermal FEM model with 1-D Gnielinski/Colebrook pipe elements). CBS3D resolves
the helium flow, so it is an independent check of the correlation-based coolant
model: straight channel first (Gnielinski holds), then the U-turn, where the FB
paper itself says local bend effects are not modelled.

## Geometry (`fw_first_wall.geo`; wrappers below)

| File | Case | Section (y × z) | Channels |
|---|---|---|---|
| `fw_straight_1m.geo` | Sec. 3.2.1, Fig. 7 | 21 × 21 mm | one, y 3–18 mm, z 8–18 mm, x 0–1 m |
| `fw_bent_1m.geo` | Sec. 3.2.2, Fig. 14 | 39 × 21 mm | outlet leg y 3–18 mm, inlet leg y 21–36 mm, x 0–0.990 m |
| `fw_bent_1m_W.geo` | Figs. 18–19, 22 | as bent | as bent; top 2 mm is a separate volume (tungsten, physical 21) |

Channel b = 15 mm (y) × a = 10 mm (z), D_h = 12 mm; 3 mm side walls, rib and
ligament under the heated face; 8 mm below. Bent channel: 10 mm solid end wall,
the rib stops at x = 0.975 m, so a sharp-cornered cross-over
(x 0.975–0.990 m, y 3–36 mm) joins the legs. Centre-line path
2 × 0.9825 + 0.018 = **1.983 m** (paper: 1.983 m). Inlet and outlet of the bent
channel are both at x = 0. Heated face z = 21 mm. Mesh volumes and face areas
were checked exactly against these dimensions.

Physical groups: 10 fluid, 20 solid, 21 armour, 511 inlet, 520 outlet,
532 heated face, 530 other external faces (adiabatic). The fluid–solid
interface is conformal and untagged.

## Data (paper Table 1 and text)

| Item | Value |
|---|---|
| Helium | 8 MPa, inlet 300 °C = 573.15 K, 0.050 kg/s |
| Helium properties (constant, CoolProp 8.0 = NIST reference) | ρ 6.60093 kg/m³, c_p 5188.81 J/kg K, k 0.24871 W/m K, μ 3.13403e-5 Pa s, Pr 0.654 |
| Flow | U_b = 50.5 m/s, Re_Dh = 1.28 × 10⁵, Ma 0.035 |
| Gnielinski (smooth) | f = 0.0171, Nu = 207, h ≈ 4290 W/m² K |
| Wall heat flux | 0.5 MW/m² on z = 21 mm (BC 532) |
| Volumetric heating | 10.93 MW/m³ in the solid (`fw_Q.matprop`); none in `fw_noQ.matprop` |
| Eurofer | k = 28.3 W/m K |
| Tungsten | k = 125 W/m K, top 2 mm |
| Peak flux (Fig. 22) | 2 MW/m², x = 0.4–0.5 m, ~9 mm wide (needs a spatial heat-flux option: not yet in CBS3D) |

Heat balance (checks the case set-up; the paper's helium rises agree):

| Case | Q, W | ΔT_He, K | Paper |
|---|---|---|---|
| Straight, no Qv | 10 500 | 40.5 | ~40 (Fig. 11) |
| Straight, Qv | 13 681 | 52.7 | ~53 (Fig. 11) |
| Bent, no Qv | 19 500 | 75.2 | 75.15 (648.31 K) |
| Bent, Qv | 25 201 | 97.1 | 97.13 |

## Targets (paper Tables 2 and 3; FEM / FB)

| Case | T_min, K | T_max, K |
|---|---|---|
| Straight, no Qv | 578.10 / 578.37 | 776.29 / 774.91 |
| Straight, Qv | 599.23 / 599.35 | 799.69 / 798.27 |
| Bent, no Qv | 584.70 / 585.67 | 843.43 / 842.65 |
| Bent, Qv | 607.32 / 608.11 | 906.37 / 904.22 |
| Bent, Qv, + 2 mm W | — | ≈ 850 (text) |

Profiles to compare: top edge and interface at the inlet and outlet planes
(Figs. 8–9, 15), along x (Figs. 10, 16), helium bulk temperature along the path
(Figs. 11, 17).

Modelling basis confirmed by the authors: constant helium and Eurofer
properties, fully developed flow from x = 0 (one Gnielinski h along the whole
channel), every external face adiabatic except the heated face, origin at the
bottom-left corner of the inlet face (x along the channel, y across, z up).
Gnielinski with Darcy f from iterated Colebrook–White; the roughness is not
given ("a sufficiently small value"). Smooth: f = 0.01711, Nu = 207.0,
h = 4291 W/m² K; ε = 1 µm gives Nu 214, 5 µm gives Nu 237 (`fw_check.py --eps`).

## Reference data (`reference/`)

* `reference/xlsx/` — **the authors' data workbook**
  (`FB_vs_FEM_Final_study_3D_FW.xlsx`), converted by
  `tools/fb_xlsx_reference.py WORKBOOK.xlsx`. Every curve is read from the cell
  range that the workbook's own chart plots. Default of `tools/fw_paper_plots.py`.
* `reference/pdf/` — vector extraction of the paper figures
  (`tools/digitise_fb_paper.py`); agrees with the workbook within 0.1–0.4 K.

| File | Content |
|---|---|
| `fb_fig08a/b.csv` | straight, top surface z = 21 mm across y at x = 0, 1 m; a without, b with Qv |
| `fb_fig09a/b.csv` | straight, z = 18 mm across y at x = 0, 1 m |
| `fb_fig10.csv` | straight, top edge y = 0 along x, both cases |
| `fb_fig11.csv` | straight, helium; FEM = upwind/exponential (as plotted); also FEM upwind/linear (sheet in °C, converted) |
| `fb_bent_top_inlet.csv`, `fb_bent_interface_inlet.csv`, `fb_bent_top_back.csv` | bent, across y (0–39 mm, y = 0 outlet leg) at x = 0 and x = 1 m |
| `fb_bent_left_edge.csv`, `fb_bent_right_edge.csv` | bent, top edges y = 0 and y = 39 mm along x |
| `fb_bent_helium.csv` | bent, helium along the 1.983 m path; FEM = fine FEM ("more elements", as plotted), also the coarse FEM (≤ 0.05 K apart) |
| `fb_peak_eurofer_*.csv`, `fb_peak_tungsten_*.csv` | bent, Qv, 2 MW/m² peak; edges along x, helium |
| `fb_massflow.csv` | Qv: T_max and T_out against ṁ 0.01–0.08 kg/s, D_h 9.5 / 12 / 13.9 mm; straight, bent, bent + W |
| `fb_tables.csv` | T_min / T_max tables (paper Tables 2, 3) |
| `fb_side_table_I19_J26.csv` | unlabelled ṁ → value table; equals Gnielinski + smooth Colebrook h for D_h 13.9 mm (b 15, a 12.95 mm) within 0.4 % |

Workbook checks (printed by the converter):

* consistent: straight profile end points equal the edge curves exactly; FEM
  curve maxima equal the FEM T_max tables (straight); FB maxima equal the FB
  tables (bent); helium outlets close the heat balance.
* **open, for the authors:**
  1. Bent FEM "Top (back)" profile is 11.4 K (16.5 K with Qv) above the FEM
     top edges at x = 1 m and above the FEM T_max table (854.82 against
     843.43 K; 922.87 against 906.37 K); FB is consistent. Which location or
     model run is it? (Unlabelled cells `Q55`, `U55`, `Q54`, `U54` hold these maxima.)
  2. Eurofer peak-flux sheet: the FB helium column is a copy of the FEM column
     (not written here).
  3. Tungsten peak-flux sheet: FB helium x is 0–1 (normalised; scaled by
     1.983 m here) — confirm.
  4. Channel dimensions (a × b) for D_h 9.5 and 13.9 mm, and the meaning of the
     side table `I19:J26`.
  5. Unlabelled cells: peak Eurofer `C209` 927.52, `H209` 928.41; peak tungsten
     `C210` 863.63; mass-flow tungsten `AD13` 1356.3.
  6. Peak-flux footprint (x 0.4–0.5 m, width): the helium rise implies
     ≈ 1400 W extra, i.e. ≈ 9.3 mm × 0.1 m at +1.5 MW/m².
  7. Roughness ε (or the h applied) for D_h = 12 mm.
  8. Straight channel with tungsten: the workbook has no data (empty columns).

## Wall-layer meshes (`fw_straight_bl*.geo`, straight channel)

The cross-section is meshed in 2-D with `nBL` = 6 stretched layers on all four
channel walls (first layer `dW1`, ratio 1.25), a structured core
(30 × 20 divisions, 0.5 mm along the walls) and unstructured Eurofer, then
extruded along x into tetrahedra (dx 1 mm for x < 0.2 m, 2 mm after). Every
wall face then samples the wall law exactly `dW1` from the wall, so the
face-to-face scatter of the sample height on unstructured tetrahedra (the
±2–3 K top-edge ripple of meshes a–c) is gone, and the first-node y⁺ is set,
not random. Optional unheated lead-in x = −`Lin`..0 (helium in its Eurofer
shell, physical 22 → material 2, no q_w, no Qv) gives developed flow where the
heating starts, as the FB/FEM models assume; the tools exclude it (x < 0).

| Wrapper | Lead-in | dW1 (y⁺) | Tetrahedra | Purpose |
|---|---|---|---|---|
| `fw_straight_bl_1m.geo` | 0.48 m | 0.10 mm (≈ 49) | ≈ 8.2 M | main result |
| `fw_straight_bl_1m_nolead.geo` | none | 0.10 mm | ≈ 6.5 M | wall mesh alone against mesh b |
| `fw_straight_bl_1m_y25.geo` | 0.48 m | 0.05 mm (≈ 25) | ≈ 8.2 M | y⁺ independence |
| `fw_straight_bl_1m_y100.geo` | 0.48 m | 0.20 mm (≈ 98) | ≈ 8.2 M | y⁺ independence |

`--clscale` scales only the Eurofer sizes; layer and x counts are fixed in the
file. Smallest local step ≈ 7 × 10⁻⁷ s (0.1 mm layer), so expect 3–4 × the
iterations of mesh b.

The lead-in shell (material 2) has k = 0.0283 W/m K (1/1000 of Eurofer)
and its wall faces carry no wall-law heat flux
(`CBS3D_CHT_ADIABATIC_MATERIALS=2`, wall shear unchanged): it only carries
the wall model while the flow develops, and the heated block keeps an
adiabatic face at x = 0 as in the FB/FEM model. Both are needed:
* conducting shell: the block leaked ≈ 4 % of its heat upstream (trial);
* insulating shell without the switch (jobs 35720/35721): the row of nodes
  at x = 0, shared by the block and the shell, was also cooled through the
  shell's own wall faces (≈ 3 × its wall area): the x = 0 plane came out
  35–60 K too cold (steel T_min 583.1 K against 594.6 K on mesh b), the
  top edge recovered by x ≈ 0.1 m; outlet, Nu, helium unaffected.

Local trial (2 ranks, 183 k tets: lead-in 0.03 m + heated 0.06 m, same
0.1 mm layer, coarser section): stable; RelU 1e-8 by 7000 iterations; inlet
and outlet mass flow 0.050000 / 0.049989 kg/s (exact face integration);
helium undershoot 1.1 K below the inlet near a corner (P1, no limiter).

```bash
source ~/cbs3d_env.sh
cd $CBS3D_CODE
T=$CBS3D_CODE/jobs/sunbird/templates; F=$CBS3D_CODE/cases/first_wall_fb
sbatch --time=06:00:00 $T/build_case.slurm $F/fw_straight_bl_1m.geo $F/fw_he.par $F/fw_Q.matprop \
    $CBS3D_SCRATCH/cases/fw_bl_lead --name fw_bl --parts 256
# when the build job has finished (RESULT: PASS in cbs3d_case_<JOBID>.out):
export CBS3D_CHT_WALL_TREATMENT=1 CBS3D_LTS_MAX_RATIO=3 CBS3D_CHT_ADIABATIC_MATERIALS=2
bash $T/submit_auto.sh $CBS3D_SCRATCH/cases/fw_bl_lead fw_bl --time 24:00:00
bash $T/submit_auto.sh $CBS3D_SCRATCH/cases/fw_bl_lead fw_bl --time 24:00:00 --matprop $F/fw_noQ.matprop
```

Checks after each run: `fw_check.py` (exact inlet/outlet mass and enthalpy
flux, solid extremes over x ≥ 0, Nu(x), Darcy f from dp/dx) and
`fw_wall_law.py` (u⁺, T⁺ against the log law and Kader at x = 0.8 m, local
u_τ from the log-layer slope). The VTU `pressure` is kinematic (p/ρ; the
momentum equation is solved per unit mass): both tools multiply by ρ.

Results, `fw_straight_bl_1m` (jobs 35720 Qv / 35721 no Qv, 256 ranks,
≈ 1 h 20 min, 36–38 k iterations, before the adiabatic-shell switch):
energy 99.97 / 99.96 %, mass 0.050000 / 0.049989 kg/s; mean Nu
(x = 0.3–0.9 m) 201.5 / 201.9 = 0.97–0.98 × Gnielinski (mesh b 0.91 ×);
Nu(x) 220 → 201 (thermal entrance); Darcy f 0.0165 = 0.96 × Colebrook;
T_max 812.60 / 788.94 K (mesh b 815.59 / 789.50, FEM 799.69 / 776.29);
at x = 0.8 m, top-wall centre: local u_τ 2.61 m/s (1.14 × the perimeter
mean), u⁺ within 2–3 % of the log law and T⁺ within 3–5 % of Kader,
y⁺ 55–560.

## Required run settings

```bash
export CBS3D_CHT_WALL_TREATMENT=1   # SA + Spalding/Kader wall model on the interface
export CBS3D_LTS_MAX_RATIO=3        # local steps within 3 x the minimum
```

* **Wall model.** y⁺ = 1 needs a 2 µm first cell (u_τ = 2.33 m/s); not
  feasible with tetrahedra over 1–2 m. The first fluid node is in the log layer
  (hF = 0.8 mm: y⁺ ≈ 200–300; the log layer reaches y⁺ ≈ 500 here).
* **Split interface temperature** (default with the wall model;
  `CBS3D_CHT_WALL_SPLIT=0` restores the old shared node). Each interface node
  carries the steel surface temperature (nodal `temperature`, solid elements)
  and a fluid wall temperature T_f (fluid elements; the slipping near-wall
  coolant; VTU array `fluid_temperature`). They exchange the Kader wall-law
  flux q = ρc_p u_τ (T_s − T_P)/T⁺(y_P⁺), P = the off-wall sample node of each
  wall face, lumped A/3 per node (exactly conservative). T_f is anchored by an
  implicit, conservative log-layer link g (T_P − T_f), g = (A/3) ρc_p κ u_τ/Pr_t,
  which does not change q. On an inlet face T_f
  takes the inlet temperature; the steel there is free (as in the FEM).
  Steady runs only. Why: with a shared node the same unknown was the steel
  surface and coolant slipping at ~38 m/s, so convection and its
  stabilisation carried the steel temperature straight into the core
  (mesh a, job 34772: Nu 610–650 against Gnielinski 207, while the friction
  factor was exactly Colebrook's 0.0171, which by the Reynolds–Colburn
  analogy requires Nu ≈ 230).
* **LTS ratio cap.** Without it the steady CBS field does not conserve mass
  when the local steps differ strongly and the pressure gradient is large
  (continuity error ~ grad(Δt)·grad(p)). Measured on the coarse straight
  channel (Re 1.3e5): LTS ratio 5 × 10⁴ lost 80 % of the mass flow over 1 m;
  ratio 3 kept it within 0.2 % and closed the energy balance to 0.02 %.
* **Solid c_p.** `fw_*.matprop` give Eurofer c_p = 0.25 J/kg K (1/2000 of the
  real value) so that the solid settles in the same pseudo-time as the flow.
  The steady solid field does not depend on ρc_p; the helium properties are
  real.

## Commands (SUNBIRD2)

Mesh study: `--clscale` 2.0 (a), 1.4 (b), 1.0 (c). Approximate sizes (scaled
from a measured clscale 4 mesh): straight 0.57 M / 1.6 M / 4.5 M tetrahedra,
bent 1.0 M / 2.9 M / 8 M.

```bash
source ~/cbs3d_env.sh
cd $CBS3D_CODE
bash tools/cbs_case.sh cases/first_wall_fb/fw_straight_1m.geo cases/first_wall_fb/fw_he.par \
    cases/first_wall_fb/fw_Q.matprop $CBS3D_SCRATCH/cases/fw_straight_c20 --name fw_straight --parts 64 --clscale 2.0
export CBS3D_CHT_WALL_TREATMENT=1 CBS3D_LTS_MAX_RATIO=3
bash jobs/sunbird/templates/submit_auto.sh $CBS3D_SCRATCH/cases/fw_straight_c20 fw_straight --time 12:00:00
```

Without volumetric heating, the same partitions with
`--matprop $CBS3D_CODE/cases/first_wall_fb/fw_noQ.matprop`.

## Checks after each run

1. Mass flow 0.050 kg/s at every section (P1 sampling of the VTU).
2. Outlet enthalpy rise = heat input (table above).
3. T_min ≥ 573.15 K (a small undershoot at the inlet corner is a P1 artefact
   on coarse meshes; coarse trial: 567.6 K).

## History

Coarse trial (straight, clscale 4, 70 561 tets, 4 ranks, Qv): converged
(RelU 8e-8 at 12 000 iterations); mass flow 0.0499–0.0500 kg/s at
x = 0, 0.05, 0.5, 0.95, 1 m; outlet T_b 625.91 K (balance 625.88 K); solid
T_max 762 K (FEM 799.7 K; mesh far too coarse, 3 elements across the channel).
Four solver faults were found and fixed on the way (commit message lists them).
