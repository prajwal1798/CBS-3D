# Native FEM HDF5 archive

`CBS3D_H5_OUTPUT=1` replaces the VTU stream with one lossless archive per run,
`output/<case>/fields.h5`: the global mesh once and the active physical state at every output
time, in the solver's own Float64 values and global node order. Native checkpoints, residual
and probe tables are unchanged. The archive is not a checkpoint.

## Build

The MPI solver needs `CBS3D_ENABLE_HDF5=ON` and a serial HDF5 library (no parallel HDF5: MPI
gathers owned nodes and rank-local elements to rank 0, which writes). On Sunbird2
`jobs/sunbird/templates/build_cbs3d.sh` turns it on when `$HDF5_ROOT` (default
`$HOME/software/hdf5`) holds an installation and prints the linked library. Without the option
`CBS3D_H5_OUTPUT=1` stops with an error.

## Schema (version 2)

| Path | Shape | Content |
|---|---|---|
| `/metadata` (attributes) | | schema version, mode, source commit, units, model and wall-treatment flags, Reynolds-stress order, index convention, filters |
| `/mesh/coordinates` | [N,3] | node coordinates [m] |
| `/mesh/tetrahedra` | [E,4] | zero-based node rows |
| `/mesh/material_id` | [E] | 0 fluid, 1 solid, ... |
| `/mesh/boundary_triangles`, `boundary_bc_id`, `boundary_parent_element` | [B,3], [B], [B] | boundary faces, BC ids, one-based parent element |
| `/mesh/global_node_id`, `global_element_id`, `node_domain_kind`, `velocity_bc_type`, `pressure_fixed`, `owner_rank` | | static, once |
| `/mesh/interface_node` | [M] | zero-based rows of the split CHT interface nodes |
| `/frozen/...` | | frozen-flow mode only, once: `velocity` [N,3], `pressure` [N], `reynolds_stress` [N,6], `rsm_omega` [N], `nu_t_e` [E] |
| `/steps/<n>/time`, `power_factor`, `complete` | [1] | physical time [s], plasma-power factor, commit marker |
| `/steps/<n>/temperature` | [N] | K; the solid surface at split interface nodes |
| `/steps/<n>/fluid_temperature` | [M] | K, coolant wall temperature $T_f$ at `/mesh/interface_node` (elsewhere the coolant temperature is `temperature`) |
| `/steps/<n>/velocity`, `pressure` | [N,3], [N] | coupled mode; kinematic gauge pressure $p/\rho$ |
| `/steps/<n>/reynolds_stress`, `rsm_omega` | [N,6], [N] | coupled mode, `turbulence_model 2`; order R11 R22 R33 R12 R13 R23, $R_{ij} = +\overline{u_i'u_j'}$ |
| `/steps/<n>/nu_tilde` | [N] | coupled mode, `turbulence_model 1` only |

Not stored, because they are exact functions of the stored state or inactive: `rsm_k`
($R_{kk}/2$), velocity magnitude, SA arrays when SA is off, SA debug terms, `nu_t`/`mu_t`
nodal diagnostics, wall distance, ghost and ownership arrays per step. Every dataset uses shuffle
+ DEFLATE 1 + Fletcher32 in 65 536-row chunks; the decoded values are the solver's bits.
`CBS3D_H5_VERIFY=1` reads every dataset back after writing and compares bytes.

Modes: **coupled** (`DistributedPost::writeSolution`, every solver output time) and
**frozen_flow** (`CBS3D_TRANSIENT_ENERGY`): the implicit energy transient changes only $T$ and
$T_f$, so the flow state is written once in `/frozen` and each step holds the temperatures.
`<n>` is the global iteration (coupled) or the transient step (frozen flow). A steady
pseudo-time run (`transient_on 0`) stores time 0; `native_xdmf.py` then uses the iteration as
the ParaView time.

## Tools

- `tools/native_xdmf.py fields.h5 --summary` checks every step (complete marker, increasing
  time, shapes, Float64, filters, finite values, mesh indices) and writes `fields.xdmf` beside
  it: per time a `volume` grid (Reynolds stresses as six named scalars), a `boundary` grid and an
  `interface` point grid with `fluid_temperature`. Keep `.h5` and `.xdmf` together; open the
  `.xdmf` in ParaView with the XDMF3 reader. `fluid_temperature_full()` in the same file
  rebuilds the full nodal $T_f$.
- `tools/compare_h5_vtu.py` compares an archive with the VTU of a second run from the same
  state, build and ranks: every Float64 value printed with `%.16g` must equal the VTU token.
  On the 110k-tet duct smoke case (4 ranks) 754 186 coupled-mode values and 377 093
  frozen-flow values matched with no exception.
- `tools/cadence_pilot.py` turns a time-step study of the pulse (probes at every step) into a
  saving-interval report (integration error against the finest step, forcing and response
  time scales, interpolation error of sub-sampled histories).

## Sunbird2 (blanket, frozen-flow pulse)

```bash
bash $T/blanket.sh h5-check <W2_RUN>          # 2 s TWICE: fields.h5 (VERIFIED) AND VTU
bash $T/blanket.sh h5-compare <H5_RUN> <VTU_RUN> <FLOW_ITERATION>
bash $T/blanket.sh pulse-pilot <W2_RUN>       # dt 0.1, 0.05, 0.025; PROBES EVERY STEP
bash $T/blanket.sh pilot-analyse <RUN_dt0.1> <RUN_dt0.05> <RUN_dt0.025>
TE_OUT=1 bash $T/blanket.sh pulse-implicit <W2_RUN>   # PRODUCTION: fields.h5 EVERY STEP
```
