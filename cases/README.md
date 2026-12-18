# Research cases

Cases used to develop and verify CBS3D beyond the four benchmark [examples](../examples). Each folder
holds the Gmsh geometry, the `.par` and `.matprop` files and a `README.md` with the set-up, the run
commands and the results obtained so far. Meshes and results are not tracked; make them with
`tools/cbs_case.sh`.

| Folder | Purpose |
|---|---|
| `box` | Unit cube, about 1 000 tetrahedra: tests the whole chain (Gmsh, conversion, mesh check, serial, PETSc and MPI runs) in seconds |
| `lid_driven_cavity` | 3D cavity with side walls (`ldc3d`) and the 2D-equivalent slab (`ldc_slab2d`) |
| `nuclear_heating_slab` | Conduction bar with wall flux and depth-dependent volumetric heating against the exact 1D solution (`tools/check_nuclear_slab.py`) |
| `square_duct_htc` | Laminar heated duct with a conducting wall: heat-transfer coefficient and Nusselt number against the laminar textbook value |
| `cht_uchannel_check` | Small conjugate case (steel block, one U-channel, mass-flow inlet, wall flux, nuclear heating) that runs in minutes; energy balance with `tools/energy_balance.py` |
| `square_duct_rsm` | Smoke test of the SSG/LRR-omega Reynolds-stress model (wall-resolved, y+ about 0.8) |
| `turbulent_duct_cht` | Turbulent heated square duct at WCLL water conditions with the SSG/LRR-omega model and the CHT wall function: friction factor, Nusselt number, log law and secondary flow against textbook correlations (SUNBIRD2 driver `duct_rsm.sh`) |
| `blanket_slice` | Fusion blanket slice: tapered plate with first wall and four nested U-channels, steady and pulsed heating |
| `first_wall_fb` | Turbulent helium conjugate heat transfer in first-wall channels with the Spalart–Allmaras and thermal wall models, against a flux-balance model and an FEM reference |

> **Note.** The reference data in `first_wall_fb/reference/` come from a colleague's unpublished
> work. Do not publish them, or results compared with them, without the authors' permission.

Quick check of the chain on the box case:

```bash
bash tools/cbs_case.sh cases/box/box.geo cases/box/box.par cases/box/box.matprop /tmp/box --parts 2
cd /tmp/box/serial && $CBS3D_SERIAL_EXE box
```
