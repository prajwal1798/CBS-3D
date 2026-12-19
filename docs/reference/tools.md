# Scripts in `tools/`

Every script prints its usage when run without arguments (or with `--help`). All Python scripts
need only NumPy and Matplotlib, except where stated.

## Case preparation

| Script | Purpose |
|---|---|
| `cbs_case.sh` | One command from a `.geo` file to a checked serial case and, with `--parts N`, an MPI partition set. |
| `gmsh_to_cbs.py` | Gmsh mesh → `.plt`, `.bco`, `.material` (needs the `gmsh` Python package). |
| `mesh_summary.py` | Integrity checks and statistics of a case; `RESULT: PASS/FAIL`. |
| `export_rank_local_cbs.py` | Splits a serial case into rank folders with METIS (through Gmsh) or a given partition file. |
| `check_partition.py` | Checks that a partition set is complete and consistent. |

## Monitoring

| Script | Purpose |
|---|---|
| `watch_run.py` | Live terminal monitor of a running MPI job: residuals, time step, stop reason. |
| `plot_residuals_pub.py` | Convergence history of a run, with a plain-language summary of how fast it is still converging. |
| `plot_convergence.py` | Velocity-residual histories of several runs on one plot. |
| `plot_probes.py` | Probe signals from `<case>_probes.csv`. |
| `probe_vtu.py` | Values at probe points read from saved VTU results (for runs without in-solver probes). |

## Post-processing and validation

| Script | Purpose |
|---|---|
| `plot_ldc_centerlines.py`, `ldc_mesh_convergence.py` | Cavity centreline profiles against Ghia et al. (1982); mesh convergence. |
| `bfs_profiles.py`, `bfs_mesh_study.py` | Turbulent backward-facing step against Liu (2006) and Denham et al. (1975). |
| `heat_transfer_coefficient.py` | Wall heat flux, heat-transfer coefficient and Nusselt number on fluid–solid interfaces. |
| `channel_analysis.py` | Pressure drop, bulk temperature, heat-transfer coefficient and Nusselt number along coolant channels. |
| `energy_balance.py` | Mass and energy balance of a steady conjugate run. |
| `solid_energy.py` | Thermal energy stored in the solid, for transient energy budgets. |
| `check_nuclear_slab.py` | Conduction slab with depth-dependent heating against the exact solution. |
| `wcll_nuclear_table.py` | Tabulated nuclear-heating profile (`.par` `material_id table N`) from the published EU-DEMO WCLL outboard radial fits; `--check` tests their continuity. |
| `plot_tmax_history.py` | Maximum-temperature history of a pulsed-heating run. |
| `coherent_structures.py` | Vortex identification and field figures with ParaView's `pvpython`. |
| `analyze_mpi_strong_scaling.py` | Speed-up and parallel efficiency from a set of runs on different rank counts. |

## Plot style

| Script | Purpose |
|---|---|
| `cbs_plotstyle.py` | The common figure style of all CBS3D plots: Arial, black and white, thin lines, open markers, inward ticks on all four sides. Import it in your own scripts. |
| `postproc_layout.py` | Fixed folder layout and file names for post-processing figures. |

## Research-case tools

`digitise_liu2006_bfs.py`, `digitise_fb_paper.py`, `fb_xlsx_reference.py`, `fw_check.py`,
`fw_nusselt.py`, `fw_paper_plots.py` and `fw_wall_law.py` belong to the research cases in `cases/`
(reference-data extraction and first-wall channel analysis).
