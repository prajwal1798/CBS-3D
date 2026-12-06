#!/usr/bin/env python3
# ================================
# FILE      : postproc_layout.py
# PURPOSE   : ONE FIXED FOLDER LAYOUT AND FILE NAME FOR EVERY POST-PROCESSING
#             FIGURE. THE CATALOGUE BELOW IS THE SINGLE SOURCE OF TRUTH: EACH
#             PLOT HAS AN ID (A1, B2, ...), A FOLDER AND A FILE STEM.
#
#             ROOT LAYOUT (ONE ROOT PER CASE):
#               <root>/.postproc_root          MARKER (cbs_plotstyle.save USES IT)
#               <root>/README.md               THE CATALOGUE OF THIS CASE
#               <root>/INDEX.md                ONE ROW PER FIGURE WRITTEN: FILE,
#                                              TIME, SOURCE RUN, COMMAND, COMMIT
#               <root>/<group>/<ID>_<name>.png AND .pdf
#               <root>/data/                   TABLES AND CSV BEHIND THE FIGURES
#
# USAGE     : python3 tools/postproc_layout.py init blanket ROOT
#             python3 tools/postproc_layout.py path blanket ROOT D1
#                 -> PRINTS ROOT/D_engineering/D1_tmax_history (NO EXTENSION)
#             python3 tools/postproc_layout.py list blanket
#             CASES: blanket, bfs, fw
# ================================

from __future__ import print_function

import os
import sys

GROUPS = {
    "A": "A_verification",
    "B": "B_flow",
    "C": "C_heat_transfer",
    "D": "D_engineering",
    "E": "E_pulse_fno",
    "V": "V_validation",
    "F": "F_fb_comparison",
}

CATALOGUE = {
    "blanket": [
        ("A1", "energy_balance", "Energy balance in time: Q_in, Q_out, dE/dt, closure"),
        ("A2", "grid_independence", "Key results on meshes h5 / h4 / h3 with GCI"),
        ("A3", "running_means", "Running means of the probes against the averaging window"),
        ("A4", "residuals", "Residual histories"),
        ("B1", "flow_numbers", "Re, Pr, Dean number, development lengths per channel (table)"),
        ("B2", "pressure_centreline", "Centreline pressure p(s) and pressure drop per channel"),
        ("B3", "velocity_profiles_bends", "u/U_b at 1, 2, 5, 10 D_h after each bend"),
        ("B4", "secondary_flow_sections", "Cross-sections after the bends: secondary flow"),
        ("B5", "wall_shear", "Wall shear stress, separation and reattachment"),
        ("B6", "probe_spectra", "Velocity spectra at the coolant probes, Strouhal number"),
        ("B7", "urms", "Velocity fluctuation (u_rms) maps"),
        ("B8", "vortex_structures", "Q and lambda2 iso-surfaces"),
        ("C1", "wall_bulk_temperature", "Wall and bulk temperature along each channel"),
        ("C2", "nusselt_local", "Local Nu along each channel per wall, against Shah & London"),
        ("C3", "htc_interface", "Heat transfer coefficient on the water-steel interface"),
        ("C4", "channel_heat_share", "Heat carried by each channel"),
        ("C5", "heat_flux_steel", "Heat-flux vectors / heatlines in the steel"),
        ("D1", "tmax_history", "T_max through the pulse, with the heating factor"),
        ("D1b", "tmax_time_constants", "Cooling and reheating time constants of T_max"),
        ("D2", "first_wall_gradient", "Temperature drop across the first wall, |grad T| in the steel"),
        ("D3", "temperature_swing", "Temperature swing per pulse at each probe"),
        ("E1", "probe_histories", "Probe temperatures through the pulse, time constants, T against f(t)"),
        ("E2", "time_constant_map", "Map of the local time constant"),
        ("E3", "pod_spectrum", "POD energy spectrum and leading modes"),
        ("E4", "fourier_spectrum", "Spatial Fourier spectrum of T and u"),
    ],
    "bfs": [
        ("V1", "profiles_liu_denham", "u/U0 at x/h = 0..8: CBS3D, Liu (2006) SA, Denham et al."),
        ("V2", "grid_independence_profiles", "u/U0 at x/h = 0..8 on meshes a, b, c against Denham et al."),
        ("V3", "residual_histories", "Velocity residual against time steps, meshes a, b, c"),
        ("V4", "wall_law", "u+ against y+ at attached stations"),
        ("V5", "reattachment_gci", "Reattachment length against mesh size, GCI"),
    ],
    # FIRST WALL AGAINST THE FLUX-BALANCE PAPER: IDs = PAPER FIGURE NUMBERS
    "fw": [
        ("F08a", "top_surface_planes_noqv", "Eurofer top surface (z = 21 mm) across y at x = 0 and 1 m, no Qv (paper Fig. 8a)"),
        ("F08b", "top_surface_planes_qv", "Same with volumetric heating (paper Fig. 8b)"),
        ("F09a", "interface_planes_noqv", "Eurofer at z = 18 mm across y at x = 0 and 1 m, no Qv (paper Fig. 9a)"),
        ("F09b", "interface_planes_qv", "Same with volumetric heating (paper Fig. 9b)"),
        ("F10", "top_edge_along_x", "Eurofer top edge (y = 0, z = 21 mm) along x (paper Fig. 10)"),
        ("F11", "helium_bulk_along_x", "Helium bulk temperature along x (paper Fig. 11)"),
        ("F12", "inlet_plane_contour", "Eurofer temperature at the inlet plane x = 0, with Qv (paper Fig. 12)"),
        ("F13", "nusselt_along_x", "Perimeter-mean Nu(x) and h(x) against the constant Gnielinski h of FB/FEM"),
        ("F14", "h_around_perimeter", "Local h around the channel perimeter at x = 0.8 m (steel-side flux)"),
    ],
}


def entry(case, pid):
    for i, name, title in CATALOGUE[case]:
        if i == pid:
            return i, name, title
    raise SystemExit("NO PLOT %s IN CASE %s (python3 tools/postproc_layout.py list %s)" % (pid, case, case))


def path(case, root, pid):
    i, name, _title = entry(case, pid)
    folder = os.path.join(root, GROUPS[i[0]])
    os.makedirs(folder, exist_ok=True)
    return os.path.join(folder, "%s_%s" % (i, name))


def init(case, root):
    os.makedirs(os.path.join(root, "data"), exist_ok=True)
    groups = sorted(set(i[0] for i, _n, _t in CATALOGUE[case]))
    for g in groups:
        os.makedirs(os.path.join(root, GROUPS[g]), exist_ok=True)
    open(os.path.join(root, ".postproc_root"), "w").write(case + "\n")
    with open(os.path.join(root, "README.md"), "w") as f:
        f.write("# Post-processing: %s\n\n" % case)
        f.write("Every figure is `<group>/<ID>_<name>.png` and `.pdf`; tables and CSV are in `data/`.\n")
        f.write("`INDEX.md` lists each figure written, with its source run, command and code commit.\n\n")
        f.write("| ID | File | Content |\n|---|---|---|\n")
        for i, name, title in CATALOGUE[case]:
            f.write("| %s | `%s/%s_%s` | %s |\n" % (i, GROUPS[i[0]], i, name, title))
    index = os.path.join(root, "INDEX.md")
    if not os.path.exists(index):
        with open(index, "w") as f:
            f.write("| Figure | Written | Source | Command | Commit |\n|---|---|---|---|---|\n")
    print("READY  : %s (%s)" % (root, ", ".join(GROUPS[g] for g in groups) + ", data"))


def main():
    a = sys.argv[1:]
    if len(a) >= 3 and a[0] == "init":
        init(a[1], os.path.abspath(a[2]))
    elif len(a) >= 4 and a[0] == "path":
        print(path(a[1], os.path.abspath(a[2]), a[3]))
    elif len(a) >= 2 and a[0] == "list":
        for i, name, title in CATALOGUE[a[1]]:
            print("%-4s %-20s %s_%s   %s" % (i, GROUPS[i[0]], i, name, title))
    else:
        print(__doc__ if __doc__ else "", end="")
        sys.exit("USAGE: postproc_layout.py init|path|list CASE [ROOT] [ID]")


if __name__ == "__main__":
    main()
