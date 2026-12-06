# Lid-driven cavity: reproducible validation (Re = 100)

**Status: preparation complete; numerical acceptance pending fresh solver runs.**

## Reference and scope

Reference: U. Ghia, K. N. Ghia and C. T. Shin (1982),
*High-Re solutions for incompressible flow using the Navier–Stokes equations and a multigrid method*,
Journal of Computational Physics **48** (1982), 387–411, Tables I and II.

This is a **two-dimensional** comparison. Use
`cases/lid_driven_cavity/ldc_slab2d.geo` with symmetry on the spanwise faces
(`BC 506`). A fully enclosed cube `ldc3d.geo` has 3D no-slip end walls and
must be assessed against an independent fully 3D reference, not directly
against the 2D Ghia centreline curves.

Reynolds definition: `Re=U_lid L/nu=100` with cavity length `L=1` and
prescribed lid velocity magnitude `U_lid=1`. The reference velocity
components and coordinates are nondimensional.

The reference points are encoded in
`tools/plot_ldc_centerlines.py::GHIA[100]`. Verify the transcription against
the published tables before external release. This package does not redistribute
scans or figures from the paper.

## 1. Generate mesh and native serial + MPI inputs

Run from repository root on the development branch (later on released `main`):

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install numpy matplotlib gmsh
export CBS3D_RUNS="$PWD/run_cases"
mkdir -p "$CBS3D_RUNS"
bash tools/cbs_case.sh \
  cases/lid_driven_cavity/ldc_slab2d.geo \
  cases/lid_driven_cavity/ldc_slab2d.par \
  cases/lid_driven_cavity/ldc_slab2d.matprop \
  "$CBS3D_RUNS/ldc_slab2d" --parts 2
```

The script creates `mesh/ldc_slab2d.msh`,
`serial/ldc_slab2d.{plt,bco,par,material,matprop}`, and
`partitions_2/rank_XXXX/` containing rank-local mesh, material, boundary and
`.mpi` metadata. It also writes a serial mesh summary and partition checks.
Inspect the Gmsh log and mesh-summary JSON.

## 2. Build and run a matching solver

Build a serial/PETSc or MPI/PETSc executable using the compiler- and
PETSc-matched procedures of the installation guide (https://prajwal1798.github.io/CBS-3D/install/). The case `.par`
selects pressure solver 3 (PETSc AMG), so a PETSc-enabled build is required
unless the solver setting is deliberately changed and documented.

**Do not use this as a ready-made successful numerical result.**

For serial, enter the `serial/` output directory and run the built executable
with `ldc_slab2d` as its case argument. Record the exact executable path,
parameters, git commit, MPI rank count and wall time.

For 2-rank MPI, the pipeline prints the rank-local directory layout and
corresponding invocation. Validate `dd4d_check_partition.py` before running.

Required convergence evidence: steady residuals, velocity profile changes
between successive output times, and conservation. `ldc_slab2d.par`
currently uses `Re=100`, `dt=1e-3`, pressure solver 3, steady tolerance
`1e-7`, and periodic VTU output. Existing README reports historical runs,
but they are **not evidence of a new run on this release commit**.

## 3. Generate reference-overlay plots and sampled profile

Pass the final serial `.vtu`, distributed `.pvtu`, or supported result directory.
From repository root:

```bash
python tools/plot_ldc_centerlines.py /absolute/path/to/final_result.pvtu \
  --re 100 --out run_cases/ldc_slab2d/validation/ldc_re100
```

The script writes `ldc_re100_u.pdf`, `ldc_re100_v.pdf`, companion
PNG plots and `ldc_re100_profiles.csv`. The two curves are:

- `u(x=0.5,y,z=z_mid)` against the Ghia vertical-centreline table;
- `v(x,y=0.5,z=z_mid)` against the Ghia horizontal-centreline table.

It samples inside the tetrahedra using the solver's P1 interpolation. A sample
not covered by a tetrahedron is marked NaN and must be rejected, not silently
interpolated across a hole.

## 4. Compute and archive quantitative errors

```bash
python cases/lid_driven_cavity/validation/compute_metrics.py \
  run_cases/ldc_slab2d/validation/ldc_re100_profiles.csv \
  --re 100 --out run_cases/ldc_slab2d/validation/metrics.json
```

For each velocity component, the script interpolates the CBS3D sampled profile
to the **published discrete reference coordinates** and computes

```text
RMSE            = sqrt(sum_k (u_CBS(x_k)-u_ref(x_k))^2 / N)
relative L2     = ||u_CBS(x_k)-u_ref(x_k)||_2 / ||u_ref(x_k)||_2
max absolute    = max_k |u_CBS(x_k)-u_ref(x_k)|
```

The output deliberately reports `COMPARISON_ONLY_NOT_ACCEPTED` and includes
the input file SHA-256. A numerical agreement metric alone is not a verified
high-fidelity result.

## 5. Required refinement and parallel studies

Produce at least three systematically refined in-plane meshes and
repeat at a sufficiently small timestep. The reference geometry sets
`lc=0.0125` and `Lz=2*lc`; if changing `lc`, document whether
spanwise thickness and element layers also change. Prefer a defined
mesh-family strategy over blind changes in `-clscale`.

Perform:

- final velocity-profile agreement against Ghia at all tabulated coordinates;
- mesh convergence of profile RMSE and primary vortex position;
- timestep/pseudo-time independence and steady convergence;
- 1-rank versus 2- and 4-rank parity using global IDs and field norms;
- comparison of the **actual 3D cube** against a separate suitable 3D study.

Do not declare PASS until thresholds are selected **before examining the new
run**, solver/mesh inputs are audited and results are reproducible.

## 6. Regression test of analysis code

```bash
python -m pip install numpy matplotlib
python -m unittest discover -s tests -p 'test_ldc_validation.py' -v
```

Tests check zero offset, known constant error, missing samples, truncated
reference coverage and JSON metadata. They do not solve Navier–Stokes.

## 7. Publication record

For each accepted run, save:
`git_commit.txt`, `modules.txt`, `toolchain.txt`,
`input_sha256.txt`, `mesh_summary.json`, `partition_manifest.json`,
raw residuals, final VTU/PVTU, sampled profiles, metrics JSON and
both vector PDF validation plots.

The existing historical comparisons are described in
`cases/lid_driven_cavity/README.md` and must not be silently relabelled
as results generated from this release candidate.
