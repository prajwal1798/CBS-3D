# CBS3D team release: verified onboarding and publication gates

> **Status (3 December 2026): PRE-RELEASE / NOT YET ACCEPTED.**
> This guide is based on the `claude/blanket` source revision `a72e98d0598e32ef6fde34dff39149140ac7679f`.
> Commands below are documented workflows, **not newly executed verification**.
> Do not publish benchmark results or advertise supported configurations without the recorded acceptance evidence.

## Purpose and boundary

Provide a reproducible release for PhD-group researchers on local Linux towers and Sunbird.
The canonical published branch will be `main`. Existing development branches must be retained until
every unique change has been reviewed, integrated, verified and archived. In particular,
`feat/fully-implicit-be-20261102` has an unmerged draft PR and is **not a validated
production path**.

**Licensing gate:** `README.md` reports an unresolved licence and legacy CBSFlow
redistribution questions. The repository owner/institution must resolve these before
advertising the repository as redistributable open-source software.

## Build requirements

- C++20 compiler (GCC/Clang/MSVC), CMake >= 3.16, Git, Python 3.
- Gmsh executable and the Python `gmsh` module for mesh preprocessing.
- OpenMP for threaded element kernels (optional).
- MPI and a matching MPI-enabled PETSc build for distributed execution.
- HYPRE/BoomerAMG **inside the PETSc installation** when `-pc_type hypre` is selected.
- ParaView for inspection; Python analysis dependencies must be recorded per script.

**ABI rule:** PETSc, MPI and CBS3D must use compatible compiler/MPI toolchains.
Never mix the MPI library used to build PETSc with another MPI launcher.

### Ubuntu local-tower prerequisite example

These package names are typical of Ubuntu/Debian; verify availability and repository versions
for your OS before installing:

```bash
sudo apt update
sudo apt install -y git build-essential cmake ninja-build pkg-config \
  python3 python3-venv python3-pip openmpi-bin libopenmpi-dev \
  libpetsc-real-dev libhypre-dev gmsh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install gmsh
which g++ cmake mpicxx gmsh
python -c 'import gmsh; print(gmsh.__version__)'
```

PETSc may require a distro-specific `PETSC_DIR`/`PETSC_ARCH` layout. Discover it from
the installed packages rather than guessing. Inspect PETSc configuration for HYPRE.
When the system packages are incompatible, build PETSc with the selected MPI/compiler;
record its configure flags, version and commit.

### Source checkout and CPU reference build

```bash
git clone https://github.com/prajwal1798/CBS-3D.git
cd CBS-3D
git rev-parse HEAD
cmake -S . -B build/serial -DCMAKE_BUILD_TYPE=Release \
  -DCBS3D_ENABLE_OPENMP=ON -DCBS3D_ENABLE_MPI=OFF \
  -DCBS3D_ENABLE_PETSC=OFF -DCBS3D_BUILD_TESTS=ON
cmake --build build/serial --parallel 4
ctest --test-dir build/serial --output-on-failure
```

Do not assume the default `main` already contains the development-branch examples below:
those must be merged through a tested release PR first.

### MPI/PETSc build

```bash
export PETSC_DIR=/verified/path/to/petsc
# export PETSC_ARCH=... # only for source-tree PETSc builds
cmake -S . -B build/mpi -DCMAKE_BUILD_TYPE=Release \
  -DCBS3D_ENABLE_OPENMP=OFF -DCBS3D_ENABLE_MPI=ON \
  -DCBS3D_ENABLE_PETSC=ON -DCBS3D_BUILD_TESTS=ON
cmake --build build/mpi --parallel 4
ctest --test-dir build/mpi --output-on-failure
```

Confirm PETSc/HYPRE availability and runtime linker resolution before running cases.
The executable output name is controlled by
`CBS3D_KEEP_LEGACY_EXECUTABLE_NAME`; inspect the actual built target.
A successful compile is not proof of MPI numerical correctness.

## Gmsh -> CBS3D native case files

The development branch includes `tools/cbs_case.sh`, `tools/gmsh_to_cbs.py`,
`tools/export_rank_local_cbs.py` and `tools/dd4d_check_partition.py`.

### One-command case preparation: lid-driven cavity

```bash
# Run from the repository root, on a revision containing these files.
export CBS3D_RUNS="$PWD/run_cases"
mkdir -p "$CBS3D_RUNS"
bash tools/cbs_case.sh \
  cases/lid_driven_cavity/ldc_slab2d.geo \
  cases/lid_driven_cavity/ldc_slab2d.par \
  cases/lid_driven_cavity/ldc_slab2d.matprop \
  "$CBS3D_RUNS/ldc_slab2d" --parts 4
```

The script:
1. runs Gmsh `-3 -format msh2` to produce `.msh`;
2. converts Gmsh physical volume/surface tags to serial `.plt`, `.bco`,
   `.material`, `.par`, `.matprop`;
3. runs the mesh-summary check;
4. optionally partitions into `rank_XXXX` case files and `.mpi` metadata;
5. invokes `dd4d_check_partition.py` on the partition output.

Do not manually fabricate these files. Check that every physical boundary and
material region in `.geo` maps to the intended numerical BC in `.bco`.

The workflow requires the chosen Python environment to import `gmsh`,
and uses the Gmsh executable for mesh generation and partitioning.

### Existing example: SA backward-facing step

```bash
bash tools/cbs_case.sh \
  cases/backward_facing_step/bfs3d_liu.geo \
  cases/backward_facing_step/bfs3d_liu.par \
  cases/backward_facing_step/bfs3d_liu.matprop \
  "$CBS3D_RUNS/bfs3d_liu" --parts 4 --clscale 1.75
```

For the documented Denham inlet-profile case, set
`CBS3D_BFS_INLET_PROFILE` to the **absolute path** of
`cases/backward_facing_step/reference/inlet_denham_station0.txt` before execution.
See the case README for the required inlet check, mesh resolution and reference curves.
The README reports limited 2-rank trials; that is not a completed mesh-independent validation.

### Running the prepared case

The development pipeline prints executable-specific run commands.
For serial, run from `run_cases/<case>/serial` with the case base name.
For MPI, run using the rank-local directory structure and solver invocation
printed by `tools/cbs_case.sh`; check the partition manifest first.

Do not treat a one-rank process with OpenMP threads as distributed MPI validation.

## Required regression and CFD benchmark matrix

| Case | Geometry status in audited development tree | Release acceptance |
| --- | --- | --- |
| Lid-driven cavity, Re=100 | Present (`ldc3d`, `ldc_slab2d`) | Centreline u/v versus Ghia for 2D-equivalent slab; true 3D cavity compared separately; mesh and time refinement; 1/2/4 ranks |
| Cylinder cross-flow, Re=100 | **Not found** | Add 3D extruded cylinder, inlet/outlet spanwise BCs, transient shedding; compare Cd, Cl rms, St and wake profiles; refine mesh/time |
| Backward-facing step, laminar | **Not found as a separate case** | Create dedicated laminar model, document Reynolds definition, validate reattachment and velocity profiles |
| Backward-facing step, SA | Present (`bfs3d_liu`) | Denham/Liu inlet and curves; verify near-wall resolution, recirculation, flux and SA convergence; mesh/step sensitivity and MPI parity |

A *2D-equivalent slab* must not be reported as a fully 3D end-wall-confined benchmark.
Likewise, an extruded cylinder with spanwise symmetry does not constitute a
general 3D turbulent-cylinder validation.

**Do not invent benchmark PASS values.** Each accepted comparison must include:
geometry and BCs; mesh counts and metrics; input and reference checksums; physical
parameters; refinement; solver tolerances; residuals; field quantities;
serial–parallel relative norms; plots; hardware and wall times.

## Mandatory publication-quality benchmark validation

A solver run is **not validated** merely because it converges or creates VTU output.
Every released example must contain a reproducible reference-data comparison.

Required files for each benchmark, preferably under `cases/<case>/validation/`:

- `references.md`: complete citation(s), figure/table number, physical geometry,
  Reynolds-number definition, boundary conditions, digitisation provenance,
  data licence, and documented deviations from the source study;
- `reference_data/`: permitted machine-readable data and digitisation method,
  together with checksums. Do not redistribute copyrighted figures without permission;
- `mesh_study.csv`, `timestep_study.csv`: mesh and time-step refinement, with
  solver tolerances and dimensional/scaling assumptions;
- `compute_metrics.py` and `plot_validation.py`: reproducible extraction,
  interpolation, reference comparisons and figures;
- `metrics.json`: RMSE, relative L2, maximum deviation and benchmark-specific
  physical observables (as appropriate);
- `figures/`: publication-quality overlays with labels/units and source attribution;
- `run_manifest.json`: Git commit, input hashes, rank count, compiler, PETSc,
  MPI, machine, solver options and output dataset locations.

Benchmark reference priorities and *scope restrictions*:

1. **Lid-driven cavity:** Ghia et al. (1982) is a *2D* comparison suitable for
   the documented spanwise-symmetric `ldc_slab2d`; it does not independently
   validate a fully three-dimensional closed cavity. Find a suitable 3D study
   for `ldc3d` and document the exact dimensions/BCs.
2. **Cylinder at Re=100:** add reference data for lift/drag, Strouhal number,
   wake recirculation and velocity profiles. Choose a reference with the **same
   dimensionality and spanwise boundary treatment**; otherwise report the
   limitation explicitly. Do not attribute this validation to Liu/Nithiarasu
   without verifying a matching published study.
3. **Laminar backward-facing step:** select a matched reference study with
   defined expansion ratio, inlet profile, Reynolds definition and
   reattachment measurement. Do not reuse turbulent SA reference profiles
   as a laminar benchmark.
4. **SA backward-facing step:** the existing
   `cases/backward_facing_step/reference/` contains digitised curves
   attributed to Liu/Nithiarasu (2006) and Denham et al.; verify the figure,
   coordinate transformations, usage rights and reference provenance before
   marking it accepted. Measure velocity-profile errors, reattachment length,
   wall quantities and mass-flow conservation.

A benchmark is **PASS** only when predeclared acceptance thresholds are met
and full evidence is attached. Reference data, solver runs and output should
be immutable and associated with one solver commit. Failed cases remain
visible as failures or development work; do not silently omit or retune them.

## Sunbird operation

Existing `docs/hpc/sunbird.md` provides a sanitised module/Slurm example.
The team release must be tested on a real allocation with a live compiler,
MPI, PETSc, HYPRE and Gmsh environment. Avoid fixed private usernames or project IDs.

For every production run archive:
`git rev-parse HEAD`, module list, `mpicxx -show` (or `--showme`),
PETSc configuration, `sha256sum` of inputs and executable, Slurm job ID,
resources, job output, convergence, numerical validation and field files.

## Publication gates

- [ ] Confirm licence/provenance and external redistribution rights.
- [ ] Merge all approved, uniquely required source changes into `main`.
- [ ] Exclude unverified experimental BE changes unless separately validated.
- [ ] Build and run clean-room local Linux installation.
- [ ] Build and run clean-room Windows installation if advertised.
- [ ] Build and run on Sunbird with exact module and toolchain record.
- [ ] Validate all four requested benchmark cases, including serial and MPI.
- [ ] Inspect source quality; remove verified redundant paths only with tests.
- [ ] Verify clean `ctest`, compiler warnings, sanitizers and CI.
- [ ] Validate Gmsh physical tagging, material classification and rank partitions.
- [ ] Attach result plots and machine-readable numerical acceptance reports.
- [ ] Update root README to reflect only accepted capabilities.
- [ ] Publish a versioned, immutable release tag and citation.
- [ ] Only after release acceptance, archive/delete obsolete remote branches.

**No branch deletion, merge or public production claim is authorised by this
document alone.**
