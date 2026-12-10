# Native FEM HDF5 archive

Opt-in implementation for the laminar blanket pulse; existing ASCII VTU
and native restarts stay unchanged unless CBS3D_H5_OUTPUT=1.
The archive replaces the VTU stream, using the existing output triggers.
It stores raw solver Float64 T, u, v, w and kinematic pressure, including solid
nodes; old VTU masks solid-only velocity and pressure and sanitises nonfinite
values. This archive does not store optional turbulence/averaging diagnostics
or wall-function fluid-side temperatures. It is not a solver checkpoint.

MPI collects owned nodes and rank-local cells to rank zero; rank zero verifies
global counts and contiguous unique IDs, writes the mesh once, and writes
one HDF5 group per output time. HDF5 shuffle + DEFLATE level 1 + Fletcher32
are applied to every nonempty dataset. Connectivity is zero-based; global IDs
and boundary parent IDs are one-based. Snapshot groups contain real physical
time and a completion marker. Do not read the file during an active write.
The root collection, compression and filesystem throughput must be benchmarked
before production; this is not collective parallel HDF5.

## Sunbird2

```bash
source "$HOME/cbs3d_env.sh"
cd "$CBS3D_CODE"
module avail HDF5 2>&1
command -v h5c++ || true
# Load an HDF5 development module matching the current compiler/MPI if needed.
cmake --preset mpi-release -DCBS3D_ENABLE_HDF5=ON
cmake --build build/mpi-release --parallel 8
ldd "$CBS3D_MPI_EXE" | grep -i hdf
bash jobs/sunbird/templates/h5_smoke.sh 832
```

The smoke test starts from the free-stream state, not the original converged
initial condition. It runs 0.3 s and verifies each written dataset by
reading it back and comparing its bytes. No production pulse is submitted.
The 0.1 s interval is a threshold, not a change to solver time step; actual
times are recorded and can differ by up to one solver step.

After job completion (replace JOB with actual job ID):

```bash
python3 "$CBS3D_CODE/tools/native_xdmf.py" \
  "$CASE_DIR/run_blanket_JOB/output/blanket/fields.h5"
```

Requires Python h5py and numpy. Transfer fields.h5 and fields.xdmf together.
Open fields.xdmf in ParaView. XDMF presents volume and boundary grids; select
the volume block before material thresholding. Production acceptance requires
successful compile, smoke round-trip, ParaView inspection, measured I/O and
an agreed fresh steady initialisation procedure. The original simulation's
initial state is not reproduced by a uniform free-stream start. The archive
is not a replacement for CBS3D native checkpoint files; continuation segments
use separate archives.

For GINO, read /steps/<iteration>/temperature (N,), velocity (N,3), pressure
(N,) in global-ID order and /mesh/coordinates (N,3), /mesh/tetrahedra (E,4).
The complete marker must exist; use actual /steps/<iteration>/time.
