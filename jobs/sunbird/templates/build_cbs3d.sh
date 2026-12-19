#!/bin/bash
# ================================
# FILE      : build_cbs3d.sh
# PURPOSE   : BUILD THE TWO PRODUCTION SOLVERS WITH THE TOOLCHAIN IN
#             $HOME/cbs3d_env.sh:
#               build/serial-petsc-release/cbs3d_serial   (OpenMP + PETSc)
#               build/mpi-release/cbs3d_parallel          (MPI + PETSc)
#
# USAGE     : bash $CBS3D_CODE/jobs/sunbird/templates/build_cbs3d.sh [JOBS]
#             ABOUT 5 MINUTES WITH 8 JOBS; FINE ON THE LOGIN NODE.
#             REBUILD AFTER EVERY git pull.
#             NATIVE HDF5 ARCHIVE (CBS3D_H5_OUTPUT): THE MPI SOLVER IS BUILT
#             WITH CBS3D_ENABLE_HDF5=ON WHEN $HDF5_ROOT (DEFAULT
#             $HOME/software/hdf5) HOLDS AN HDF5 INSTALLATION; CBS3D_HDF5=0
#             FORCES IT OFF.
# ================================

set -euo pipefail
source "$HOME/cbs3d_env.sh"
JOBS="${1:-8}"

cd "$CBS3D_CODE"
# THE PETSc PRESETS MUST USE THE SAME MPI WRAPPERS THAT BUILT PETSc.
export CC=mpicc CXX=mpicxx

HDF5_ROOT="${HDF5_ROOT:-$HOME/software/hdf5}"
H5_FLAG="-DCBS3D_ENABLE_HDF5=OFF"
if [[ "${CBS3D_HDF5:-1}" != 0 && -f "$HDF5_ROOT/include/hdf5.h" ]]; then
    export HDF5_ROOT
    export LD_LIBRARY_PATH="$HDF5_ROOT/lib:$HDF5_ROOT/lib64:${LD_LIBRARY_PATH:-}"
    H5_FLAG="-DCBS3D_ENABLE_HDF5=ON"
fi
echo "HDF5   : $H5_FLAG (HDF5_ROOT $HDF5_ROOT)"

for p in serial-petsc-release mpi-release; do
    EXTRA=""
    [[ "$p" == mpi-release ]] && EXTRA="$H5_FLAG"
    if cmake --preset "$p" $EXTRA > "build_$p.log" 2>&1 &&
       cmake --build "build/$p" --parallel "$JOBS" >> "build_$p.log" 2>&1; then
        echo "OK   $p"
    else
        echo "FAIL $p (SEE $CBS3D_CODE/build_$p.log)"
        tail -30 "build_$p.log"
        exit 1
    fi
done

ls -lh "$CBS3D_SERIAL_EXE" "$CBS3D_MPI_EXE"
ldd "$CBS3D_MPI_EXE" | grep -E "petsc|libmpi|HYPRE|hdf5" || true
grep -h "native HDF5 archive" "build_mpi-release.log" || true
echo "git commit: $(git rev-parse --short HEAD) ($(git rev-parse --abbrev-ref HEAD))"
