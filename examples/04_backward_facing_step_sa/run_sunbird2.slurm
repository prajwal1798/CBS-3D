#!/bin/bash -l
# ================================
# FILE      : run_sunbird2.slurm
# PURPOSE   : EXAMPLE 4 ON SUNBIRD2: SA STEP, Re = 3025, ON THREE MESHES
#             (GMSH -clscale 1.75, 1.25, 1.0), ONE ARRAY TASK PER RUN, 128 MPI
#             RANKS EACH. EVERY TASK RUNS THE FULL WORKFLOW.
#
# USAGE     : cd $CBS3D_SCRATCH && mkdir -p bfs_sa && cd bfs_sa
#             sbatch --account=YOUR_PROJECT $CBS3D_CODE/examples/04_backward_facing_step_sa/run_sunbird2.slurm
#             (ONE TASK ONLY, E.G. THE COARSE MESH: sbatch --array=0 ...)
#
#             TASK      0     1     2
#             clscale   1.75  1.25  1.0
#
# OUTPUT    : $SLURM_SUBMIT_DIR/re<RE>_h<N>/  (MESH, CASE, RUN, FIGURES, CSV)
# NEEDS     : $HOME/cbs3d_env.sh (SEE THE SUNBIRD2 INSTALLATION GUIDE)
# ================================
#SBATCH --job-name=cbs3d_bfs_sa
#SBATCH --partition=compute
#SBATCH --array=0-2
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem-per-cpu=2G
#SBATCH --time=24:00:00
#SBATCH --output=cbs3d_bfs_sa_%A_%a.out

set -euo pipefail

# A CBS3D_CODE GIVEN AT SUBMISSION (sbatch --export=ALL,CBS3D_CODE=...) WINS
# OVER THE ONE IN cbs3d_env.sh; THE MPI PROGRAM IS TAKEN FROM THAT CODE FOLDER.
CODE_AT_SUBMIT="${CBS3D_CODE:-}"
source "$HOME/cbs3d_env.sh"
if [ -n "$CODE_AT_SUBMIT" ]; then
    export CBS3D_CODE="$CODE_AT_SUBMIT"
    export CBS3D_MPI_EXE="$CBS3D_CODE/build/mpi-release/cbs3d_parallel"
fi

SCALES=(1.75 1.25 1.0)
NAMES=(c175 c125 c100)

K="$SLURM_ARRAY_TASK_ID"
export CBS3D_ROOT="$CBS3D_CODE"
export OMP_NUM_THREADS=1

bash "$CBS3D_CODE/examples/04_backward_facing_step_sa/run_example.sh" \
    "${SCALES[$K]}" "$SLURM_NTASKS" "$SLURM_SUBMIT_DIR/${NAMES[$K]}"
