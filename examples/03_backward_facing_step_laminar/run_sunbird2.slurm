#!/bin/bash -l
# ================================
# FILE      : run_sunbird2.slurm
# PURPOSE   : EXAMPLE 3 ON SUNBIRD2: LAMINAR STEP, Re = 800, ON THREE MESHES
#             (h = H/20, H/40, H/80), ONE ARRAY TASK PER RUN, 64 MPI RANKS
#             EACH. EVERY TASK RUNS THE FULL WORKFLOW.
#
# USAGE     : cd $CBS3D_SCRATCH && mkdir -p bfs_lam && cd bfs_lam
#             sbatch --account=YOUR_PROJECT $CBS3D_CODE/examples/03_backward_facing_step_laminar/run_sunbird2.slurm
#             (ONE TASK ONLY, E.G. THE FINE MESH: sbatch --array=2 ...)
#
#             TASK   0     1     2
#             h      H/20  H/40  H/80
#
# OUTPUT    : $SLURM_SUBMIT_DIR/re<RE>_h<N>/  (MESH, CASE, RUN, FIGURES, CSV)
# NEEDS     : $HOME/cbs3d_env.sh (SEE THE SUNBIRD2 INSTALLATION GUIDE)
# ================================
#SBATCH --job-name=cbs3d_bfs
#SBATCH --partition=compute
#SBATCH --array=0-2
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem-per-cpu=2G
#SBATCH --time=24:00:00
#SBATCH --output=cbs3d_bfs_%A_%a.out

set -euo pipefail

# A CBS3D_CODE GIVEN AT SUBMISSION (sbatch --export=ALL,CBS3D_CODE=...) WINS
# OVER THE ONE IN cbs3d_env.sh; THE MPI PROGRAM IS TAKEN FROM THAT CODE FOLDER.
CODE_AT_SUBMIT="${CBS3D_CODE:-}"
source "$HOME/cbs3d_env.sh"
if [ -n "$CODE_AT_SUBMIT" ]; then
    export CBS3D_CODE="$CODE_AT_SUBMIT"
    export CBS3D_MPI_EXE="$CBS3D_CODE/build/mpi-release/cbs3d_parallel"
fi

RES=(800 800 800)
HCS=(0.05 0.025 0.0125)
NAMES=(H20 H40 H80)

K="$SLURM_ARRAY_TASK_ID"
export CBS3D_ROOT="$CBS3D_CODE"
export OMP_NUM_THREADS=1

bash "$CBS3D_CODE/examples/03_backward_facing_step_laminar/run_example.sh" \
    "${RES[$K]}" "${HCS[$K]}" "$SLURM_NTASKS" \
    "$SLURM_SUBMIT_DIR/re${RES[$K]}_h${NAMES[$K]}"
