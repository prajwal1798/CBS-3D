#!/bin/bash -l
# ================================
# FILE      : run_sunbird2.slurm
# PURPOSE   : EXAMPLE 1 ON SUNBIRD2: Re = 100, 400, 1000 ON THREE MESHES
#             (h = 1/40, 1/80, 1/160), ONE ARRAY TASK PER RUN, 32 MPI RANKS
#             EACH. EVERY TASK RUNS THE FULL WORKFLOW (run_example.sh).
#
# USAGE     : cd $CBS3D_SCRATCH && mkdir -p ldc && cd ldc
#             sbatch --account=YOUR_PROJECT $CBS3D_CODE/examples/01_lid_driven_cavity/run_sunbird2.slurm
#             (ONE TASK ONLY, E.G. Re = 1000 FINE: sbatch --array=8 ...)
#
#             TASK   0    1    2    3    4    5    6    7    8
#             Re     100  100  100  400  400  400  1000 1000 1000
#             h      1/40 1/80 1/160 (REPEATED FOR EACH Re)
#
# OUTPUT    : $SLURM_SUBMIT_DIR/re<RE>_h<N>/  (MESH, CASE, RUN, FIGURES, CSV)
# NEEDS     : $HOME/cbs3d_env.sh (SEE THE SUNBIRD2 INSTALLATION GUIDE)
# ================================
#SBATCH --job-name=cbs3d_ldc
#SBATCH --partition=compute
#SBATCH --array=0-8
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem-per-cpu=2G
#SBATCH --time=08:00:00
#SBATCH --output=cbs3d_ldc_%A_%a.out

set -euo pipefail

# A CBS3D_CODE GIVEN AT SUBMISSION (sbatch --export=ALL,CBS3D_CODE=...) WINS
# OVER THE ONE IN cbs3d_env.sh; THE MPI PROGRAM IS TAKEN FROM THAT CODE FOLDER.
CODE_AT_SUBMIT="${CBS3D_CODE:-}"
source "$HOME/cbs3d_env.sh"
if [ -n "$CODE_AT_SUBMIT" ]; then
    export CBS3D_CODE="$CODE_AT_SUBMIT"
    export CBS3D_MPI_EXE="$CBS3D_CODE/build/mpi-release/cbs3d_parallel"
fi

RES=(100 100 100 400 400 400 1000 1000 1000)
LCS=(0.025 0.0125 0.00625 0.025 0.0125 0.00625 0.025 0.0125 0.00625)
NAMES=(40 80 160 40 80 160 40 80 160)

K="$SLURM_ARRAY_TASK_ID"
export CBS3D_ROOT="$CBS3D_CODE"
export OMP_NUM_THREADS=1

bash "$CBS3D_CODE/examples/01_lid_driven_cavity/run_example.sh" \
    "${RES[$K]}" "${LCS[$K]}" "$SLURM_NTASKS" \
    "$SLURM_SUBMIT_DIR/re${RES[$K]}_h${NAMES[$K]}"
