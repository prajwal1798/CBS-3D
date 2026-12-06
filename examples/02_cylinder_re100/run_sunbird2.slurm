#!/bin/bash -l
# ================================
# FILE      : run_sunbird2.slurm
# PURPOSE   : EXAMPLE 2 ON SUNBIRD2: Re = 20 AND 100 ON THREE MESHES
#             (h ON THE CYLINDER = D/20, D/40, D/80), ONE ARRAY TASK PER RUN,
#             64 MPI RANKS EACH. EVERY TASK RUNS THE FULL WORKFLOW.
#
# USAGE     : cd $CBS3D_SCRATCH && mkdir -p cyl && cd cyl
#             sbatch --account=YOUR_PROJECT $CBS3D_CODE/examples/02_cylinder_re100/run_sunbird2.slurm
#             (ONE TASK ONLY, E.G. Re = 100 FINE: sbatch --array=5 ...)
#
#             TASK   0     1     2     3     4     5
#             Re     20    20    20    100   100   100
#             h      D/20  D/40  D/80  (REPEATED FOR EACH Re)
#
# OUTPUT    : $SLURM_SUBMIT_DIR/re<RE>_h<N>/  (MESH, CASE, RUN, FIGURES, CSV)
# NEEDS     : $HOME/cbs3d_env.sh (SEE THE SUNBIRD2 INSTALLATION GUIDE)
# ================================
#SBATCH --job-name=cbs3d_cyl
#SBATCH --partition=compute
#SBATCH --array=0-5
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem-per-cpu=2G
#SBATCH --time=24:00:00
#SBATCH --output=cbs3d_cyl_%A_%a.out

set -euo pipefail

# A CBS3D_CODE GIVEN AT SUBMISSION (sbatch --export=ALL,CBS3D_CODE=...) WINS
# OVER THE ONE IN cbs3d_env.sh; THE MPI PROGRAM IS TAKEN FROM THAT CODE FOLDER.
CODE_AT_SUBMIT="${CBS3D_CODE:-}"
source "$HOME/cbs3d_env.sh"
if [ -n "$CODE_AT_SUBMIT" ]; then
    export CBS3D_CODE="$CODE_AT_SUBMIT"
    export CBS3D_MPI_EXE="$CBS3D_CODE/build/mpi-release/cbs3d_parallel"
fi

RES=(20 20 20 100 100 100)
HCS=(0.005 0.0025 0.00125 0.005 0.0025 0.00125)
NAMES=(D20 D40 D80 D20 D40 D80)

K="$SLURM_ARRAY_TASK_ID"
export CBS3D_ROOT="$CBS3D_CODE"
export OMP_NUM_THREADS=1

bash "$CBS3D_CODE/examples/02_cylinder_re100/run_example.sh" \
    "${RES[$K]}" "${HCS[$K]}" "$SLURM_NTASKS" \
    "$SLURM_SUBMIT_DIR/re${RES[$K]}_h${NAMES[$K]}"
