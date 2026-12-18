#!/bin/bash
#SBATCH --job-name=duct_bench
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=duct_bench_%j.out
#SBATCH --error=duct_bench_%j.err
# ================================
# FILE      : duct_benchmark.slurm
# PURPOSE   : TURBULENT DUCT BENCHMARK OF ONE STEADY RUN ON A COMPUTE NODE:
#               1. tools/channel_analysis.py ON THE LAST SNAPSHOT (WALL FLUX,
#                  T_b, T_w, PRESSURE PER BIN OF 1 D_h)
#               2. tools/duct_benchmark.py (f, Nu, u+, STRESSES, SECONDARY FLOW
#                  AGAINST PETUKHOV, GNIELINSKI, DITTUS-BOELTER, LOG LAW)
# USAGE     : sbatch duct_benchmark.slurm RUN_DIR [duct_benchmark.py OPTIONS]
#                 e.g. --window 25 35 --x0 30 (IN D_h)
# OUTPUT    : RUN_DIR/post/duct_*  (CSV, VTU, PNG, PDF)
# ================================
set -euo pipefail
RUN="$(readlink -f "${1:?USAGE: sbatch duct_benchmark.slurm RUN_DIR [OPTIONS]}")"
shift
source "$HOME/cbs3d_env.sh"
LAST="$(ls -1 "$RUN"/output/*/*_step_*.pvtu | sort | tail -1)"
[[ -n "$LAST" ]] || { echo "ERROR: NO .pvtu IN $RUN/output" >&2; exit 1; }
mkdir -p "$RUN/post"
echo "RUN    : $RUN"
echo "RESULT : $LAST"
cd "$(dirname "$LAST")"
python3 "$CBS3D_CODE/tools/channel_analysis.py" "$LAST" --dh 0.010 --bin 1.0 \
    --out "$RUN/post/duct" --no-plots
python3 "$CBS3D_CODE/tools/duct_benchmark.py" "$LAST" \
    --stations "$RUN/post/duct_stations.csv" --out "$RUN/post/duct" "$@"
echo "DONE   : $RUN/post/duct_*"
