#!/bin/bash
#SBATCH --job-name=channels
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=channels_%j.out
#SBATCH --error=channels_%j.err
# ================================
# FILE      : channel_analysis.slurm
# PURPOSE   : PRESSURE DROP, WALL HEAT FLUX, BULK TEMPERATURE, h AND Nu ALONG
#             EVERY COOLANT CHANNEL (tools/channel_analysis.py) ON A COMPUTE
#             NODE (THE h4 MESH NEEDS SEVERAL GB; NOT ON THE LOGIN NODE).
# USAGE     : sbatch channel_analysis.slurm RUN_DIR T_START T_END [OPTIONS]
#                 TIME MEAN OVER EVERY SNAPSHOT WITH T_START <= t <= T_END (FROM
#                 THE RUN'S .pvd), STEEL STORAGE FROM THE TREND OF T(t)
#             sbatch channel_analysis.slurm RUN_DIR last [OPTIONS]
#                 THE LAST SNAPSHOT ONLY (STEADY RESULT, e.g. 30102, 30040)
#             OPTIONS ARE PASSED TO channel_analysis.py (e.g. --bin 1.0)
# OUTPUT    : RUN_DIR/post/channels_<WINDOW>_*  (CSV, VTU, PNG, PDF)
# ================================
set -euo pipefail
RUN="$(readlink -f "${1:?USAGE: sbatch channel_analysis.slurm RUN_DIR T_START T_END | RUN_DIR last}")"
source "$HOME/cbs3d_env.sh"
PVD="$(ls "$RUN"/output/*/*_distributed.pvd | head -1)"
OUT="$(dirname "$PVD")"
if [[ "${2:?T_START or last}" == last ]]; then
    TAG=last
    shift 2
    FILES="$(cd "$OUT" && ls -1 *_step_*.pvtu | sort | tail -1)"
else
    T0="$2"
    T1="${3:?T_END}"
    TAG="${T0}_${T1}"
    shift 3
    FILES=$(python3 - "$PVD" "$T0" "$T1" <<'EOF'
import re, sys
pvd, t0, t1 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
seen = {}
for t, f in re.findall(r'timestep="([^"]+)"[^>]*file="([^"]+)"', open(pvd).read()):
    if t0 - 1e-9 <= float(t) <= t1 + 1e-9:
        seen[f] = float(t)
print(" ".join(sorted(seen, key=seen.get)))
EOF
)
fi
[[ -n "$FILES" ]] || { echo "ERROR: NO SNAPSHOT SELECTED IN $PVD" >&2; exit 1; }
mkdir -p "$RUN/post"
echo "RUN    : $RUN"
echo "FILES  : $(echo $FILES | wc -w) SNAPSHOT(S): $(echo $FILES | tr ' ' '\n' | head -1) ... $(echo $FILES | tr ' ' '\n' | tail -1)"
cd "$OUT"
python3 "$CBS3D_CODE/tools/channel_analysis.py" $FILES --pvd "$PVD" \
    --dh 0.015 0.010 0.010 0.005 --out "$RUN/post/channels_${TAG}" "$@"
echo "DONE   : $RUN/post/channels_${TAG}_*"
