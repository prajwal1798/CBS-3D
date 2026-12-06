#!/usr/bin/env bash
# ================================
# FILE      : run_validation_campaign.sh
# PURPOSE   : RUN THE FOUR CBS3D VALIDATION EXAMPLES ONE AFTER ANOTHER ON ONE
#             WORKSTATION, THEN PACK ALL RESULTS (CSV, FIGURES, LOGS) INTO ONE
#             ARCHIVE. A CASE THAT HAS FINISHED IS SKIPPED, SO AN INTERRUPTED
#             CAMPAIGN CONTINUES WHERE IT STOPPED WHEN STARTED AGAIN.
#
# USAGE     : bash run_validation_campaign.sh LEVEL CAMPAIGN_DIR [NP]
#               LEVEL         coarse  (ALL EXAMPLES, COARSE MESHES)
#                             medium  (coarse + MEDIUM MESHES)
#               CAMPAIGN_DIR  FOLDER FOR ALL RUNS (CREATED IF NEEDED)
#               NP            MPI RANKS (DEFAULT: NUMBER OF PHYSICAL CORES)
#
#             IN THE BACKGROUND, SURVIVING LOG-OUT:
#               nohup bash run_validation_campaign.sh medium ~/PhD/CBS3D/runs/validation \
#                     > ~/PhD/CBS3D/runs/validation.log 2>&1 &
#             PROGRESS:  tail -f ~/PhD/CBS3D/runs/validation.log
#
# NEEDS     : THE CBS3D ENVIRONMENT (CBS3D_ROOT, CBS3D_SERIAL_EXE, CBS3D_MPI_EXE)
# OUTPUT    : CAMPAIGN_DIR/<case>/ ... AND CAMPAIGN_DIR/cbs3d_validation_results.tgz
# ================================

set -uo pipefail

if [ "$#" -lt 2 ]; then
    sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

LEVEL="$1"
CAMPAIGN="$2"
HERE="$(cd "$(dirname "$0")" && pwd)"
PHYSICAL=$(lscpu -p=core 2>/dev/null | grep -v '^#' | sort -u | wc -l)
NP="${3:-${PHYSICAL:-2}}"
export OMP_NUM_THREADS=1
mkdir -p "$CAMPAIGN"

# ================================
# CASE LIST: NAME | SCRIPT | ARGUMENTS BEFORE NP AND WORK_DIR
# ================================
CASES=(
    "ldc_re100_h40|01_lid_driven_cavity|100 0.025"
    "ldc_re400_h40|01_lid_driven_cavity|400 0.025"
    "ldc_re1000_h40|01_lid_driven_cavity|1000 0.025"
    "cyl_re20_D20|02_cylinder_re100|20 0.005"
    "bfs_re800_H20|03_backward_facing_step_laminar|800 0.05"
    "cyl_re100_D20|02_cylinder_re100|100 0.005"
    "bfs_sa_c175|04_backward_facing_step_sa|1.75"
)
if [ "$LEVEL" = "medium" ]; then
    CASES+=(
        "ldc_re100_h80|01_lid_driven_cavity|100 0.0125"
        "ldc_re400_h80|01_lid_driven_cavity|400 0.0125"
        "ldc_re1000_h80|01_lid_driven_cavity|1000 0.0125"
        "cyl_re20_D40|02_cylinder_re100|20 0.0025"
        "bfs_re800_H40|03_backward_facing_step_laminar|800 0.025"
        "cyl_re100_D40|02_cylinder_re100|100 0.0025"
    )
elif [ "$LEVEL" != "coarse" ]; then
    echo "LEVEL MUST BE coarse OR medium"
    exit 1
fi

echo "CBS3D VALIDATION CAMPAIGN: $LEVEL, ${#CASES[@]} CASES, $NP MPI RANKS, $(date)"

# ================================
# RUN EVERY CASE (SKIP THOSE WITH A done MARKER)
# ================================
for entry in "${CASES[@]}"; do
    IFS='|' read -r NAME EXAMPLE ARGS <<< "$entry"
    WORK="$CAMPAIGN/$NAME"
    if [ -f "$WORK/done" ]; then
        echo "SKIP  $NAME (FINISHED BEFORE)"
        continue
    fi
    rm -rf "$WORK"
    START=$(date +%s)
    echo "START $NAME  $(date '+%d %b %H:%M')"
    # shellcheck disable=SC2086
    if bash "$HERE/$EXAMPLE/run_example.sh" $ARGS "$NP" "$WORK" > "$CAMPAIGN/$NAME.log" 2>&1; then
        touch "$WORK/done"
        echo "DONE  $NAME  $(( ($(date +%s) - START) / 60 )) min"
    else
        echo "FAIL  $NAME  (SEE $CAMPAIGN/$NAME.log)"
    fi
done

# ================================
# PACK THE RESULTS (NO MESHES, NO VTU FIELDS: CSV, FIGURES, LOGS, FORCES)
# ================================
cd "$CAMPAIGN"
find . -maxdepth 2 \( -name '*.csv' -o -name '*.png' -o -name '*.pdf' -o -name 'gmsh.log' \) > pack.list
find . -maxdepth 1 -name '*.log' >> pack.list
find . -path '*/run*/run.log' >> pack.list
find . -path '*/serial/run.log' >> pack.list
find . -name '*_forces.csv' -path '*/output/*' >> pack.list
tar czf cbs3d_validation_results.tgz -T pack.list
echo "RESULTS: $CAMPAIGN/cbs3d_validation_results.tgz  $(date)"
