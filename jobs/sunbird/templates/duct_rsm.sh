#!/bin/bash
# ================================
# FILE      : duct_rsm.sh
# PURPOSE   : TURBULENT HEATED SQUARE-DUCT BENCHMARK OF THE SSG/LRR-OMEGA
#             MODEL WITH THE CHT WALL FUNCTION AT WCLL WATER CONDITIONS
#             (cases/turbulent_duct_cht), ONE SUB-COMMAND PER STEP (LOGIN
#             NODE; HEAVY WORK GOES TO SLURM):
#
#   setup MESH [--force]  MESH = M1 | M2 | M3 (WALL SIZE lcW = 0.6 / 0.3 /
#                       0.15 mm; ~1.1 / 2.8 / 10 M TETS; FIRST-NODE y+ AT
#                       Re 1.38e5 ~ 410 / 265 / 135). MESHES AND CONVERTS THE
#                       CASE (ONE JOB) INTO $DUCT_DIR/MESH AND BUILDS ITS
#                       PARTITION SETS (LADDER_M1/M2/M3)
#   smoke MESH RE       300 ITERATIONS ON THE SMALLEST SET (30 MIN LIMIT).
#                       RE = R138 (U_b 1.65 m/s, Re 1.38e5) | R30 (Re 3e4)
#   run MESH RE [OPTS]  STEADY FLOW + ENERGY (LTS) TO CONVERGENCE. OPTS ARE
#                       submit_auto.sh OPTIONS: --time T --max N --sets N --dry-run
#   energy RUN_DIR      IMPLICIT STEADY ENERGY ON THE FROZEN FLOW OF RUN_DIR
#                       (THE SOLVER OF blanket.sh pulse-implicit, ONE STEP AT
#                       f = 1): CROSS-CHECK OF Nu AGAINST THE COUPLED RUN
#   analyse RUN_DIR [OPTS]  channel_analysis.py + duct_benchmark.py ON A
#                       COMPUTE NODE -> RUN_DIR/post/duct_* (OPTS: --window A B
#                       --x0 X IN D_h; DEFAULT 25 35 AND 30)
#   collect             f AND Nu OF EVERY ANALYSED RUN AGAINST Re, WITH THE
#                       CORRELATIONS -> $DUCT_DIR/duct_benchmark_*
#   status              YOUR JOBS AND THE LATEST PROGRESS LINE OF EACH RUN
#   scale MESH "P1 P2 ..." [NIT]  STRONG SCALING: CASE R138 FOR NIT [500]
#                       ITERATIONS (NO VTU, NO EARLY STOP) ON EACH P, WHOLE
#                       EXCLUSIVE NODES (submit_mpi.sh ... nodes); MISSING
#                       PARTITION SETS ARE MADE FIRST (ONE JOB EACH)
#   scale-analyse MESH  t PER ITERATION, SPEEDUP, EFFICIENCY AND THE LIMIT OF
#                       EVERY FINISHED scale RUN OF MESH (tools/scaling_study.py)
#                       -> $DUCT_DIR/MESH/scaling.csv AND _time / _efficiency PLOTS
#
# SETTINGS  : ENVIRONMENT VARIABLES (DEFAULTS IN BRACKETS)
#   DUCT_DIR    CASE ROOT            [$CBS3D_SCRATCH/cases/turbulent_duct_cht]
#   LADDER_M1   PARTITION SETS OF M1 ["32 64"]
#   LADDER_M2   PARTITION SETS OF M2 ["64 128"]
#   LADDER_M3   PARTITION SETS OF M3 ["128 256"]
#
# EXAMPLE   : bash $T/duct_rsm.sh setup M2
#             bash $T/duct_rsm.sh smoke M2 R138
#             bash $T/duct_rsm.sh run M2 R138
#             bash $T/duct_rsm.sh analyse <RUN_DIR>
#             bash $T/duct_rsm.sh collect
# ================================

set -euo pipefail
usage() { sed -n '2,46p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
[[ "$#" -ge 1 ]] || usage

source "$HOME/cbs3d_env.sh"
T="$CBS3D_CODE/jobs/sunbird/templates"
SRC="$CBS3D_CODE/cases/turbulent_duct_cht"
ROOT="${DUCT_DIR:-$CBS3D_SCRATCH/cases/turbulent_duct_cht}"
CASE=duct
MATPROP="$SRC/duct_wcll.matprop"

# THE WALL FUNCTION NEEDS THE CHT WALL TREATMENT; ITS KADER CONDUCTIVITY
# CANNOT BE COMBINED WITH THE TEMPERATURE LIMITER (AS blanket.sh W STAGES).
export CBS3D_CHT_WALL_TREATMENT=1
export CBS3D_TEMPERATURE_AFC=0
export CBS3D_LTS_MONOTONE="${CBS3D_LTS_MONOTONE:-1}"

CMD="$1"
shift

# ================================
# HELPERS
# ================================
mesh_lcw() {
    case "$1" in
        M1) echo 0.0006 ;;
        M2) echo 0.0003 ;;
        M3) echo 0.00015 ;;
        *) echo "ERROR: UNKNOWN MESH '$1'; USE M1, M2 OR M3" >&2; exit 1 ;;
    esac
}

mesh_ladder() {
    case "$1" in
        M1) echo "${LADDER_M1:-32 64}" ;;
        M2) echo "${LADDER_M2:-64 128}" ;;
        M3) echo "${LADDER_M3:-128 256}" ;;
    esac
}

re_par() {
    local f="$SRC/duct_$1.par"
    [[ -s "$f" ]] || { echo "ERROR: UNKNOWN CASE '$1' (NO $f); USE R138 OR R30" >&2; exit 1; }
    echo "$f"
}

progress() {
    sed 's/\x1b\[[0-9;]*m//g' "$1" 2>/dev/null | tr '\r' '\n' |
        grep -oE "(it=|Iteration )[0-9]+/[0-9]+.*" | tail -1 | cut -c1-170
}

case "$CMD" in

# ================================
# MESH -> CBS CASE -> PARTITION SETS
# ================================
setup)
    MESH="${1:?USAGE: duct_rsm.sh setup M1|M2|M3 [--force]}"
    LCW="$(mesh_lcw "$MESH")"
    DIR="$ROOT/$MESH"
    if compgen -G "$DIR/partitions_*" > /dev/null || compgen -G "$DIR/run_*" > /dev/null; then
        [[ "${2:-}" == --force ]] || {
            echo "ERROR: $DIR ALREADY HAS PARTITIONS OR RUNS. setup WOULD DELETE THEM; ADD --force." >&2
            exit 1; }
    fi
    # prepare_partitions.sh NEEDS THE FOLDER NOW; THE CONVERSION EMPTIES AND
    # RECREATES IT, SO ITS LOG GOES ONE LEVEL UP (AS blanket.sh setup).
    mkdir -p "$ROOT/geo" "$DIR"
    GEO="$ROOT/geo/duct_$MESH.geo"
    sed "s/lcW = {0.0006, Name \"lcW\"}/lcW = {$LCW, Name \"lcW\"}/" "$SRC/duct_turb.geo" > "$GEO"
    grep -q "lcW = {$LCW," "$GEO" || { echo "ERROR: COULD NOT SET lcW IN $GEO" >&2; exit 1; }
    J=$(cd "$ROOT" && sbatch --parsable \
        --output="$ROOT/cbs3d_case_${MESH}_%j.out" --error="$ROOT/cbs3d_case_${MESH}_%j.err" \
        "$T/build_case.slurm" "$GEO" "$(re_par R138)" "$MATPROP" "$DIR" --name "$CASE" --overwrite)
    echo "CONVERT: JOB $J  $GEO (lcW $LCW m) -> $DIR/serial/$CASE  (LOG $ROOT/cbs3d_case_${MESH}_$J.out)"
    bash "$T/prepare_partitions.sh" "$DIR" "$CASE" $(mesh_ladder "$MESH") --after "$J"
    echo "NEXT   : squeue -u \$USER ; WHEN ALL ARE DONE: bash $T/duct_rsm.sh smoke $MESH R138"
    ;;

# ================================
# SHORT START-UP TEST
# ================================
smoke)
    MESH="${1:?USAGE: duct_rsm.sh smoke MESH RE}"
    RE="${2:?USAGE: duct_rsm.sh smoke MESH RE}"
    mesh_lcw "$MESH" > /dev/null
    DIR="$ROOT/$MESH"
    PAR="$DIR/smoke_${RE}.par"
    awk '/^#/ { print; next }
         want == 1 { $1 = 300; want = 0 }
         want == 2 { $NF = 1000000; $6 = 300; want = 0 }
         /ntime transient_on/ { want = 1 }
         /steady_min_iterations/ { want = 2 }
         { print }' "$(re_par "$RE")" > "$PAR"
    SMALL="$(mesh_ladder "$MESH" | tr ' ' '\n' | sort -n | head -1)"
    bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$SMALL" --time 00:30:00 \
        --par "$PAR" --matprop "$MATPROP"
    echo "CHECK  : bash $T/duct_rsm.sh status   (NO ERROR, clips=.../.../.../0, Tmin ~ 568.1 K)"
    ;;

# ================================
# PRODUCTION RUN
# ================================
run)
    MESH="${1:?USAGE: duct_rsm.sh run MESH RE [OPTS]}"
    RE="${2:?USAGE: duct_rsm.sh run MESH RE [OPTS]}"
    shift 2
    mesh_lcw "$MESH" > /dev/null
    echo "CASE   : $MESH $RE  ($(re_par "$RE"))"
    echo "WALL   : CBS3D_CHT_WALL_TREATMENT=$CBS3D_CHT_WALL_TREATMENT, AFC $CBS3D_TEMPERATURE_AFC, LTS MONOTONE $CBS3D_LTS_MONOTONE"
    bash "$T/submit_auto.sh" "$ROOT/$MESH" "$CASE" --time 24:00:00 "$@" \
        --par "$(re_par "$RE")" --matprop "$MATPROP"
    ;;

# ================================
# IMPLICIT STEADY ENERGY ON THE FROZEN FLOW OF A RUN
# ================================
energy)
    RUN="$(readlink -f "${1:?USAGE: duct_rsm.sh energy RUN_DIR [OPTS]}")"
    shift
    LAST="$(ls -1 "$RUN"/output/"$CASE"/"$CASE"_step_*.pvtu 2>/dev/null | sort | tail -1)"
    [[ -n "$LAST" ]] || { echo "ERROR: NO .pvtu IN $RUN/output/$CASE" >&2; exit 1; }
    ITER="$(basename "$LAST" .pvtu | sed 's/.*_step_0*//')"
    NR=$(ls -d "$RUN"/partitions/rank_* | wc -l)
    PAR="$(ls "$RUN"/partitions/rank_0000/*.par)"
    export CBS3D_RESTART=1 CBS3D_RESTART_FORMAT=legacy_vtu
    export CBS3D_RESTART_ROOT="$RUN/output/$CASE" CBS3D_RESTART_ITERATION="$ITER"
    export CBS3D_RESTART_VELOCITY_ARRAY=velocity
    unset CBS3D_RESTART_AS_INITIAL_CONDITION CBS3D_STEADY_ENERGY CBS3D_HEAT_PULSE_FILE
    export CBS3D_TRANSIENT_ENERGY=1 CBS3D_TRANSIENT_ENERGY_DT=1.0 CBS3D_TRANSIENT_ENERGY_END=1.0
    echo "FLOW   : $LAST (ITERATION $ITER, $NR RANKS), FROZEN"
    echo "ENERGY : IMPLICIT STEADY AT f = 1 (STEP 0 OF THE OUTPUT), PAR $PAR"
    bash "$T/submit_auto.sh" "$(dirname "$RUN")" "$CASE" --sets "$NR" --time 01:00:00 "$@" \
        --par "$PAR" --matprop "$MATPROP"
    echo "THEN   : bash $T/duct_rsm.sh analyse <NEW_RUN_DIR>"
    ;;

# ================================
# BENCHMARK OF ONE RUN
# ================================
analyse)
    RUN="$(readlink -f "${1:?USAGE: duct_rsm.sh analyse RUN_DIR [OPTS]}")"
    shift
    J=$(cd "$RUN" && sbatch --parsable "$T/duct_benchmark.slurm" "$RUN" "$@")
    echo "ANALYSE: JOB $J -> $RUN/post/duct_*  (LOG $RUN/duct_bench_$J.out)"
    ;;

# ================================
# ALL ANALYSED RUNS AGAINST Re
# ================================
collect)
    FILES=() LABELS=()
    for f in $(ls -1 "$ROOT"/M*/run_"$CASE"_*/post/duct_benchmark.csv 2>/dev/null); do
        r="$(dirname "$(dirname "$f")")"
        FILES+=("$f")
        LABELS+=("$(basename "$(dirname "$r")")_$(basename "$r" | sed "s/run_${CASE}_//")")
    done
    [[ "${#FILES[@]}" -gt 0 ]] || { echo "ERROR: NO ANALYSED RUN UNDER $ROOT (RUN analyse FIRST)" >&2; exit 1; }
    python3 "$CBS3D_CODE/tools/duct_benchmark.py" collect "${FILES[@]}" --labels "${LABELS[@]}" \
        --out "$ROOT/duct_benchmark"
    ;;

# ================================
# STRONG SCALING
# ================================
scale)
    MESH="${1:?USAGE: duct_rsm.sh scale MESH \"P1 P2 ...\" [NIT]}"
    PLIST="${2:?USAGE: duct_rsm.sh scale MESH \"P1 P2 ...\" [NIT]}"
    NIT="${3:-500}"
    mesh_lcw "$MESH" > /dev/null
    DIR="$ROOT/$MESH"
    [[ -s "$DIR/serial/$CASE.plt" ]] || { echo "ERROR: NO CASE IN $DIR; RUN setup $MESH FIRST" >&2; exit 1; }
    PAR="$DIR/scaling_R138_${NIT}.par"
    # NIT ITERATIONS, NO EARLY STOP, NO VTU OUTPUT (I/O IS NOT PART OF THE TEST)
    awk -v n="$NIT" '/^#/ { print; next }
         want == 1 { $1 = n; want = 0 }
         want == 2 { $5 = 0; $NF = 1000000; want = 0 }
         /ntime transient_on/ { want = 1 }
         /steady_min_iterations/ { want = 2 }
         { print }' "$(re_par R138)" > "$PAR"
    export CBS3D_PAR="$PAR" CBS3D_MATPROP="$MATPROP"
    unset CBS3D_CHECKPOINT_EVERY
    for P in $PLIST; do
        echo "== P = $P"
        bash "$T/submit_mpi.sh" "$DIR" "$CASE" "$P" nodes 02:00:00
    done
    echo "THEN   : bash $T/duct_rsm.sh scale-analyse $MESH   (WHEN squeue IS EMPTY)"
    ;;

scale-analyse)
    MESH="${1:?USAGE: duct_rsm.sh scale-analyse MESH}"
    DIR="$ROOT/$MESH"
    RUNS=()
    for r in "$DIR"/run_"$CASE"_*; do
        grep -q "master par: .*scaling_R138_" "$r/run_record.txt" 2>/dev/null && RUNS+=("$r")
    done
    [[ "${#RUNS[@]}" -ge 2 ]] || { echo "ERROR: FEWER THAN TWO scale RUNS IN $DIR" >&2; exit 1; }
    python3 "$CBS3D_CODE/tools/scaling_study.py" "${RUNS[@]}" --out "$DIR/scaling" \
        --mesh-summary "$DIR/serial/mesh_summary.json"
    ;;

status)
    squeue -u "$USER" -o "%.10i %.16j %.8T %.10M %.6D %.6C %R" || true
    for r in $(ls -1dt "$ROOT"/M*/run_"${CASE}"_* 2>/dev/null | head -8); do
        echo "$(basename "$(dirname "$r")")/$(basename "$r"): $(progress "$r/solver.out")"
        grep -h "ERROR\|FATAL\|stop reason" "$r/solver.out" "$r/solver.err" 2>/dev/null | head -3 || true
    done
    ;;

*)
    usage
    ;;
esac
