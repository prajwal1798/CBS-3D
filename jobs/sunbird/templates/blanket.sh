#!/bin/bash
# ================================
# FILE      : blanket.sh
# PURPOSE   : EVERYTHING FOR THE LAMINAR BLANKET-SLICE STUDY ON SUNBIRD2,
#             ONE SUB-COMMAND PER STEP (LOGIN NODE; HEAVY WORK GOES TO SLURM):
#
#   update [FILE ...]   FILE = A GIT BUNDLE (.bundle: ITS BRANCH IS CHECKED OUT
#                       AS claude/blanket) OR PATCH FILES (git am); WITHOUT
#                       ARGUMENTS git pull --ff-only. THEN REBUILD AND RUN
#                       selfcheck.sh
#   setup MSH [--force] CONVERT THE GMSH MESH TO A CBS CASE (ONE JOB) AND
#                       BUILD THE PARTITION LADDER $LADDER (ONE JOB EACH,
#                       STARTED WHEN THE CONVERSION HAS FINISHED)
#   smoke [STAGE]       300 ITERATIONS ON THE SMALLEST SET (30 MIN LIMIT):
#                       START-UP, HEAT INPUT, TIME STEP, NO CRASH
#   run STAGE [OPTS]    STAGE = L0 (FLOW ONLY), L1 (+ WALL FLUX), L2 (+ NUCLEAR
#                       HEATING), L1T (L1 IN PHYSICAL TIME, FOR TIME AVERAGES),
#                       W2 (L2 AT EU-DEMO WCLL WATER CONDITIONS, SSG/LRR-OMEGA
#                       WITH THE CHT WALL FUNCTION; SETS CBS3D_CHT_WALL_TREATMENT=1,
#                       CBS3D_TEMPERATURE_AFC=0 AND USES blanket_wcll.matprop).
#                       PICKS THE LARGEST READY SET THAT FITS THE FREE CORES
#                       (submit_auto.sh). OPTS: --time T --max N --sets N --dry-run
#   energy RUN_DIR [L1|L2]  IMPLICIT STEADY ENERGY (WATER + STEEL, ONE PETSc
#                       SOLVE, SteadyEnergySolver) ON THE LAST FLOW FIELD OF
#                       RUN_DIR (ITS mean_velocity WHEN IT HAS ONE), SAME RANKS
#   pulse-implicit RUN_DIR [OPTS]  WCLL PULSE: IMPLICIT TRANSIENT ENERGY
#                       (TransientEnergySolver) ON THE FROZEN FLOW AND EDDY
#                       VISCOSITY OF THE CONVERGED W2 RUN RUN_DIR (LAST VTU),
#                       SAME RANKS; dt TE_DT [0.1] s TO TE_END [600] s; STARTS
#                       FROM THE IMPLICIT STEADY STATE AT f(0)
#                       H5=1 [DEFAULT]: NATIVE fields.h5 ONLY (T, T_f EVERY TE_OUT
#                       [1] STEPS; FLOW, STRESSES, omega, nu_t ONCE), NO VTU;
#                       H5_VERIFY=1 READS EVERY DATASET BACK; FNO_GRID="nx ny nz"
#                       ADDS THE FLOAT32 GRID SAMPLES (OFF BY DEFAULT)
#   pulse-pilot RUN_DIR   THE PULSE AT dt = PILOT_DTS ["0.1 0.05 0.025"], PROBES
#                       EVERY STEP, NO FIELDS: TIME-STEP AND SAVING-INTERVAL STUDY
#   pilot-analyse RUN.. PILOT REPORT (tools/cadence_pilot.py) INTO $DIR/pilot
#   h5-check RUN_DIR      2 s OF THE PULSE TWICE (fields.h5 VERIFIED, AND VTU)
#   h5-compare H5_RUN VTU_RUN ITER  VALUE-BY-VALUE CHECK OF THE TWO
#   pulse RUN_DIR [OPTS]  TRANSIENT L2 RUN WITH A PLASMA PULSE (STAGE L2P),
#                       STARTING FROM THE LAST VTU OF RUN_DIR (A CONVERGED L2
#                       ENERGY RUN, E.G. run_blanket_30102) AT t = 0, SAME
#                       RANKS. HEATING x f(t) FROM CBS3D_HEAT_PULSE_FILE
#                       [$SRC/pulse_600s.txt]; PROBES CBS3D_PROBE_FILE
#                       [$SRC/blanket_probes.txt] EVERY CBS3D_PROBE_DT [0.01] s;
#                       GRID CBS3D_GRID_DIMS ["176 140 15"] EVERY CBS3D_GRID_DT
#                       [0.1] s; VTU EVERY 5 s; CHECKPOINT EVERY
#                       CBS3D_CHECKPOINT_EVERY [50000] ITERATIONS
#   pulse-resume RUN_DIR [OPTS]  CONTINUE AN INTERRUPTED pulse RUN FROM ITS
#                       NEWEST CHECKPOINT (SAME PULSE, PROBES, GRID)
#   hold RUN_DIR [OPTS]   TRANSIENT L2 RUN AT CONSTANT FULL POWER (NO PULSE)
#                       FROM THE LAST VTU OF RUN_DIR AT t = 0, WITH TIME
#                       AVERAGES (mean_velocity, mean_temperature, u'T') FROM
#                       HOLD_AVERAGE_START [10] s TO HOLD_END [110] s; PROBES
#                       AS pulse; VTU EVERY HOLD_VTU_DT [25] s. THEN
#                       energy ON THIS RUN SOLVES THE STEADY ENERGY ON ITS
#                       mean_velocity, FOR A LIKE-WITH-LIKE COMPARISON
#   hold-resume RUN_DIR [OPTS]  CONTINUE A hold RUN FROM ITS NEWEST CHECKPOINT
#                       (THE AVERAGING WINDOW CONTINUES)
#   check [RUN_DIR]     MASS + ENERGY BALANCE AND RESIDUAL PLOT OF A RUN
#                       (DEFAULT: THE NEWEST RUN)
#   status              YOUR JOBS AND THE LATEST PROGRESS LINE OF EACH RUN
#   watch [RUN_DIR]     LIVE MONITOR (tools/watch_run.py) OF A RUN
#                       (DEFAULT: THE NEWEST RUN)
#
# SETTINGS  : ENVIRONMENT VARIABLES (DEFAULTS IN BRACKETS)
#   BLANKET_DIR   CASE FOLDER          [$CBS3D_SCRATCH/cases/blanket_slice]
#   BLANKET_CASE  CASE NAME            [blanket]
#   LADDER        PARTITION SETS       ["40 80 128 256"]
#   CP_SCALE      DIVIDE THE SOLID c_p BY THIS FACTOR [1]. THE STEADY RESULT
#                 DOES NOT DEPEND ON THE SOLID c_p; A FACTOR > 1 SHORTENS THE
#                 SOLID'S THERMAL TIME CONSTANT (TRANSIENT IS THEN NOT PHYSICAL)
#   CBS3D_LTS_MONOTONE     [1] LOCAL TIME STEPS MAY ONLY DECREASE ON A REFRESH
#                 (OTHERWISE THE 3.2 M-TET RUN REFRESHED EVERY ~2.5 ITERATIONS
#                 AND CYCLED INSTEAD OF CONVERGING)
#   CBS3D_AVERAGE_START_TIME  [OFF] TRANSIENT STAGE L1T: TIME AVERAGES FROM
#                 THIS PHYSICAL TIME [s] (TimeAverage.hpp); check THEN ALSO
#                 BALANCES THE MEAN FIELDS
#   CBS3D_TEMPERATURE_AFC  [1] ALGEBRAIC FLUX CORRECTION OF THE TEMPERATURE
#                 (NO UNDER/OVERSHOOT AT HIGH CELL PECLET NUMBER); 0 = OFF
#
# EXAMPLE   : bash $T/blanket.sh update ~/cbs3d-blanket.bundle
#             bash $T/blanket.sh setup $CBS3D_SCRATCH/meshes/slice_h5.msh
#             bash $T/blanket.sh smoke L1
#             bash $T/blanket.sh run L1 --time 48:00:00
#             bash $T/blanket.sh check
# ================================

set -euo pipefail
usage() { sed -n '2,87p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
[[ "$#" -ge 1 ]] || usage

source "$HOME/cbs3d_env.sh"
T="$CBS3D_CODE/jobs/sunbird/templates"
SRC="$CBS3D_CODE/cases/blanket_slice"
DIR="${BLANKET_DIR:-$CBS3D_SCRATCH/cases/blanket_slice}"
CASE="${BLANKET_CASE:-blanket}"
LADDER="${LADDER:-40 80 128 256}"
CP_SCALE="${CP_SCALE:-1}"
# WATER AT Pr ~ 6 GIVES CELL PECLET NUMBERS OF SEVERAL HUNDRED: WITHOUT THE
# LIMITER THE TEMPERATURE UNDERSHOOTS THE INLET VALUE BY TENS OF KELVIN.
export CBS3D_TEMPERATURE_AFC="${CBS3D_TEMPERATURE_AFC:-1}"
export CBS3D_LTS_MONOTONE="${CBS3D_LTS_MONOTONE:-1}"

CMD="$1"
shift

# ================================
# HELPERS
# ================================
stage_par() {
    local f="$SRC/blanket_$1.par"
    [[ -s "$f" ]] || { echo "ERROR: UNKNOWN STAGE '$1' (NO $f); USE L0, L1, L1T, L2, L2P, W2 OR W2P" >&2; exit 1; }
    echo "$f"
}

# WCLL STAGES (W*): HOT PRESSURISED WATER (blanket_wcll.matprop) AND THE
# SSG/LRR-OMEGA MODEL WITH THE CHT WALL FUNCTION.  THE TEMPERATURE LIMITER
# (ISOTROPIC k_eff) CANNOT BE COMBINED WITH THE KADER WALL TREATMENT AND IS
# SWITCHED OFF; AT Pr ~ 0.9 THE CELL PECLET NUMBER IS SEVEN TIMES SMALLER.
MATPROP_BASE="$SRC/blanket.matprop"
stage_env() {
    if [[ "$1" == W* ]]; then
        export CBS3D_CHT_WALL_TREATMENT=1
        export CBS3D_TEMPERATURE_AFC=0
        MATPROP_BASE="$SRC/blanket_wcll.matprop"
    fi
}

# MATPROP FOR THE RUN: THE CASE COPY, OR ONE WITH EVERY SOLID c_p / CP_SCALE.
run_matprop() {
    if [[ "$CP_SCALE" == 1 ]]; then
        echo "$MATPROP_BASE"
        return
    fi
    local out="$DIR/$(basename "$MATPROP_BASE" .matprop)_cpscale${CP_SCALE}.matprop"
    awk -v s="$CP_SCALE" 'NR == 1 || /^#/ { print; next }
        $3 == "solid" { $5 = $5 / s } { print }' "$MATPROP_BASE" > "$out"
    echo "$out"
}

newest_run() {
    ls -1dt "$DIR"/run_"${CASE}"_* 2>/dev/null | head -1
}

progress() {
    # LAST "it=" PROGRESS LINE OF A solver.out, WITHOUT COLOURS
    sed 's/\x1b\[[0-9;]*m//g' "$1" 2>/dev/null | tr '\r' '\n' |
        grep -oE "(it=|Iteration )[0-9]+/[0-9]+.*" | tail -1 | cut -c1-170
}

case "$CMD" in

# ================================
# UPDATE THE CODE, BUILD, SELF-CHECK
# ================================
update)
    FILES=()
    for f in "$@"; do FILES+=("$(readlink -f "$f")"); done
    set -- "${FILES[@]}"
    cd "$CBS3D_CODE"
    if [[ -n "$(git status --porcelain --untracked-files=no)" ]]; then
        echo "ERROR: $CBS3D_CODE HAS UNCOMMITTED CHANGES; COMMIT OR STASH THEM FIRST" >&2
        git status --short --untracked-files=no
        exit 1
    fi
    if [[ "$#" -eq 1 && "$1" == *.bundle ]]; then
        B="$1"
        git bundle verify "$B" > /dev/null || { echo "ERROR: $B IS NOT A VALID BUNDLE FOR THIS REPOSITORY" >&2; exit 1; }
        HEAD_REF="$(git bundle list-heads "$B" | awk 'NR == 1 { print $2 }')"
        # FETCH INTO A SIDE REF (git REFUSES TO FETCH INTO THE CHECKED-OUT
        # BRANCH), THEN FAST-FORWARD claude/blanket; STOP IF IT HAS DIVERGED
        git fetch "$B" "+$HEAD_REF:refs/remotes/bundle/latest"
        if [[ "$(git rev-parse --abbrev-ref HEAD)" == claude/blanket ]]; then
            git merge --ff-only bundle/latest || {
                echo "ERROR: claude/blanket HAS COMMITS THAT ARE NOT IN $B:" >&2
                git log --oneline bundle/latest..HEAD >&2
                exit 1; }
        else
            git branch -f claude/blanket bundle/latest
            git checkout claude/blanket
        fi
        echo "BRANCH : claude/blanket FROM $B ($HEAD_REF)"
    elif [[ "$#" -gt 0 ]]; then
        for p in "$@"; do
            [[ -s "$p" ]] || { echo "ERROR: NO PATCH FILE $p" >&2; exit 1; }
        done
        git config user.email > /dev/null || {
            echo "ERROR: git NEEDS YOUR IDENTITY TO APPLY PATCHES, ONCE:" >&2
            echo "  git config --global user.name  \"Your Name\"" >&2
            echo "  git config --global user.email \"you@example.com\"" >&2
            exit 1; }
        git am --3way "$@" || {
            echo "ERROR: PATCH DID NOT APPLY. UNDO WITH: git -C $CBS3D_CODE am --abort" >&2
            exit 1; }
    else
        git pull --ff-only
    fi
    git log --oneline -3
    bash "$T/build_cbs3d.sh"
    bash "$T/selfcheck.sh"
    ;;

# ================================
# MESH -> CBS CASE -> PARTITION LADDER
# ================================
setup)
    MSH="$(readlink -f "${1:?USAGE: blanket.sh setup MSH [--force]}")"
    FORCE="${2:-}"
    [[ -s "$MSH" ]] || { echo "ERROR: NO MESH $MSH" >&2; exit 1; }
    if compgen -G "$DIR/partitions_*" > /dev/null || compgen -G "$DIR/run_*" > /dev/null; then
        [[ "$FORCE" == --force ]] || {
            echo "ERROR: $DIR ALREADY HAS PARTITIONS OR RUNS. setup WOULD DELETE THEM." >&2
            echo "       USE ANOTHER BLANKET_DIR, OR ADD --force." >&2
            exit 1; }
    fi
    mkdir -p "$DIR"
    PARENT="$(dirname "$DIR")"
    # THE CONVERSION EMPTIES AND RECREATES $DIR, SO ITS LOG GOES ONE LEVEL UP.
    J=$(cd "$PARENT" && sbatch --parsable \
        --output="$PARENT/cbs3d_case_%j.out" --error="$PARENT/cbs3d_case_%j.err" \
        "$T/build_case.slurm" "$MSH" "$(stage_par L1)" \
        "$SRC/blanket.matprop" "$DIR" --name "$CASE" --overwrite)
    echo "CONVERT: JOB $J  $MSH -> $DIR/serial/$CASE  (LOG $PARENT/cbs3d_case_$J.out)"
    # THE PARTITION JOBS START ONLY AFTER THE CONVERSION HAS SUCCEEDED.
    bash "$T/prepare_partitions.sh" "$DIR" "$CASE" $LADDER --after "$J"
    echo "NEXT   : squeue -u \$USER ; WHEN ALL ARE DONE: bash $T/blanket.sh smoke L1"
    ;;

# ================================
# SHORT START-UP TEST
# ================================
smoke)
    STAGE="${1:-L1}"
    stage_env "$STAGE"
    PAR="$DIR/smoke_${STAGE}.par"
    # 300 ITERATIONS, NO EARLY STOP, ONE FINAL VTU
    awk '/^#/ { print; next }
         want == 1 { $1 = 300; want = 0 }
         want == 2 { $NF = 1000000; $6 = 300; want = 0 }
         /ntime transient_on/ { want = 1 }
         /steady_min_iterations/ { want = 2 }
         { print }' "$(stage_par "$STAGE")" > "$PAR"
    SMALL="$(echo $LADDER | tr ' ' '\n' | sort -n | head -1)"
    bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$SMALL" --time 00:30:00 \
        --par "$PAR" --matprop "$(run_matprop)"
    echo "CHECK  : bash $T/blanket.sh status   (THEN LOOK FOR HEAT_INPUT_TOTAL_W, dt AND NO ERROR)"
    ;;

# ================================
# PRODUCTION RUN
# ================================
run)
    STAGE="${1:?USAGE: blanket.sh run L0|L1|L2|W2 [--time T] [--max N] [--dry-run]}"
    shift
    stage_env "$STAGE"
    PAR="$(stage_par "$STAGE")"
    MAT="$(run_matprop)"
    echo "STAGE  : $STAGE  ($PAR)"
    echo "SOLID  : c_p divided by $CP_SCALE  ($MAT)"
    echo "AFC    : CBS3D_TEMPERATURE_AFC=$CBS3D_TEMPERATURE_AFC   LTS: CBS3D_LTS_MONOTONE=$CBS3D_LTS_MONOTONE"
    echo "AVERAGE: start time ${CBS3D_AVERAGE_START_TIME:-off} s, start iteration ${CBS3D_AVERAGE_START_ITERATION:-off}"
    if [[ "${CBS3D_RESTART:-0}" != 0 ]]; then
        echo "RESTART: ${CBS3D_RESTART_FORMAT:-native} FROM ${CBS3D_RESTART_ROOT:-?} (ITERATION ${CBS3D_RESTART_ITERATION:-from manifest}); AS INITIAL CONDITION: ${CBS3D_RESTART_AS_INITIAL_CONDITION:-0}"
        echo "         THE RUN MUST USE THE SAME RANK COUNT (PASS --sets N)"
    fi
    bash "$T/submit_auto.sh" "$DIR" "$CASE" --time 24:00:00 "$@" --par "$PAR" --matprop "$MAT"
    ;;

# ================================
# IMPLICIT STEADY ENERGY ON THE FLOW OF AN EARLIER RUN
# ================================
energy)
    RUN="$(readlink -f "${1:?USAGE: blanket.sh energy RUN_DIR [L1|L2] [OPTS]}")"
    STAGE="${2:-L1}"
    shift; [[ "$#" -gt 0 ]] && shift
    LAST="$(ls -1 "$RUN"/output/"$CASE"/"$CASE"_step_*.pvtu 2>/dev/null | sort | tail -1)"
    [[ -n "$LAST" ]] || { echo "ERROR: NO .pvtu IN $RUN/output/$CASE" >&2; exit 1; }
    ITER="$(basename "$LAST" .pvtu | sed 's/.*_step_0*//')"
    ARR=velocity
    grep -q 'Name="mean_velocity"' "$LAST" && ARR=mean_velocity
    NR=$(ls -d "$RUN"/partitions/rank_* | wc -l)
    export CBS3D_STEADY_ENERGY=1 CBS3D_RESTART=1 CBS3D_RESTART_FORMAT=legacy_vtu
    export CBS3D_RESTART_ROOT="$RUN/output/$CASE" CBS3D_RESTART_ITERATION="$ITER"
    export CBS3D_RESTART_VELOCITY_ARRAY="$ARR"
    unset CBS3D_AVERAGE_START_TIME CBS3D_AVERAGE_START_ITERATION
    echo "FLOW   : $LAST ($ARR, ITERATION $ITER, $NR RANKS)"
    echo "STAGE  : $STAGE  ($(stage_par "$STAGE")); AFC $CBS3D_TEMPERATURE_AFC"
    bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$NR" --time 01:00:00 "$@" \
        --par "$(stage_par "$STAGE")" --matprop "$(run_matprop)"
    echo "THEN   : bash $T/blanket.sh status ; bash $T/blanket.sh check"
    ;;

# ================================
# TRANSIENT RUN WITH A PLASMA PULSE, FROM A CONVERGED FIELD OR A CHECKPOINT
# ================================
pulse-implicit|pulse-pilot|h5-check)
    RUN="$(readlink -f "${1:?USAGE: blanket.sh $CMD W2_RUN_DIR [OPTS]}")"
    shift
    NR=$(ls -d "$RUN"/partitions/rank_* | wc -l)
    LAST="$(ls -1 "$RUN"/output/"$CASE"/"$CASE"_step_*.pvtu 2>/dev/null | sort | tail -1)"
    [[ -n "$LAST" ]] || { echo "ERROR: NO .pvtu IN $RUN/output/$CASE" >&2; exit 1; }
    ITER="$(basename "$LAST" .pvtu | sed 's/.*_step_0*//')"
    stage_env W2
    export CBS3D_RESTART=1 CBS3D_RESTART_FORMAT=legacy_vtu
    export CBS3D_RESTART_ROOT="$RUN/output/$CASE" CBS3D_RESTART_ITERATION="$ITER"
    export CBS3D_RESTART_VELOCITY_ARRAY=velocity
    unset CBS3D_RESTART_AS_INITIAL_CONDITION CBS3D_STEADY_ENERGY CBS3D_AVERAGE_START_TIME CBS3D_AVERAGE_START_ITERATION
    unset CBS3D_H5_OUTPUT CBS3D_H5_VERIFY CBS3D_GRID_DIMS
    export CBS3D_TRANSIENT_ENERGY=1
    export CBS3D_TRANSIENT_ENERGY_THETA="${TE_THETA:-1}"
    export CBS3D_HEAT_PULSE_FILE="${CBS3D_HEAT_PULSE_FILE:-$SRC/pulse_600s.txt}"
    export CBS3D_PROBE_FILE="${CBS3D_PROBE_FILE:-$SRC/blanket_probes.txt}"
    # THE W2 .par IS A STEADY (transient_on 0) FILE, SO THE SAMPLER COUNTS
    # STEPS: 1 = A PROBE ROW AT EVERY IMPLICIT ENERGY STEP
    export CBS3D_PROBE_EVERY=1 CBS3D_GRID_EVERY="${CBS3D_GRID_EVERY:-10}"
    MAT="$(run_matprop)"
    PARF="$(stage_par W2)"
    echo "FLOW   : $LAST (ITERATION $ITER, $NR RANKS), FROZEN"
    echo "PULSE  : $CBS3D_HEAT_PULSE_FILE"
    case "$CMD" in
    pulse-implicit)
        # PRODUCTION: H5=1 (DEFAULT) -> fields.h5 ONLY (T AND T_f EVERY TE_OUT
        # STEPS, FLOW STATE ONCE); H5=0 -> LEGACY VTU EVERY TE_OUT STEPS
        export CBS3D_TRANSIENT_ENERGY_DT="${TE_DT:-0.1}"
        export CBS3D_TRANSIENT_ENERGY_END="${TE_END:-600}"
        export CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY="${TE_OUT:-1}"
        export CBS3D_PROBE_DT="$CBS3D_TRANSIENT_ENERGY_DT"
        if [[ "${H5:-1}" == 1 ]]; then
            export CBS3D_H5_OUTPUT=1 CBS3D_H5_VERIFY="${H5_VERIFY:-0}"
        fi
        if [[ -n "${FNO_GRID:-}" ]]; then
            export CBS3D_GRID_DIMS="$FNO_GRID" CBS3D_GRID_DT="${CBS3D_GRID_DT:-1.0}"
        fi
        echo "ENERGY : IMPLICIT, dt $CBS3D_TRANSIENT_ENERGY_DT s, theta $CBS3D_TRANSIENT_ENERGY_THETA, TO $CBS3D_TRANSIENT_ENERGY_END s"
        echo "OUTPUT : EVERY $CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY STEPS, $([[ "${H5:-1}" == 1 ]] && echo "fields.h5 (VERIFY ${CBS3D_H5_VERIFY})" || echo VTU); PROBES EVERY STEP"
        bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$NR" --time 24:00:00 "$@" --par "$PARF" --matprop "$MAT"
        echo "THEN   : transient_energy.csv, output/$CASE/fields.h5 AND ${CASE}_probes.csv IN THE RUN FOLDER;"
        echo "         python3 \$CBS3D_CODE/tools/native_xdmf.py <RUN>/output/$CASE/fields.h5 --summary"
        ;;
    pulse-pilot)
        # TIME-STEP STUDY FOR THE SAVING INTERVAL: THE FULL PULSE AT
        # PILOT_DTS ["0.1 0.05 0.025"], PROBES EVERY STEP, NO FIELD OUTPUT
        for dt in ${PILOT_DTS:-0.1 0.05 0.025}; do
            export CBS3D_TRANSIENT_ENERGY_DT="$dt" CBS3D_TRANSIENT_ENERGY_END="${TE_END:-600}"
            export CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY=100000000 CBS3D_PROBE_DT="$dt"
            echo "PILOT  : dt $dt s"
            bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$NR" --time 24:00:00 "$@" --par "$PARF" --matprop "$MAT"
        done
        echo "THEN   : bash $T/blanket.sh pilot-analyse RUN_dt0.1 RUN_dt0.05 RUN_dt0.025"
        ;;
    h5-check)
        # SAME STATE, SAME BUILD, SAME RANKS: 2 s OF THE PULSE WITH fields.h5
        # (VERIFIED READ-BACK) AND WITH VTU, FIELDS EVERY 5 STEPS
        export CBS3D_TRANSIENT_ENERGY_DT=0.1 CBS3D_TRANSIENT_ENERGY_END=2.0
        export CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY=5 CBS3D_PROBE_DT=0.1
        echo "H5 RUN :"
        CBS3D_H5_OUTPUT=1 CBS3D_H5_VERIFY=1 bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$NR" --time 01:00:00 "$@" \
            --par "$PARF" --matprop "$MAT"
        echo "VTU RUN:"
        bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$NR" --time 01:00:00 "$@" --par "$PARF" --matprop "$MAT"
        echo "THEN   : bash $T/blanket.sh h5-compare H5_RUN VTU_RUN $ITER"
        ;;
    esac
    ;;

h5-compare)
    H5R="$(readlink -f "${1:?USAGE: blanket.sh h5-compare H5_RUN VTU_RUN FLOW_ITERATION}")"
    VR="$(readlink -f "${2:?USAGE: blanket.sh h5-compare H5_RUN VTU_RUN FLOW_ITERATION}")"
    OFF="${3:?USAGE: blanket.sh h5-compare H5_RUN VTU_RUN FLOW_ITERATION}"
    python3 "$CBS3D_CODE/tools/compare_h5_vtu.py" "$H5R/output/$CASE/fields.h5" "$VR/output/$CASE" \
        --case "$CASE" --offset "$OFF" --steps 0 5 10 15 20 | grep -v "^  steps/" 
    python3 "$CBS3D_CODE/tools/native_xdmf.py" "$H5R/output/$CASE/fields.h5" --summary
    ls -l "$H5R/output/$CASE/fields.h5"; du -sh "$VR/output/$CASE"
    ;;

pilot-analyse)
    [[ "$#" -ge 2 ]] || { echo "USAGE: blanket.sh pilot-analyse RUN_FINEST_LAST... (2 OR MORE PILOT RUNS)" >&2; exit 1; }
    python3 "$CBS3D_CODE/tools/cadence_pilot.py" "$@" --case "$CASE" --out "$DIR/pilot"
    ;;

pulse|pulse-resume)
    RUN="$(readlink -f "${1:?USAGE: blanket.sh $CMD RUN_DIR [OPTS]}")"
    shift
    NR=$(ls -d "$RUN"/partitions/rank_* | wc -l)
    export CBS3D_RESTART=1
    if [[ "$CMD" == pulse ]]; then
        LAST="$(ls -1 "$RUN"/output/"$CASE"/"$CASE"_step_*.pvtu 2>/dev/null | sort | tail -1)"
        [[ -n "$LAST" ]] || { echo "ERROR: NO .pvtu IN $RUN/output/$CASE" >&2; exit 1; }
        ITER="$(basename "$LAST" .pvtu | sed 's/.*_step_0*//')"
        export CBS3D_RESTART_FORMAT=legacy_vtu CBS3D_RESTART_AS_INITIAL_CONDITION=1
        export CBS3D_RESTART_ROOT="$RUN/output/$CASE" CBS3D_RESTART_ITERATION="$ITER"
        export CBS3D_RESTART_VELOCITY_ARRAY=velocity
        echo "START  : $LAST (ITERATION $ITER, $NR RANKS) AS THE FIELD AT t = 0"
    else
        CK="$(ls -1d "$RUN"/output/"$CASE"/restart/step_* 2>/dev/null | sort | tail -1)"
        [[ -n "$CK" ]] || { echo "ERROR: NO CHECKPOINT IN $RUN/output/$CASE/restart" >&2; exit 1; }
        export CBS3D_RESTART_FORMAT=native CBS3D_RESTART_ROOT="$CK"
        unset CBS3D_RESTART_ITERATION CBS3D_RESTART_AS_INITIAL_CONDITION CBS3D_RESTART_VELOCITY_ARRAY
        echo "RESUME : $CK ($(grep physical_time "$CK/restart_manifest.txt" 2>/dev/null))"
    fi
    unset CBS3D_STEADY_ENERGY CBS3D_AVERAGE_START_TIME CBS3D_AVERAGE_START_ITERATION
    # PULSE_STAGE=W2P: THE WCLL TURBULENT PULSE (RUN_DIR A W2 RUN); THE SPLIT
    # INTERFACE TEMPERATURE OF THE CHT WALL TREATMENT IS FOR STEADY RUNS ONLY.
    PSTAGE="${PULSE_STAGE:-L2P}"
    stage_env "$PSTAGE"
    [[ "$PSTAGE" == W* ]] && export CBS3D_CHT_WALL_SPLIT=0
    export CBS3D_HEAT_PULSE_FILE="${CBS3D_HEAT_PULSE_FILE:-$SRC/pulse_600s.txt}"
    export CBS3D_PROBE_FILE="${CBS3D_PROBE_FILE:-$SRC/blanket_probes.txt}"
    export CBS3D_PROBE_DT="${CBS3D_PROBE_DT:-0.01}"
    export CBS3D_GRID_DIMS="${CBS3D_GRID_DIMS:-176 140 15}"
    export CBS3D_GRID_DT="${CBS3D_GRID_DT:-0.1}"
    export CBS3D_CHECKPOINT_EVERY="${CBS3D_CHECKPOINT_EVERY:-50000}"
    echo "PULSE  : $CBS3D_HEAT_PULSE_FILE"
    echo "PROBES : $CBS3D_PROBE_FILE EVERY $CBS3D_PROBE_DT s"
    echo "GRID   : $CBS3D_GRID_DIMS EVERY $CBS3D_GRID_DT s"
    echo "STAGE  : $PSTAGE ($(stage_par "$PSTAGE")); AFC $CBS3D_TEMPERATURE_AFC; CHECKPOINT EVERY $CBS3D_CHECKPOINT_EVERY"
    bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$NR" --time 24:00:00 "$@" \
        --par "$(stage_par "$PSTAGE")" --matprop "$(run_matprop)"
    echo "THEN   : bash $T/blanket.sh status   (PROBES: output/$CASE/${CASE}_probes.csv IN THE RUN FOLDER)"
    ;;

# ================================
# TRANSIENT RUN AT CONSTANT FULL POWER WITH TIME AVERAGES
# ================================
hold|hold-resume)
    RUN="$(readlink -f "${1:?USAGE: blanket.sh $CMD RUN_DIR [OPTS]}")"
    shift
    NR=$(ls -d "$RUN"/partitions/rank_* | wc -l)
    HOLD_END="${HOLD_END:-110}"
    HOLD_VTU_DT="${HOLD_VTU_DT:-25}"
    export CBS3D_AVERAGE_START_TIME="${HOLD_AVERAGE_START:-10}"
    export CBS3D_RESTART=1
    if [[ "$CMD" == hold ]]; then
        LAST="$(ls -1 "$RUN"/output/"$CASE"/"$CASE"_step_*.pvtu 2>/dev/null | sort | tail -1)"
        [[ -n "$LAST" ]] || { echo "ERROR: NO .pvtu IN $RUN/output/$CASE" >&2; exit 1; }
        ITER="$(basename "$LAST" .pvtu | sed 's/.*_step_0*//')"
        export CBS3D_RESTART_FORMAT=legacy_vtu CBS3D_RESTART_AS_INITIAL_CONDITION=1
        export CBS3D_RESTART_ROOT="$RUN/output/$CASE" CBS3D_RESTART_ITERATION="$ITER"
        export CBS3D_RESTART_VELOCITY_ARRAY=velocity
        echo "START  : $LAST (ITERATION $ITER, $NR RANKS) AS THE FIELD AT t = 0"
    else
        CK="$(ls -1d "$RUN"/output/"$CASE"/restart/step_* 2>/dev/null | sort | tail -1)"
        [[ -n "$CK" ]] || { echo "ERROR: NO CHECKPOINT IN $RUN/output/$CASE/restart" >&2; exit 1; }
        export CBS3D_RESTART_FORMAT=native CBS3D_RESTART_ROOT="$CK"
        unset CBS3D_RESTART_ITERATION CBS3D_RESTART_AS_INITIAL_CONDITION CBS3D_RESTART_VELOCITY_ARRAY
        echo "RESUME : $CK ($(grep physical_time "$CK/restart_manifest.txt" 2>/dev/null))"
    fi
    # L2P WITH end_rtime = HOLD_END AND A VTU EVERY HOLD_VTU_DT SECONDS
    PAR="$DIR/hold_L2.par"
    awk -v e="$HOLD_END" -v v="$HOLD_VTU_DT" '/^#/ { print; next }
         want == 1 { $4 = e; want = 0 }
         want == 2 { $7 = v; want = 0 }
         /end_rtime/ { want = 1 }
         /vtu_output_every_sim_time/ { want = 2 }
         { print }' "$(stage_par L2P)" > "$PAR"
    unset CBS3D_STEADY_ENERGY CBS3D_HEAT_PULSE_FILE CBS3D_AVERAGE_START_ITERATION
    unset CBS3D_GRID_DIMS CBS3D_GRID_DT
    export CBS3D_PROBE_FILE="${CBS3D_PROBE_FILE:-$SRC/blanket_probes.txt}"
    export CBS3D_PROBE_DT="${CBS3D_PROBE_DT:-0.01}"
    export CBS3D_CHECKPOINT_EVERY="${CBS3D_CHECKPOINT_EVERY:-50000}"
    echo "HEATING: CONSTANT FULL POWER (NO PULSE FILE)"
    echo "AVERAGE: FROM $CBS3D_AVERAGE_START_TIME s TO $HOLD_END s; VTU EVERY $HOLD_VTU_DT s"
    echo "STAGE  : L2P WITH end_rtime $HOLD_END ($PAR); AFC $CBS3D_TEMPERATURE_AFC"
    bash "$T/submit_auto.sh" "$DIR" "$CASE" --sets "$NR" --time 24:00:00 "$@" \
        --par "$PAR" --matprop "$(run_matprop)"
    echo "THEN   : bash $T/blanket.sh status ; WHEN DONE: bash $T/blanket.sh energy <THIS RUN> L2"
    ;;

# ================================
# ENERGY BALANCE + RESIDUALS
# ================================
check)
    RUN="${1:-$(newest_run)}"
    [[ -n "$RUN" && -d "$RUN" ]] || { echo "ERROR: NO RUN FOLDER IN $DIR" >&2; exit 1; }
    RUN="$(readlink -f "$RUN")"
    echo "RUN    : $RUN"
    progress "$RUN/solver.out" || true
    sed 's/\x1b\[[0-9;]*m//g' "$RUN/solver.out" | grep -E "HEAT INPUT|nuclear heating|BC 532|HEAT_INPUT_TOTAL_W|stop reason" || true
    if ls "$RUN"/output/"$CASE"/*.pvtu > /dev/null 2>&1; then
        python3 "$CBS3D_CODE/tools/energy_balance.py" "$RUN/output/$CASE" \
            --log "$RUN/solver.out" --plane y=0 --rho 997 --cp 4182 || true
        # TRANSIENT RUN WITH TIME AVERAGES: ALSO THE BALANCE OF THE MEAN FIELDS
        LAST="$(ls -1t "$RUN"/output/"$CASE"/*.pvtu | head -1)"
        if grep -q 'Name="mean_velocity"' "$LAST"; then
            echo "---- TIME-AVERAGED FIELDS ----"
            sed 's/\x1b\[[0-9;]*m//g' "$RUN/solver.out" | grep "\[AVG\]" | tail -1 || true
            python3 "$CBS3D_CODE/tools/energy_balance.py" "$LAST" --mean \
                --log "$RUN/solver.out" --plane y=0 --rho 997 --cp 4182 || true
        fi
    else
        echo "NOTE   : NO .pvtu YET (FIRST ONE AT THE vtu_output_every_iterations STEP)"
    fi
    if ls "$RUN"/output/"$CASE"/*residuals.csv > /dev/null 2>&1; then
        python3 "$CBS3D_CODE/tools/plot_residuals_pub.py" "$RUN/output/$CASE" \
            --out "$RUN/residuals" && echo "PLOT   : $RUN/residuals.png"
    fi
    ;;

# ================================
# WHAT IS RUNNING
# ================================
status)
    squeue -u "$USER" -o "%.10i %.16j %.8T %.10M %.6D %.6C %R" || true
    for r in $(ls -1dt "$DIR"/run_"${CASE}"_* 2>/dev/null | head -5); do
        echo "$(basename "$r"): $(progress "$r/solver.out")"
        grep -h "ERROR\|FATAL" "$r/solver.out" "$r/solver.err" 2>/dev/null | head -3 || true
    done
    ;;

# ================================
# LIVE MONITOR
# ================================
watch)
    RUN="${1:-$(newest_run)}"
    [[ -n "$RUN" && -d "$RUN" ]] || { echo "ERROR: NO RUN FOLDER IN $DIR" >&2; exit 1; }
    shift || true
    python3 "$CBS3D_CODE/tools/watch_run.py" "$(readlink -f "$RUN")" "$@"
    ;;

*)
    usage
    ;;
esac
