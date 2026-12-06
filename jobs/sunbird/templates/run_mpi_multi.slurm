#!/bin/bash -l
# ================================
# FILE      : run_mpi_multi.slurm
# PURPOSE   : SEVERAL CBS3D RUNS AT THE SAME TIME IN ONE JOB, ONE MASTER
#             .par EACH, ALL ON THE SAME PARTITION SET. EVERY RUN GETS ITS
#             OWN WHOLE NODE(S) (NO SHARED CORES OR MEMORY BANDWIDTH), SO
#             THE MEASURED TIMES ARE THOSE OF A DEDICATED RUN.
#
# USAGE     : sbatch --nodes=K --ntasks=M run_mpi_multi.slurm PARTITION_ROOT CASE PAR1 [PAR2 ...]
#               K = (NUMBER OF PARs) x ceil(N / 128),  M = (NUMBER OF PARs) x N,
#               N = RANK FOLDERS IN PARTITION_ROOT
#             EASIER: bash jobs/sunbird/run_ldc3d_re_sweep.sh (WORKS K AND M OUT)
#
# OUTPUT    : <SUBMIT DIR>/run_<CASE>_<PAR STEM>_<JOBID>/  (ONE PER PAR, SAME
#             LAYOUT AS run_mpi.slurm: solver.out, run_record.txt, output/)
#             <SUBMIT DIR>/timing_<CASE>_<JOBID>.txt  AND  .csv
#               PER RUN: NODES, ITERATIONS, STOP REASON, PHYSICAL TIME,
#               SOLVER SETUP TIME, SOLVER LOOP TIME (TIME TO STEADY STATE,
#               MAX OVER RANKS, MPI_Wtime), srun WALL TIME (date, INCLUDES
#               MPI START-UP AND FILE READING), LOOP TIME PER ITERATION
#
# NOTES     : THE STEPS START TOGETHER (srun ... &, THEN wait). --exact AND AN
#             EXPLICIT --nodelist KEEP EACH STEP ON ITS OWN NODES.
# ================================
#SBATCH --job-name=cbs3d_multi
#SBATCH --partition=compute
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem-per-cpu=2G
#SBATCH --time=12:00:00
#SBATCH --output=cbs3d_multi_%j.out
#SBATCH --error=cbs3d_multi_%j.err

set -uo pipefail

PART_ROOT="$(readlink -f "${1:?USAGE: sbatch run_mpi_multi.slurm PARTITION_ROOT CASE PAR1 [PAR2 ...]}")"
CASE="${2:?USAGE: sbatch run_mpi_multi.slurm PARTITION_ROOT CASE PAR1 [PAR2 ...]}"
shift 2
PARS=("$@")
NRUN=${#PARS[@]}
[[ "$NRUN" -ge 1 ]] || { echo "FATAL: NO .par GIVEN" >&2; exit 1; }

source "$HOME/cbs3d_env.sh"

export OMP_NUM_THREADS=1
export OMP_PLACES=cores
export OMP_PROC_BIND=close

# ================================
# STEP 1: CHECK THE PARTITIONS AND THE ALLOCATION
# ================================
NRANK=$(find "$PART_ROOT" -maxdepth 1 -type d -name 'rank_[0-9][0-9][0-9][0-9]' | wc -l)
[[ "$NRANK" -ge 1 ]] || { echo "FATAL: NO rank_XXXX FOLDERS IN $PART_ROOT" >&2; exit 1; }
for i in $(seq 0 $((NRANK - 1))); do
    r=$(printf '%04d' "$i")
    for ext in plt bco material par matprop mpi; do
        [[ -s "$PART_ROOT/rank_$r/${CASE}_rank_$r.$ext" ]] || {
            echo "FATAL: missing $PART_ROOT/rank_$r/${CASE}_rank_$r.$ext" >&2; exit 1; }
    done
done
[[ -x "$CBS3D_MPI_EXE" ]] || { echo "FATAL: missing $CBS3D_MPI_EXE" >&2; exit 1; }
[[ "$SLURM_NTASKS" -eq $((NRUN * NRANK)) ]] || {
    echo "FATAL: --ntasks=$SLURM_NTASKS, NEED $NRUN RUNS x $NRANK RANKS = $((NRUN * NRANK))" >&2; exit 1; }
(( SLURM_JOB_NUM_NODES % NRUN == 0 )) || {
    echo "FATAL: $SLURM_JOB_NUM_NODES NODES DO NOT SPLIT INTO $NRUN EQUAL GROUPS" >&2; exit 1; }
NPN=$((SLURM_JOB_NUM_NODES / NRUN))
mapfile -t HOSTS < <(scontrol show hostnames "$SLURM_JOB_NODELIST")
for p in "${PARS[@]}"; do
    [[ -s "$p" ]] || { echo "FATAL: MISSING .par $p" >&2; exit 1; }
done

COMMIT="$(git -C "$CBS3D_CODE" rev-parse HEAD 2>/dev/null || echo unknown)"
TIMING_TXT="$SLURM_SUBMIT_DIR/timing_${CASE}_${SLURM_JOB_ID}.txt"
TIMING_CSV="$SLURM_SUBMIT_DIR/timing_${CASE}_${SLURM_JOB_ID}.csv"

# ================================
# STEP 2: STAGE ONE PRIVATE COPY PER RUN (HARD LINKS), MASTER .par TO EVERY RANK
# ================================
RUN_DIRS=()
for k in $(seq 0 $((NRUN - 1))); do
    PAR="$(readlink -f "${PARS[$k]}")"
    STEM="$(basename "$PAR" .par)"
    RUN_DIR="$SLURM_SUBMIT_DIR/run_${STEM}_${SLURM_JOB_ID}"
    mkdir -p "$RUN_DIR/partitions"
    cp -al "$PART_ROOT/." "$RUN_DIR/partitions/"
    for d in "$RUN_DIR"/partitions/rank_*; do
        r="${d##*rank_}"
        cp --remove-destination "$PAR" "$d/${CASE}_rank_$r.par"
    done
    NODES_K="$(IFS=,; echo "${HOSTS[*]:$((k * NPN)):$NPN}")"
    {
        echo "date      : $(date -Is)"
        echo "job       : $SLURM_JOB_ID, run $((k + 1)) of $NRUN, $NPN node(s), $NRANK ranks"
        echo "nodes     : $NODES_K"
        echo "partitions: $PART_ROOT"
        echo "exe       : $CBS3D_MPI_EXE"
        echo "git commit: $COMMIT"
        echo "master par: $PAR"
        sha256sum "$CBS3D_MPI_EXE" "$PAR" "$RUN_DIR/partitions/rank_0000/${CASE}_rank_0000.matprop"
    } > "$RUN_DIR/run_record.txt"
    echo "$NODES_K" > "$RUN_DIR/nodes.txt"
    RUN_DIRS+=("$RUN_DIR")
done

# ================================
# STEP 3: START ALL RUNS TOGETHER, TIME EACH ONE
# ================================
PIDS=()
for k in $(seq 0 $((NRUN - 1))); do
    RUN_DIR="${RUN_DIRS[$k]}"
    NODES_K="$(cat "$RUN_DIR/nodes.txt")"
    (
        cd "$RUN_DIR"
        T0=$(date +%s.%N)
        srun --exact --mpi="$CBS3D_SRUN_MPI" --unbuffered \
            --nodes="$NPN" --nodelist="$NODES_K" --ntasks="$NRANK" \
            --cpus-per-task=1 --mem-per-cpu=2G \
            --distribution=block:block --cpu-bind=cores --kill-on-bad-exit=1 \
            stdbuf -oL -eL "$CBS3D_MPI_EXE" "$CASE" "$RUN_DIR/partitions" \
            > solver.out 2> solver.err
        RC=$?
        T1=$(date +%s.%N)
        printf 'start=%s\nend=%s\nrc=%s\n' "$T0" "$T1" "$RC" > wall.txt
    ) &
    PIDS+=($!)
    echo "STARTED: $(basename "$RUN_DIR") on $NODES_K"
done
for pid in "${PIDS[@]}"; do
    wait "$pid"
done

# ================================
# STEP 4: TIMING SUMMARY
# ================================
field() {   # field FILE "LABEL"  ->  VALUE AFTER "LABEL :" IN THE Run complete / Run configuration BLOCKS
    grep -m1 -E "^ +$2 +:" "$1" 2>/dev/null | sed -E 's/^[^:]*: *//; s/ s$//'
}
echo "run,par,nodes,ranks,exit,iterations,stop_reason,physical_time,setup_s,loop_s,srun_wall_s,loop_s_per_iteration" > "$TIMING_CSV"
{
    echo "CBS3D TIMING: job $SLURM_JOB_ID, case $CASE, $NRUN runs at the same time, $NRANK ranks each on $NPN dedicated node(s)"
    echo "commit $COMMIT"
    echo "loop = solver time from the first to the last iteration (max over ranks, MPI_Wtime): THE TIME TO STEADY STATE"
    echo "srun = whole step incl. MPI start-up, reading the partitions and the final VTU"
    echo
    printf '%-26s %10s %-34s %12s %10s %12s %12s %12s\n' \
        "run" "iterations" "stop reason" "phys. time" "setup s" "loop s" "srun s" "loop s/it"
    for k in $(seq 0 $((NRUN - 1))); do
        RUN_DIR="${RUN_DIRS[$k]}"
        OUT="$RUN_DIR/solver.out"
        # shellcheck disable=SC1090
        source "$RUN_DIR/wall.txt"
        WALL=$(awk -v a="$start" -v b="$end" 'BEGIN { printf "%.2f", b - a }')
        # THE FIRST "iterations" LINE IS THE CONFIGURED LIMIT; THE LAST IS THE ONE RUN
        ITS=$(grep -E "^ +iterations +:" "$OUT" 2>/dev/null | tail -1 | sed -E 's/^[^:]*: *//')
        STOP=$(field "$OUT" "stop reason")
        PHYS=$(field "$OUT" "physical time")
        SETUP=$(field "$OUT" "setup time")
        LOOP=$(field "$OUT" "loop time")
        PERIT=$(awk -v l="${LOOP:-0}" -v n="${ITS:-0}" 'BEGIN { if (n > 0) printf "%.5f", l / n; else print "nan" }')
        STEM="$(basename "$RUN_DIR")"
        printf '%-26s %10s %-34s %12s %10s %12s %12s %12s\n' \
            "$STEM" "${ITS:-?}" "${STOP:-FAILED (see solver.err)}" "${PHYS:-?}" "${SETUP:-?}" "${LOOP:-?}" "$WALL" "$PERIT"
        echo "$STEM,${PARS[$k]},$(cat "$RUN_DIR/nodes.txt" | tr ',' ' '),$NRANK,$rc,${ITS:-},\"${STOP:-}\",${PHYS:-},${SETUP:-},${LOOP:-},$WALL,$PERIT" >> "$TIMING_CSV"
    done
    echo
    sacct -j "$SLURM_JOB_ID" --format=JobID%20,Elapsed,State,ExitCode,MaxRSS 2>/dev/null || true
} | tee "$TIMING_TXT"
echo "DONE: $TIMING_TXT"
