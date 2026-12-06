#!/bin/bash -l
# ================================
# FILE      : run_mpi_cases.slurm
# PURPOSE   : SEVERAL DIFFERENT CBS3D CASES (E.G. A MESH STUDY) AT THE SAME
#             TIME IN ONE JOB. EACH CASE HAS ITS OWN PARTITION SET, CASE NAME
#             AND MASTER .par; THE RANK COUNTS MAY DIFFER. THE STEPS SHARE THE
#             ALLOCATED NODE(S) ON SEPARATE CORES (srun --exact).
#
# USAGE     : sbatch --nodes=1 --ntasks=M run_mpi_cases.slurm TAG \
#                 PARTITION_ROOT1,CASE1,PAR1 PARTITION_ROOT2,CASE2,PAR2 ...
#               M = SUM OF THE RANK FOLDERS OF ALL PARTITION ROOTS
#             EASIER: bash jobs/sunbird/run_ldc3d_coarse.sh RE
#
# OUTPUT    : <CASE DIR>/run_<CASE>_<PAR STEM>_<JOBID>/  PER CASE (solver.out,
#             run_record.txt, output/), CASE DIR = PARENT OF PARTITION_ROOT
#             <SUBMIT DIR>/timing_<TAG>_<JOBID>.txt AND .csv:
#               ITERATIONS, STOP REASON, PHYSICAL TIME, SETUP TIME, LOOP TIME
#               (= TIME TO STEADY STATE, MAX OVER RANKS), srun WALL TIME
# ================================
#SBATCH --job-name=cbs3d_cases
#SBATCH --partition=compute
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem-per-cpu=2G
#SBATCH --time=02:00:00
#SBATCH --output=cbs3d_cases_%j.out
#SBATCH --error=cbs3d_cases_%j.err

set -uo pipefail

TAG="${1:?USAGE: sbatch run_mpi_cases.slurm TAG PART_ROOT,CASE,PAR ...}"
shift
SPECS=("$@")
NRUN=${#SPECS[@]}
[[ "$NRUN" -ge 1 ]] || { echo "FATAL: NO CASE GIVEN" >&2; exit 1; }

source "$HOME/cbs3d_env.sh"
export OMP_NUM_THREADS=1
export OMP_PLACES=cores
export OMP_PROC_BIND=close
[[ -x "$CBS3D_MPI_EXE" ]] || { echo "FATAL: missing $CBS3D_MPI_EXE" >&2; exit 1; }
COMMIT="$(git -C "$CBS3D_CODE" rev-parse HEAD 2>/dev/null || echo unknown)"

# ================================
# STEP 1: CHECK EVERY CASE AND STAGE A PRIVATE COPY
# ================================
RUN_DIRS=(); CASES=(); NRANKS=(); TOTAL=0
for spec in "${SPECS[@]}"; do
    IFS=, read -r PART CASE PAR <<< "$spec"
    PART="$(readlink -f "$PART")"; PAR="$(readlink -f "$PAR")"
    [[ -s "$PAR" ]] || { echo "FATAL: MISSING .par $PAR" >&2; exit 1; }
    N=$(find "$PART" -maxdepth 1 -type d -name 'rank_[0-9][0-9][0-9][0-9]' | wc -l)
    [[ "$N" -ge 1 ]] || { echo "FATAL: NO rank_XXXX FOLDERS IN $PART" >&2; exit 1; }
    for i in $(seq 0 $((N - 1))); do
        r=$(printf '%04d' "$i")
        for ext in plt bco material par matprop mpi; do
            [[ -s "$PART/rank_$r/${CASE}_rank_$r.$ext" ]] || {
                echo "FATAL: missing $PART/rank_$r/${CASE}_rank_$r.$ext" >&2; exit 1; }
        done
    done
    RUN_DIR="$(dirname "$PART")/run_${CASE}_$(basename "$PAR" .par)_${SLURM_JOB_ID}"
    mkdir -p "$RUN_DIR/partitions"
    cp -al "$PART/." "$RUN_DIR/partitions/"
    for d in "$RUN_DIR"/partitions/rank_*; do
        r="${d##*rank_}"
        cp --remove-destination "$PAR" "$d/${CASE}_rank_$r.par"
    done
    {
        echo "date      : $(date -Is)"
        echo "job       : $SLURM_JOB_ID ($TAG), $N ranks on $SLURM_JOB_NODELIST, shared with $((NRUN - 1)) other case(s)"
        echo "partitions: $PART"
        echo "exe       : $CBS3D_MPI_EXE"
        echo "git commit: $COMMIT"
        echo "master par: $PAR"
        sha256sum "$CBS3D_MPI_EXE" "$PAR"
    } > "$RUN_DIR/run_record.txt"
    RUN_DIRS+=("$RUN_DIR"); CASES+=("$CASE"); NRANKS+=("$N"); TOTAL=$((TOTAL + N))
done
[[ "$SLURM_NTASKS" -eq "$TOTAL" ]] || {
    echo "FATAL: --ntasks=$SLURM_NTASKS BUT THE CASES NEED $TOTAL RANKS" >&2; exit 1; }

# ================================
# STEP 2: START ALL CASES TOGETHER, TIME EACH ONE
# ================================
PIDS=()
for k in $(seq 0 $((NRUN - 1))); do
    (
        cd "${RUN_DIRS[$k]}"
        T0=$(date +%s.%N)
        srun --exact --mpi="$CBS3D_SRUN_MPI" --unbuffered \
            --ntasks="${NRANKS[$k]}" --cpus-per-task=1 --mem-per-cpu=2G \
            --cpu-bind=cores --kill-on-bad-exit=1 \
            stdbuf -oL -eL "$CBS3D_MPI_EXE" "${CASES[$k]}" "${RUN_DIRS[$k]}/partitions" \
            > solver.out 2> solver.err
        RC=$?
        T1=$(date +%s.%N)
        printf 'start=%s\nend=%s\nrc=%s\n' "$T0" "$T1" "$RC" > wall.txt
    ) &
    PIDS+=($!)
    echo "STARTED: ${RUN_DIRS[$k]} (${NRANKS[$k]} ranks)"
done
for pid in "${PIDS[@]}"; do wait "$pid"; done

# ================================
# STEP 3: TIMING SUMMARY
# ================================
field() { grep -E "^ +$2 +:" "$1" 2>/dev/null | tail -1 | sed -E 's/^[^:]*: *//; s/ s$//'; }
TXT="$SLURM_SUBMIT_DIR/timing_${TAG}_${SLURM_JOB_ID}.txt"
CSV="$SLURM_SUBMIT_DIR/timing_${TAG}_${SLURM_JOB_ID}.csv"
echo "run,ranks,rc,mesh,iterations,stop_reason,physical_time,setup_s,loop_s,srun_wall_s" > "$CSV"
{
    echo "CBS3D TIMING: job $SLURM_JOB_ID ($TAG), $NRUN cases at the same time on $SLURM_JOB_NODELIST, commit $COMMIT"
    echo "loop = time from the first to the last iteration (max over ranks): THE TIME TO STEADY STATE"
    echo
    printf '%-34s %6s %30s %10s %-34s %11s %9s %9s %9s\n' "run" "ranks" "mesh" "iters" "stop reason" "phys. time" "setup s" "loop s" "srun s"
    for k in $(seq 0 $((NRUN - 1))); do
        R="${RUN_DIRS[$k]}"; OUT="$R/solver.out"
        # shellcheck disable=SC1091
        source "$R/wall.txt"
        WALL=$(awk -v a="$start" -v b="$end" 'BEGIN { printf "%.2f", b - a }')
        MESH=$(field "$OUT" "mesh")
        ITS=$(field "$OUT" "iterations"); STOP=$(field "$OUT" "stop reason")
        PHYS=$(field "$OUT" "physical time"); SETUP=$(field "$OUT" "setup time"); LOOP=$(field "$OUT" "loop time")
        printf '%-34s %6s %30s %10s %-34s %11s %9s %9s %9s\n' "$(basename "$R")" "${NRANKS[$k]}" "${MESH:-?}" \
            "${ITS:-?}" "${STOP:-FAILED (see solver.err)}" "${PHYS:-?}" "${SETUP:-?}" "${LOOP:-?}" "$WALL"
        echo "$(basename "$R"),${NRANKS[$k]},$rc,\"${MESH:-}\",${ITS:-},\"${STOP:-}\",${PHYS:-},${SETUP:-},${LOOP:-},$WALL" >> "$CSV"
    done
} | tee "$TXT"
echo "DONE: $TXT"
