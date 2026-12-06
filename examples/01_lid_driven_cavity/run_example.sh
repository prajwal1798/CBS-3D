#!/usr/bin/env bash
# ================================
# FILE      : run_example.sh
# PURPOSE   : EXAMPLE 1, LID-DRIVEN CAVITY. RUNS EVERY STEP OF THE CBS3D
#             WORKFLOW AND PRINTS EACH COMMAND BEFORE IT RUNS:
#               1. GMSH        ldc_slab.geo -> ldc.msh
#               2. CASE FILES  ldc.msh -> .plt .bco .material .par .matprop
#                              (+ ONE FOLDER PER RANK WITH .mpi FOR MPI)
#               3. SOLVER      cbs3d_serial (NP = 1) OR mpirun cbs3d_parallel
#               4. RESULTS     CENTRELINE PROFILES AGAINST GHIA ET AL. (1982)
#
# USAGE     : bash run_example.sh RE LC NP WORK_DIR
#               RE        100, 400 OR 1000
#               LC        ELEMENT SIZE (0.025 COARSE, 0.0125 MEDIUM, 0.00625 FINE)
#               NP        1 = SERIAL, N > 1 = N MPI RANKS
#               WORK_DIR  NEW FOLDER FOR THE RUN
#
# NEEDS     : gmsh ON PATH (OR GMSH=/path/to/gmsh), CBS3D BUILT, AND
#               CBS3D_ROOT        THE CBS3D SOURCE FOLDER
#               CBS3D_SERIAL_EXE  PATH OF cbs3d_serial    (NP = 1)
#               CBS3D_MPI_EXE     PATH OF cbs3d_parallel  (NP > 1)
#
# EXAMPLE   : bash run_example.sh 100 0.025 2 ~/cbs3d_runs/ldc_re100_coarse
# ================================

set -euo pipefail

if [ "$#" -ne 4 ]; then
    sed -n '2,25p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

RE="$1"
LC="$2"
NP="$3"
WORK="$4"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="${CBS3D_ROOT:-$(cd "$HERE/../.." && pwd)}"
PYTHON="${PYTHON:-python3}"
GMSH="${GMSH:-gmsh}"

run() { echo; echo ">>> $*"; "$@"; }

[ -f "$HERE/input/ldc_re$RE.par" ] || { echo "NO INPUT FOR Re = $RE"; exit 1; }
mkdir -p "$WORK"

# CONTROL FILE: A COPY IN THE RUN FOLDER
PAR="$WORK/ldc_re$RE.par"
cp "$HERE/input/ldc_re$RE.par" "$PAR"

# OPTIONAL QUICK CHECK: CBS3D_STEPS=N STOPS THE RUN AFTER N STEPS AND WRITES
# THE FIELD AT STEP N (TESTS THE WHOLE CHAIN IN MINUTES; NOT A VALIDATION RUN)
if [ -n "${CBS3D_STEPS:-}" ]; then
    awk -v n="$CBS3D_STEPS" 'prev ~ /^ntime/ {$1 = n; $5 = n} {print; prev = $0}' \
        "$PAR" > "$PAR.tmp" && mv "$PAR.tmp" "$PAR"
fi

# ================================
# STEP 1: MESH WITH GMSH
# ================================
run "$GMSH" -3 -setnumber lc "$LC" "$HERE/geometry/ldc_slab.geo" \
    -format msh22 -o "$WORK/ldc.msh" > "$WORK/gmsh.log" 2>&1 \
    || { tail -20 "$WORK/gmsh.log"; exit 1; }

# ================================
# STEP 2: CBS3D CASE FILES (AND RANK FOLDERS FOR MPI)
# ================================
PARTS=()
[ "$NP" -gt 1 ] && PARTS=(--parts "$NP")
run bash "$ROOT/tools/cbs_case.sh" "$WORK/ldc.msh" "$PAR" \
    "$HERE/input/ldc.matprop" "$WORK/case" --name ldc "${PARTS[@]}" --gmsh "$GMSH" --overwrite

# ================================
# STEP 3: RUN THE SOLVER
# ================================
if [ "$NP" -eq 1 ]; then
    cd "$WORK/case/serial"
    run env OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" "$CBS3D_SERIAL_EXE" ldc | tee run.log
    RESULT="$WORK/case/serial/output/ldc"
else
    mkdir -p "$WORK/case/run_np$NP" && cd "$WORK/case/run_np$NP"
    run env OMP_NUM_THREADS=1 mpirun ${MPIRUN_FLAGS:-} -np "$NP" "$CBS3D_MPI_EXE" ldc \
        "$WORK/case/partitions_$NP" | tee run.log
    RESULT="$WORK/case/run_np$NP/output/ldc"
fi

# ================================
# STEP 4: CENTRELINE PROFILES AND PLOTS
# ================================
run "$PYTHON" "$HERE/postprocess.py" "$RESULT" --re "$RE" --out "$WORK/ldc_re$RE"
echo
echo "DONE: $WORK"
