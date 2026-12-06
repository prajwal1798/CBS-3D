#!/usr/bin/env bash
# ================================
# FILE      : run_example.sh
# PURPOSE   : EXAMPLE 4, TURBULENT BACKWARD-FACING STEP, SPALART-ALLMARAS,
#             Re = 3025 (NITHIARASU AND LIU 2006; DENHAM ET AL. 1975).
#             RUNS EVERY STEP OF THE CBS3D WORKFLOW AND PRINTS EACH COMMAND:
#               1. GMSH        bfs3d_liu.geo -> bfs3d_liu.msh
#               2. CASE FILES  bfs3d_liu.msh -> .plt .bco .material .par .matprop
#                              (+ ONE FOLDER PER RANK WITH .mpi FOR MPI)
#               3. SOLVER      cbs3d_serial (NP = 1) OR mpirun cbs3d_parallel,
#                              WITH DENHAM'S MEASURED INLET PROFILE; STEADY,
#                              LOCAL TIME STEPS
#               4. RESULTS     u(y) AT x/h = 0, 1, 2, 4, 6, 8 AGAINST LIU'S SA
#                              SOLUTION AND DENHAM'S DATA; REATTACHMENT LENGTH
#
# USAGE     : bash run_example.sh CLSCALE NP WORK_DIR
#               CLSCALE   GMSH SIZE FACTOR (1.75 COARSE ~281,000 TETS, 1.25,
#                         1.0 FINE ~ FIRST CELL 0.03 h)
#               NP        1 = SERIAL, N > 1 = N MPI RANKS
#               WORK_DIR  NEW FOLDER FOR THE RUN
#
# NEEDS     : gmsh ON PATH (OR GMSH=/path/to/gmsh), CBS3D BUILT, AND
#               CBS3D_ROOT        THE CBS3D SOURCE FOLDER
#               CBS3D_SERIAL_EXE  PATH OF cbs3d_serial    (NP = 1)
#               CBS3D_MPI_EXE     PATH OF cbs3d_parallel  (NP > 1)
#
# EXAMPLE   : bash run_example.sh 1.75 64 $CBS3D_SCRATCH/bfs_sa_c175
# ================================

set -euo pipefail

if [ "$#" -ne 3 ]; then
    sed -n '2,25p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

CLSCALE="$1"
NP="$2"
WORK="$3"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="${CBS3D_ROOT:-$(cd "$HERE/../.." && pwd)}"
PYTHON="${PYTHON:-python3}"
GMSH="${GMSH:-gmsh}"

run() { echo; echo ">>> $*"; "$@"; }

mkdir -p "$WORK"

# CONTROL FILE: A COPY IN THE RUN FOLDER
PAR="$WORK/bfs3d_liu.par"
cp "$HERE/input/bfs3d_liu.par" "$PAR"

# OPTIONAL QUICK CHECK: CBS3D_STEPS=N STOPS THE RUN AFTER N STEPS AND WRITES
# THE FIELD AT STEP N (TESTS THE WHOLE CHAIN IN MINUTES; NOT A VALIDATION RUN)
if [ -n "${CBS3D_STEPS:-}" ]; then
    awk -v n="$CBS3D_STEPS" 'prev ~ /^ntime/ {$1 = n; $5 = n} {print; prev = $0}' \
        "$PAR" > "$PAR.tmp" && mv "$PAR.tmp" "$PAR"
fi

# ================================
# STEP 1: MESH WITH GMSH
# ================================
run "$GMSH" -3 -clscale "$CLSCALE" "$HERE/geometry/bfs3d_liu.geo" \
    -format msh22 -o "$WORK/bfs3d_liu.msh" > "$WORK/gmsh.log" 2>&1 \
    || { tail -20 "$WORK/gmsh.log"; exit 1; }

# ================================
# STEP 2: CBS3D CASE FILES (AND RANK FOLDERS FOR MPI)
# ================================
PARTS=()
[ "$NP" -gt 1 ] && PARTS=(--parts "$NP")
run bash "$ROOT/tools/cbs_case.sh" "$WORK/bfs3d_liu.msh" "$PAR" \
    "$HERE/input/bfs3d_liu.matprop" "$WORK/case" --name bfs3d_liu "${PARTS[@]}" --gmsh "$GMSH" --overwrite

# INLET u(y): DENHAM'S MEASURED PROFILE (BC 507)
export CBS3D_INLET_PROFILE="$HERE/reference/inlet_denham_station0.txt"

# ================================
# STEP 3: RUN THE SOLVER
# ================================
if [ "$NP" -eq 1 ]; then
    cd "$WORK/case/serial"
    run env OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" "$CBS3D_SERIAL_EXE" bfs3d_liu | tee run.log
    RESULT="$WORK/case/serial/output/bfs3d_liu"
else
    mkdir -p "$WORK/case/run_np$NP" && cd "$WORK/case/run_np$NP"
    run env OMP_NUM_THREADS=1 mpirun ${MPIRUN_FLAGS:-} -np "$NP" "$CBS3D_MPI_EXE" bfs3d_liu \
        "$WORK/case/partitions_$NP" | tee run.log
    RESULT="$WORK/case/run_np$NP/output/bfs3d_liu"
fi

# ================================
# STEP 4: PROFILES AGAINST LIU AND DENHAM, REATTACHMENT LENGTH, PLOTS
# ================================
run "$PYTHON" "$ROOT/tools/bfs_profiles.py" "$RESULT" \
    --csv "$WORK/bfs_sa_profiles.csv" --plot "$WORK/bfs_sa_profiles.pdf"
echo
echo "DONE: $WORK"
