#!/usr/bin/env bash
# ================================
# FILE      : run_example.sh
# PURPOSE   : EXAMPLE 3, LAMINAR BACKWARD-FACING STEP (GARTLING 1990, Re = 800).
#             RUNS EVERY STEP OF THE CBS3D WORKFLOW AND PRINTS EACH COMMAND:
#               1. GMSH        bfs_slab.geo -> bfs.msh
#               2. CASE FILES  bfs.msh -> .plt .bco .material .par .matprop
#                              (+ ONE FOLDER PER RANK WITH .mpi FOR MPI)
#               3. SOLVER      cbs3d_serial (NP = 1) OR mpirun cbs3d_parallel,
#                              WITH THE INLET TABLE; STEADY, LOCAL TIME STEPS
#               4. RESULTS     u(y) AT x = 7 AND 15, SEPARATION AND REATTACHMENT
#
# USAGE     : bash run_example.sh RE H NP WORK_DIR
#               RE        800
#               H         ELEMENT SIZE (0.05 = H/20 COARSE, 0.025 = H/40 MEDIUM,
#                         0.0125 = H/80 FINE)
#               NP        1 = SERIAL, N > 1 = N MPI RANKS
#               WORK_DIR  NEW FOLDER FOR THE RUN
#
# NEEDS     : gmsh ON PATH (OR GMSH=/path/to/gmsh), CBS3D BUILT, AND
#               CBS3D_ROOT        THE CBS3D SOURCE FOLDER
#               CBS3D_SERIAL_EXE  PATH OF cbs3d_serial    (NP = 1)
#               CBS3D_MPI_EXE     PATH OF cbs3d_parallel  (NP > 1)
#
# EXAMPLE   : bash run_example.sh 800 0.05 2 ~/cbs3d_runs/bfs_re800_coarse
# ================================

set -euo pipefail

if [ "$#" -ne 4 ]; then
    sed -n '2,25p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

RE="$1"
HC="$2"
NP="$3"
WORK="$4"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="${CBS3D_ROOT:-$(cd "$HERE/../.." && pwd)}"
PYTHON="${PYTHON:-python3}"
GMSH="${GMSH:-gmsh}"

run() { echo; echo ">>> $*"; "$@"; }

[ -f "$HERE/input/bfs_re$RE.par" ] || { echo "NO INPUT FOR Re = $RE"; exit 1; }
mkdir -p "$WORK"

# CONTROL FILE: A COPY IN THE RUN FOLDER
PAR="$WORK/bfs_re$RE.par"
cp "$HERE/input/bfs_re$RE.par" "$PAR"

# OPTIONAL QUICK CHECK: CBS3D_STEPS=N STOPS THE RUN AFTER N STEPS AND WRITES
# THE FIELD AT STEP N (TESTS THE WHOLE CHAIN IN MINUTES; NOT A VALIDATION RUN)
if [ -n "${CBS3D_STEPS:-}" ]; then
    awk -v n="$CBS3D_STEPS" 'prev ~ /^ntime/ {$1 = n; $5 = n} {print; prev = $0}' \
        "$PAR" > "$PAR.tmp" && mv "$PAR.tmp" "$PAR"
fi

# ================================
# STEP 1: MESH WITH GMSH
# ================================
run "$GMSH" -3 -setnumber h "$HC" "$HERE/geometry/bfs_slab.geo" \
    -format msh22 -o "$WORK/bfs.msh" > "$WORK/gmsh.log" 2>&1 \
    || { tail -20 "$WORK/gmsh.log"; exit 1; }

# ================================
# STEP 2: CBS3D CASE FILES (AND RANK FOLDERS FOR MPI)
# ================================
PARTS=()
[ "$NP" -gt 1 ] && PARTS=(--parts "$NP")
run bash "$ROOT/tools/cbs_case.sh" "$WORK/bfs.msh" "$PAR" \
    "$HERE/input/bfs.matprop" "$WORK/case" --name bfs "${PARTS[@]}" --gmsh "$GMSH" --overwrite

# INLET u(y) TABLE (BC 507)
export CBS3D_INLET_PROFILE="$HERE/input/inlet_re$RE.txt"

# ================================
# STEP 3: RUN THE SOLVER
# ================================
if [ "$NP" -eq 1 ]; then
    cd "$WORK/case/serial"
    run env OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" "$CBS3D_SERIAL_EXE" bfs | tee run.log
    RESULT="$WORK/case/serial/output/bfs"
else
    mkdir -p "$WORK/case/run_np$NP" && cd "$WORK/case/run_np$NP"
    run env OMP_NUM_THREADS=1 mpirun ${MPIRUN_FLAGS:-} -np "$NP" "$CBS3D_MPI_EXE" bfs \
        "$WORK/case/partitions_$NP" | tee run.log
    RESULT="$WORK/case/run_np$NP/output/bfs"
fi

# ================================
# STEP 4: PROFILES, SEPARATION AND REATTACHMENT, PLOTS
# ================================
run "$PYTHON" "$HERE/postprocess.py" "$RESULT" --out "$WORK/bfs_re$RE"
echo
echo "DONE: $WORK"
