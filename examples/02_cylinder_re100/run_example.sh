#!/usr/bin/env bash
# ================================
# FILE      : run_example.sh
# PURPOSE   : EXAMPLE 2, CYLINDER IN A CHANNEL (DFG BENCHMARK). RUNS EVERY
#             STEP OF THE CBS3D WORKFLOW AND PRINTS EACH COMMAND BEFORE IT RUNS:
#               1. GMSH        cylinder_slab.geo -> cyl.msh
#               2. CASE FILES  cyl.msh -> .plt .bco .material .par .matprop
#                              (+ ONE FOLDER PER RANK WITH .mpi FOR MPI)
#               3. SOLVER      cbs3d_serial (NP = 1) OR mpirun cbs3d_parallel,
#                              WITH THE INLET TABLE AND THE FORCE MONITOR ON
#               4. RESULTS     C_D, C_L, St AGAINST SCHAEFER AND TUREK (1996)
#
# USAGE     : bash run_example.sh RE HC NP WORK_DIR
#               RE        20 (STEADY, CASE 2D-1) OR 100 (PERIODIC, CASE 2D-2)
#               HC        ELEMENT SIZE ON THE CYLINDER (0.005 = D/20 COARSE,
#                         0.0025 = D/40 MEDIUM, 0.00125 = D/80 FINE);
#                         THE TIME STEP IS 0.04 HC
#               NP        1 = SERIAL, N > 1 = N MPI RANKS
#               WORK_DIR  NEW FOLDER FOR THE RUN
#
# NEEDS     : gmsh ON PATH (OR GMSH=/path/to/gmsh), CBS3D BUILT, AND
#               CBS3D_ROOT        THE CBS3D SOURCE FOLDER
#               CBS3D_SERIAL_EXE  PATH OF cbs3d_serial    (NP = 1)
#               CBS3D_MPI_EXE     PATH OF cbs3d_parallel  (NP > 1)
#
# EXAMPLE   : bash run_example.sh 100 0.005 2 ~/cbs3d_runs/cyl_re100_coarse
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

[ -f "$HERE/input/cyl_re$RE.par" ] || { echo "NO INPUT FOR Re = $RE"; exit 1; }
mkdir -p "$WORK"

# TIME STEP 0.04 HC: SAME COURANT NUMBER ON EVERY MESH
DT=$("$PYTHON" -c "print('%.3e' % (0.04 * $HC))")
awk -v dt="$DT" 'prev ~ /^ntime/ {$4 = dt} {print; prev = $0}' \
    "$HERE/input/cyl_re$RE.par" > "$WORK/cyl_re$RE.par"
PAR="$WORK/cyl_re$RE.par"
# OPTIONAL QUICK CHECK: CBS3D_STEPS=N STOPS THE RUN AFTER N STEPS AND WRITES
# THE FIELD AT STEP N (TESTS THE WHOLE CHAIN IN MINUTES; NOT A VALIDATION RUN)
if [ -n "${CBS3D_STEPS:-}" ]; then
    awk -v n="$CBS3D_STEPS" 'prev ~ /^ntime/ {$1 = n; $5 = n} {print; prev = $0}' \
        "$PAR" > "$PAR.tmp" && mv "$PAR.tmp" "$PAR"
fi


# ================================
# STEP 1: MESH WITH GMSH
# ================================
run "$GMSH" -3 -setnumber hc "$HC" "$HERE/geometry/cylinder_slab.geo" \
    -format msh22 -o "$WORK/cyl.msh" > "$WORK/gmsh.log" 2>&1 \
    || { tail -20 "$WORK/gmsh.log"; exit 1; }

# ================================
# STEP 2: CBS3D CASE FILES (AND RANK FOLDERS FOR MPI)
# ================================
PARTS=()
[ "$NP" -gt 1 ] && PARTS=(--parts "$NP")
run bash "$ROOT/tools/cbs_case.sh" "$WORK/cyl.msh" "$PAR" \
    "$HERE/input/cyl.matprop" "$WORK/case" --name cyl "${PARTS[@]}" --gmsh "$GMSH" --overwrite

# INLET u(y) TABLE (BC 507) AND FORCE ON THE CYLINDER FACES ONLY
export CBS3D_INLET_PROFILE="$HERE/input/inlet_re$RE.txt"
export CBS3D_FORCE_BC=530
export CBS3D_FORCE_BOX="0.14 0.26 0.14 0.26 -1 1"
export CBS3D_FORCE_EVERY=10

# ================================
# STEP 3: RUN THE SOLVER
# ================================
if [ "$NP" -eq 1 ]; then
    cd "$WORK/case/serial"
    run env OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}" "$CBS3D_SERIAL_EXE" cyl | tee run.log
    RESULT="$WORK/case/serial/output/cyl"
else
    mkdir -p "$WORK/case/run_np$NP" && cd "$WORK/case/run_np$NP"
    run env OMP_NUM_THREADS=1 mpirun ${MPIRUN_FLAGS:-} -np "$NP" "$CBS3D_MPI_EXE" cyl \
        "$WORK/case/partitions_$NP" | tee run.log
    RESULT="$WORK/case/run_np$NP/output/cyl"
fi

# ================================
# STEP 4: DRAG, LIFT, STROUHAL NUMBER AND PLOTS
# ================================
run "$PYTHON" "$HERE/postprocess.py" "$RESULT/cyl_forces.csv" --re "$RE" --out "$WORK/cyl_re$RE"
echo
echo "DONE: $WORK"
