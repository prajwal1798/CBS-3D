#!/bin/bash
# Submit a short input/output smoke test, NOT a production initial condition.
set -euo pipefail
source "$HOME/cbs3d_env.sh"
N="${1:-832}"
CASE_DIR="${2:-/scratch/scw7008/$USER/cases/blanket_slice_h4}"
OLD="$CASE_DIR/run_blanket_31157/partitions/rank_0000"
T="$CBS3D_CODE/jobs/sunbird/templates"
PART="$CASE_DIR/partitions_$N"
[[ "$N" =~ ^[0-9]+$ && "$N" -gt 800 ]]
[[ -s "$OLD/blanket_rank_0000.par" && -s "$OLD/blanket_rank_0000.matprop" ]]
[[ $(find "$PART" -maxdepth 1 -type d -name 'rank_*' | wc -l) -eq "$N" ]]
cd "$CASE_DIR"
mkdir -p h5
export CBS3D_PAR="$(mktemp "$CASE_DIR/h5/smoke.XXXXXX.par")"
export CBS3D_MATPROP="$OLD/blanket_rank_0000.matprop"
python3 - "$OLD/blanket_rank_0000.par" "$CBS3D_PAR" <<'PY'
import sys
from pathlib import Path
lines=Path(sys.argv[1]).read_text().splitlines()
def edit(label,index,value):
    hits=[i for i,l in enumerate(lines) if l.startswith(label)]
    assert len(hits)==1,label
    i=hits[0]+1
    v=lines[i].split()
    v[index]=value
    lines[i]="  ".join(v)
edit("Restart from prior run",0,"0")
edit("Output Controls",3,"0.3")
edit("CBS3D output/monitor controls:",4,"1")
edit("CBS3D output/monitor controls:",5,"0")
edit("CBS3D output/monitor controls:",6,"0.1")
Path(sys.argv[2]).write_text("\n".join(lines)+"\n")
PY
unset CBS3D_RESTART_ROOT CBS3D_RESTART_ITERATION CBS3D_RESTART_AS_INITIAL_CONDITION
unset CBS3D_STEADY_ENERGY CBS3D_AVERAGE_START_TIME CBS3D_AVERAGE_START_ITERATION
unset CBS3D_GRID_DIMS CBS3D_GRID_DT CBS3D_PROBE_FILE
export CBS3D_RESTART=0 CBS3D_H5_OUTPUT=1 CBS3D_H5_VERIFY=1
export CBS3D_CHECKPOINT_EVERY=0 CBS3D_TEMPERATURE_AFC=1 CBS3D_LTS_MONOTONE=1
export CBS3D_HEAT_PULSE_FILE="$CBS3D_CODE/cases/blanket_slice/pulse_600s.txt"
sbatch --job-name=h5_smoke --ntasks="$N" --time=00:30:00 "$T/run_mpi_anycores.slurm" "$PART" blanket
