# Restarts

`cbs3d_parallel` can stop and continue a run exactly, which is needed for runs longer than the
cluster time limit and useful to change settings part-way through a calculation.

## Checkpoints

```console
$ export CBS3D_CHECKPOINT_EVERY=10000
$ mpirun -np 8 $CBS3D_MPI_EXE duct ../partitions_8
```

Every 10 000 iterations each rank writes its complete solution state (velocity, pressure,
temperature, turbulence variable, time, time-step history and running averages) to

```text
output/duct/restart/step_00010000/
├── restart_manifest.txt
└── one binary file per rank
```

A checkpoint is written safely: the manifest is written last, only after every rank file is
complete, so a job killed while writing never leaves a damaged checkpoint behind.

## Continue from a checkpoint

```console
$ export CBS3D_RESTART=1
$ export CBS3D_RESTART_ROOT=../run_np8/output/duct/restart/step_00010000
$ export CBS3D_CONTINUATION_ITERATIONS=50000
$ mpirun -np 8 $CBS3D_MPI_EXE duct ../partitions_8
```

The run continues from iteration 10 000 with the time step history and averaging window of the
checkpoint. A native restart requires the same mesh, the same partition set and the same number of
ranks; the solver checks this and stops with a clear message otherwise.

Controls in the `.par` file may change between segments, for example a smaller `csafm` or a
different output interval.

## Start from a VTU result

Any written result of the same partition set can serve as the starting field of a new run:

```console
$ export CBS3D_RESTART=1 CBS3D_RESTART_FORMAT=legacy_vtu
$ export CBS3D_RESTART_ROOT=../run_np8/output/duct
$ export CBS3D_RESTART_ITERATION=60000
$ mpirun -np 8 $CBS3D_MPI_EXE duct ../partitions_8
```

A VTU holds no time history. For a transient run, add `CBS3D_RESTART_AS_INITIAL_CONDITION=1` to
use the field as the initial condition at $t = 0$. `CBS3D_RESTART_VELOCITY_ARRAY=mean_velocity`
starts from the time-averaged field of an earlier run instead of its last snapshot.

## Steady temperature from a converged flow

```console
$ CBS3D_RESTART=1 CBS3D_RESTART_ROOT=.../restart/step_00200000 CBS3D_STEADY_ENERGY=1 \
      mpirun -np 8 $CBS3D_MPI_EXE duct ../partitions_8
```

reads the flow, solves the steady energy equation for that velocity field in one implicit solve,
writes the result and stops. For conjugate problems with heavy solids this replaces a very long
pseudo-transient run.

## On SUNBIRD2

Export the variables before `submit_mpi.sh`; Slurm passes them to the job. Chain several
three-day segments with `sbatch --dependency=afterok:<jobid>` so that each starts when the
previous one ends.
