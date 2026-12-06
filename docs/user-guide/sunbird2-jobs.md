# Running on SUNBIRD2

The job scripts in `jobs/sunbird/templates/` cover the whole chain on the cluster. All of them load
`~/cbs3d_env.sh` ([installation](../install/sunbird2.md)) and take the project account from
`SBATCH_ACCOUNT`, so they need no editing.

```console
$ source ~/cbs3d_env.sh
$ T=$CBS3D_CODE/jobs/sunbird/templates
```

## 1. Make the case

Meshing large geometries takes time and memory, so it runs as a job, not on the login node:

```console
$ sbatch $T/build_case.slurm my.geo my.par my.matprop $CBS3D_SCRATCH/cases/my
```

The result is the serial case in `$CBS3D_SCRATCH/cases/my/serial/`. Small cases can be made on your
laptop with `cbs_case.sh` and copied to scratch instead.

## 2. Partition and run

```console
$ bash $T/submit_mpi.sh $CBS3D_SCRATCH/cases/my my 256
```

`submit_mpi.sh` makes the partition set `partitions_256` if it does not exist yet (a short job),
then submits the run, held until the partitions are ready. Optional fourth and fifth arguments:

| Argument | Values |
|---|---|
| mode | `nodes` (default): whole nodes, ⌈N/128⌉ of them, exclusive, fastest. `any`: N cores wherever they are free (starts sooner, runs slower). |
| time | Slurm time limit, default `04:00:00`, at most `3-00:00:00` on `compute` |

`free_cores.sh` shows how many cores are free now; `prepare_partitions.sh` makes several partition
sets in advance so that a run can start on whatever is free.

Each run goes to `run_<case>_<jobid>/` in the submission folder, with its own copy of the partition
links, so editing the `.par` of one run never changes another. To change the `.par` or `.matprop`
for one run only:

```console
$ CBS3D_PAR=$PWD/my_test.par bash $T/submit_mpi.sh $CBS3D_SCRATCH/cases/my my 256
```

## 3. Follow the run

```console
$ squeue --me
$ python3 $CBS3D_CODE/tools/watch_run.py run_my_<jobid>
$ tail -f cbs3d_mpi_<jobid>.out
```

Cancel with `scancel <jobid>`. After the job, `sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,State`
reports the run time and the memory used.

## Long runs

The `compute` partition stops a job after 3 days. For longer runs write checkpoints and chain the
jobs:

```console
$ export CBS3D_CHECKPOINT_EVERY=20000
$ bash $T/submit_mpi.sh $CBS3D_SCRATCH/cases/my my 256 nodes 3-00:00:00
```

and continue from the last checkpoint as described in [Restarts](restart.md).

## Good practice on a shared machine

- Test every new case with a short run (small `ntime`, `any` mode, few cores) before asking for
  nodes for days.
- Request the time you need: short jobs start sooner.
- Copy results you keep from scratch to backed-up storage; scratch is not backed up.
