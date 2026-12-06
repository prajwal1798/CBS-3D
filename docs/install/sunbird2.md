# SUNBIRD2 cluster

SUNBIRD2 is the Supercomputing Wales / SA2C cluster at Swansea. CBS3D is installed once in your
home folder; runs go to project scratch. Everything cluster-specific lives in **one** file,
`~/cbs3d_env.sh`, which every job script loads.

| Item | Value |
|---|---|
| Compute node | 2 × 64 cores (128 physical cores), 773 GB memory |
| Partition | `compute`, time limit 3 days |
| Toolchain | `gnu/13.5.0-x86_64`, `mpi/openmpi/5.0.10-gnu-13.5.0-ucx-mt-x86_64`, `cmake/3.31.10` |
| PETSc | not provided as a module: build it once in your home folder (step 3) |
| Gmsh | pip package in a Python environment (step 2) |

```{note}
Module names change when the cluster software is updated. Check them with
`module avail gnu mpi cmake python` and correct them in `~/cbs3d_env.sh` only.
```

## 1. Get the code

Log in to a SUNBIRD2 login node and clone into your home folder (backed up):

```console
$ mkdir -p ~/CBS3D_SB2 && cd ~/CBS3D_SB2
$ git clone https://github.com/prajwal1798/CBS-3D.git code
```

## 2. Python environment with Gmsh

```console
$ module load python/3.14.6
$ python3 -m venv ~/venvs/cbs
$ ~/venvs/cbs/bin/pip install gmsh numpy matplotlib
```

## 3. Build PETSc with hypre (once, about 30 minutes)

The recipe builds an optimised PETSc with hypre, METIS and ParMETIS into
`~/software/petsc-sb2`. It downloads packages, so it runs on the login node:

```console
$ mkdir -p ~/software && cd ~/software
$ nohup bash ~/CBS3D_SB2/code/jobs/sunbird/templates/build_petsc_sunbird2.sh \
      > build_petsc_sb2.log 2>&1 &
$ tail -f build_petsc_sb2.log
```

It has finished when the log ends with `PETSC BUILD DONE`.

## 4. Environment file

```console
$ cp ~/CBS3D_SB2/code/jobs/sunbird/templates/sunbird_env.sh.example ~/cbs3d_env.sh
$ nano ~/cbs3d_env.sh
```

Edit two lines: your project code in `CBS3D_SCRATCH` and in `SBATCH_ACCOUNT`. Slurm reads the
account from `SBATCH_ACCOUNT`, so none of the job scripts contains a project code. The file sets:

```bash
module load gnu/13.5.0-x86_64 mpi/openmpi/5.0.10-gnu-13.5.0-ucx-mt-x86_64 cmake/3.31.10 python/3.14.6
export PETSC_DIR="$HOME/software/petsc-sb2"
source "$HOME/venvs/cbs/bin/activate"
export CBS3D_CODE="$HOME/CBS3D_SB2/code"
export CBS3D_SERIAL_EXE="$CBS3D_CODE/build/serial-petsc-release/cbs3d_serial"
export CBS3D_MPI_EXE="$CBS3D_CODE/build/mpi-release/cbs3d_parallel"
export CBS3D_SCRATCH="/scratch/YOUR_PROJECT/$USER"
export SBATCH_ACCOUNT="YOUR_PROJECT"
```

## 5. Build CBS3D

```console
$ bash ~/CBS3D_SB2/code/jobs/sunbird/templates/build_cbs3d.sh 8
OK   serial-petsc-release
OK   mpi-release
```

The script loads `~/cbs3d_env.sh`, builds both programs with the MPI compiler wrappers that built
PETSc, and lists the PETSc, MPI and hypre libraries they use. Run it again after every
`git pull`.

## 6. First job

```console
$ source ~/cbs3d_env.sh
$ mkdir -p $CBS3D_SCRATCH/ldc && cd $CBS3D_SCRATCH/ldc
$ sbatch --array=0 $CBS3D_CODE/examples/01_lid_driven_cavity/run_sunbird2.slurm
$ squeue --me
```

Array task 0 is the cavity at $Re = 100$ on the coarse mesh with 32 MPI ranks. Its output is in
`$CBS3D_SCRATCH/ldc/re100_h40/` and the job log in `cbs3d_ldc_<job>_0.out`. Running your own cases
on the cluster is described in [Running on SUNBIRD2](../user-guide/sunbird2-jobs.md).

## Rules for the shared system

- Build and edit on the login node; never run the solver there.
- Keep code in `$HOME`, runs in `$CBS3D_SCRATCH`. Scratch is not backed up: copy results you
  need to keep.
- Do not commit `~/cbs3d_env.sh`, user names, project codes or paths to the repository.
