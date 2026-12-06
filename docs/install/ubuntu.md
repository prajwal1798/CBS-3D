# Ubuntu and other Linux

Tested on Ubuntu 24.04 LTS and 26.04 LTS. Debian 12 and later work the same way. For other
distributions install the same packages under their local names, or build PETSc from source
([PETSc and hypre from source](from-source.md)).

## 1. System packages

```console
$ sudo apt update
$ sudo apt install -y build-essential cmake git pkg-config \
      openmpi-bin libopenmpi-dev \
      petsc-dev libhypre-dev \
      python3 python3-venv python3-pip
```

`petsc-dev` is the PETSc library built against Open MPI with hypre enabled. It is installed
under `/usr/lib/petscdir/petsc<version>/x86_64-linux-gnu-real`.

Check the compiler, MPI and PETSc:

```console
$ g++ --version | head -1
$ mpirun --version | head -1
$ ls -d /usr/lib/petscdir/petsc*/x86_64-linux-gnu-real
```

## 2. Python environment with Gmsh

The case scripts need the Gmsh Python package (it also provides the `gmsh` program) together with
NumPy and Matplotlib. Keep them in their own environment:

```console
$ python3 -m venv ~/venvs/cbs
$ ~/venvs/cbs/bin/pip install --upgrade pip
$ ~/venvs/cbs/bin/pip install gmsh numpy matplotlib
$ ~/venvs/cbs/bin/gmsh --version
```

```{note}
Do not use the `gmsh` package from `apt` for CBS3D cases: it is built without Netgen, so the
3D algorithm used by several example geometries (`Mesh.Algorithm3D = 4`) fails.
```

## 3. Get the code

```console
$ git clone https://github.com/prajwal1798/CBS-3D.git ~/CBS3D
$ cd ~/CBS3D
```

## 4. Build

PETSc is located through `PETSC_DIR`:

```console
$ export PETSC_DIR=$(ls -d /usr/lib/petscdir/petsc*/x86_64-linux-gnu-real | head -1)
$ cmake --preset serial-petsc-release
$ cmake --build build/serial-petsc-release -j 8
$ cmake --preset mpi-release
$ cmake --build build/mpi-release -j 8
```

Each build takes two to five minutes. The programs are:

```text
build/serial-petsc-release/cbs3d_serial
build/mpi-release/cbs3d_parallel
```

## 5. Environment file

Create `~/cbs3d_env.sh` so that every terminal and every run script finds the same tools:

```bash
# ~/cbs3d_env.sh  --  load with:  source ~/cbs3d_env.sh
export CBS3D_ROOT=$HOME/CBS3D
export CBS3D_SERIAL_EXE=$CBS3D_ROOT/build/serial-petsc-release/cbs3d_serial
export CBS3D_MPI_EXE=$CBS3D_ROOT/build/mpi-release/cbs3d_parallel
export PETSC_DIR=$(ls -d /usr/lib/petscdir/petsc*/x86_64-linux-gnu-real | head -1)
export OMP_NUM_THREADS=1
source $HOME/venvs/cbs/bin/activate
```

## 6. Check the installation

Continue with [Check the installation](verify.md): the unit tests and a two-minute test run.
