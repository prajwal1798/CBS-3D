# PETSc and hypre from source

Use this page when the package manager has no suitable PETSc (another Linux distribution, an older
system, or a cluster without a PETSc module). The result is a private installation that only
CBS3D uses.

## Requirements

A C/C++ compiler, MPI with its compiler wrappers `mpicc` and `mpicxx`, Python 3, `make` and an
internet connection (PETSc downloads hypre and METIS while it configures).

```console
$ mpicc --version && mpicxx --version
```

## Build

```console
$ git clone --depth 1 -b release https://gitlab.com/petsc/petsc.git ~/software/petsc-src
$ cd ~/software/petsc-src
$ ./configure --prefix=$HOME/software/petsc PETSC_ARCH=arch-opt \
      --with-cc=mpicc --with-cxx=mpicxx --with-fc=0 \
      --with-debugging=0 COPTFLAGS=-O3 CXXOPTFLAGS=-O3 \
      --with-shared-libraries=1 \
      --download-f2cblaslapack --download-hypre --download-metis --download-parmetis
$ make PETSC_DIR=$PWD PETSC_ARCH=arch-opt all
$ make PETSC_DIR=$PWD PETSC_ARCH=arch-opt install
```

| Option | Why |
|---|---|
| `--with-cc=mpicc --with-cxx=mpicxx` | PETSc and CBS3D must use the same MPI. |
| `--with-fc=0` | No Fortran compiler is needed. |
| `--with-debugging=0`, `-O3` | Optimised library; a debug PETSc is several times slower. |
| `--download-hypre` | BoomerAMG algebraic multigrid for the pressure equation. |
| `--download-metis --download-parmetis` | Graph partitioning used by PETSc. |
| `--download-f2cblaslapack` | Portable BLAS/LAPACK; replace by `--with-blaslapack-dir` to use an optimised one. |

## Use it

```console
$ export PETSC_DIR=$HOME/software/petsc
$ unset PETSC_ARCH
$ export LD_LIBRARY_PATH=$PETSC_DIR/lib:$LD_LIBRARY_PATH
$ export CC=mpicc CXX=mpicxx
$ cmake --preset mpi-release && cmake --build build/mpi-release -j 8
```

Put the first three lines in `~/cbs3d_env.sh`. Setting `CC` and `CXX` to the MPI wrappers makes
CMake compile CBS3D with the same compiler and MPI that built PETSc.
