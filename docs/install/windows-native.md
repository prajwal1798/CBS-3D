# Windows, native (MSYS2)

This route builds `cbs3d_serial` as a Windows program with the MSYS2 **UCRT64** toolchain (GCC,
OpenMP and a PETSc package). It needs no Linux layer. MPI runs (`cbs3d_parallel`) are not built
natively; use [WSL2](windows-wsl2.md) for them.

```{important}
Use the **MSYS2 UCRT64** terminal for every command on this page. Do not mix it with PowerShell,
the Visual Studio prompt or WSL in the same build: the toolchains are not compatible.
```

## 1. Install MSYS2

Download the installer from [msys2.org](https://www.msys2.org) and install to the default
`C:\msys64`. Start **MSYS2 UCRT64** from the Start menu and update it (the terminal may close
once; start it again and repeat until nothing is left to update):

```console
$ pacman -Syu
```

## 2. Packages

```console
$ pacman -S --needed git \
      mingw-w64-ucrt-x86_64-gcc \
      mingw-w64-ucrt-x86_64-cmake \
      mingw-w64-ucrt-x86_64-ninja \
      mingw-w64-ucrt-x86_64-petsc \
      mingw-w64-ucrt-x86_64-python \
      mingw-w64-ucrt-x86_64-python-pip \
      mingw-w64-ucrt-x86_64-python-numpy \
      mingw-w64-ucrt-x86_64-python-matplotlib
```

The MSYS2 PETSc package is built without MPI (PETSc calls this MPIUNI); the CMake configuration
detects this and builds the serial program without an MPI library.

## 3. Gmsh

Install the Gmsh Python package into the MSYS2 Python:

```console
$ python -m pip install gmsh
$ gmsh --version
```

If the pip package is not available for your Python version, download the Windows SDK of Gmsh from
[gmsh.info](https://gmsh.info), unpack it (for example to `C:\gmsh`) and pass its program to the
scripts with `GMSH=/c/gmsh/bin/gmsh.exe`.

## 4. Build

The preset `local-msys2-petsc` holds the complete MSYS2 configuration (compiler, PETSc location
and layout):

```console
$ git clone https://github.com/prajwal1798/CBS-3D.git ~/CBS3D
$ cd ~/CBS3D
$ cmake --preset local-msys2-petsc
$ cmake --build build/local-msys2-petsc
```

The program is `build/local-msys2-petsc/cbs3d_serial.exe`; the preset also builds the unit tests
(`ctest --test-dir build/local-msys2-petsc`). The MSYS2 PETSc has no hypre, so the PETSc pressure
solver uses PETSc's own algebraic multigrid (GAMG) instead of BoomerAMG; CBS3D selects it
automatically.

If MSYS2 is not installed in `C:\msys64`, edit the paths in the preset, or configure by hand:

```console
$ PETSC_DIR=/ucrt64 PETSC_ARCH=dto cmake -S . -B build/msys2 -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCBS3D_ENABLE_OPENMP=ON -DCBS3D_ENABLE_MPI=OFF -DCBS3D_ENABLE_PETSC=ON
```

For a build without PETSc (built-in conjugate-gradient pressure solver only) use
`-DCBS3D_ENABLE_PETSC=OFF`.

## 5. Run

The run scripts are Bash scripts and run unchanged in the UCRT64 terminal. Set
`CBS3D_SERIAL_EXE` to the `.exe` and use one rank (third argument 1):

```console
$ export CBS3D_ROOT=~/CBS3D
$ export CBS3D_SERIAL_EXE=$CBS3D_ROOT/build/local-msys2-petsc/cbs3d_serial.exe
$ bash examples/01_lid_driven_cavity/run_example.sh 100 0.025 1 ~/runs/ldc_re100
```

## Path rules

| Shell | Path to `C:\Users\me\runs` |
|---|---|
| MSYS2 UCRT64 | `/c/Users/me/runs` |
| Windows | `C:\Users\me\runs` |

Quote paths that contain spaces, and use forward slashes in Bash commands. A build folder made by
one toolchain or generator must not be reused by another: delete it and configure again.
