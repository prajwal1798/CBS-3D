# Check the installation

## 1. Programs and libraries

```console
$ source ~/cbs3d_env.sh
$ ls -l $CBS3D_SERIAL_EXE $CBS3D_MPI_EXE
$ ldd $CBS3D_MPI_EXE | grep -E "petsc|HYPRE|libmpi"
```

Every library must resolve to a path; `not found` means the environment (usually `PETSC_DIR` or
`LD_LIBRARY_PATH`) differs from the one used for the build.

## 2. Unit tests

The test suite checks the finite-element kernels, the turbulence wall functions and the MPI
wall-model coupling against exact or published values. Build and run it once:

```console
$ cd $CBS3D_ROOT
$ cmake -S . -B build/tests -DCMAKE_BUILD_TYPE=Release \
      -DCBS3D_BUILD_TESTS=ON -DCBS3D_BUILD_MPI_TESTS=ON \
      -DCBS3D_ENABLE_MPI=ON -DCBS3D_ENABLE_PETSC=ON
$ cmake --build build/tests -j 8
$ ctest --test-dir build/tests --output-on-failure
...
100% tests passed, 0 tests failed out of 15
```

## 3. A two-minute run

`CBS3D_STEPS` makes any example stop after the given number of steps. It checks the complete chain
(Gmsh, case files, partitioning, serial and MPI solver, post-processing) without waiting for
convergence; the plots of such a run are not meaningful.

```console
$ cd $CBS3D_ROOT/examples/01_lid_driven_cavity
$ CBS3D_STEPS=200 bash run_example.sh 100 0.025 1 /tmp/cbs3d_check_serial
$ CBS3D_STEPS=200 bash run_example.sh 100 0.025 2 /tmp/cbs3d_check_mpi
```

Both end with `DONE`. The serial and the two-rank results agree to round-off.
