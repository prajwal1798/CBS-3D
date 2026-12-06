# Testing

## Unit tests

```console
$ cmake -S . -B build/tests -DCMAKE_BUILD_TYPE=Release \
      -DCBS3D_BUILD_TESTS=ON -DCBS3D_BUILD_MPI_TESTS=ON \
      -DCBS3D_ENABLE_MPI=ON -DCBS3D_ENABLE_PETSC=ON
$ cmake --build build/tests -j 8
$ ctest --test-dir build/tests --output-on-failure
```

The tests are listed in [Verification and validation](../validation/index.md). A test is a small
program that returns 0 on success; it is registered in `CMakeLists.txt` with

```cmake
cbs3d_add_verification(cbs3d_my_verification
    TEST_NAME my_feature
    SOURCES tests/MyFeatureVerification.cpp src/<module>/MyFeature.cpp ...
)
```

and with the option `MPI` for a two-rank test. Good tests compute the expected value
independently of the production code (by hand, from a formula, or by a slower exact algorithm) and
use asymmetric data, such as a skewed element and unequal nodal values, so that swapped indices or
signs cannot pass.

## Regression runs

Every change to the numerics must leave the existing results unchanged unless the change is meant
to alter them. Before and after the change, run the quick examples with a fixed number of steps
and compare the residual histories and fields:

```console
$ CBS3D_STEPS=200 bash examples/01_lid_driven_cavity/run_example.sh 100 0.025 1 /tmp/before_ser
$ CBS3D_STEPS=200 bash examples/01_lid_driven_cavity/run_example.sh 100 0.025 2 /tmp/before_mpi
```

A pure refactoring must reproduce the residual CSV files bit for bit. A change that alters results
must state why, and show the effect on the affected benchmark.

## Serial–parallel agreement

Run the same case serially and on two or more ranks; the fields must agree to round-off. A
disagreement points to a missing exchange or a value counted twice at a partition boundary.
