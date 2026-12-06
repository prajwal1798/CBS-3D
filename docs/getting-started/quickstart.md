# Quick start

This page runs the first benchmark, the lid-driven cavity at $Re = 100$, from mesh to validation
plot. It assumes CBS3D is already built ([Installation](../install/index.md)) and takes about ten
minutes on a laptop.

## 1. Set the environment

The run scripts find the code and the programs through four variables. Put them in a file, for
example `~/cbs3d_env.sh`, and load it in every new terminal:

```bash
export CBS3D_ROOT=$HOME/CBS3D                       # the cloned repository
export CBS3D_SERIAL_EXE=$CBS3D_ROOT/build/serial-petsc-release/cbs3d_serial
export CBS3D_MPI_EXE=$CBS3D_ROOT/build/mpi-release/cbs3d_parallel
export OMP_NUM_THREADS=1
```

```console
$ source ~/cbs3d_env.sh
$ ls -l $CBS3D_SERIAL_EXE $CBS3D_MPI_EXE
```

## 2. Run the example

```console
$ cd $CBS3D_ROOT/examples/01_lid_driven_cavity
$ bash run_example.sh 100 0.025 1 ~/cbs3d_runs/ldc_re100
```

The four arguments are the Reynolds number, the element size (0.025 gives 40 × 40 elements in the
plane), the number of MPI ranks (1 means a serial run) and a new folder for the run. The script prints
every command before it runs it:

1. `gmsh` meshes `geometry/ldc_slab.geo`;
2. `tools/cbs_case.sh` writes the case files into `~/cbs3d_runs/ldc_re100/case/serial`;
3. `cbs3d_serial ldc` solves the flow until the velocity residual drops below $10^{-7}$;
4. `postprocess.py` extracts the centreline velocity profiles and plots them against Ghia et al.
   (1982).

To run on four cores instead, give 4 as the third argument; the script then partitions the mesh
and starts `mpirun -np 4 cbs3d_parallel`.

## 3. Look at the results

```text
~/cbs3d_runs/ldc_re100/
├── ldc.msh, gmsh.log                 mesh
├── case/serial/                      case files and the run
│   ├── ldc.par  ldc.plt  ldc.bco  ldc.material  ldc.matprop
│   ├── run.log                       solver output
│   └── output/ldc/                   VTU/PVD fields, residual history
└── ldc_re100_*.png, *.pdf, *.csv     centreline profiles against Ghia et al.
```

Open `case/serial/output/ldc/*.pvd` in ParaView to see the velocity and pressure fields. The
centreline plot should lie on the reference symbols.

## Where next

- [The workflow in detail](../user-guide/workflow.md): what each stage does and how to set up your
  own case.
- [Examples](../examples/index.md): the cylinder wake, the laminar backward-facing step and the
  turbulent step.
- [`.par` reference](../reference/par-file.md): every control in the input file.
