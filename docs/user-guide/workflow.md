# The workflow

Every CBS3D calculation passes through the same chain of files:

```text
 geometry.geo ──gmsh──▶ mesh.msh ──cbs_case.sh──▶ serial/NAME.{plt,bco,material,par,matprop}
                                        │
                                        └─(--parts N)──▶ partitions_N/rank_XXXX/NAME_rank_XXXX.{…,mpi}
                                                                      │
          cbs3d_serial NAME  ◀── serial case               mpirun -np N cbs3d_parallel NAME partitions_N
                 │                                                    │
                 └──────────────▶ output/NAME/ (VTU, PVD, CSV) ◀──────┘
```

## 1. Geometry and mesh

Write a Gmsh `.geo` file, or build the geometry in the Gmsh window and save it. Two things matter
to CBS3D:

- every boundary surface belongs to a `Physical Surface` whose number is a CBS3D **boundary code**
  (for example 530 for a no-slip wall, 520 for a pressure outlet);
- every volume belongs to a `Physical Volume` named `fluid` or `solid`.

See [Meshing with Gmsh](meshing.md).

## 2. Control and material files

Copy the `.par` and `.matprop` files of the example closest to your problem and change them:

- `.par`: the solver controls (Reynolds number, time stepping, energy equation, turbulence, output),
  described line by line in the [`.par` reference](../reference/par-file.md);
- `.matprop`: density, specific heat, conductivity, viscosity and heat source of each material,
  see [`.matprop`](../reference/matprop.md).

## 3. Case files

```console
$ bash $CBS3D_ROOT/tools/cbs_case.sh my.geo my.par my.matprop ~/runs/my_case --parts 8
```

`cbs_case.sh` runs Gmsh, converts the mesh, checks it, and with `--parts N` writes `N` rank folders
for an MPI run. See [Case files](case-files.md).

## 4. Run

```console
$ cd ~/runs/my_case && mkdir run_np8 && cd run_np8
$ mpirun -np 8 $CBS3D_MPI_EXE my ../partitions_8 | tee run.log
```

See [Running a case](running.md), and [Running on SUNBIRD2](sunbird2-jobs.md) for the cluster.

## 5. Results

Fields go to `output/<name>/` as VTU/PVD files for ParaView, with the residual history, forces and
probe signals as CSV files. See [Monitoring a run](monitoring.md) and
[Post-processing](postprocessing.md).

## Recommended practice

1. **Start coarse.** Run the case on a coarse mesh (`--clscale 2`) first and check the boundary
   codes in ParaView before spending hours on a fine mesh.
2. **Check with a short run.** `CBS3D_STEPS=200` in the example scripts, or a small `ntime`,
   tests the whole chain in minutes.
3. **Refine.** Results are only meaningful when they no longer change with the mesh: run at least
   three meshes, each about twice as fine as the previous one.
4. **Keep a record.** For every run keep the `.par`, `.matprop`, the `.geo`, the Git commit
   (`git rev-parse --short HEAD`) and the solver log.
