# Case files

A CBS3D case is a set of text files with one base name. For a case called `duct`:

| File | Content | Written by |
|---|---|---|
| `duct.par` | solver controls | you (copy from an example) |
| `duct.matprop` | material properties | you |
| `duct.plt` | tetrahedra, node coordinates, boundary faces | `gmsh_to_cbs.py` |
| `duct.bco` | boundary codes used in the mesh | `gmsh_to_cbs.py` |
| `duct.material` | material number of every tetrahedron | `gmsh_to_cbs.py` |
| `duct_rank_XXXX.mpi` | partition data of one MPI rank | `export_rank_local_cbs.py` |

The formats are described in [Reference](../reference/index.md).

## Making a case: `cbs_case.sh`

```console
$ bash $CBS3D_ROOT/tools/cbs_case.sh GEO PAR MATPROP OUT_DIR [--name NAME] [--parts N]
                                     [--clscale S] [--threads T] [--gmsh PATH] [--overwrite]
```

| Argument | Meaning |
|---|---|
| `GEO` | Gmsh geometry (`.geo`) or a finished mesh (`.msh`; then it is not meshed again) |
| `PAR`, `MATPROP` | control and material files, copied unchanged into the case |
| `OUT_DIR` | new folder for the case |
| `--name NAME` | case base name (default: the `.geo` file name) |
| `--parts N` | also write a partition set for `N` MPI ranks (`N` ≥ 2) |
| `--clscale S` | multiply every mesh size by `S` |
| `--threads T` | Gmsh meshing threads |
| `--gmsh PATH` | Gmsh program (default: the one in the active Python environment) |
| `--overwrite` | replace an existing `OUT_DIR` |

It runs four steps and stops at the first failure:

1. `gmsh -3` meshes the geometry (log in `OUT_DIR/mesh/gmsh.log`);
2. `gmsh_to_cbs.py` writes the serial case to `OUT_DIR/serial/`;
3. `mesh_summary.py` checks it (`RESULT: PASS`);
4. with `--parts N`: `export_rank_local_cbs.py` partitions the mesh with METIS and writes
   `OUT_DIR/partitions_N/rank_0000 ... rank_{N-1}`, then `check_partition.py` verifies that
   every rank folder is complete and that all `.mpi` headers agree on the rank numbers, the
   number of ranks and the global mesh size.

```text
OUT_DIR/
├── mesh/NAME.msh, gmsh.log
├── serial/NAME.{par,matprop,plt,bco,material}, mesh_summary.json
└── partitions_8/
    ├── partition_manifest.json, partition_counts.csv
    ├── rank_0000/NAME_rank_0000.{par,matprop,plt,bco,material,mpi}
    ├── ...
    └── rank_0007/NAME_rank_0007.{...}
```

## Another number of ranks later

Partition an existing serial case without meshing again:

```console
$ python3 $CBS3D_ROOT/tools/export_rank_local_cbs.py OUT_DIR/serial/NAME \
      --parts 16 --out-dir OUT_DIR/partitions_16
$ python3 $CBS3D_ROOT/tools/check_partition.py OUT_DIR/partitions_16 NAME 16
```

METIS divides any mesh into any number of parts; aim for at least 20 000 tetrahedra per rank
(fewer and the communication starts to dominate).

## Changing the `.par` file of an existing case

Every rank folder holds its **own copy** of the `.par` and `.matprop` files. After editing the
serial copy, copy it into every rank:

```console
$ for d in OUT_DIR/partitions_8/rank_*; do
      r=$(basename $d)
      cp OUT_DIR/serial/NAME.par $d/NAME_$r.par
  done
```

The solver checks at start-up that all ranks read the same turbulence switch, but not every value,
so never edit one rank alone.
