# Mesh and partition files

These files are written by the case scripts; you rarely edit them, but knowing their layout helps
when checking a case or writing your own converter. All numbering is 1-based.

## `.plt`: the mesh

```text
     37084     11577     19494                        nelem npoin nboun
         1      4367      2962      9502      4159    element  n1 n2 n3 n4      (nelem lines)
         ...
         1 0.0000000000000000e+00 1.0000000000000000e+00 0.0000000000000000e+00
         ...                                          node  x y z               (npoin lines)
      4367      2962      4159         1       530    n1 n2 n3  parent  code    (nboun lines)
```

1. **Header**: number of tetrahedra, nodes and boundary faces.
2. **Elements**: element number and its four nodes, ordered so that the volume is positive (Gmsh
   writes them so); the solver stops at an element with zero or negative volume.
3. **Nodes**: node number and coordinates.
4. **Boundary faces**: the three nodes of a boundary triangle, the tetrahedron it belongs to and its
   boundary code.

## `.bco`: boundary codes

```text
         4         0            number of codes, (unused flag)
       506       506            code in the .plt   condition applied
       507       507
       520       520
       530       530
```

Each line maps a code in the `.plt` file to the condition the solver applies. The converter writes
the identity map; changing the second column re-labels a boundary without meshing again.

## `.material`: element materials

```text
         1      4367      2962      9502      4159     0      element n1 n2 n3 n4 material
```

One line per tetrahedron, with the same connectivity as the `.plt` file and the material number
(0 fluid, 1 solid, ...), which selects the row of the `.matprop` file.

## `.mpi`: partition of one rank

Every rank folder of a parallel case holds the same files as a serial case, restricted to the
elements of that rank, plus `NAME_rank_XXXX.mpi`:

```text
CBS3D_MPI_PARTITION 1                 format version
PARTITION 1 0 2                       partition (1-based), MPI rank (0-based), number of ranks
GLOBAL 37084 11577 19494              global elements, nodes, boundary faces
LOCAL 18542 5763 5763 0 9596          local elements, local nodes, owned nodes, ghost nodes, local faces
NODES
1 1 0                                 local node, global node, owning rank   (one line per local node)
...
ELEMENTS
1 1                                   local element, global element          (one line per local element)
...
NEIGHBOURS 1                          number of neighbouring ranks
NEIGHBOUR 1 60 0                      rank, nodes sent to it, nodes received from it
SEND 189 190 521 ...                  local nodes this rank owns and the neighbour holds as ghosts
RECV                                  local ghost nodes owned by the neighbour
END
```

The partitioning rules that make the parallel result identical to the serial one:

1. Each element belongs to exactly one rank (no duplicated elements).
2. A node is owned by the lowest-numbered rank that has an element touching it; on the other ranks
   it is a ghost.
3. Local nodes are numbered owned nodes first, then ghosts, each in ascending global order.
4. A rank keeps the boundary faces whose parent element it holds.

See [Parallel algorithm](../theory/parallel.md) for how the solver uses these lists.

## Partition summary files

`partitions_N/partition_manifest.json` records the global mesh size, the consistency checks of
the export and the load balance; `partition_counts.csv` lists the elements, owned nodes and ghost nodes of every rank,
which shows the load balance.
