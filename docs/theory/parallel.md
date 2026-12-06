# Parallel algorithm

`cbs3d_parallel` distributes the mesh over $P$ MPI processes (ranks) by domain decomposition. The
algorithm is designed so that the parallel result equals the serial result to round-off for any
$P$.

## Partition

The tetrahedra are divided into $P$ parts by METIS (through Gmsh), which minimises the number of
cut faces while balancing the element count. Every element belongs to exactly one rank; no element
is duplicated. A node shared by elements of several ranks is **owned** by the lowest-numbered of
them and is a **ghost** on the others. Each rank stores its elements, its owned nodes and its ghost
nodes, numbered owned first; the `.mpi` file lists, for each neighbouring rank $q$, the owned nodes
whose copies $q$ holds as ghosts (sent to $q$) and the ghosts owned by $q$ (received from $q$).

## Assembly with element ownership

Because elements are not duplicated, each element integral is computed exactly once. A node on a
partition boundary, however, receives contributions from elements on several ranks. Every assembled
nodal quantity $r_I$ (a residual, a diagonal $D_I$, a mass) is completed in two exchanges:

1. **reverse exchange** (ghost → owner): each rank sends the partial sums at its ghost nodes to the
   owners, which add them to their own partial sums. The owner now holds the complete
   $r_I = \sum_{e \ni I} r^e_I$;
2. the owner performs the nodal update ($u^*_I$, $T^{n+1}_I$, ...);
3. **forward exchange** (owner → ghost): the updated owner value is copied to every ghost.

Since the reverse exchange adds exactly the contributions of the missing elements, the result does
not depend on the partition. Quantities that are minima rather than sums, such as the nodal time
step of local time stepping, are reduced with a minimum instead of a sum, so that both sides of a
cut advance a node with the same step.

## One parallel iteration

```text
Step 1   element residuals          → reverse sum → owner update u* → boundary conditions → forward copy
Step 2   PETSc matrix and right-hand side on owned rows (assembled from element contributions)
         distributed CG + BoomerAMG                                → forward copy of p
Step 3   element pressure gradients → reverse sum → owner update u^{n+1} → boundary conditions → forward copy
SA       as Step 1 for ν̃
Step 4   as Step 1 for T  (with flux correction: limiter bounds also exchanged)
norms    global reductions (MPI_Allreduce) over owned nodes only
```

Global sums (residual norms, forces, mass flows) count owned nodes and owned faces only, so no
value is counted twice.

## Scaling

The computation of a rank is proportional to its number of elements, $N/P$; the data it exchanges
to the number of nodes on its partition surface, which for compact parts scales as
$(N/P)^{2/3}$. The ratio of communication to computation therefore grows as $(N/P)^{-1/3}$ when
$P$ increases at fixed $N$: strong scaling remains efficient while each rank holds a few tens of
thousands of elements. The pressure solve adds global reductions in every conjugate-gradient
iteration and the coarse levels of the multigrid hierarchy, which limit scaling at very large $P$.
