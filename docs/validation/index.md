# Validation

Three levels of evidence support the results of CBS3D:

1. **Verification of the components**: unit tests compare each finite-element kernel and wall
   function with an independently computed exact value.
2. **Verification of the parallel implementation**: the same case run in serial and on any number
   of MPI ranks gives the same result to round-off.
3. **Validation against benchmarks**: the [examples](../examples/index.md) compare the complete
   solver with published reference solutions and measurements.

## Unit tests

Built with `-DCBS3D_BUILD_TESTS=ON` (and `-DCBS3D_BUILD_MPI_TESTS=ON` for the two-rank tests), run
with `ctest` ([Check the installation](../install/verify.md)).

| Test | What it verifies |
|---|---|
| `liu_nithiarasu_element` | Momentum and Spalart–Allmaras element residuals on a skewed tetrahedron with asymmetric nodal fields, against values computed independently from the matrices of Liu (2005, App. B) |
| `sa_neg_negative_branch` | SA-neg transport of negative $\tilde\nu$ in the same element assembly |
| `step4_solid_volumetric_source` | Volumetric source in the energy residual ($Q V_e/4$ per node) and its input rules |
| `wall_distance_exactness` | The accelerated wall-distance search against an exhaustive point-to-triangle search |
| `wall_treatment` | Spalding wall function: sublayer limit $\tau_w \to \rho\nu U/y$, log-layer identity, tangency and dissipation of the wall shear |
| `wall_treatment_nasa_reference` | The wall law against the tabulated form of NASA/TP-2006-214497 |
| `wall_treatment_reynolds_sweep` | Robustness of the $u_\tau$ root solve over a wide range of $Re_y$ |
| `thermal_wall_treatment` | Kader thermal wall function: conductive limit $k_n \to k$, zero-shear limit, positivity |
| `turbulence_wall_topology` | Classification of walls and fluid–solid interfaces on a two-tetrahedron mesh |
| `wall_model_coupling` | The modelled wall traction replaces (not adds to) the viscous boundary term; nodal loads sum to the face load; impermeability by the normal projector |
| `cht_wall_model_coupling` | Wall-model coupling at a fluid–solid interface |
| `bfs_inlet_profile` | Inlet table reading, interpolation and rejection of malformed tables |
| `turbulence_wall_topology_mpi`, `wall_model_coupling_mpi`, `cht_wall_model_coupling_mpi` | The same on two ranks, with the interface or the wall split across the partition |

## Serial and parallel agreement

The partitioning and exchange rules ([Parallel algorithm](../theory/parallel.md)) make every
assembled nodal value independent of the partition. In practice the serial and parallel runs of
the cavity agree to about $10^{-11}$ in the centreline velocities; the remaining difference comes
from the order of floating-point summation and from the pressure solve tolerance.

## Benchmarks

| Example | Physics tested | Reference | Status |
|---|---|---|---|
| [Lid-driven cavity](../examples/01-lid-driven-cavity.md) | steady recirculation, closed domain | Ghia et al. (1982) | coarse mesh compared; mesh study in progress |
| [Cylinder](../examples/02-cylinder.md) | steady wake, periodic shedding, wall forces | Schäfer & Turek (1996) | $Re = 20$ drag within 0.04 %; $Re = 100$ in progress |
| [Laminar step](../examples/03-backward-facing-step.md) | separation and reattachment | Gartling (1990) | in progress |
| [Turbulent step](../examples/04-backward-facing-step-sa.md) | Spalart–Allmaras in separated flow | Nithiarasu & Liu (2006), Denham et al. (1975) | in progress |

```{toctree}
:hidden:

limitations
```
