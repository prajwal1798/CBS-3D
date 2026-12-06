# Algebraic flux correction

## Why

The Galerkin energy residual {eq}`eq-step4` is second-order accurate but not monotone: where the
element Péclet number $\mathrm{Pe}_e = \lvert\mathbf u\rvert h_e/(2\alpha)$ is large and the
temperature changes steeply, it can create new extrema, small over- and undershoots that are
unphysical (a coolant colder than its inlet, for instance). Algebraic flux correction (Zalesak 1979;
Kuzmin & Möller 2005) removes them while keeping the second-order scheme wherever the solution
is smooth. It is switched on with `CBS3D_TEMPERATURE_AFC=1`.

## Construction

Write the assembled residual of Step 4 for a fixed velocity as $r_I = \sum_J A_{IJ}\,T_J + c_I$,
where $\mathbf{A}$ is the discrete convection–stabilisation–conduction operator and $\mathbf{c}$
the sources and fluxes. The rows of $\mathbf{A}$ sum to zero, so the residual can be written as a
sum of pairwise exchanges between neighbouring nodes.

1. **Low-order operator.** For every pair of nodes $(a, b)$ of a fluid element add the graph
   viscosity

   $$
   d_{ab} = \max\bigl(0,\; -A_{ab},\; -A_{ba}\bigr),
   $$

   as a symmetric diffusion $d_{ab}(T_b - T_a)$. The modified operator has non-negative
   off-diagonal coefficients, so the low-order update $T^L$ satisfies a discrete maximum principle:
   no node becomes hotter or colder than its neighbours were.

2. **Antidiffusive fluxes.** The difference between the high- and low-order residuals is a sum of
   pairwise fluxes $f_{ab} = -d_{ab}(T_b - T_a) = -f_{ba}$. Adding all of them recovers the
   Galerkin scheme.

3. **Limiting.** Each flux is multiplied by a correction factor $\alpha_{ab} \in [0, 1]$ computed
   with Zalesak's nodal limiter: the sums of positive and negative fluxes into node $I$ are compared
   with the distance of $T^L_I$ to the largest and smallest temperatures of its neighbours, and the
   factors are reduced just enough that the corrected value stays within that range. Fluxes are
   limited symmetrically, $\alpha_{ab} = \alpha_{ba}$, so energy is conserved exactly.

The corrected update is
$D_{T,I}(T^{n+1}_I - T^n_I) = r^L_I + \sum_{J} \alpha_{IJ} f_{IJ}$. In smooth regions all
$\alpha_{ab} = 1$ and the scheme is the original second-order one; near steep fronts it becomes
locally first order and bounded.

Solid elements are not limited by default: conduction alone satisfies the maximum principle on
acute meshes, and limiting it on obtuse tetrahedra only adds error. `CBS3D_AFC_SOLID=1` extends the
correction to the solid. `CBS3D_AFC_MIN_TEMPERATURE` adds an absolute lower bound.

## Steady problems

With `CBS3D_STEADY_ENERGY=1` the same bounded scheme is solved for the steady state by defect
correction: the low-order system is solved with one preconditioner built once, and the limited
antidiffusive fluxes are updated iteratively, under-relaxed by `CBS3D_STEADY_ENERGY_RELAX`, until
the temperature changes by less than `CBS3D_STEADY_ENERGY_TOL`.

```{note}
The steady implicit flux-corrected solve is more diffusive than the explicit transient scheme on
convection-dominated channel flows; see [Limitations](../validation/limitations.md).
```
