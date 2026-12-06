# Time stepping

## Stability limit

The explicit Steps 1 and 4 are stable when the time step of each element satisfies both a
convective and a diffusive limit. CBS3D uses

$$
\Delta t_e = c\, \min\!\left( \frac{h_e}{\lvert \mathbf{u}_e \rvert},\;
\frac{h_e^2}{2 D_e} \right),
$$ (eq-dt)

where $c$ is the safety factor `csafm` of the `.par` file, $h_e$ a characteristic length of the
element, $\lvert\mathbf{u}_e\rvert$ a representative speed and $D_e$ the largest diffusivity of the
element:

| Mode | $D_e$ |
|---|---|
| non-dimensional | $1/Re$ |
| material mode, fluid | $\max(\nu_{\mathrm{eff}}, \alpha_{\mathrm{eff}})$, with $\nu_{\mathrm{eff}} = \nu + \nu_t$ and $\alpha_{\mathrm{eff}} = k_{\mathrm{eff}}/(\rho c_p)$ |
| material mode, solid | $\alpha = k/(\rho c_p)$ |

The length $h_e$ is selected by `htype`: (1) a geometric length of the tetrahedron; (2) the length of
the element along the local flow direction, which is smaller for elements stretched across the
flow; (3) the geometric length with the speed taken at the element centroid.

## Global, local and fixed steps

**Global step** (`ilots` = 0, and every transient run): all elements use the smallest value,
$\Delta t = \min_e \Delta t_e$. This is the time-accurate mode.

**Local step** (`ilots` = 1 or 2, steady runs): every element advances with its own
$\Delta t_e$. The iteration is then no longer time-accurate, but its fixed point is the same steady
solution of the discrete equations, apart from the dependence of the characteristic stabilisation
on $\Delta t_e$. Since small elements no longer dictate the step of large ones, the steady state is
reached in far fewer iterations on graded meshes.

In the parallel program the local step field is *frozen* between refreshes: it is recomputed only
when some element's frozen step exceeds a fraction (`CBS3D_LTS_REFRESH_MARGIN`, 0.8 by default) of
its current stable value, for example because the velocity or the eddy viscosity has grown. Each
refresh also rebuilds the pressure matrix, whose coefficients contain $\Delta t_e$
({eq}`eq-step2-discrete`). Two further controls make the local-step iteration more robust:
`CBS3D_LTS_MAX_RATIO` limits the ratio of the largest to the smallest local step, and
`CBS3D_LTS_MONOTONE` lets the frozen steps only decrease at a refresh.

**Fixed step** (`dtfixed` = 1 or `ilots` ≤ −1): every element uses `dtfix`. `dtfix_end` applies
the fixed step only during the first iterations of a run, which helps the start from rest.

## Nodal steps and blending

Besides the element steps, a nodal step is computed from the same limits with nodal lengths. With
`beta_opt` = 1 the nodal step is blended between its convective and diffusive values with the
weight $\beta_I = \Delta t_{\mathrm{diff},I} / (\Delta t_{\mathrm{adv},I} + \Delta t_{\mathrm{diff},I})$;
with `rem_deltp` = 1 a nodal step may only decrease from one iteration to the next.

## Convergence to a steady state

After every iteration the solver evaluates, for each field $\phi \in \{u, v, w, p, T\}$, the
relative change

$$
R_\phi = \frac{\lVert \phi^{n+1} - \phi^n \rVert_2}{\lVert \phi^{n+1} \rVert_2 + \epsilon},
$$

over the nodes where the field is active (velocity on fluid nodes away from the solid, pressure on
fluid nodes, temperature everywhere). A steady run stops when the velocity change and, if
requested, the temperature, pressure and turbulence changes all fall below their tolerances, but
not before `steady_min_iterations` iterations.
