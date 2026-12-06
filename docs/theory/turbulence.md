# Turbulence

## Spalart–Allmaras model

CBS3D solves the one-equation model of Spalart & Allmaras (1994) in the fully turbulent form
without the trip term ($f_{t2} = 0$), as used by Liu (2005) and Nithiarasu & Liu (2006). The
working variable $\tilde\nu$ obeys

$$
\frac{\partial \tilde\nu}{\partial t} + \frac{\partial (u_j \tilde\nu)}{\partial x_j}
= c_{b1}\,\tilde S\,\tilde\nu
- c_{w1} f_w \left(\frac{\tilde\nu}{d}\right)^2
+ \frac{1}{\sigma}\left[ \frac{\partial}{\partial x_j}\!\left( (\nu + \tilde\nu)\frac{\partial\tilde\nu}{\partial x_j} \right)
+ c_{b2}\,\frac{\partial\tilde\nu}{\partial x_j}\frac{\partial\tilde\nu}{\partial x_j} \right],
$$ (eq-sa)

where $d$ is the distance to the nearest wall. The eddy viscosity and the auxiliary functions are

$$
\nu_t = \tilde\nu\, f_{v1}, \qquad
f_{v1} = \frac{\chi^3}{\chi^3 + c_{v1}^3}, \qquad
\chi = \frac{\tilde\nu}{\nu},
$$

$$
\tilde S = \Omega + \frac{\tilde\nu}{\kappa^2 d^2} f_{v2}, \qquad
f_{v2} = 1 - \frac{\chi}{1 + \chi f_{v1}}, \qquad
\Omega = \lvert \nabla\times\mathbf{u} \rvert,
$$

$$
f_w = g \left( \frac{1 + c_{w3}^6}{g^6 + c_{w3}^6} \right)^{1/6}, \qquad
g = r + c_{w2}\,(r^6 - r), \qquad
r = \min\!\left( \frac{\tilde\nu}{\tilde S \kappa^2 d^2},\, 10 \right),
$$

with $\Omega$ the vorticity magnitude and the constants

| $c_{b1}$ | $c_{b2}$ | $\sigma$ | $\kappa$ | $c_{w1}$ | $c_{w2}$ | $c_{w3}$ | $c_{v1}$ |
|---|---|---|---|---|---|---|---|
| 0.1355 | 0.622 | 2/3 | 0.41 | $c_{b1}/\kappa^2 + (1 + c_{b2})/\sigma$ | 0.3 | 2 | 7.1 |

Boundary conditions: $\tilde\nu = 0$ on walls, $\tilde\nu = r\,\nu$ on inflow boundaries with the
ratio $r$ = `sa_inlet_ratio`, zero normal flux on outlets and symmetry planes.

The SA-neg variant (`turbulence_model` = 1, Allmaras, Johnson & Spalart 2012) modifies the source
and diffusion terms for $\tilde\nu < 0$, so that small negative values produced by the
discretisation decay instead of being clipped.

## Discretisation

Equation {eq}`eq-sa` is advanced after Step 3 with the corrected velocity, explicitly and with the
same lumped diagonal $D_u$ as the momentum equation. Its Galerkin residual follows the matrices of
Liu (2005, App. B): the convection uses the conservative form $\nabla\cdot(\mathbf u\tilde\nu)$
integrated exactly; the characteristic stabilisation is
$-\frac{\Delta t_e}{2}\int \nabla\cdot(\mathbf u N_a)\,\nabla\cdot(\mathbf u\tilde\nu)\,d\Omega$, as
for momentum; production and destruction are weighted with the consistent linear-element integrals
{eq}`eq-consistent-load`. The wall distance $d$ is computed once, exactly, as the distance to the
nearest wall triangle. After each update the eddy viscosity $\nu_t$ updates $\nu_{\mathrm{eff}}$ in
the momentum equation and, optionally, $k_{\mathrm{eff}}$ in the energy equation.

The model requires material mode, because $\chi = \tilde\nu/\nu$ needs the molecular viscosity of
the `.matprop` file.

## Wall function

On meshes whose first node lies outside the viscous sublayer, the wall shear stress is computed
from Spalding's (1961) law of the wall (`CBS3D_SA_WALL_TREATMENT=1`), which covers the sublayer,
the buffer layer and the log layer in one expression:

$$
y^+ = u^+ + e^{-\kappa B}\left[ e^{\kappa u^+} - 1 - \kappa u^+ - \frac{(\kappa u^+)^2}{2}
- \frac{(\kappa u^+)^3}{6} \right],
\qquad
u^+ = \frac{U_p}{u_\tau}, \quad y^+ = \frac{u_\tau y}{\nu},
$$ (eq-spalding)

with $\kappa = 0.41$, $B = 5.2$ (changeable through `CBS3D_WALL_KAPPA` and `CBS3D_WALL_B`), $U_p$
the tangential speed at the first off-wall node and $y$ its wall distance. For given $U_p$ and $y$
the equation is solved for $u_\tau$ by a safeguarded Newton–bisection iteration. On the modelled
wall faces the viscous boundary term of Step 1, $\int N_a \nu_{\mathrm{eff}}(\nabla\mathbf u\cdot\mathbf n)\,d\Gamma$,
is replaced by the wall-law traction $\int N_a\,\tau_w/\rho\;d\Gamma$ with
$\lvert\tau_w\rvert/\rho = u_\tau^2$, directed against the tangential velocity; the wall nodes keep
their tangential velocity and only the normal component is set to zero. At edges and corners the
normal space is spanned by all adjacent wall normals, so no normals are averaged.
