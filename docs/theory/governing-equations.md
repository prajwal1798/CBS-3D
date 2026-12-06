# Governing equations

## Fluid region

The fluid is incompressible and Newtonian with constant properties in each element. Mass
conservation requires the velocity field to be solenoidal,

$$
\frac{\partial u_i}{\partial x_i} = 0 \quad\text{in } \Omega_f .
$$ (eq-continuity)

Momentum conservation, divided by the density $\rho$ and written in conservative form, is

$$
\frac{\partial u_i}{\partial t}
+ \frac{\partial (u_j u_i)}{\partial x_j}
= -\frac{\partial p}{\partial x_i}
+ \frac{\partial \tau_{ij}}{\partial x_j}
\quad\text{in } \Omega_f ,
$$ (eq-momentum)

where $p$ is the kinematic pressure (the thermodynamic pressure divided by $\rho$) and
$\tau_{ij}$ the kinematic deviatoric stress,

$$
\tau_{ij} = \nu_{\mathrm{eff}}
\left( \frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}
- \frac{2}{3}\,\delta_{ij}\,\frac{\partial u_k}{\partial x_k} \right),
\qquad \nu_{\mathrm{eff}} = \nu + \nu_t .
$$ (eq-stress)

$\nu$ is the molecular kinematic viscosity and $\nu_t$ the eddy viscosity of the turbulence model
($\nu_t = 0$ for laminar flow). The divergence term in {eq}`eq-stress` vanishes for an exactly
solenoidal field; it is retained because the discrete velocity is solenoidal only in the weak sense
of the projection. No body force is included: buoyancy is not modelled
([Limitations](../validation/limitations.md)).

## Energy equation

In the fluid, temperature is transported by convection and conduction,

$$
\rho c_p \left( \frac{\partial T}{\partial t} + u_j \frac{\partial T}{\partial x_j} \right)
= \frac{\partial}{\partial x_j}\!\left( k_{\mathrm{eff}} \frac{\partial T}{\partial x_j} \right) + Q
\quad\text{in } \Omega_f ,
$$ (eq-energy-fluid)

with $k_{\mathrm{eff}} = k + \rho c_p \nu_t / Pr_t$ when the turbulent conductivity is switched on
($Pr_t$ is the turbulent Prandtl number), otherwise $k_{\mathrm{eff}} = k$. Viscous dissipation and
pressure work are neglected, which is consistent with incompressible, low-speed flow.

In the solid the velocity is zero and only conduction remains,

$$
\rho c_p \frac{\partial T}{\partial t}
= \frac{\partial}{\partial x_j}\!\left( k \frac{\partial T}{\partial x_j} \right) + Q
\quad\text{in } \Omega_s .
$$ (eq-energy-solid)

## Fluid–solid interface

On the interface $\Gamma_{fs} = \partial\Omega_f \cap \partial\Omega_s$ the velocity vanishes
(no slip), and temperature and normal heat flux are continuous:

$$
\mathbf{u} = \mathbf{0}, \qquad
T_f = T_s, \qquad
k_f \frac{\partial T_f}{\partial n} = k_s \frac{\partial T_s}{\partial n}
\qquad\text{on } \Gamma_{fs} .
$$ (eq-interface)

The finite-element discretisation satisfies the last two conditions without any explicit coupling
term ([Heat transfer](heat-transfer.md)).

## Boundary conditions

On the outer boundary $\Gamma$ each face carries one of the conditions listed in
[Boundary codes](../reference/boundary-codes.md). In mathematical form they are:

| Type | Condition |
|---|---|
| Prescribed velocity (inlets, moving and fixed walls) | $u_i = \bar u_i$ |
| Symmetry | $u_j n_j = 0$, zero tangential traction, $\partial T/\partial n = 0$ |
| Pressure outlet | $p = \bar p$; traction-free in the weak form |
| Prescribed temperature | $T = \bar T$ |
| Heat flux | $k\,\partial T/\partial n = q''$ (positive into the domain) |
| Adiabatic | $\partial T/\partial n = 0$ (natural condition) |

## Non-dimensional form

With a reference length $L$ and velocity $U$, the scaling $x_i^* = x_i/L$, $u_i^* = u_i/U$,
$t^* = tU/L$, $p^* = p/U^2$ turns {eq}`eq-momentum` into the same equation with $\nu$ replaced by
$1/Re$, $Re = UL/\nu$. CBS3D's non-dimensional mode solves exactly this form. A non-dimensional
energy equation, $\partial T/\partial t + u_j \partial T/\partial x_j = \nabla^2 T/(Re\,Pr)$, is
obtained in material mode with $\rho = c_p = 1$, $\mu = 1/Re$, $k = 1/(Re\,Pr)$.
