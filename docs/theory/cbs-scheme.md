# The characteristic-based split

The CBS scheme (Zienkiewicz & Codina 1995; Nithiarasu, Codina & Zienkiewicz 2006) advances the
incompressible equations in time in three steps: a momentum prediction without the pressure, a
pressure equation that enforces continuity, and a correction of the velocity by the pressure
gradient. The time discretisation along the characteristics provides the stabilisation of the
convective terms, and the splitting the stabilisation of the pressure.

## Time discretisation along the characteristics

Consider a scalar transport equation $\partial\phi/\partial t + u_j\,\partial\phi/\partial x_j = S$.
Along the characteristic $d\mathbf{x}/dt = \mathbf{u}$ it becomes the ordinary differential equation
$d\phi/dt = S$. Integrating from the foot of the characteristic, $\mathbf{x} - \mathbf{u}\Delta t$,
to $\mathbf{x}$ over one step and expanding the values at the foot in a Taylor series about
$\mathbf{x}$ gives, to second order in $\Delta t$,

$$
\frac{\phi^{n+1} - \phi^n}{\Delta t}
= \left[ -u_j \frac{\partial\phi}{\partial x_j} + S \right]^n
+ \frac{\Delta t}{2}\, u_k \frac{\partial}{\partial x_k}
\left[ u_j \frac{\partial\phi}{\partial x_j} - S \right]^n + O(\Delta t^2) .
$$ (eq-char)

The last term is a streamline diffusion with coefficient $\Delta t\,u_k u_j/2$, derived here from
the time discretisation rather than added as a separate stabilisation. Applied to the momentum
equation {eq}`eq-momentum` in conservative form, with $\phi = u_i$, the convective flux
$\partial(u_j u_i)/\partial x_j$ replaces $u_j\,\partial u_i/\partial x_j$.

## Splitting

The pressure gradient is removed from the momentum equation and an intermediate velocity $u_i^*$
is computed first. With $\Delta u_i^* = u_i^* - u_i^n$, the three steps of the semi-implicit scheme
are:

**Step 1, intermediate momentum**

$$
\frac{\Delta u_i^*}{\Delta t}
= \left[ -\frac{\partial (u_j u_i)}{\partial x_j} + \frac{\partial \tau_{ij}}{\partial x_j}
+ \frac{\Delta t}{2}\, u_k \frac{\partial}{\partial x_k}
\frac{\partial (u_j u_i)}{\partial x_j} \right]^n .
$$ (eq-step1)

**Step 2, pressure**

$$
\Delta t\, \frac{\partial^2 p^{n+1}}{\partial x_i \partial x_i}
= \frac{\partial u_i^*}{\partial x_i} .
$$ (eq-step2)

**Step 3, velocity correction**

$$
u_i^{n+1} = u_i^* - \Delta t \,\frac{\partial p^{n+1}}{\partial x_i} .
$$ (eq-step3)

Taking the divergence of {eq}`eq-step3` and requiring $\partial u_i^{n+1}/\partial x_i = 0$ yields
{eq}`eq-step2`. The pressure is treated implicitly ($\theta_1 = \theta_2 = 1$ in the notation of
Nithiarasu et al. 2006), so the time step is limited only by convection and diffusion, not by a
pressure wave speed. In {eq}`eq-step1` the characteristic term is kept for the convective flux;
its viscous part and the characteristic term of the pressure in {eq}`eq-step3` are of higher order
for the meshes and Reynolds numbers of interest and are omitted.

The energy equation (Step 4) and the turbulence equation are advanced after Step 3 with the
corrected velocity; they are described in [Heat transfer](heat-transfer.md) and
[Turbulence](turbulence.md).

### Why the split stabilises the pressure

Equal-order linear interpolation of velocity and pressure violates the inf–sup condition of a mixed
Galerkin method, and the unsplit method produces checkerboard pressures. In the split scheme the
pressure operator of Step 2 is the continuous Laplacian $\Delta t\,\mathbf{H}$ rather than the
discrete product $\Delta t\,\mathbf{G}^T\mathbf{M}_L^{-1}\mathbf{G}$ of the divergence and gradient
matrices. Their difference acts as a pressure stabilisation proportional to $\Delta t$, which makes
equal-order interpolation usable (Zienkiewicz, Taylor & Nithiarasu 2014, Ch. 3).

## Discrete equations

The Galerkin weak forms use the shape functions $N_a$ as weights; second derivatives are
integrated by parts. Every quantity at level $n$ is interpolated as in {eq}`eq-interp`, and
$\Delta t$ is the element value $\Delta t_e$ (equal for all elements in a time-accurate run).

### Step 1

$$
D_{u,I}\,\bigl(u^*_{i,I} - u^n_{i,I}\bigr) = \sum_{e \ni I} r^{(1),e}_{a,i},
$$

with $D_u$ from {eq}`eq-lumped` and the element residual, for the local node $a$ of the global node
$I$,

$$
\begin{aligned}
r^{(1),e}_{a,i} ={}&
- \int_{\Omega_e} N_a\, \frac{\partial (u_j u_i)}{\partial x_j}\, d\Omega
&& \text{convection}\\
& - \int_{\Omega_e} \frac{\partial N_a}{\partial x_j}\, \tau_{ij}\, d\Omega
+ \int_{\Gamma_e \cap \Gamma} N_a\, \tau_{ij}\, n_j\, d\Gamma
&& \text{diffusion and traction}\\
& - \frac{\Delta t_e}{2} \int_{\Omega_e}
\frac{\partial (u_k N_a)}{\partial x_k}\,
\frac{\partial (u_j u_i)}{\partial x_j}\, d\Omega
&& \text{characteristic stabilisation}
\end{aligned}
$$ (eq-step1-discrete)

all evaluated with $\mathbf{u}^n$. The integrals are exact:

- $\partial(u_j u_i)/\partial x_j = u_j\,\partial u_i/\partial x_j + u_i\,\partial u_j/\partial x_j$
  is a linear field (the gradients are constant), so the convection integral follows from
  {eq}`eq-consistent-load`;
- $\tau_{ij}$ is constant in the element, so the diffusion term equals $-V_e N_{a,j}\tau_{ij}$ and
  the traction on a boundary face of area $A_f$ is $\tau_{ij} n_j A_f/3$ at each of its nodes;
- $\partial(u_k N_a)/\partial x_k = u_k N_{a,k} + N_a\,\partial u_k/\partial x_k$ is linear, so the
  stabilisation is an integral of two linear fields, {eq}`eq-product`.

The stabilisation integrand is the product of $\nabla\!\cdot(\mathbf{u}N_a)$ and
$\nabla\!\cdot(\mathbf{u}u_i)$: this is the matrix $\mathbf{K}_u$ of Liu (2005, App. B), obtained
from the characteristic term of {eq}`eq-step1` by integration by parts with the boundary term
omitted. After the update, the strong velocity boundary conditions are imposed on $\mathbf{u}^*$.

### Step 2

$$
\sum_{e} \Delta t_e\, \mathbf{H}^e\, \mathbf{p}^{n+1} = \mathbf{b},
\qquad
H^e_{ab} = \int_{\Omega_e} \frac{\partial N_a}{\partial x_i}\frac{\partial N_b}{\partial x_i}\,d\Omega
= V_e\, N_{a,i} N_{b,i},
$$ (eq-step2-discrete)

$$
b_a = \sum_{e} \left[ \int_{\Omega_e} \frac{\partial N_a}{\partial x_i}\, u^*_i\, d\Omega
- \int_{\Gamma_e \cap \Gamma} N_a\, u^n_i n_i\, d\Gamma \right]
= \sum_e \left[ N_{a,i}\,\frac{V_e}{4}\sum_{b=1}^4 u^*_{i,b}
- \frac{A_f}{12}\Bigl(\sum_{b \in f} u^n_{i,b} + u^n_{i,a}\Bigr) n_i \right].
$$

The equation follows from the weak form of $\partial u^{n+1}_i/\partial x_i = 0$ with
{eq}`eq-step3` substituted; the boundary flux $u^{n+1}_i n_i$ is approximated by its value at
level $n$. Only fluid elements contribute, and only nodes of fluid elements carry a pressure.
Nodes on pressure boundaries (504, 520) are fixed; a domain without them has the pressure at node
`pnode` fixed, which removes the constant null space of $\mathbf{H}$. The resulting matrix is
symmetric positive definite; it is solved iteratively ([Linear solvers](linear-solvers.md)).

### Step 3

$$
D_{u,I}\,\bigl(u^{n+1}_{i,I} - u^*_{i,I}\bigr)
= - \sum_{e \ni I} \int_{\Omega_e} N_a \frac{\partial p^{n+1}}{\partial x_i}\, d\Omega
= - \sum_{e \ni I} \frac{V_e}{4} \left.\frac{\partial p^{n+1}}{\partial x_i}\right|_e .
$$ (eq-step3-discrete)

For a uniform time step this is $\mathbf{u}^{n+1} = \mathbf{u}^* - \Delta t\,\mathbf{M}_L^{-1}\mathbf{G}\,\mathbf{p}^{n+1}$.
The strong velocity boundary conditions are imposed again, and the velocity in the solid and on the
fluid–solid interface is set to zero.

## One iteration

```text
for n = 0, 1, 2, ...
    compute Δt_e                                   (Time stepping)
    Step 1   u*      from  u^n                     (velocity boundary conditions on u*)
    Step 2   p^{n+1} from  u*                      (pressure boundary conditions)
    Step 3   u^{n+1} from  u*, p^{n+1}             (velocity boundary conditions)
    SA       ν̃^{n+1}, ν_t from u^{n+1}             (if turbulence is on)
    Step 4   T^{n+1} from  T^n, u^{n+1}            (if the energy equation is on)
    convergence test, output
```
