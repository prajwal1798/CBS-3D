# Heat transfer and conjugate heat transfer

## Step 4: the energy equation

The energy equations {eq}`eq-energy-fluid` and {eq}`eq-energy-solid` are discretised over the whole
domain $\Omega = \Omega_f \cup \Omega_s$ with one temperature unknown per node. The update is
explicit:

$$
D_{T,I}\,\bigl(T^{n+1}_I - T^n_I\bigr) = \sum_{e \ni I} r^{(4),e}_a ,
$$

with $D_T$ from {eq}`eq-lumped`. The element residual, for local node $a$, is

$$
\begin{aligned}
r^{(4),e}_a ={}&
- (\rho c_p)_e \int_{\Omega_e} N_a\, u^{n+1}_j \frac{\partial T^n}{\partial x_j}\, d\Omega
&& \text{convection (fluid)}\\
& - \frac{\Delta t_e}{2}\,(\rho c_p)_e\, V_e\,
(\bar{\mathbf u}\cdot\nabla N_a)\,(\bar{\mathbf u}\cdot\nabla T^n)
&& \text{characteristic stabilisation (fluid)}\\
& - k_{\mathrm{eff},e}\, V_e\, \nabla N_a \cdot \nabla T^n
&& \text{conduction (fluid and solid)}\\
& + Q_e\,\frac{V_e}{4}
&& \text{volumetric source}\\
& + \sum_{f \subset \Gamma_{q}} q''\,\frac{A_f}{3}
&& \text{wall heat flux}
\end{aligned}
$$ (eq-step4)

where $\mathbf{u}^{n+1}$ is the corrected velocity of Step 3, $\bar{\mathbf u}$ its average over the
element, $\nabla T^n$ the constant element gradient {eq}`eq-grad`, $Q_e$ the source of the element
and $\Gamma_q$ the faces with code 532. The convection integral is evaluated exactly with
{eq}`eq-consistent-load`:

$$
\int_{\Omega_e} N_a\, \mathbf{u}^{n+1}\!\cdot\nabla T^n\, d\Omega
= \frac{V_e}{20}\Bigl(\sum_{b=1}^4 \mathbf{u}^{n+1}_b + \mathbf{u}^{n+1}_a\Bigr)\cdot \nabla T^n .
$$

The stabilisation term is the scalar form of the characteristic correction {eq}`eq-char`. Nodes on
boundaries with a prescribed temperature (501, 502, 503, 508, 510, 511) keep that value.

## Conjugate coupling

At a node on the fluid–solid interface, $D_{T,I}$ sums the heat capacities of the adjacent fluid
and solid elements and the residual sums the conduction of both. The update therefore enforces the
balance of the heat conducted from the solid and carried away by the fluid at the shared node, and
the temperature is single-valued there. Continuity of temperature and of normal heat flux,
{eq}`eq-interface`, hold in the weak sense of the Galerkin method without an interface condition,
an iteration between solvers or a heat-transfer coefficient. This is the monolithic treatment of
conjugate heat transfer.

## Volumetric sources

$Q_e$ is one of: the material value of the `.matprop` file; the value `source_solid` of the `.par`
file in solid elements; or, for materials listed in the heating block,

$$
Q_e = A_m \exp\!\left(-\frac{d(\mathbf{x}_e)}{\lambda_m}\right),
\qquad
d(\mathbf{x}) = \max\!\bigl(0,\, (\mathbf{x} - \mathbf{x}_0)\cdot\mathbf{n}\bigr),
$$

evaluated at the element centroid $\mathbf{x}_e$, where $A_m$ is the peak source of material $m$,
$\lambda_m$ its decay length, $\mathbf{x}_0$ a point on the heated plane and $\mathbf{n}$ the unit
normal into the material. This is the usual exponential fit of nuclear heating in fusion blanket
materials. A time factor $f(t) \ge 0$, interpolated linearly in a table, can multiply all sources and
the wall flux.

## Stiffness of steady conjugate problems

The time scale of the solid, $L^2/\alpha_s$, is usually orders of magnitude longer than the
convective time of the fluid. An explicit march to the steady state then needs a very large number
of iterations. Two exact remedies exist, both used in practice:

1. The steady temperature does not depend on $\rho c_p$. Reducing the solid heat capacity shortens
   its time scale without changing the steady solution.
2. For a given velocity field the steady energy equation is linear in $T$:
   $-\mathbf{M}\,\mathbf{T} = \mathbf{c} + \mathbf{q}$, where $\mathbf{M}$ collects the convection,
   stabilisation and conduction operators of {eq}`eq-step4`, $\mathbf{c}$ the sources and
   $\mathbf{q}$ the wall flux. `CBS3D_STEADY_ENERGY=1` assembles this system and solves it with
   PETSc (GMRES with an additive-Schwarz/ILU preconditioner) in one step. After the solve the
   explicit residual {eq}`eq-step4` is evaluated independently and reported, which checks the
   matrix.

## Implicit transient energy on a frozen flow

With constant properties and no buoyancy the same linearity holds in time. For a frozen velocity and
eddy-viscosity field (a converged RANS run) the residual is affine in the temperature unknowns $U$,
$R(U,t) = \mathbf{J}U + \mathbf{r}_0 + f(t)\,\mathbf{r}_h$, with $f(t)$ the plasma-power factor. With
lumped capacities $\mathbf{C}$ (entries $\rho c_p V/4$) the θ scheme

$$
\left(\frac{\mathbf{C}}{\Delta t} - \theta\mathbf{J}\right)U^{n+1}
= \left(\frac{\mathbf{C}}{\Delta t} + (1-\theta)\mathbf{J}\right)U^{n}
+ \theta\,\mathbf{r}(t^{n+1}) + (1-\theta)\,\mathbf{r}(t^{n})
$$

is solved with one matrix and preconditioner for the whole run (`CBS3D_TRANSIENT_ENERGY=1`). The time
step is set by the thermal physics (pulse ramps, wall conduction), not by the convective limit of the
explicit scheme, which at coolant velocities of metres per second is tens of microseconds.

With the split CHT wall treatment the unknowns are the nodal temperature (the solid surface at
interface nodes) and the coolant wall temperature $T_f$ at interface nodes. The Kader wall flux
$Q = (A/3)(k_n/y_P)(T_s - T_P)$ and the log-layer link $g(T_P - T_f)$,
$g = (A/3)\rho c_p\,0.41\,u_\tau/\mathrm{Pr}_t$, enter the matrix exactly as in the explicit split
assembly; each side keeps its own capacity (solid elements for $T$, fluid elements for $T_f$). The run
starts from the implicit steady state at $f(0)$; at that state the production split assembly is
evaluated once and must return a zero residual and an unchanged $T_f$ (printed as the matrix check).

### Discrete maximum principle

With no heat sinks the exact temperature can never fall below the inlet temperature, and with
$f(t) \le f(0)$ it can never exceed the steady state at $f(0)$. A scheme that keeps these bounds
satisfies the discrete maximum principle (DMP). For backward Euler ($\theta = 1$) with lumped
$\mathbf{C}$ a sufficient condition is that $\mathbf{C}/\Delta t - \mathbf{J}$ is an M-matrix:
every off-diagonal entry of $\mathbf{J}$ non-negative (its row sums are zero). Galerkin convection,
the CBS streamline term, obtuse tetrahedra in the conduction term and the Kader link all produce
negative entries, so the condition is generally not met. It is only sufficient, so the run measures
the actual excursions instead: the solver prints how many rows of $\mathbf{J}$ break the condition,
and `transient_energy.csv` records at every step the undershoot below the inlet temperature and the
overshoot above the steady full-power maximum (the run summary prints their maxima).

The algebraic flux correction of the explicit step (`CBS3D_TEMPERATURE_AFC`) cannot be combined with
the CHT wall function. As a safeguard, `CBS3D_TRANSIENT_ENERGY_LOW_ORDER=1` adds the discrete-upwind
diffusion of algebraic flux correction element by element,
$d_{ab} = \max(0, -J_{ab}, -J_{ba})$, which removes every negative element entry and enforces the
bounds, at first-order accuracy. On the 110k-tetrahedron duct smoke case (600 s pulse) the default
operator undershot the inlet by 0.19 K (0.6 % of the 33 K temperature rise, already present in the
steady state and not increased by the power ramps); the low-order operator removed it but lowered the
peak temperature by 6.3 K, so it is not used for results.

## Thermal wall function

On coarse near-wall meshes in turbulent flow, the conduction across the first fluid cell is replaced
by a wall function (`CBS3D_CHT_WALL_TREATMENT=1`). With the friction velocity $u_\tau$ from the
momentum wall function ([Turbulence](turbulence.md)), the wall distance $y$ of the first node and
$y^+ = u_\tau y/\nu$, the dimensionless temperature follows Kader (1981):

$$
T^+ = Pr\,y^+ e^{-\Gamma} + \bigl[2.12 \ln(1 + y^+) + \beta\bigr] e^{-1/\Gamma},
$$

$$
\beta = \bigl(3.85\,Pr^{1/3} - 1.3\bigr)^2 + 2.12 \ln Pr,
\qquad
\Gamma = \frac{0.01\,(Pr\,y^+)^4}{1 + 5\,Pr^3 y^+} .
$$

The wall heat flux is $q_w = \rho c_p u_\tau (T_s - T_P)/T^+$, with $T_s$ the solid surface
temperature and $T_P$ the fluid temperature at the off-wall sample node of the face; it is
distributed as $q_w A_f/3$ to the face nodes, which conserves energy exactly. Equivalently, the
wall-normal conductivity is $k_n = \rho c_p u_\tau y / T^+$; as $y^+ \to 0$, $T^+ \to Pr\,y^+$ and
$k_n \to k$, so the function reduces to molecular conduction when the wall is resolved.

With the momentum wall function the fluid slips along the wall, so a single temperature per
interface node would be both the steel surface and moving coolant, and the stabilised convection
would carry the wall temperature into the flow. By default (`CBS3D_CHT_WALL_SPLIT` on) each
interface node therefore carries two temperatures: the solid surface temperature $T_s$ (field
`temperature`, assembled from the solid elements) and a fluid wall temperature $T_f$ (field
`fluid_temperature`, assembled from the fluid elements). The two exchange only the wall-function
flux $q_w$; $T_f$ is tied to the first fluid node by a conservative log-layer link that does not
change $q_w$, and equals the inlet temperature on inlet faces.
