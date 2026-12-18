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

(ssg-lrr-omega)=
## SSG/LRR-ω Reynolds-stress model

`turbulence_model` = 2 solves a transport equation for each of the six Reynolds stresses and for
the specific dissipation rate ω, following the NASA Turbulence Modeling Resource (TMR) page for
SSG/LRR-ω (variants SSG/LRR-RSM-w2012-SD and -w2012) and Eisfeld, Rumsey & Togiti (2016). Unlike an
eddy-viscosity model it transports the anisotropy of the stresses, so it produces the
turbulence-driven secondary flow of non-circular ducts (Prandtl's second kind) and carries the
effect of streamline curvature through the exact production term.

### Equations

With $R_{ij} = +\langle u_i'u_j'\rangle$ (the TMR sign), $k = R_{kk}/2$ and the total kinematic stress
$\tau_{ij} = 2\nu S^*_{ij} - R_{ij}$,

$$
\frac{\partial R_{ij}}{\partial t} + \frac{\partial (u_k R_{ij})}{\partial x_k}
= P_{ij} + \Pi_{ij} - \varepsilon_{ij} + D_{ij},
\qquad
P_{ij} = -R_{ik}\frac{\partial u_j}{\partial x_k} - R_{jk}\frac{\partial u_i}{\partial x_k},
\qquad
\varepsilon_{ij} = \tfrac23 C_\mu k\,\omega\,\delta_{ij},
$$ (eq-rsm)

$$
\begin{aligned}
\Pi_{ij} ={}& -\bigl(C_1\varepsilon + \tfrac12 C_1^* P_{kk}\bigr)a_{ij}
+ C_2\varepsilon\bigl(a_{ik}a_{kj} - \tfrac13 a_{kl}a_{kl}\delta_{ij}\bigr)
+ \bigl(C_3 - C_3^*\sqrt{a_{kl}a_{kl}}\bigr)k S^*_{ij}\\
&+ C_4 k\bigl(a_{ik}S_{jk} + a_{jk}S_{ik} - \tfrac23 a_{kl}S_{kl}\delta_{ij}\bigr)
+ C_5 k\bigl(a_{ik}W_{jk} + a_{jk}W_{ik}\bigr),
\end{aligned}
$$

with $a_{ij} = R_{ij}/k - \tfrac23\delta_{ij}$, $\varepsilon = C_\mu k\omega$,
$S_{ij} = \tfrac12(\partial_j u_i + \partial_i u_j)$, $S^*_{ij} = S_{ij} - \tfrac13 S_{kk}\delta_{ij}$ and
$W_{ij} = \tfrac12(\partial_j u_i - \partial_i u_j)$;

$$
\frac{\partial \omega}{\partial t} + \frac{\partial (u_k\omega)}{\partial x_k}
= \alpha\frac{\omega}{k}\frac{P_{kk}}{2} - \beta\omega^2
+ \frac{\partial}{\partial x_k}\Bigl[\Bigl(\nu + \sigma_\omega\frac{k}{\omega}\Bigr)\frac{\partial\omega}{\partial x_k}\Bigr]
+ \frac{\sigma_d}{\omega}\max\Bigl(\frac{\partial k}{\partial x_j}\frac{\partial\omega}{\partial x_j},0\Bigr).
$$ (eq-rsm-omega)

Diffusion: simple gradient $D_{ij} = \partial_k[(\nu + D_{SD}\nu_t/C_\mu)\,\partial_k R_{ij}]$ with
$\nu_t = k/\omega$ (`rsm_diffusion` = 0), or generalised gradient
$D_{ij} = \partial_k[(\nu\delta_{kl} + D\,R_{kl}/(C_\mu\omega))\,\partial_l R_{ij}]$ (`rsm_diffusion` = 1).
With isotropic $R_{kl} = \tfrac23 k\delta_{kl}$ the second reduces to the first with $D_{SD} = \tfrac23 D$,
which is why TMR lists $0.5C_\mu = \tfrac23(0.75C_\mu)$ and $\tfrac23\,0.22$ for the simple form.

Every coefficient is blended, $\phi = F_1\phi^{(\omega)} + (1-F_1)\phi^{(\varepsilon)}$, with
$F_1 = \tanh\zeta^4$,
$\zeta = \min\{\max[\sqrt k/(C_\mu\omega d),\,500\nu/(\omega d^2)],\,4\sigma_\omega^{(\varepsilon)}k/(CD\,d^2)\}$ and
$CD = \max(\sigma_d^{(\varepsilon)}\max(\nabla k\cdot\nabla\omega,0)/\omega,\,10^{-20})$.

| | $\alpha$ | $\beta$ | $\sigma_\omega$ | $\sigma_d$ | $C_1$ | $C_1^*$ | $C_2$ | $C_3$ | $C_3^*$ | $C_4$ | $C_5$ | $D$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ω set (LRR) | 0.5556 | 0.075 | 0.5 | 0 | 1.8 | 0 | 0 | 0.8 | 0 | 0.9709 | 0.5782 | $0.75C_\mu$ |
| ε set (SSG) | 0.44 | 0.0828 | 0.856 | 1.712 | 1.7 | 0.9 | 1.05 | 0.8 | 0.65 | 0.625 | 0.2 | 0.22 |

$C_\mu = 0.09$; the ω-set $C_4 = 0.5(18C_2^{LRR}+12)/11$ and $C_5 = 0.5(-14C_2^{LRR}+20)/11$ with
$C_2^{LRR} = 0.52$. Papers that use the original SSG normalisation ($b_{ij} = a_{ij}/2$) list
$C_1 = 3.4$, $C_1^* = 1.8$, $C_2 = 4.2$, $C_3^* = 1.3$, $C_4 = 1.25$, $C_5 = 0.4$ and LRR $C_1 = 3.6$; halving
them (quartering $C_2$) gives the table. The unit test `reynolds_stress_element` checks this.

### Discretisation

The seven equations are advanced after Step 3 from the same $\mathbf u^{n+1}$, explicitly, with
the CBS residual of the SA equation: conservative convection, the characteristic stabilisation
$-\frac{\Delta t_e}{2}\int\nabla\cdot(\mathbf uN_a)\,\nabla\cdot(\mathbf u\phi)\,d\Omega$ and diffusion with the
element diffusivity tensor (`ScalarTransportAssembly`). Sources use nodal quadrature,
$\int N_a S\,d\Omega \approx S(\phi_a)\,V_e/4$, with the element velocity gradient and $F_1$, so that each
node balances its own production against its own dissipation. The update is in delta form,

$$
\phi^{n+1}_I = \phi^n_I + \frac{m_I\,r_I}{1 + m_I C_I + m_I\,\max(-r_I,0)/\phi^n_I},
\qquad m_I = (M_L/\Delta t)^{-1}_I,
$$

where $C_I \ge 0$ is the lumped point-implicit diagonal of the stiff sinks
($C_1C_\mu\omega + \tfrac12C_1^*\max(P_{kk},0)/k$, plus $\tfrac13C_\mu\omega$ for the normal stresses, and
$2\beta\omega$ for ω) and the last term, applied only to $R_{11}, R_{22}, R_{33}$ and ω, keeps them positive.
The steady state is the zero of the explicit residual $r$, whatever $C$.

After each update: wall nodes $R_{ij} = 0$ and $\omega = 60\nu/(\beta^{(\omega)} d_1^2)$, with $d_1$ the
smallest wall distance of an off-wall node joined to the wall node by an element; inlet nodes the
inlet state; symmetry nodes (BC 506) $R \leftarrow PRP + NRN$ with $P$ the tangential projector of the
symmetry operator and $N = I - P$ (zero shear across the plane); then realizability:
$R_{\alpha\alpha} \ge 0$, $|R_{\alpha\beta}| \le \sqrt{R_{\alpha\alpha}R_{\beta\beta}}$ (TMR) and, with
`realizability` = 1, the eigenvalue projection $R \leftarrow V\max(\Lambda,0)V^T$, because the pairwise
conditions admit tensors with a negative eigenvalue. Each kind of clip is counted in the residual CSV.

In Step 1 the stress enters as $-\int\nabla N_a\cdot(-R)\,d\Omega = V_e\,\nabla N_a\cdot\bar R$ (exact, $\bar R$ the
element mean) and on boundary faces as $-\int_f N_a R\,\mathbf n\,d\Gamma$ with the face-linear $R$. The
isotropic $\nu_t = k/\omega$ enters the diffusive time-step limit together with the largest transport
diffusivity of the seven equations, and the turbulent heat flux through
$k_{\mathrm{eff}} = k + \rho c_p\nu_t/Pr_t$.

### Requirements and limitations

- `cbs3d_parallel` and material mode only; one fluid viscosity (the inlet ω uses it).
- Integrate to the wall: first-node $y^+ \lesssim 1$. On coarser meshes the jump between the wall
  ω and the first node is not resolved and ω reaches its floor next to the wall
  (`rsm_clip_omega_floor` in the residual CSV).
- Restart: native checkpoints store the six stresses and ω (flag bit 4 of the rank file); a legacy
  VTU import (`CBS3D_RESTART_FORMAT=legacy_vtu`) reads the `reynolds_stress` and `rsm_omega` arrays of a
  model-2 VTU and fails if they are missing. A restarted run continues bit for bit (with
  `CBS3D_CHT_WALL_SPLIT=0`; the split interface temperature of steady CHT runs is not checkpointed).
- Explicit time step: at WCLL velocities the global step is about 40 times smaller than in the
  laminar slice runs (convective limit), which makes long physical-time runs expensive.
- The wall function (`wall_treatment 1`) acts on fluid/solid interface faces only.

### Wall function (`wall_treatment 1`)

On the fluid/solid interface the CHT wall treatment (`CBS3D_CHT_WALL_TREATMENT=1`) replaces no-slip by
impermeability plus the Spalding wall shear, and the wall heat flux by the Kader law. The friction
velocity $u_\tau$ of each interface face comes from the velocity at the opposite node of its fluid
tetrahedron, at height $y_P = 3V/A$. The Reynolds-stress model then takes its wall-node state from the
log-layer equilibrium of its own ω-set (LRR) pressure-strain in simple shear,
$P_{ij} + \Pi_{ij} - \varepsilon_{ij} = 0$, whose anisotropy is

$$
a_{11} = 0.23973,\quad a_{22} = -0.22896,\quad a_{33} = -(a_{11}+a_{22}),\quad a_{12} = -0.30548 .
$$

With the log-layer total shear $-R_{12} = u_\tau^2$:

$$
k = \frac{u_\tau^2}{|a_{12}|} = 3.274\,u_\tau^2,\qquad
R_{ij} = k\left(a_{ij} + \tfrac{2}{3}\delta_{ij}\right),\qquad
\frac{(R_{tt}, R_{nn}, R_{bb}, R_{tn})}{u_\tau^2} = (2.967,\ 1.433,\ 2.147,\ -1),
$$

in the frame of the sampled tangential velocity $t$, the normal into the fluid $n$ and $b = t\times n$.
With $\varepsilon = C_\mu k\omega = u_\tau^3/(\kappa y)$:

$$
\omega_{\log} = \frac{u_\tau}{C_\mu (k/u_\tau^2)\,\kappa\, y_P} = \frac{u_\tau}{0.2946\,\kappa\, y_P},\qquad
\omega_{\mathrm{vis}} = \frac{6\nu}{\beta_1 y_P^2},\qquad
\omega = \sqrt{\omega_{\mathrm{vis}}^2 + \omega_{\log}^2},
$$

with κ the Spalding value (0.41, `CBS3D_WALL_KAPPA`). Each face adds $A/3$ times its state to its three
nodes; the nodal value is the area-weighted mean, a convex combination of positive semi-definite
tensors and therefore realizable at edges and corners. The Reynolds-stress traction is not added on
interface faces (they are interior faces of the full mesh), so the wall traction is the Spalding shear
alone. The state is the log-layer one: use first-node $y^+$ of about 30 to 300.
- RANS: corner vortices in straight ducts are typically under-predicted in peak magnitude; unsteady
  separation after sharp U-turns is outside the model.

References: NASA TMR, "SSG/LRR Full Reynolds Stress Model" (turbmodels page, updated 25 Jan 2022);
Eisfeld, Rumsey & Togiti, AIAA J. 54(5) 1524–1541, 2016, and erratum 54(9) 2926 (verify against the
journal text); Cécora, Radespiel, Eisfeld & Probst, AIAA J. 53(3) 739–755, 2015 (verify); Speziale,
Sarkar & Gatski, J. Fluid Mech. 227, 1991; Launder, Reece & Rodi, J. Fluid Mech. 68(3), 1975; Menter,
AIAA J. 32(8), 1994.
