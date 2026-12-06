# Theory

This manual derives the equations CBS3D solves and the discrete operators it assembles, in the
order in which the solver applies them. Every operator is stated as it is implemented; where the
implementation makes a specific choice among several options in the literature, the choice is
stated.

```{toctree}
:maxdepth: 1

governing-equations
finite-elements
cbs-scheme
time-stepping
heat-transfer
turbulence
afc
linear-solvers
parallel
references
```

## Notation

Indices $i, j, k \in \{1, 2, 3\}$ denote Cartesian components, with summation over repeated
indices; $a, b \in \{1, 2, 3, 4\}$ denote the local nodes of a tetrahedron; $e$ an element and $I$
a global node. A superscript $n$ denotes the time level $t^n$.

| Symbol | Meaning | Unit (material mode) |
|---|---|---|
| $x_i$ | Cartesian coordinates | m |
| $t$ | time | s |
| $u_i$, $\mathbf{u}$ | velocity | m/s |
| $p$ | kinematic pressure (pressure divided by density) | m²/s² |
| $T$ | temperature | K |
| $\rho$ | density | kg/m³ |
| $\mu$, $\nu = \mu/\rho$ | dynamic and kinematic molecular viscosity | Pa s, m²/s |
| $\nu_t$ | turbulent (eddy) kinematic viscosity | m²/s |
| $\tilde\nu$ | Spalart–Allmaras working variable | m²/s |
| $c_p$ | specific heat capacity | J/(kg K) |
| $k$ | thermal conductivity | W/(m K) |
| $\alpha = k/(\rho c_p)$ | thermal diffusivity | m²/s |
| $Q$ | volumetric heat source | W/m³ |
| $q''$ | wall heat flux, positive into the domain | W/m² |
| $\tau_{ij}$ | kinematic deviatoric stress | m²/s² |
| $\delta_{ij}$ | Kronecker delta | — |
| $n_i$ | outward unit normal of a boundary | — |
| $\Omega$, $\Omega_f$, $\Omega_s$ | domain, fluid region, solid region | — |
| $\Gamma$ | boundary of the domain | — |
| $\Omega_e$, $V_e$ | tetrahedron $e$ and its volume | m³ |
| $N_a$ | linear shape function of local node $a$ | — |
| $\Delta t$, $\Delta t_e$ | time step, time step of element $e$ | s |
| $h_e$ | characteristic length of element $e$ | m |
| $Re$, $Pr$ | Reynolds and Prandtl numbers | — |
