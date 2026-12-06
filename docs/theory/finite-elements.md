# Linear tetrahedral elements

## Interpolation

The domain is divided into four-node tetrahedra. In element $\Omega_e$ every unknown
$\phi \in \{u_i, p, T, \tilde\nu\}$ is interpolated linearly from its nodal values $\phi_a$:

$$
\phi^h(\mathbf{x}) = \sum_{a=1}^{4} N_a(\mathbf{x})\,\phi_a ,
\qquad \sum_{a=1}^4 N_a = 1 .
$$ (eq-interp)

The same interpolation for velocity and pressure (equal order) does not satisfy the inf–sup
condition of mixed methods; the characteristic-based split provides the stabilisation that makes
it usable ([CBS scheme](cbs-scheme.md)).

## Geometry

The map from the reference tetrahedron with coordinates $(\xi, \eta, \zeta)$ is affine,

$$
\mathbf{x} = \mathbf{x}_1 + \mathbf{J}_e \begin{bmatrix}\xi\\ \eta\\ \zeta\end{bmatrix},
\qquad
\mathbf{J}_e =
\begin{bmatrix}
x_2-x_1 & x_3-x_1 & x_4-x_1\\
y_2-y_1 & y_3-y_1 & y_4-y_1\\
z_2-z_1 & z_3-z_1 & z_4-z_1
\end{bmatrix},
$$

where $(x_a, y_a, z_a)$ are the coordinates of local node $a$. The volume is
$V_e = \det\mathbf{J}_e / 6$; the node order must make it positive, and the solver stops on any
element with $\det\mathbf{J}_e \le 0$.

Because the map is affine, the shape-function gradients
$N_{a,i} \equiv \partial N_a/\partial x_i$ are constant in each element and so are all gradients of
interpolated fields:

$$
\left.\frac{\partial \phi^h}{\partial x_i}\right|_e = \sum_{a=1}^4 N_{a,i}\,\phi_a .
$$ (eq-grad)

The solver computes $N_{a,i}$ and $\det\mathbf{J}_e$ once, before the first iteration.

## Exact integrals

All element integrals in CBS3D are evaluated exactly with the following identities, valid for
linear shape functions on a tetrahedron of volume $V_e$ and a triangle of area $A_f$:

$$
\int_{\Omega_e} N_a \, d\Omega = \frac{V_e}{4},
\qquad
\int_{\Omega_e} N_a N_b \, d\Omega = \frac{V_e}{20}\,(1 + \delta_{ab}),
$$

$$
\int_{\Gamma_f} N_a \, d\Gamma = \frac{A_f}{3},
\qquad
\int_{\Gamma_f} N_a N_b \, d\Gamma = \frac{A_f}{12}\,(1 + \delta_{ab}).
$$

Two consequences are used throughout. For a linear field $f^h$,

$$
\int_{\Omega_e} N_a f^h \, d\Omega = \frac{V_e}{20}\Bigl(\sum_{b=1}^4 f_b + f_a\Bigr),
$$ (eq-consistent-load)

and for two linear fields $f^h$, $g^h$,

$$
\int_{\Omega_e} f^h g^h \, d\Omega
= \frac{V_e}{20}\Bigl[\Bigl(\sum_a f_a\Bigr)\Bigl(\sum_a g_a\Bigr) + \sum_a f_a g_a\Bigr].
$$ (eq-product)

## Mass matrix and lumping

The consistent mass matrix of an element, $M^e_{ab} = \int_{\Omega_e} N_a N_b\,d\Omega$, is replaced
by its row-sum lumped form,

$$
M^e_{L,ab} = \frac{V_e}{4}\,\delta_{ab} .
$$

With element time steps $\Delta t_e$ the explicit updates of the CBS steps use the diagonal
matrices

$$
D_{u,I} = \sum_{e \ni I,\; e \subset \Omega_f} \frac{V_e}{4\,\Delta t_e},
\qquad
D_{T,I} = \sum_{e \ni I} \frac{(\rho c_p)_e\,V_e}{4\,\Delta t_e},
$$ (eq-lumped)

where the sums run over the elements that contain node $I$ (fluid elements only for $D_u$). Each
nodal update then has the form $\phi_I^{n+1} = \phi_I^n + r_I / D_I$, with $r_I$ the assembled
residual. For a uniform time step this is the classical lumped-mass forward-Euler update
$\phi^{n+1} = \phi^n + \Delta t\,M_L^{-1} r$; with element time steps it is the corresponding local
time-stepping update.
