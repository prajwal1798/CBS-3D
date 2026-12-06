# Linear solvers

The only linear system of the CBS steps is the pressure equation {eq}`eq-step2-discrete`. After the
prescribed pressures are eliminated, its matrix $\mathbf{A}_p = \sum_e \Delta t_e\,\mathbf{H}^e$ is
symmetric and positive definite, and the conjugate-gradient method applies.

## Built-in conjugate gradient

`cbs3d_serial` with `solver_opt` = 1 uses a matrix-free preconditioned conjugate gradient. The
product $\mathbf{y} = \mathbf{A}_p\mathbf{x}$ is formed element by element from the stored
element coefficients ($\Delta t_e H^e_{aa}$ and the six off-diagonal $\Delta t_e H^e_{ab}$,
$a < b$), so no global matrix is stored. With the Jacobi preconditioner
$\mathbf{M} = \operatorname{diag}(\mathbf{A}_p)$ the iteration is

$$
\begin{aligned}
&\mathbf r_0 = \mathbf b - \mathbf A_p \mathbf p_0,\quad
\mathbf z_0 = \mathbf M^{-1}\mathbf r_0,\quad \mathbf d_0 = \mathbf z_0,\\
&\alpha_k = \frac{\mathbf r_k^T\mathbf z_k}{\mathbf d_k^T \mathbf A_p \mathbf d_k},\quad
\mathbf p_{k+1} = \mathbf p_k + \alpha_k \mathbf d_k,\quad
\mathbf r_{k+1} = \mathbf r_k - \alpha_k \mathbf A_p \mathbf d_k,\\
&\mathbf z_{k+1} = \mathbf M^{-1}\mathbf r_{k+1},\quad
\beta_k = \frac{\mathbf r_{k+1}^T\mathbf z_{k+1}}{\mathbf r_k^T\mathbf z_k},\quad
\mathbf d_{k+1} = \mathbf z_{k+1} + \beta_k \mathbf d_k ,
\end{aligned}
$$

started from the pressure of the previous step. It stops when
$\lVert\mathbf r_k\rVert_2 \le \varepsilon_{rel}\lVert\mathbf r_0\rVert_2$ or
$\max_I \lvert r_{k,I}\rvert \le \varepsilon_{abs}$ (`cg_conv_test` = 3, tolerances on `.par`
line 24). The number of iterations grows with the mesh size, roughly as $N^{1/3}$ for $N$ nodes,
which makes the method slow on large meshes.

## PETSc with algebraic multigrid

`cbs3d_parallel`, and `cbs3d_serial` with `solver_opt` = 3, assemble $\mathbf{A}_p$ as a sparse
PETSc matrix and solve it with PETSc's conjugate gradient preconditioned by hypre BoomerAMG
algebraic multigrid (or PETSc's GAMG when PETSc was built without hypre). Multigrid makes the
iteration count nearly independent of the mesh size, typically 5–15 iterations per step.

In the parallel program the matrix structure and the multigrid hierarchy are built once and reused
(*persistent* system): the coefficients are updated only when the time steps $\Delta t_e$ change
(with local time stepping, at a refresh of the frozen step field), so most steps need only a new
right-hand side and a solve warm-started from the previous pressure.

All PETSc settings can be changed at run time through `PETSC_OPTIONS`, for example

```console
$ PETSC_OPTIONS="-ksp_monitor -ksp_converged_reason" mpirun -np 8 $CBS3D_MPI_EXE ...
$ PETSC_OPTIONS="-pc_hypre_boomeramg_strong_threshold 0.5" mpirun -np 8 $CBS3D_MPI_EXE ...
```
