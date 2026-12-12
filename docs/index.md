---
html_theme.sidebar_secondary.remove: true
---

# CBS3D

::::{div} cbs-hero
```{image} _static/cbs3d-logo-light.svg
:alt: CBS3D
:class: only-light cbs-hero-logo
```
```{image} _static/cbs3d-logo-dark.svg
:alt: CBS3D
:class: only-dark cbs-hero-logo
```

:::{div} cbs-tagline
Multiphysics finite-element flow solver
:::

:::{div} cbs-subline
Incompressible flow, heat transfer through fluids and solids, turbulence and internal heat generation
on unstructured tetrahedral meshes, from a laptop to a supercomputer.
:::

:::{div} cbs-buttons
```{button-ref} install/index
:ref-type: doc
:color: primary
:class: sd-mr-2
Install
```
```{button-ref} getting-started/quickstart
:ref-type: doc
:color: secondary
:outline:
First run in ten minutes
```
:::
::::

## What CBS3D solves

CBS3D solves the three-dimensional incompressible Navier–Stokes equations, coupled to the energy
equation, with the **Characteristic-Based Split (CBS)** finite-element method. The CBS method was
developed at Swansea University by Zienkiewicz, Codina, Nithiarasu and co-workers. CBS3D is its
modern C++20 implementation for research problems in fusion thermohydraulics, heat exchangers and
general laminar and turbulent flow.

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} Incompressible flow
Laminar and turbulent flow on linear tetrahedra, semi-implicit CBS splitting, steady
(local time stepping) and transient runs.
:::

:::{grid-item-card} Conjugate heat transfer
Fluid and solid regions in one mesh. Heat conducts through the solids and crosses the
fluid–solid interface without any coupling iterations.
:::

:::{grid-item-card} Turbulence
Spalart–Allmaras one-equation model with an optional Spalding wall function and a matching
thermal wall treatment.
:::

:::{grid-item-card} Internal heat generation
Uniform or depth-dependent volumetric heating per material, such as nuclear heating in a
fusion blanket, and time-dependent heat pulses.
:::

:::{grid-item-card} Parallel computing
MPI domain decomposition with Gmsh/METIS partitions and a PETSc pressure solver with hypre
BoomerAMG multigrid. Also runs in serial.
:::

:::{grid-item-card} Open workflow
Gmsh for geometry and meshing, plain-text case files, ParaView output (VTU/PVD) and
Python post-processing scripts.
:::
::::

## Find your way

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} {fas}`download` Installation
:link: install/index
:link-type: doc
Ubuntu, Windows (WSL2 or native) and the SUNBIRD2 cluster, step by step from a clean machine.
:::

:::{grid-item-card} {fas}`book-open` User guide
:link: user-guide/index
:link-type: doc
From a Gmsh geometry to results: meshing, case files, serial and parallel runs, cluster jobs,
restarts and post-processing.
:::

:::{grid-item-card} {fas}`flask` Examples
:link: examples/index
:link-type: doc
Four complete benchmark cases with meshes, input files, run scripts and comparison against
published data.
:::

:::{grid-item-card} {fas}`table` Reference
:link: reference/index
:link-type: doc
Every line of the `.par` file, the boundary codes, all file formats and every run-time option.
:::

:::{grid-item-card} {fas}`square-root-variable` Theory manual
:link: theory/index
:link-type: doc
Governing equations, finite-element discretisation, the CBS steps, conjugate heat transfer,
turbulence modelling and the parallel algorithm.
:::

:::{grid-item-card} {fas}`code` Developer guide
:link: developer/index
:link-type: doc
Code layout, conventions, tests and the complete source reference generated from the headers.
:::
::::

```{toctree}
:hidden:
:maxdepth: 2

getting-started/index
install/index
user-guide/index
examples/index
reference/index
theory/index
validation/index
developer/index
citing
```
