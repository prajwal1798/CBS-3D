# Examples

Four benchmark problems with published reference solutions. Each lives in `examples/` with
everything needed to reproduce it:

```text
examples/NN_name/
├── geometry/          Gmsh .geo file, mesh size as a parameter
├── input/             .par, .matprop, inlet tables
├── reference/         published data (with the source in the file header)
├── run_example.sh     the whole workflow: mesh → case → run → comparison plots
├── run_sunbird2.slurm the same as a Slurm array over meshes and parameters
└── postprocess.py     extraction and plots against the reference
```

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} 1. Lid-driven cavity
:link: 01-lid-driven-cavity
:link-type: doc
Steady recirculating flow, $Re$ = 100, 400, 1000. Ghia, Ghia & Shin (1982).
:::

:::{grid-item-card} 2. Cylinder in a channel
:link: 02-cylinder
:link-type: doc
Steady ($Re$ = 20) and periodic vortex shedding ($Re$ = 100): drag, lift, Strouhal number.
Schäfer & Turek (1996).
:::

:::{grid-item-card} 3. Backward-facing step, laminar
:link: 03-backward-facing-step
:link-type: doc
Separation and reattachment at $Re$ = 800. Gartling (1990).
:::

:::{grid-item-card} 4. Backward-facing step, turbulent
:link: 04-backward-facing-step-sa
:link-type: doc
Spalart–Allmaras model at $Re$ = 3025. Nithiarasu & Liu (2006), Denham et al. (1975).
:::
::::

## Running all of them

`examples/run_validation_campaign.sh` runs every example on a ladder of meshes, skips runs that
have already finished, and packs the figures and tables at the end:

```console
$ bash examples/run_validation_campaign.sh coarse ~/cbs3d_validation 8   # all examples, coarse meshes
$ bash examples/run_validation_campaign.sh medium ~/cbs3d_validation 8   # adds the medium meshes
```

A quick check of all examples (a few hundred steps each, minutes in total) is
`CBS3D_STEPS=200 bash examples/run_validation_campaign.sh coarse /tmp/check 2`.

```{toctree}
:hidden:

01-lid-driven-cavity
02-cylinder
03-backward-facing-step
04-backward-facing-step-sa
```
