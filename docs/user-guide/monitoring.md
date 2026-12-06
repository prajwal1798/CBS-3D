# Monitoring a run

## Residuals

The residual history `output/<case>/<case>_distributed_residuals.csv` (serial:
`<case>_residuals.csv`) grows during the run. Follow it live:

```console
$ python3 $CBS3D_ROOT/tools/watch_run.py ~/runs/duct/run_np8
```

or plot it at any time:

```console
$ python3 $CBS3D_ROOT/tools/plot_residuals_pub.py ~/runs/duct/run_np8/output/duct
```

**Reading the residuals.** `u_rel`, `p_rel` and `T_rel` are the relative change of each field per
iteration. In a steady run they fall by several orders of magnitude and the run stops at the
tolerance of `.par` line 26. A residual that levels off above the tolerance usually means one of:

- the solution is not steady (vortex shedding, for example): use a transient run;
- the tolerance is below what the time step allows: near the steady state the change per step is
  of the order of the round-off of the pressure solve, typically $10^{-6}$–$10^{-8}$;
- part of the domain is still developing: watch a physical quantity, not only the residual.

## Physical quantities

The residual says the solution has stopped changing, not that it is right. Monitor the quantities
the study is about:

**Forces** on a body (drag, lift). The cylinder of example 2 is a wall (530) like the channel
walls, so a box selects its faces:

```console
$ export CBS3D_FORCE_BC=530 CBS3D_FORCE_BOX="0.14 0.26 0.14 0.26 -1 1" CBS3D_FORCE_EVERY=10
$ mpirun -np 8 $CBS3D_MPI_EXE cyl ../partitions_8
```

The pressure and viscous forces on the selected faces are written to `<case>_forces.csv`.

**Point values**: a probe file lists named points,

```text
# NAME  x      y      z
inlet   0.0    0.05   0.005
wake1   0.30   0.20   0.005
```

and `CBS3D_PROBE_FILE=probes.txt` records temperature, velocity, pressure and vorticity there in
`<case>_probes.csv`, every `CBS3D_PROBE_DT` of simulated time (transient) or `CBS3D_PROBE_EVERY`
iterations (steady). `tools/plot_probes.py` plots them.

**Time averages** of a transient run: `CBS3D_AVERAGE_START_TIME=5.0` accumulates mean and r.m.s.
velocity, pressure and temperature from $t = 5$ on; they appear as extra arrays in the VTU output.

## Stop a run cleanly

Press `Ctrl+C` (or `scancel` on the cluster). The last VTU output and the last checkpoint remain
valid; the residual history is complete up to the stop.
