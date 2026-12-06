# Post-processing

## ParaView

Open `output/<case>/<case>_distributed.pvd` (serial: `<case>.pvd`) with **File → Open**. The
time controls step through the written iterations. Useful filters:

| Task | Filter |
|---|---|
| Field on a plane | **Slice** (normal and origin), colour by the field |
| Profile along a line | **Plot Over Line**, then **File → Save Data** to CSV |
| Streamlines | **Stream Tracer** on `velocity`, seeded by a line or point cloud |
| Values on a boundary | **Threshold** on `bc_id` (needs `write_boundary_debug_arrays` = 1) |
| Solid or fluid only | **Threshold** on `material_id` |
| Vortices | **Gradient** of `velocity` with *Compute Q Criterion*, then **Contour** |

For results computed on SUNBIRD2, copy the `output/` folder (or only the last `.pvtu` with its
`_rank_` files) to your computer, or use ParaView's client–server mode.

## Contour figures

`tools/plot_contours.py` draws a filled contour plot of any field on a plane of mesh nodes, in the
common CBS3D figure style, as PNG and PDF:

```console
$ python3 $CBS3D_ROOT/tools/plot_contours.py run_np8/output/cyl --field velocity_magnitude \
      --xlim 0 1.2 --lines
$ python3 $CBS3D_ROOT/tools/plot_contours.py run_np8/output/bfs --field u --cmap gray
```

The plane must contain mesh nodes, for example the symmetry face of a slab ($z = 0$, the default)
or an extrusion layer; holes in the domain stay empty. `--field` takes `velocity_magnitude`, `u`,
`v`, `w`, `pressure`, `temperature` or any point array of the result.

## Line and profile plots

All plotting scripts use `tools/cbs_plotstyle.py`, so figures of different cases match: Arial,
black lines and open markers, inward ticks on all four sides, units in the form "x, m". Use it in
your own scripts:

```python
import sys; sys.path.insert(0, "/path/to/CBS3D/tools")
import cbs_plotstyle as ps

ps.setup()
fig, ax = ps.figure(3.5, 3.0)
ax.plot(x, u, **ps.line(0), label="CBS3D")
ax.plot(x_ref, u_ref, **ps.marker(0), label="Reference")
ax.set_xlabel(ps.label("x", "m"))
ps.legend(ax)
ps.save(fig, "figures/u_profile")       # writes u_profile.png and u_profile.pdf
```

## Reading results in Python

The VTU files are XML with ASCII data. `tools/heat_transfer_coefficient.py` contains a reader that
merges all rank pieces of a `.pvtu` into one global mesh (and caches it as `.npz` next to the
result); `tools/probe_vtu.py` interpolates fields at arbitrary points. For larger work the
[`meshio`](https://github.com/nschloe/meshio) and [`pyvista`](https://pyvista.org) packages read
the files directly.
