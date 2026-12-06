# Writing the documentation

The documentation is written in Markdown (MyST) and built with Sphinx and the PyData theme. The
[Source reference](../api/index.md) is generated from the C++ headers on every build by
`docs/_ext/gen_api.py`.

## Build locally

```console
$ python3 -m venv ~/venvs/docs
$ ~/venvs/docs/bin/pip install -r docs/requirements.txt
$ ~/venvs/docs/bin/sphinx-build -W -b html docs docs/_build/html
$ xdg-open docs/_build/html/index.html
```

`-W` turns warnings (a broken link, a missing page in a table of contents) into errors; the
published build uses it too.

## Publication

The workflow `.github/workflows/docs.yml` builds the site on every push to `master` and publishes
it with GitHub Pages. In the repository settings, **Pages → Source** must be set to
*GitHub Actions* once.

## Style

- Write for a new PhD student: state what a setting does and when to use it.
- Define every symbol where an equation first uses it; give units in material mode.
- Use tables for options and file formats, numbered steps for procedures.
- Every command must have been run as written.
- Figures follow `tools/cbs_plotstyle.py`.
