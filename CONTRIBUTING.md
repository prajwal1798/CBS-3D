# Contributing to CBS3D

The full guide, with the coding conventions and the testing procedure, is in the documentation:
<https://prajwal1798.github.io/CBS-3D/developer/index.html>. In short:

1. Branch from `master`: `feature/<capability>`, `fix/<problem>`, `docs/<topic>` or
   `validation/<case>`.
2. One logical change per commit, with a message that says what changed and why.
3. Build without warnings, run `ctest` and the regression runs of the examples
   (`CBS3D_STEPS=200 bash examples/01_lid_driven_cavity/run_example.sh 100 0.025 2 /tmp/check`).
4. Update the documentation of every input, option or behaviour you change.
5. Open a pull request against `master` with the evidence: tests, comparison plots, timings, and
   any change in results.

A numerical change states its purpose and reference, the continuous and discrete equations, units,
the arrays it reads and writes, its behaviour at boundaries and fluid–solid interfaces, its MPI
exchanges, and its verification.

Do not commit build folders, meshes, results, personal paths, cluster user names or project codes,
credentials, or data you have no permission to publish.
