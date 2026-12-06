# Contributing

## Workflow

1. Create a branch from `master` with a descriptive name: `feature/<capability>`,
   `fix/<problem>`, `docs/<topic>`, `validation/<case>`.
2. Make one logical change per commit, with a message that says what changed and why.
3. Build without warnings, run the unit tests and the regression runs ([Testing](testing.md)).
4. Update the documentation of every input, option or behaviour the change touches.
5. Open a pull request against `master`. Describe the change, the evidence (tests, comparison
   plots, timings) and any change in results.

## What a numerical change must document

1. The physical or mathematical purpose and its reference.
2. The continuous equation and its discrete finite-element form.
3. Units and coefficients.
4. The arrays it reads and writes.
5. Boundary-condition and material-domain behaviour (fluid, solid, interface).
6. Its MPI implications: which values are exchanged, which reductions are needed.
7. Verification evidence.

## What not to commit

Build folders, meshes and results (they are ignored by `.gitignore`), personal paths, cluster
user names and project codes, credentials, and data you do not have permission to publish.
