# Coding conventions

## Language and build

- C++20, standard library only (plus MPI and PETSc behind `CBS3D_USE_MPI` and `CBS3D_USE_PETSC`).
- The code compiles without warnings with `-Wall -Wextra -pedantic` (GCC, Clang) and `/W4` (MSVC).
  A change that introduces a warning is not accepted.
- One class per header, `include/cbs/<module>/Name.hpp`, implemented in
  `src/<module>/Name.cpp`. Headers start with `#pragma once`.

## Naming and layout

| Item | Style | Example |
|---|---|---|
| Classes and structs | PascalCase | `PressureAssembly`, `RunConfig` |
| Member functions | camelCase | `assembleStep2Rhs` |
| Variables, data members, free functions | snake_case | `dt_min`, `node_wall_mask`, `consistent_scalar_load` |
| Constants | snake_case, `constexpr` | `node_touches_fluid` |
| Namespace | `cbs` (sub-namespaces `turbulence`, `liu_nithiarasu`) | |

Four-space indentation, braces on their own lines, one statement per line. Classes made only of
static functions group the operations of one numerical step (`Steps`, `PressureAssembly`).

## Indexing

All solver arrays are one-based (`Array1D/2D/3D`), so loops read like the equations:
`for (Int ie = 1; ie <= s.cfg.nelem; ++ie)`. Index 0 is unused. File formats are one-based too;
only the MPI rank numbers are zero-based.

## Comments

Every file opens with a banner that states its purpose and, for numerical code, the equations it
implements:

```cpp
// ================================
// CBS3D
//
// PRESSURE ASSEMBLY FOR THE SEMI-IMPLICIT CBS PRESSURE-CORRECTION STEP.
//
//     H_ij^(e) = V_e grad(N_i) . grad(N_j)
// ================================
```

Comment text is written in capitals; symbols, equations and code names keep their case. Comments
explain *why* and state the equation being implemented; they do not repeat the code. A comment
above a declaration in a header is its documentation and appears in the
[Source reference](../api/index.md).

## Numerical code

- An element routine states the integral it evaluates and how it is integrated (exact identity or
  quadrature).
- No silent fallbacks: invalid input (a non-positive volume, a missing material, an inconsistent
  option combination) throws `std::runtime_error` with a message that names the cause.
- New physics is switched off by default, so that existing cases give unchanged results.
- In MPI code every assembled nodal quantity is completed by a reverse exchange before it is used,
  and global sums count owned entities only ([Parallel algorithm](../theory/parallel.md)).
