#pragma once

// ================================
// CBS3D
//
// PERSISTENT DISTRIBUTED PETSc PRESSURE SYSTEM USED BY THE MPI CBS LOOP.
//
// THE GEOMETRY-ONLY PRESSURE MATRIX IS ASSEMBLED ONCE ON MPI_COMM_WORLD:
//
//     K_ij = INTEGRAL grad(N_i) . grad(N_j) dV
//
// FOR THE GLOBAL CBS TIME STEP dt, THE USUAL EQUATION
//
//     dt K p = b
//
// IS SOLVED IN THE EQUIVALENT PERSISTENT FORM
//
//     K p = b / dt.
//
// THIS KEEPS THE MATRIX SPARSITY, COEFFICIENTS, KSP OBJECT AND AMG HIERARCHY
// UNCHANGED BETWEEN CBS ITERATIONS WHILE PRESERVING THE ORIGINAL ALGEBRA.
// ================================

#include "cbs/core/CBSStateSI.hpp"
#include "cbs/linalg/ConjugateGradient.hpp"

namespace cbs
{
    class PetscPersistentDistributedPressureSystem
    {
    public:
        PetscPersistentDistributedPressureSystem();
        ~PetscPersistentDistributedPressureSystem();

        PetscPersistentDistributedPressureSystem(
            const PetscPersistentDistributedPressureSystem&) = delete;

        PetscPersistentDistributedPressureSystem& operator=(
            const PetscPersistentDistributedPressureSystem&) = delete;

        // BUILDS THE DISTRIBUTED PRESSURE DOF MAP, MATRIX, VECTORS, KSP AND AMG
        // HIERARCHY. THIS ROUTINE MUST BE CALLED COLLECTIVELY EXACTLY ONCE.
        void initialise(CBSStateSI& s);

        // REWRITES THE OPERATOR AFTER THE FROZEN LOCAL-TIMESTEP FIELD IS
        // REFRESHED.  REUSES THE EXISTING MAT OBJECT AND SPARSITY PATTERN AND
        // FORCES THE PRECONDITIONER TO BE REBUILT.
        void rebuildOperator(CBSStateSI& s);

        // UPDATES ONLY THE PRESSURE RHS AND INITIAL GUESS, THEN SOLVES USING THE
        // ALREADY-BUILT MATRIX AND PRECONDITIONER HIERARCHY.
        ConjugateGradient::Result solve(CBSStateSI& s);

        // COLLECTIVELY RELEASES ALL PETSc RESOURCES OWNED BY THIS OBJECT.
        void shutdown() noexcept;

        [[nodiscard]] bool ready() const noexcept;

    private:
        // ASSEMBLES A_p = sum_e dt_e H_e INTO THE PERSISTENT MATRIX.
        void assembleOperator(CBSStateSI& s);

        struct Impl;
        Impl* impl_ = nullptr;
    };
}
