#pragma once

// ================================
// CBS3D
//
// SERIAL CONJUGATE GRADIENT SOLVER FOR THE CBS PRESSURE EQUATION.
//
// THE PRESSURE SYSTEM IS:
//
//     A p = b
//
// WHERE A IS THE SYMMETRIC PRESSURE OPERATOR ASSEMBLED OVER THE FLUID DOMAIN.
// PRESCRIBED-PRESSURE NODES ARE IMPOSED AS FIXED ROWS, WHILE SOLID-ONLY NODES
// ARE EXCLUDED FROM THE PRESSURE SPACE.
//
// THE SOLVER SUPPORTS:
//
//     cg_preconditioner = 0   NO PRECONDITIONER
//     cg_preconditioner = 1   JACOBI PRECONDITIONER
//
// FOR JACOBI PRECONDITIONING:
//
//     z_i = r_i / A_ii
//
// THE RESULT STRUCTURE STORES THE CONVERGENCE MEASURES AND THE TIME SPENT IN
// THE MAIN PARTS OF ONE PRESSURE CG SOLVE.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class ConjugateGradient
    {
    public:
        struct Result
        {
            // NUMBER OF COMPLETED PRESSURE CG ITERATIONS.
            Int iterations = 0;

            // INITIAL AND FINAL EUCLIDEAN RESIDUAL NORMS.
            Real initial_l2 = 0.0;
            Real final_l2 = 0.0;

            // RELATIVE RESIDUAL:
            //
            //     ||r_k||_2 / ||r_0||_2
            Real final_relative_l2 = 0.0;

            // MAXIMUM ABSOLUTE RESIDUAL OVER FREE PRESSURE NODES.
            Real final_max_abs = 0.0;

            // LINEAR-SOLVER ACCEPTANCE DIAGNOSTICS.  PETSc's KRYLOV RESIDUAL
            // AND AN EXPLICITLY RECOMPUTED B-AX CAN SEPARATE AT THE LAST FEW
            // DIGITS ONCE THE PRESSURE CORRECTION REACHES FLOATING-POINT
            // ACCURACY.  THESE FIELDS MAKE THAT DISTINCTION VISIBLE.
            Real acceptance_l2 = 0.0;
            Real roundoff_floor_inf = 0.0;
            Int solver_reason = 0;
            bool roundoff_limited = false;

            bool converged = false;

            // TIMING INFORMATION FOR ONE PRESSURE SOLVE.
            double total_seconds = 0.0;
            double setup_seconds = 0.0;
            double matvec_seconds = 0.0;
            double dot_seconds = 0.0;
            double preconditioner_seconds = 0.0;
            double vector_update_seconds = 0.0;
            double constraint_seconds = 0.0;

            // NUMBER OF MAJOR ALGEBRAIC OPERATIONS PERFORMED.
            Int matvec_calls = 0;
            Int dot_calls = 0;
            Int preconditioner_calls = 0;
        };

        // SOLVES THE CONSTRAINED FLUID-PRESSURE SYSTEM USING CONJUGATE
        // GRADIENT ITERATION.
        static Result solvePressure(CBSStateSI& s);
    };
}
