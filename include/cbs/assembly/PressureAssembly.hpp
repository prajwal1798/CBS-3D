#pragma once

// ================================
// CBS3D
//
// PRESSURE ASSEMBLY FOR THE SEMI-IMPLICIT THREE-DIMENSIONAL CBS SOLVER.
//
// THE PRESSURE-CORRECTION EQUATION IS ASSEMBLED ONLY OVER FLUID ELEMENTS:
//
//     mat_elem(e) = 0
//
// FOR A FOUR-NODE LINEAR TETRAHEDRAL ELEMENT, THE PRESSURE STIFFNESS MATRIX IS
//
//     H_ij^(e) = integral(V_e) grad(N_i) . grad(N_j) dV
//
// BECAUSE grad(N_i) IS CONSTANT INSIDE A P1 TETRAHEDRON,
//
//     H_ij^(e) = V_e grad(N_i) . grad(N_j)
//
// THE ELEMENT MATRIX IS STORED IN COMPACT FORM:
//
//     pdiagE : FOUR DIAGONAL ENTRIES
//     gstifE : SIX UPPER-TRIANGULAR OFF-DIAGONAL ENTRIES
//
// OFF-DIAGONAL ORDERING:
//
//     1 -> (1,2)
//     2 -> (1,3)
//     3 -> (1,4)
//     4 -> (2,3)
//     5 -> (2,4)
//     6 -> (3,4)
//
// THE TIME-STEP-SCALED GLOBAL PRESSURE OPERATOR IS COMPLETED LATER BY
// TimeStep::updateLhsDiagonal().
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class PressureAssembly
    {
    public:
        // CALCULATES THE COMPACT ELEMENT PRESSURE-STIFFNESS COEFFICIENTS.
        static void buildElementPressureTerms(CBSStateSI& s);

        // INITIALISES THE GLOBAL PRESSURE ARRAYS BEFORE TIME-STEP SCALING.
        static void buildGlobalPressureTerms(CBSStateSI& s);

        // ASSEMBLES THE WEAK-DIVERGENCE RIGHT-HAND SIDE FOR CBS STEP 2.
        static void assembleStep2Rhs(CBSStateSI& s);

    };
}
