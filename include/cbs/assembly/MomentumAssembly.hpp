#pragma once

// ================================
// CBS3D
//
// MOMENTUM RESIDUAL ASSEMBLY FOR CBS STEP 1.
//
// THE SEMI-IMPLICIT MOMENTUM PREDICTOR IS WRITTEN IN THE NODAL FORM:
//
//     M_L / dt * (u* - u^n) = r_m
//
// OR:
//
//     u* = u^n + D_u^(-1) r_m
//
// WHERE:
//
//     M_L        LUMPED MOMENTUM MASS MATRIX
//     D_u^(-1)   INVERSE MOMENTUM mass/time DIAGONAL STORED IN elcoe2
//     r_m        STEP 1 MOMENTUM RESIDUAL STORED IN RHS
//
// THE ASSEMBLED RESIDUAL CONTAINS:
//
//     1. GALERKIN CONVECTION
//     2. CBS CHARACTERISTIC CORRECTION
//     3. VISCOUS DIFFUSION
//
// PRESSURE CORRECTION IS NOT PERFORMED HERE. IT IS APPLIED LATER IN CBS
// STEP 3.
//
// MOMENTUM IS ASSEMBLED ONLY OVER FLUID ELEMENTS:
//
//     mat_elem(e) = 0
//
// THE NODAL VELOCITY UPDATE ITSELF IS PERFORMED IN Steps::step1SemiImplicit().
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class MomentumAssembly
    {
    public:
        // ASSEMBLES THE COMPLETE CBS STEP 1 MOMENTUM RESIDUAL.
        static void assembleStep1Rhs(CBSStateSI& s);

    };
}
