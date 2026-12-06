#pragma once

// ================================
// CBS3D
//
// HIGH-LEVEL EXECUTION OF THE SEMI-IMPLICIT CBS STEPS AND THE OPTIONAL
// SPALART-ALLMARAS TURBULENCE TRANSPORT STEP.
//
// THE NUMERICAL SEQUENCE IS:
//
//     STEP 1     MOMENTUM PREDICTOR
//     STEP 2     PRESSURE SOLVE
//     STEP 3     PRESSURE-GRADIENT VELOCITY CORRECTION
//     STEP SA    SPALART-ALLMARAS TURBULENCE TRANSPORT, WHEN ENABLED
//     STEP 4     ENERGY EQUATION
//
// STEP SA IS DELIBERATELY NOT CALLED STEP 5.  IT IS NOT A FIFTH CBS SPLITTING
// STEP.  IT IS AN ADDITIONAL TRANSPORTED SCALAR EQUATION INSERTED AFTER THE
// CORRECTED VELOCITY IS AVAILABLE FROM STEP 3 AND BEFORE THE ENERGY EQUATION USES
// THE UPDATED TURBULENT THERMAL DIFFUSIVITY.
//
// FOR THE SEMI-IMPLICIT CBS FORMULATION, THE STANDARD NODAL UPDATES HAVE THE
// GENERAL FORM:
//
//     u*       = u^n + D_u^(-1) r_m
//
//     A_p p    = b_p
//
//     u^(n+1)  = u* + D_u^(-1) r_p
//
//     nu_tilde^(n+1) = nu_tilde^n + D_u^(-1) r_SA
//
//     T^(n+1)  = T^n + D_T^(-1) r_T
//
// WHERE:
//
//     D_u^(-1) = elcoe2   INVERSE FLUID LUMPED mass/time DIAGONAL
//     D_T^(-1) = elcoe2p  INVERSE thermal-capacitance/time DIAGONAL
//
// THE DETAILED FINITE-ELEMENT RESIDUALS ARE ASSEMBLED IN MomentumAssembly,
// PressureAssembly, SpalartAllmarasAssembly AND EnergyAssembly.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class Steps
    {
    public:
        // EXECUTES CBS STEP 1: MOMENTUM PREDICTOR.
        static void step1(CBSStateSI& s);

        // EXECUTES CBS STEP 2: PRESSURE-SYSTEM ASSEMBLY AND SOLUTION.
        static void step2(CBSStateSI& s);

        // EXECUTES CBS STEP 3: VELOCITY CORRECTION FROM THE PRESSURE GRADIENT.
        static void step3(CBSStateSI& s);

        // EXECUTES THE OPTIONAL SPALART-ALLMARAS TURBULENCE TRANSPORT STEP.
        static void stepSpalartAllmaras(CBSStateSI& s);

        // EXECUTES CBS STEP 4: THERMAL OR CHT ENERGY UPDATE.
        static void step4(CBSStateSI& s);

    private:
        static void step1SemiImplicit(CBSStateSI& s);
        static void step2SemiImplicit(CBSStateSI& s);
        static void step3SemiImplicit(CBSStateSI& s);
        static void step4Energy(CBSStateSI& s);

        // REPORTS THAT THE EXPLICIT CBS KERNELS ARE NOT YET AVAILABLE.
        static void rejectExplicitMode(const char* step_name);
    };
}
