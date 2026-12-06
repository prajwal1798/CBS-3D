#pragma once

// ================================
// CBS3D
//
// SPALART-ALLMARAS TURBULENCE ASSEMBLY INTERFACE.
//
// THIS CLASS OWNS THE CBS-LEVEL ROUTINES FOR THE TRANSPORTED SA WORKING
// VARIABLE.  THE VARIABLE ADVANCED BY THE MODEL IS
//
//     nu_tilde
//
// NOT THE EDDY VISCOSITY ITSELF.  THE EDDY VISCOSITY IS CALCULATED AFTERWARDS
// FROM
//
//     nu_t = nu_tilde fv1
//     mu_t = rho nu_t
//
// THE CLASS THEREFORE CONTAINS TWO SEPARATE GROUPS OF OPERATIONS:
//
//     1. SA TRANSPORT EQUATION ASSEMBLY AND NODAL UPDATE.
//     2. CONVERSION OF nu_tilde INTO nu_t, mu_t, mu_eff AND k_eff.
//
// THE LAMINAR PATH MUST REMAIN UNTOUCHED.  WHEN turbulence_on = 0, THE
// EFFECTIVE PROPERTIES ARE RESET TO THEIR MOLECULAR VALUES:
//
//     mu_eff_e = mu_e
//     k_eff_e  = k_e
//
// NO PRESSURE EQUATION IS ASSEMBLED HERE.  THE PRESSURE CORRECTION REMAINS THE
// ORIGINAL CBS STEP 2 OPERATOR.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class SpalartAllmarasAssembly
    {
    public:
        // RESTORES THE TURBULENCE-DERIVED ELEMENT PROPERTIES TO LAMINAR VALUES.
        static void resetEffectiveProperties(CBSStateSI& s);

        // CONVERTS THE CURRENT nu_tilde FIELD INTO nu_t, mu_t, mu_eff AND k_eff.
        static void updateEddyViscosity(CBSStateSI& s);

        // ASSEMBLES THE FINITE-ELEMENT RESIDUAL OF THE SA TRANSPORT EQUATION.
        static void assembleTransportRhs(CBSStateSI& s);

        // APPLIES THE NODAL SA UPDATE USING THE ASSEMBLED RESIDUAL.
        static void updateNuTilde(CBSStateSI& s);
    };
}
