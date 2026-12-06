#pragma once

// ================================
// CBS3D
//
// ALGEBRAIC SUPPORT ROUTINES FOR THE SPALART-ALLMARAS TURBULENCE MODEL.
//
// THIS FILE DELIBERATELY CONTAINS ONLY SMALL SCALAR FORMULAE.  IT DOES NOT KNOW
// ANYTHING ABOUT THE MESH, ELEMENTS, NODES, MPI PARTITIONS, OR THE CBS TIME
// INTEGRATION LOOP.  KEEPING THESE FORMULAE SEPARATE MAKES THE TURBULENCE MODEL
// EASIER TO CHECK BEFORE IT IS COUPLED TO THE FINITE-ELEMENT ASSEMBLY.
//
// CODING-STYLE RULE FOR THIS PUBLIC SOLVER:
//
//     * USE PLAIN C++ SYNTAX;
//     * AVOID DECORATIVE ATTRIBUTES SUCH AS [[nodiscard]];
//     * AVOID COMPACT NAMESPACE SYNTAX;
//     * KEEP EVERY FORMULA CLOSE TO THE NOTATION USED IN THE TURBULENCE MODEL.
//
// THE FULL SA TRANSPORT EQUATION IS NOT ASSEMBLED HERE.  THESE ROUTINES ARE USED
// BY THE TURBULENCE ASSEMBLY TO EVALUATE fv1, fv2, FW, PRODUCTION, DESTRUCTION,
// AND THE EDDY-VISCOSITY RELATION.
// ================================

#include "cbs/core/Types.hpp"

namespace cbs
{
    namespace turbulence
    {
        // STANDARD SPALART-ALLMARAS CONSTANTS.
        //
        // cb1, SIGMA, cb2, KAPPA, cw2, cw3, cv1, ct3 AND ct4 ARE THE USUAL
        // CONSTANTS OF THE STANDARD ONE-EQUATION SA MODEL.  THE CONSTANT cw1 IS
        // NOT STORED DIRECTLY BECAUSE IT IS DERIVED FROM cb1, cb2, SIGMA AND
        // kappa.
        struct SpalartAllmarasConstants
        {
            Real cb1 = 0.1355;
            Real sigma = 2.0 / 3.0;
            Real cb2 = 0.622;
            Real kappa = 0.41;
            Real cw2 = 0.3;
            Real cw3 = 2.0;
            Real cv1 = 7.1;
            Real ct3 = 1.2;
            Real ct4 = 0.5;

            // CONSTANTS USED IN THE ALLMARAS-JOHNSON-SPALART LIMITING OF
            // S_tilde.  THE LIMITER AVOIDS AN INVALID DENOMINATOR WHEN THE
            // UNMODIFIED CORRECTION S_bar IS TOO NEGATIVE.
            Real c2 = 0.7;
            Real c3 = 0.9;

            // SA-NEG CONSTANT.  THE NEGATIVE BRANCH IS NOT ACTIVATED BY THE
            // FIRST SA IMPLEMENTATION, BUT THE CONSTANT IS KEPT HERE SO THE
            // INTERFACE REMAINS STABLE WHEN SA-NEG IS ADDED LATER.
            Real cn1 = 16.0;

            Real cw1() const;
        };

        // RATIO BETWEEN THE TRANSPORTED SA WORKING VARIABLE AND THE MOLECULAR
        // KINEMATIC VISCOSITY.
        Real chi(Real nu_tilde, Real molecular_nu);

        // VISCOSITY DAMPING FUNCTIONS.
        Real fv1(Real chi_value, const SpalartAllmarasConstants& c);
        Real fv2(Real chi_value, Real fv1_value);
        Real ft2(Real chi_value, const SpalartAllmarasConstants& c);

        // COMPUTES THE CORRECTION S_bar USED IN S_tilde.
        Real sBar(
            Real nu_tilde,
            Real molecular_nu,
            Real wall_distance,
            const SpalartAllmarasConstants& c);

        // APPLIES THE PROTECTED S_tilde FORMULA.  THE INPUT OMEGA IS THE
        // MAGNITUDE OF VORTICITY USED BY THE SA MODEL.
        Real limitedSTilde(
            Real omega,
            Real s_bar,
            const SpalartAllmarasConstants& c);

        // COMPUTES THE WALL-DESTRUCTION ARGUMENT r, LIMITED TO THE INTERVAL
        // [0, 10] FOR THE STANDARD NON-NEGATIVE SA BRANCH.
        Real rFunction(
            Real nu_tilde,
            Real s_tilde,
            Real wall_distance,
            const SpalartAllmarasConstants& c);

        // WALL-DESTRUCTION FUNCTION.
        Real fw(Real r_value, const SpalartAllmarasConstants& c);

        // EDDY-VISCOSITY RELATION:
        //
        //     nu_t = nu_tilde * fv1
        //
        // FOR THE FIRST NON-NEGATIVE SA IMPLEMENTATION, NEGATIVE nu_tilde DOES
        // NOT CREATE NEGATIVE EDDY VISCOSITY.  THE RETURNED nu_t IS ZERO WHEN
        // nu_tilde IS NOT POSITIVE.
        Real eddyKinematicViscosity(
            Real nu_tilde,
            Real molecular_nu,
            const SpalartAllmarasConstants& c);

        // SA-NEG AUXILIARY FUNCTION.  IT IS PROVIDED FOR A LATER ROBUST BRANCH;
        // THE STANDARD SA PATH DOES NOT CALL IT DURING THE FIRST IMPLEMENTATION.
        Real negativeBranchFn(
            Real chi_value,
            const SpalartAllmarasConstants& c);

        // POINTWISE PRODUCTION AND DESTRUCTION TERMS OF THE STANDARD SA MODEL.
        Real productionTerm(
            Real nu_tilde,
            Real s_tilde,
            Real ft2_value,
            const SpalartAllmarasConstants& c);

        Real destructionCoefficient(
            Real wall_distance,
            Real fw_value,
            Real ft2_value,
            const SpalartAllmarasConstants& c);

        Real destructionTerm(
            Real nu_tilde,
            Real wall_distance,
            Real fw_value,
            Real ft2_value,
            const SpalartAllmarasConstants& c);
    }
}
