#pragma once

// ================================
// CBS3D
//
// CONVERGENCE MEASURES FOR THE CBS ITERATION LOOP.
//
// FOR A NODAL VARIABLE PHI, THE RELATIVE CHANGE BETWEEN TWO CBS ITERATIONS IS
//
//     R_phi =
//         sqrt[ sum_i (phi_i^(n+1) - phi_i^n)^2
//               /
//               (sum_i (phi_i^(n+1))^2 + EPSILON) ]
//
// THE CURRENT-FIELD L2 NORM IS
//
//     ||phi^(n+1)||_2 = sqrt[ sum_i (phi_i^(n+1))^2 ]
//
// FOR VELOCITY AND TEMPERATURE, AN ADDITIONAL RESIDUAL IS RECONSTRUCTED ON
// THE ASSEMBLED RHS SCALE BY DIVIDING THE NODAL UPDATE BY THE INVERSE DIAGONAL:
//
//     r_u,i = (u_i^(n+1) - u_i^n) / elcoe2(i)
//
//     r_T,i = (T_i^(n+1) - T_i^n) / elcoe2p(i)
//
// MATERIAL-DOMAIN TREATMENT:
//
//     VELOCITY     FLUID-ONLY NODES THAT DO NOT TOUCH THE SOLID
//     PRESSURE     ALL FLUID-CONNECTED NODES, INCLUDING INTERFACE NODES
//     TEMPERATURE  COMPLETE FLUID-SOLID THERMAL DOMAIN
//
// RESIDUAL STORAGE IN CBSStateSI::hb:
//
//     hb[0]   RELATIVE RESIDUAL OF u
//     hb[1]   L2 NORM OF u
//     hb[2]   RHS-SCALE RESIDUAL OF u
//
//     hb[3]   RELATIVE RESIDUAL OF v
//     hb[4]   L2 NORM OF v
//     hb[5]   RHS-SCALE RESIDUAL OF v
//
//     hb[6]   RELATIVE RESIDUAL OF w
//     hb[7]   L2 NORM OF w
//     hb[8]   RHS-SCALE RESIDUAL OF w
//
//     hb[9]   RELATIVE PRESSURE RESIDUAL
//     hb[10]  L2 NORM OF PRESSURE
//     hb[11]  ABSOLUTE PRESSURE-UPDATE NORM
//
//     hb[12]  RELATIVE TEMPERATURE RESIDUAL
//     hb[13]  L2 NORM OF TEMPERATURE
//     hb[14]  RHS-SCALE TEMPERATURE RESIDUAL
//
// CBSStateSI::hb MUST THEREFORE CONTAIN 15 ENTRIES.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class Convergence
    {
    public:
        // CALCULATES ALL VELOCITY, PRESSURE AND TEMPERATURE CONVERGENCE
        // MEASURES FOR THE CURRENT CBS ITERATION.
        static void evaluate(CBSStateSI& s);

        // RETURNS TRUE WHEN EVERY ENABLED STEADY-STATE CRITERION IS SATISFIED.
        static bool steadyStateReached(const CBSStateSI& s);

        // RETURNS THE LARGEST RELATIVE RESIDUAL AMONG u, v AND w.
        static Real velocityResidual(const CBSStateSI& s);

        // RETURNS THE RELATIVE PRESSURE RESIDUAL.
        static Real pressureResidual(const CBSStateSI& s);

        // RETURNS THE RELATIVE TEMPERATURE RESIDUAL.
        static Real temperatureResidual(const CBSStateSI& s);

        // RETURNS THE RELATIVE L2 RESIDUAL OF THE SPALART-ALLMARAS WORKING
        // VARIABLE:
        //
        //     R_nu = ||nu_tilde^(n+1) - nu_tilde^n|| / max(||nu_tilde^(n+1)||, eps)
        //
        // UNDER MPI THE TWO SUMS ARE ACCUMULATED OVER OWNED NODES ONLY AND THEN
        // REDUCED WITH MPI_Allreduce, SO THE REPORTED VALUE IS THE GLOBAL
        // RESIDUAL AND DOES NOT CHANGE WITH THE NUMBER OF PARTITIONS.  SUMMING
        // OVER ALL LOCAL NODES INSTEAD WOULD COUNT EVERY INTERFACE NODE ONCE PER
        // RANK THAT HOLDS A COPY.
        static Real turbulenceResidual(const CBSStateSI& s);

        // GLOBAL EXTREMA OF THE SPALART-ALLMARAS FIELDS.
        //
        // ALL VALUES ARE REDUCED WITH MPI_Allreduce OVER OWNED NODES AND LOCAL
        // ELEMENTS, SO THEY ARE INDEPENDENT OF THE PARTITION COUNT AND CAN BE
        // COMPARED DIRECTLY BETWEEN A SERIAL AND A DISTRIBUTED RUN.  THEY EXIST
        // TO MAKE A DIVERGING SA FIELD VISIBLE IN THE ITERATION MONITOR WHILE IT
        // IS STILL GROWING, RATHER THAN AFTER IT HAS PRODUCED A NON-FINITE
        // EFFECTIVE VISCOSITY.
        struct TurbulenceDiagnostics
        {
            Real nu_tilde_min = 0.0;
            Real nu_tilde_max = 0.0;
            Real nu_t_min = 0.0;
            Real nu_t_max = 0.0;
            Real mu_t_max = 0.0;
            Real mu_eff_max = 0.0;
            Real chi_max = 0.0;
            Real residual = 0.0;

            // SSG/LRR-OMEGA (turbulence_model = 2) ONLY.
            Real rsm_k_min = 0.0;
            Real rsm_k_max = 0.0;
            Real rsm_omega_min = 0.0;
            Real rsm_omega_max = 0.0;
            long long rsm_clips[4] = { 0, 0, 0, 0 };
        };

        static TurbulenceDiagnostics turbulenceDiagnostics(const CBSStateSI& s);
    };
}
