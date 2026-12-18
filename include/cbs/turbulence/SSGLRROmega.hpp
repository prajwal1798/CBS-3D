#pragma once

// ================================
// CBS3D
//
// SSG/LRR-OMEGA DIFFERENTIAL REYNOLDS-STRESS MODEL: POINTWISE CLOSURE.
//
// NASA TURBULENCE MODELING RESOURCE, SSG/LRR-RSM-w2012 AND -w2012-SD,
// EISFELD, RUMSEY & TOGITI, AIAA J. 54(5), 2016 (VERIFY AGAINST THE JOURNAL
// TEXT AND ITS ERRATUM).  SIGN CONVENTION OF THE TMR PAGE:
//
//     R_ij = + <u_i' u_j'>,   k = R_kk / 2,   TOTAL KINEMATIC STRESS
//     tau_ij = 2 nu S*_ij - R_ij.
//
// TRANSPORT EQUATIONS (INCOMPRESSIBLE, CONSTANT DENSITY):
//
//     dR_ij/dt + d(u_k R_ij)/dx_k = P_ij + PI_ij - eps_ij + D_ij
//     P_ij   = -R_ik du_j/dx_k - R_jk du_i/dx_k
//     eps_ij = (2/3) C_mu k omega delta_ij
//     PI_ij  = -(C1 eps + C1* P_kk/2) a_ij
//              + C2 eps (a_ik a_kj - (1/3) a_kl a_kl delta_ij)
//              + (C3 - C3* sqrt(a_kl a_kl)) k S*_ij
//              + C4 k (a_ik S_jk + a_jk S_ik - (2/3) a_kl S_kl delta_ij)
//              + C5 k (a_ik W_jk + a_jk W_ik)
//     a_ij   = R_ij / k - (2/3) delta_ij,   eps = C_mu k omega
//
//     domega/dt + d(u_k omega)/dx_k = alpha (omega/k) P_kk/2 - beta omega^2
//              + d/dx_k[(nu + sigma_w k/omega) domega/dx_k]
//              + (sigma_d/omega) max(dk/dx_j domega/dx_j, 0)
//
// EVERY COEFFICIENT IS BLENDED phi = F1 phi_omega + (1 - F1) phi_eps WITH
//
//     F1   = tanh(zeta^4)
//     zeta = min{ max[ sqrt(k)/(C_mu omega d), 500 nu/(omega d^2) ],
//                 4 sigma_w_eps k / (CD d^2) }
//     CD   = sigma_d_eps max(grad k . grad omega, 0) / omega
// ================================

#include "cbs/core/Types.hpp"

#include <cmath>

namespace cbs
{
    namespace turbulence
    {
        // COMPONENT ORDER OF THE SIX TRANSPORTED STRESSES:
        //
        //     1 R_11   2 R_22   3 R_33   4 R_12   5 R_13   6 R_23
        //
        // rsm_index(i, j) RETURNS THE COMPONENT NUMBER FOR 1 <= i, j <= 3.
        inline Int rsm_index(const Int i, const Int j)
        {
            if (i == j)
            {
                return i;
            }
            const Int lo = i < j ? i : j;
            const Int hi = i < j ? j : i;
            if (lo == 1)
            {
                return hi == 2 ? 4 : 5;
            }
            return 6;
        }

        // TMR CONSTANTS.  THE omega SET IS THE NEAR-WALL (LRR) SET, THE eps
        // SET THE OUTER (SSG) SET.  C4 AND C5 OF THE omega SET FOLLOW FROM
        // C2_LRR:
        //
        //     C4 = 0.5 (18 C2_LRR + 12) / 11,   C5 = 0.5 (-14 C2_LRR + 20) / 11
        //
        // THE SIMPLE-DIFFUSION COEFFICIENT IS THE TWO-THIRDS ISOTROPIC LIMIT OF
        // THE GENERALISED ONE:
        //
        //     D_SD = 0.5 C_mu F1 + (2/3) 0.22 (1 - F1) = (2/3) D_GGD.
        struct SSGLRROmegaConstants
        {
            Real c_mu = 0.09;
            Real c2_lrr = 0.52;

            Real alpha_w = 0.5556;
            Real beta_w = 0.075;
            Real sigma_w = 0.5;
            Real sigma_d_w = 0.0;
            Real c1_w = 1.8;
            Real c1s_w = 0.0;
            Real c2_w = 0.0;
            Real c3_w = 0.8;
            Real c3s_w = 0.0;

            Real alpha_e = 0.44;
            Real beta_e = 0.0828;
            Real sigma_e = 0.856;
            Real sigma_d_e = 1.712;
            Real c1_e = 1.7;
            Real c1s_e = 0.9;
            Real c2_e = 1.05;
            Real c3_e = 0.8;
            Real c3s_e = 0.65;
            Real c4_e = 0.625;
            Real c5_e = 0.2;
            Real d_ggd_e = 0.22;

            // POSITIVE FLOOR OF THE CROSS-DIFFUSION TERM CD IN zeta.
            Real cd_floor = 1.0e-20;

            Real c4_w() const { return 0.5 * (18.0 * c2_lrr + 12.0) / 11.0; }
            Real c5_w() const { return 0.5 * (-14.0 * c2_lrr + 20.0) / 11.0; }
            Real d_ggd_w() const { return 0.75 * c_mu; }
        };

        // COEFFICIENTS AFTER BLENDING WITH F1.
        struct SSGLRROmegaCoefficients
        {
            Real alpha = 0.0;
            Real beta = 0.0;
            Real sigma_w = 0.0;
            Real sigma_d = 0.0;
            Real c1 = 0.0;
            Real c1s = 0.0;
            Real c2 = 0.0;
            Real c3 = 0.0;
            Real c3s = 0.0;
            Real c4 = 0.0;
            Real c5 = 0.0;
            Real d_ggd = 0.0;
            Real d_sd = 0.0;
        };

        // F1 = tanh(zeta^4), zeta AS IN THE FILE BANNER.  grad_k_dot_grad_w IS
        // grad k . grad omega; d IS THE WALL DISTANCE, nu THE MOLECULAR
        // KINEMATIC VISCOSITY.
        Real blendingF1(
            Real k,
            Real omega,
            Real d,
            Real nu,
            Real grad_k_dot_grad_w,
            const SSGLRROmegaConstants& c);

        // phi = F1 phi_omega + (1 - F1) phi_eps FOR EVERY COEFFICIENT.
        SSGLRROmegaCoefficients blendedCoefficients(
            Real f1,
            const SSGLRROmegaConstants& c);

        // EXACT PRODUCTION P_ij = -R_ik G_jk - R_jk G_ik, WITH
        // G_ij = du_i/dx_j.  ARRAYS USE INDICES 1..3.
        void production(
            const Real r[4][4],
            const Real g[4][4],
            Real p[4][4]);

        // PRESSURE-STRAIN PI_ij OF THE FILE BANNER FOR STRESS r, VELOCITY
        // GRADIENT g AND SPECIFIC DISSIPATION omega.  k IS TAKEN FROM r AND
        // MUST BE POSITIVE.
        void pressureStrain(
            const Real r[4][4],
            const Real g[4][4],
            Real omega,
            Real c_mu,
            const SSGLRROmegaCoefficients& b,
            Real pi[4][4]);

        // NON-NEGATIVE DIAGONAL COEFFICIENT FOR THE POINT-IMPLICIT DELTA-FORM
        // UPDATE OF R_ij:
        //
        //     c_R = C1 C_mu omega + (C1*/2) max(P_kk, 0)/k   (SLOW RETURN)
        //         + (1/3) C_mu omega                         (DIAGONAL ONLY,
        //                                                     d eps_ii / d R_ii)
        //
        // IT ONLY SCALES THE PSEUDO-TIME STEP; THE STEADY STATE IS THE ZERO OF
        // THE EXPLICIT RESIDUAL.
        Real stressImplicitCoefficient(
            Real k,
            Real omega,
            Real p_kk,
            Real c_mu,
            const SSGLRROmegaCoefficients& b,
            bool diagonal_component);

        // REALIZABILITY LIMITER ON ONE SYMMETRIC TENSOR (COMPONENT ORDER OF
        // rsm_index).  RETURNS THE NUMBER OF CLIPS PER KIND:
        //
        //     clips[0]  R_aa < 0 SET TO ZERO
        //     clips[1]  |R_ab| > sqrt(R_aa R_bb) LIMITED
        //     clips[2]  NEGATIVE EIGENVALUE REMOVED (project_psd ONLY)
        //
        // THE COMPONENT CONDITIONS (TMR) DO NOT GUARANTEE A POSITIVE
        // SEMI-DEFINITE TENSOR; project_psd ADDS THE EIGENVALUE PROJECTION
        //     R <- V max(Lambda, 0) V^T.
        void realize(
            Real r[7],
            bool project_psd,
            Int clips[3]);

        // ================================
        // WALL-FUNCTION STATE (rsm_wall_treatment 1)
        //
        // LOG-LAYER EQUILIBRIUM OF THE OMEGA-SET (LRR) PRESSURE-STRAIN IN
        // SIMPLE SHEAR, P_ij + PI_ij - eps_ij = 0, SOLVED FOR THE ANISOTROPY
        // a_ij = R_ij/k - (2/3) delta_ij (VERIFIED IN THE UNIT TEST):
        //
        //     a11 = 0.23973063973063979   (STREAMWISE)
        //     a22 = -0.22895622895622891  (WALL-NORMAL)
        //     a33 = -(a11 + a22)          (SPANWISE)
        //     a12 = -0.3054805540029093   (y INTO THE FLUID)
        //
        // THE TOTAL SHEAR IN THE LOG LAYER IS u_tau^2, SO -R12 = u_tau^2 AND
        //
        //     k = u_tau^2 / |a12|,   R_ij = k (a_ij + (2/3) delta_ij)
        //
        // (R11, R22, R33, R12)/u_tau^2 = (2.967, 1.433, 2.147, -1).
        // WITH eps = C_mu k omega = P = u_tau^3/(kappa y):
        //
        //     omega_log = u_tau / (C_mu (k/u_tau^2) kappa y)
        //               = u_tau / (0.29462 kappa y)
        //     omega_vis = 6 nu / (beta_1 y^2)
        //     omega     = sqrt(omega_vis^2 + omega_log^2)
        //
        // t IS THE UNIT TANGENT OF THE SAMPLED VELOCITY, n THE UNIT NORMAL
        // POINTING INTO THE FLUID.  r RECEIVES THE GLOBAL-FRAME TENSOR
        //     R = k(a+2/3 I) EXPRESSED IN (t, n, b = t x n).
        // ================================
        struct LogLayerEquilibrium
        {
            Real a11 = 0.23973063973063979;
            Real a22 = -0.22895622895622891;
            Real a12 = -0.3054805540029093;
            Real a33() const { return -(a11 + a22); }
            Real k_plus() const { return 1.0 / std::abs(a12); }
        };

        void wallFunctionStress(
            Real u_tau,
            const Real t[3],
            const Real n[3],
            Real r[7]);

        Real wallFunctionOmega(
            Real u_tau,
            Real y,
            Real nu,
            Real kappa,
            const SSGLRROmegaConstants& c);

        // EIGENVALUES OF A SYMMETRIC 3 x 3 TENSOR (COMPONENT ORDER OF
        // rsm_index) BY THE JACOBI METHOD, WITH EIGENVECTORS AS COLUMNS OF v.
        void symmetricEigen(
            const Real r[7],
            Real lambda[4],
            Real v[4][4]);
    }
}
