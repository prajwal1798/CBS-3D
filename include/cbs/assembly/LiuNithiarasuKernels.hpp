#pragma once

// ================================
// CBS3D
//
// SMALL ALGEBRAIC KERNELS THAT ENCODE THE 3-D P1/TET4 MATRICES DOCUMENTED IN
// CHUN-BIN LIU (2005), APPENDIX B, FOR THE CBS RANS FORMULATION DEVELOPED AT
// Swansea under P. Nithiarasu.
//
// THESE ROUTINES ARE DELIBERATELY MESH-AGNOSTIC.  THEY MAKE THE TWO FORMULATION
// DETAILS THAT ARE EASIEST TO LOSE DURING A C++ REWRITE EXPLICIT AND TESTABLE:
//
//   1. MOMENTUM DIFFUSION IS THE FULL DEVIATORIC SYMMETRIC STRESS, NOT THREE
//      UNRELATED SCALAR LAPLACIANS;
//   2. SCALAR convection/stabilisation USES div(u q) AND div(u N_a), EXACTLY AS
//      IN THE C_nu AND K_{u nu} MATRICES OF APPENDIX B.
// ================================

#include "cbs/core/Types.hpp"

namespace cbs
{
    namespace liu_nithiarasu
    {
        // INTEGRAL OF N_a q_h OVER A FOUR-NODE TETRAHEDRON.  FOR P1 TET4:
        //
        //   int N_a q_h dV = V/20 * (sum_b q_b + q_a).
        inline Real consistent_scalar_load(
            const Real volume,
            const Real q[5],
            const Int a)
        {
            Real sum = 0.0;
            for (Int b = 1; b <= 4; ++b)
            {
                sum += q[b];
            }
            return volume * (sum + q[a]) / 20.0;
        }

        // INTEGRAL OF N_a f_h FOR A LINEAR NODAL SCALAR f_h.
        inline Real consistent_linear_load(
            const Real volume,
            const Real f[5],
            const Int a)
        {
            return consistent_scalar_load(volume, f, a);
        }

        // EXACT INTEGRAL OF THE PRODUCT OF TWO P1 SCALARS WHOSE NODAL VALUES ARE
        // f_a AND g_a:
        //
        //   int f_h g_h dV = V/20 * [(sum f)(sum g) + sum(f_a g_a)].
        inline Real p1_product_integral(
            const Real volume,
            const Real f[5],
            const Real g[5])
        {
            Real sf = 0.0;
            Real sg = 0.0;
            Real sfg = 0.0;
            for (Int a = 1; a <= 4; ++a)
            {
                sf += f[a];
                sg += g[a];
                sfg += f[a] * g[a];
            }
            return volume * (sf * sg + sfg) / 20.0;
        }

        // FORMS THE KINEMATIC DEVIATORIC STRESS USED BY LIU APPENDIX B Eq. B.5:
        //
        // tau_ij = nu_eff [du_i/dx_j + du_j/dx_i
        //                   - 2/3 div(u) delta_ij].
        //
        // THE GRADIENT ARRAYS USE INDICES 1..3.
        inline void deviatoric_stress(
            const Real velocity_gradient[4][4],
            const Real nu_eff,
            Real tau[4][4])
        {
            const Real div_u =
                velocity_gradient[1][1]
                + velocity_gradient[2][2]
                + velocity_gradient[3][3];

            for (Int i = 1; i <= 3; ++i)
            {
                for (Int j = 1; j <= 3; ++j)
                {
                    tau[i][j] = nu_eff *
                        (velocity_gradient[i][j]
                         + velocity_gradient[j][i]
                         - (i == j ? (2.0 / 3.0) * div_u : 0.0));
                }
            }
        }

        // NODAL VALUES OF div(u q) FOR P1 u AND q.  THE DIVERGENCE ITSELF IS
        // LINEAR BECAUSE u_h q_h IS QUADRATIC:
        //
        //   div(u q) = u . grad(q) + q div(u).
        inline void conservative_scalar_divergence_nodes(
            const Real velocity[5][4],
            const Real q[5],
            const Real grad_q[4],
            const Real div_u,
            Real div_uq[5])
        {
            for (Int a = 1; a <= 4; ++a)
            {
                div_uq[a] =
                    velocity[a][1] * grad_q[1]
                    + velocity[a][2] * grad_q[2]
                    + velocity[a][3] * grad_q[3]
                    + q[a] * div_u;
            }
        }

        // NODAL VALUES OF div(u N_a), USED BY THE LIU CBS STABILISATION MATRIX
        // K_{u nu} = -1/2 int div(u N)^T div(u N) dV (APPENDIX B Eq. B.60).
        inline void test_function_divergence_nodes(
            const Real velocity[5][4],
            const Real grad_na[4],
            const Real div_u,
            const Int test_node,
            Real div_u_na[5])
        {
            for (Int b = 1; b <= 4; ++b)
            {
                div_u_na[b] =
                    velocity[b][1] * grad_na[1]
                    + velocity[b][2] * grad_na[2]
                    + velocity[b][3] * grad_na[3]
                    + (b == test_node ? div_u : 0.0);
            }
        }
    }
}
