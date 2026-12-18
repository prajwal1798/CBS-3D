#pragma once

// ================================
// CBS3D
//
// GENERIC CBS SCALAR-TRANSPORT ELEMENT RESIDUAL ON P1 TETRAHEDRA.
//
// FOR A TRANSPORTED SCALAR q WITH A SYMMETRIC ELEMENT DIFFUSIVITY TENSOR K,
// THE EXPLICIT CHARACTERISTIC-GALERKIN RESIDUAL OF LOCAL NODE a IS
//
//     r_a = - INTEGRAL N_a div(u q) dV                        CONVECTION
//           - dt_e/2 INTEGRAL div(u N_a) div(u q) dV          CHARACTERISTIC
//           - INTEGRAL grad(N_a) . K grad(q) dV               DIFFUSION
//
// EXACTLY AS THE C_nu, K_u_nu AND K_nu MATRICES OF LIU (2005, APP. B) USED BY
// THE SPALART-ALLMARAS ASSEMBLY.  SOURCES ARE ADDED BY THE CALLER.  WITH P1
// u AND q, div(u q) AND div(u N_a) ARE LINEAR, SO BOTH VOLUME INTEGRALS ARE
// EXACT; grad(q) IS CONSTANT, SO THE DIFFUSION INTEGRAL IS V grad(N_a).K grad(q).
// ================================

#include "cbs/core/Types.hpp"

namespace cbs
{
    // GEOMETRY AND KINEMATICS OF ONE ELEMENT, INDICES 1..4 (NODES) AND 1..3
    // (DIRECTIONS).
    struct ScalarTransportElement
    {
        Real volume = 0.0;
        Real dt = 0.0;
        Real grad_n[5][4] = {};
        Real velocity[5][4] = {};
        Real div_u = 0.0;
    };

    class ScalarTransportAssembly
    {
    public:
        // FILLS div_u FROM velocity AND grad_n.
        static void completeKinematics(ScalarTransportElement& e);

        // GRADIENT OF THE P1 FIELD q (CONSTANT IN THE ELEMENT).
        static void gradient(
            const ScalarTransportElement& e,
            const Real q[5],
            Real grad_q[4]);

        // ELEMENT RESIDUAL r_a OF THE FILE BANNER FOR a = 1..4.  k IS THE
        // SYMMETRIC DIFFUSIVITY TENSOR (INDICES 1..3).
        static void residual(
            const ScalarTransportElement& e,
            const Real q[5],
            const Real k[4][4],
            Real r[5]);
    };
}
