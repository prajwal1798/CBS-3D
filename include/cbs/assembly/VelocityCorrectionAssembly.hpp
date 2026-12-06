#pragma once

// ================================
// CBS3D
//
// FINITE-ELEMENT ASSEMBLY OF THE CBS STEP 3 PRESSURE-GRADIENT CORRECTION.
//
// FOR EACH FLUID P1 TETRAHEDRON, THE ELEMENT CONTRIBUTION IS
//
//     r_{p,a}^{(e)} = - (V_e / 4) grad(p_h)|_e
//
// WITH
//
//     grad(p_h)|_e = sum_b p_b grad(N_b).
//
// THE ROUTINE PERFORMS RANK-LOCAL ELEMENT ASSEMBLY ONLY. IN DISTRIBUTED-MEMORY
// EXECUTION, SHARED-NODE CONTRIBUTIONS MUST SUBSEQUENTLY BE REVERSE-SUMMED TO
// THE UNIQUE NODE OWNER BEFORE THE NODAL VELOCITY UPDATE IS APPLIED.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class VelocityCorrectionAssembly
    {
    public:
        // ASSEMBLES THE RANK-LOCAL STEP 3 PRESSURE-GRADIENT VECTOR INTO s.rhs.
        static void assembleStep3Rhs(CBSStateSI& s);
    };
}
