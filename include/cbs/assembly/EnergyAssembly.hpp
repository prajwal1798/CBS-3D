#pragma once

// ================================
// CBS3D
//
// ENERGY-EQUATION RESIDUAL ASSEMBLY FOR THREE-DIMENSIONAL CONJUGATE HEAT
// TRANSFER.
//
// THE DIMENSIONAL ENERGY EQUATION IS:
//
//     rho cp [ dT/dt + u . grad(T) ]
//         = div(k grad(T)) + Q
//
// THE SEMI-IMPLICIT NODAL UPDATE IS:
//
//     T^(n+1) = T^n + D_T^(-1) r_T
//
// WHERE:
//
//     D_T^(-1) = elcoe2p
//
// IS THE INVERSE LUMPED thermal-capacitance/time DIAGONAL AND r_T IS ASSEMBLED
// INTO rhs1.
//
// ELEMENT TREATMENT:
//
//     FLUID ELEMENT:
//         CONVECTION
//         CBS/SUPG-style CONVECTION STABILISATION
//         THERMAL DIFFUSION
//         VOLUMETRIC HEAT SOURCE
//
//     SOLID ELEMENT:
//         THERMAL DIFFUSION
//         VOLUMETRIC HEAT SOURCE
//
// BOUNDARY TREATMENT:
//
//     BC 532:
//         PRESCRIBED EXTERNAL HEAT FLUX
//
//     BC 901:
//         CONFORMAL FLUID-SOLID INTERFACE
//
// NO SEPARATE INTERFACE RHS IS REQUIRED FOR BC 901 BECAUSE FLUID AND SOLID
// TETRAHEDRA SHARE THE SAME INTERFACE NODES. TEMPERATURE CONTINUITY IS
// THEREFORE IMPOSED NATURALLY BY THE CONFORMAL FINITE-ELEMENT MESH.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class EnergyAssembly
    {
    public:
        // ASSEMBLES THE COMPLETE CBS STEP 4 THERMAL RESIDUAL.
        static void assembleStep4Rhs(CBSStateSI& s);

        // ================================
        // ASSEMBLE ONLY ONE MATERIAL: 0 = ALL ELEMENTS (DEFAULT), 1 = FLUID
        // ELEMENTS ONLY, 2 = SOLID ELEMENTS ONLY. USED BY THE SPLIT CHT WALL
        // MODEL (CHTWallModelCoupling::assembleSplitEnergy).
        // ================================
        static void setMaterialFilter(int filter);

        // ================================
        // LINEAR PART OF THE ELEMENT RESIDUAL OF assembleStep4Rhs:
        //     lrhs_a = SUM_b M[a][b] T_b + (TERMS INDEPENDENT OF T)
        // (CONVECTION, ITS div(u) CORRECTION, STABILISATION AND CONDUCTION,
        // FOR THE CURRENT UNKNO AND DELTE). INDICES 1..4. USED BY THE
        // IMPLICIT STEADY ENERGY SOLVER.
        // ================================
        static void elementOperator(const CBSStateSI& s, Int ie, Real M[5][5]);
    };
}
