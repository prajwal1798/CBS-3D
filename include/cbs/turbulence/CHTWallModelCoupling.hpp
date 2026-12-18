#pragma once

// ================================
// CBS3D
//
// COARSE-WALL TREATMENT FOR A CONFORMAL fluid/solid CHT INTERFACE.
//
// RUNTIME ACTIVATION:
//
//     CBS3D_CHT_WALL_TREATMENT=1
//
// MOMENTUM USES THE EXISTING CONTINUOUS SPALDING WALL LAW ON THE FLUID SIDE OF
// EVERY RECONSTRUCTED fluid/solid TETRAHEDRAL FACE.  STRONG MATERIAL-INTERFACE
// NO-SLIP IS CONVERTED TO STRONG IMPERMEABILITY PLUS WEAK TANGENTIAL TRACTION.
//
// ENERGY USES A CONTINUOUS KADER TEMPERATURE LAW.  SINCE FLUID AND SOLID SHARE
// THE SAME INTERFACE TEMPERATURE DOF, THE UNRESOLVED FLUID-SIDE THERMAL LAYER
// IS REPRESENTED BY REPLACING ONLY THE FIRST FLUID tetrahedron's WALL-NORMAL
// CONDUCTIVITY.  SOLID CONDUCTION AND TANGENTIAL FLUID DIFFUSION ARE RETAINED.
// THIS AVOIDS ADDING AN ARTIFICIAL INTERFACE HEAT SOURCE OR DOUBLE-COUNTING THE
// ORDINARY FIRST-CELL DIFFUSION OPERATOR.
// ================================

#include "cbs/core/CBSStateSI.hpp"

#include <array>
#include <vector>

namespace cbs
{
    namespace turbulence
    {
        struct CHTCapturedWallVelocity
        {
            std::vector<Int> nodes;
            std::vector<std::array<Real, 3>> values;
        };

        struct CHTWallMomentumDiagnostics
        {
            long long local_faces = 0;
            Real local_area = 0.0;
            Real minimum_y_plus = 0.0;
            Real maximum_y_plus = 0.0;
            Real modeled_wall_work = 0.0;
            std::array<Real, 3> modeled_surface_load = {0.0, 0.0, 0.0};
            std::array<Real, 3> assembled_nodal_load = {0.0, 0.0, 0.0};
        };

        struct CHTWallThermalDiagnostics
        {
            long long local_faces = 0;
            Real local_area = 0.0;
            Real minimum_y_plus = 0.0;
            Real maximum_y_plus = 0.0;
            Real minimum_prandtl = 0.0;
            Real maximum_prandtl = 0.0;
            Real minimum_kn_over_k = 0.0;
            Real maximum_kn_over_k = 0.0;
            Real residual_correction_sum = 0.0;
        };

        // ================================
        // LINEAR SPLIT WALL SYSTEM FOR THE IMPLICIT ENERGY SOLVER (FROZEN
        // VELOCITY): THE SAME TERMS AS assembleSplitEnergy, PER MODELLED FACE
        //
        //     Q    = conductance (T_s,a - T_P)    T ROW OF a: -Q,  T_f ROW OF a: +Q
        //     LINK = link (T_P - T_f,a)          (a NOT AN INLET NODE)
        //                                        T_f ROW OF a: +LINK,
        //                                        T ROW OF THE SAMPLE NODE: -LINK
        //
        // conductance = (A/3) k_n / y_P (ZERO ON ADIABATIC FACES),
        // link = (A/3) rho cp 0.41 u_tau / Pr_t; T_P IS T_f WHEN THE SAMPLE
        // NODE IS ITSELF AN INTERFACE NODE.  FLAGS ARE HALO-CONSISTENT.
        // ================================
        struct CHTSplitWallFace
        {
            std::array<Int, 3> nodes = {0, 0, 0};
            Int sample_node = 0;
            Real conductance = 0.0;
            Real link = 0.0;
        };

        struct CHTSplitWallSystem
        {
            Array1D<Real> interface_flag;   // 1 AT INTERFACE NODES
            Array1D<Real> inlet_flag;       // 1 AT INLET-FACE NODES (T_f = INLET T)
            std::vector<CHTSplitWallFace> faces;
        };

        class CHTWallModelCoupling
        {
        public:
            static bool enabled(const CBSStateSI& s);
            static long long globalWallFaceCount(const CBSStateSI& s);
            static bool isModelWallNode(const CBSStateSI& s, Int ip);

            // ================================
            // SPLIT INTERFACE TEMPERATURE (DEFAULT WITH THE WALL MODEL;
            // CBS3D_CHT_WALL_SPLIT=0 RETURNS TO THE SHARED-NODE RANK-ONE
            // TREATMENT). EACH INTERFACE NODE CARRIES THE SOLID SURFACE
            // TEMPERATURE (THE NODAL TEMPERATURE, SOLID ELEMENTS) AND A FLUID
            // WALL TEMPERATURE T_f (FLUID ELEMENTS: THE SLIPPING NEAR-WALL
            // FLUID). THEY EXCHANGE THE KADER WALL-LAW FLUX
            //     q = rho cp u_tau (T_s - T_P) / T+(y_P+)
            // WITH P THE SAMPLE NODE OF EACH WALL FACE. STEADY RUNS ONLY.
            // ================================
            static bool splitEnabled(const CBSStateSI& s);

            // LINEAR SPLIT WALL SYSTEM (SEE ABOVE) AT THE LAGGED VELOCITY.
            static CHTSplitWallSystem splitWallSystem(const CBSStateSI& s);

            // SETS T_f AT THE INTERFACE NODES (OTHER ENTRIES IGNORED).
            static void setFluidTemperature(
                const CBSStateSI& s,
                const Array1D<Real>& fluid_temperature);

            // ASSEMBLES STEP 4: LEAVES IN rhs1 THE SOLID-SIDE (AND NON-
            // INTERFACE) RESIDUAL, UPDATES T_f ITSELF (OWNED + GHOSTS)
            static void assembleSplitEnergy(CBSStateSI& s);

            // FLUID-SIDE TEMPERATURE OF A NODE (T_f AT INTERFACE NODES)
            static Real fluidTemperature(const CBSStateSI& s, Int ip);

            // TRUE AT AN INTERFACE NODE ONCE THE SPLIT IS ACTIVE: ITS NODAL
            // TEMPERATURE IS THE SOLID SURFACE, NOT FIXED BY A FLUID INLET
            static bool isSplitInterfaceNode(const CBSStateSI& s, Int ip);

            static CHTCapturedWallVelocity captureVelocity(
                const CBSStateSI& s,
                bool owned_only);

            static void restoreTangentialAndEnforceImpermeability(
                CBSStateSI& s,
                const CHTCapturedWallVelocity& captured);

            static void enforceImpermeability(
                CBSStateSI& s,
                bool owned_only);

            static CHTWallMomentumDiagnostics addMomentumWallFlux(
                CBSStateSI& s);

            // SSG/LRR-OMEGA WALL-FUNCTION STATE (turbulence_model 2,
            // rsm_wall_treatment 1).  FOR EVERY MODELLED FACE THE SPALDING
            // u_tau OF ITS SAMPLE NODE (CURRENT VELOCITY) GIVES THE LOG-LAYER
            // EQUILIBRIUM STRESS IN THE FACE FRAME AND omega AT THE SAMPLE
            // HEIGHT (wallFunctionStress / wallFunctionOmega).  THE FACE ADDS
            // A/3 TIMES THESE TO ITS THREE NODES:
            //
            //     sums(1)    AREA WEIGHT
            //     sums(2-7)  AREA x R_ij (rsm_index ORDER)
            //     sums(8)    AREA x omega
            //
            // sums HAS SHAPE (8, npoin) AND IS OVERWRITTEN.  THE CALLER SUMS
            // GHOST CONTRIBUTIONS TO OWNERS AND DIVIDES BY THE WEIGHT; A
            // CONVEX COMBINATION OF POSITIVE SEMI-DEFINITE TENSORS STAYS
            // REALIZABLE AT EDGES AND CORNERS.
            static void accumulateReynoldsStressWallState(
                const CBSStateSI& s,
                Array2D<Real>& sums);

            // RECONSTRUCT ORDINARY SA TURBULENT CONDUCTIVITY AND PLACE A
            // CONSERVATIVE WALL-NORMAL STABILITY BOUND IN k_eff_e BEFORE THE
            // EXPLICIT timestep/energy STAGE.
            static void prepareThermalStabilityConductivity(
                CBSStateSI& s);

            // REPLACE THE TEMPORARY ISOTROPIC STABILITY CONDUCTIVITY BY THE
            // INTENDED ANISOTROPIC KADER WALL-NORMAL CORRECTION IN rhs1.
            static CHTWallThermalDiagnostics correctThermalWallDiffusion(
                CBSStateSI& s);
        };
    }
}
