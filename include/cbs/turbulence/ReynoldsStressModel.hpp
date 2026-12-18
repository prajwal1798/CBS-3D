#pragma once

// ================================
// CBS3D
//
// SSG/LRR-OMEGA REYNOLDS-STRESS MODEL: FIELD MANAGEMENT AND CBS TRANSPORT STEP.
//
// SEVEN EXPLICIT CHARACTERISTIC-GALERKIN EQUATIONS (R_11, R_22, R_33, R_12,
// R_13, R_23, omega), ADVANCED AFTER CBS STEP 3 FROM THE SAME u^{n+1}:
//
//     (M_L/dt + C) (phi^{n+1} - phi^n) = r(phi^n),
//
// WITH M_L/dt THE LUMPED MOMENTUM DIAGONAL (elcoe2 = [M_L/dt]^-1), r THE
// ELEMENT-ASSEMBLED EXPLICIT RESIDUAL (CONVECTION, CHARACTERISTIC
// STABILISATION, DIFFUSION, SOURCES) AND C >= 0 A LUMPED POINT-IMPLICIT
// DIAGONAL OF THE STIFF SINKS.  THE DELTA FORM MAKES THE STEADY STATE THE
// ZERO OF r, INDEPENDENT OF C.
//
// DISCRETE SOURCES PER ELEMENT, BY NODAL QUADRATURE:
//
//     INTEGRAL N_a S dV = S(R_a, omega_a; grad u_e, F1_e) V/4
//
// FOR P_ij, PI_ij, eps_ij AND THE omega SOURCES, SO THAT EVERY NODE BALANCES
// ITS OWN PRODUCTION AGAINST ITS OWN DISSIPATION.  DIFFUSIVITIES AND F1 USE
// THE ELEMENT MEANS.
//
// AFTER EACH UPDATE: STRONG WALL AND INLET VALUES, THE SYMMETRY MIRROR
// CONDITION, REALIZABILITY, AND THE ISOTROPIC EDDY VISCOSITY nu_t = k/omega
// USED BY THE TIMESTEP BOUND, THE OPTIONAL MOMENTUM SPLIT AND THE TURBULENT
// HEAT FLUX alpha_t = nu_t/Pr_t.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class DistributedSymmetryProjector;

    class ReynoldsStressModel
    {
    public:
        // RESIZES THE turbulence_model = 2 ARRAYS OF THE STATE.
        static void allocate(CBSStateSI& s);

        // INITIALISES THE FIELDS AFTER THE TURBULENCE NODE CLASSIFICATION AND
        // THE WALL DISTANCE EXIST: WALL omega, INLET STATE, INITIAL FIELD,
        // RELAXED STRAIN, EDDY VISCOSITY.
        static void prepare(CBSStateSI& s);

        // ONE TRANSPORT STEP OF THE SEVEN EQUATIONS FROM THE CURRENT u.
        // symmetry MAY BE NULL WHEN THE CASE HAS NO BC 506 FACES.
        static void advance(
            CBSStateSI& s,
            const DistributedSymmetryProjector* symmetry);

        // ELEMENT-ASSEMBLED EXPLICIT RESIDUAL AND IMPLICIT DIAGONAL (LOCAL
        // CONTRIBUTIONS ONLY; THE CALLER COMPLETES THEM ACROSS RANKS).
        static void assembleTransportRhs(CBSStateSI& s);

        // DELTA-FORM NODAL UPDATE AND REALIZABILITY ON OWNED NODES.
        static void updateFields(CBSStateSI& s);

        // WALL-FUNCTION AREA SUMS (rsm_wall_state) FROM THE CHT SPALDING
        // COUPLING AND THE CURRENT VELOCITY, COMPLETED ACROSS RANKS.  NO-OP
        // UNLESS rsm_wall_treatment = 1.
        static void updateWallFunctionState(CBSStateSI& s);

        // STRONG WALL, INLET AND INACTIVE-NODE VALUES ON EVERY LOCAL NODE.
        static void applyBoundaryValues(CBSStateSI& s);

        // nu_t = k/omega PER ELEMENT, EFFECTIVE PROPERTIES, NODAL k AND nu_t,
        // TRANSPORT DIFFUSIVITY BOUND, RELAXED STRAIN (SPLIT 1).
        static void updateEddyViscosity(CBSStateSI& s);

        // GLOBAL RELATIVE L2 CHANGE OF THE SIX STRESSES OVER OWNED NODES.
        static Real residual(const CBSStateSI& s);

        struct Diagnostics
        {
            Real k_min = 0.0;
            Real k_max = 0.0;
            Real omega_min = 0.0;
            Real omega_max = 0.0;
            Real nu_t_max = 0.0;
            Real residual = 0.0;
        };

        static Diagnostics diagnostics(const CBSStateSI& s);
    };
}
