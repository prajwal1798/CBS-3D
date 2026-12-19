#pragma once

// ================================
// CBS3D
//
// FILE      : TransientEnergySolver.hpp
// PURPOSE   : IMPLICIT TRANSIENT CONJUGATE ENERGY ON A FROZEN VELOCITY AND
//             EDDY-VISCOSITY FIELD (FOR EXAMPLE A 600 s PLASMA PULSE ON A
//             CONVERGED TURBULENT FLOW).
//
//             WITH CONSTANT PROPERTIES AND NO BUOYANCY THE FLOW DOES NOT
//             DEPEND ON T, SO THE EXPLICIT STEP-4 RESIDUAL IS AFFINE IN THE
//             TEMPERATURE UNKNOWNS U:
//
//                 R(U, t) = J U + r_base + f(t) r_heat
//
//             J  ELEMENT OPERATOR (EnergyAssembly::elementOperator: CONVECTION,
//                div(u) CORRECTION, STABILISATION, CONDUCTION WITH k_eff) AND,
//                WITH THE CHT WALL TREATMENT, THE SPLIT KADER WALL FLUX AND
//                LOG-LAYER LINK (CHTWallModelCoupling::splitWallSystem)
//             r_base  T_ref SHIFT (SOURCES OFF)
//             r_heat  VOLUMETRIC SOURCE + BC 532 LOAD AT FULL POWER
//             f(t)    PLASMA-POWER FACTOR (HeatPulse)
//
//             UNKNOWNS: T AT EVERY NODE (THE SOLID SURFACE AT INTERFACE NODES)
//             AND, IN THE SPLIT CHT MODE, T_f AT EVERY INTERFACE NODE.
//             CAPACITIES (LUMPED, rho cp V/4 PER ELEMENT NODE): T ROWS FROM
//             THE SOLID ELEMENTS AT INTERFACE NODES AND FROM ALL ELEMENTS
//             ELSEWHERE; T_f ROWS FROM THE FLUID ELEMENTS.  THIS GIVES EACH SIDE
//             ITS OWN THERMAL INERTIA, WHICH THE EXPLICIT SPLIT (STEADY ONLY)
//             DOES NOT.
//
//             THETA SCHEME (theta = 1 BACKWARD EULER, 0.5 CRANK-NICOLSON):
//
//                 (C/dt - theta J) U^{n+1} = (C/dt + (1 - theta) J) U^n
//                                            + theta r(t^{n+1}) + (1 - theta) r(t^n)
//
//             DIRICHLET ROWS: T AT THE THERMAL BOUNDARY NODES, T_f = INLET T AT
//             INLET INTERFACE NODES.  ONE MATRIX AND ONE PRECONDITIONER FOR THE
//             WHOLE RUN (dt AND theta FIXED); GMRES + ASM/ILU(1), PREFIX
//             tenergy_.  THE STEADY STATE (-J U = r) IS SOLVED WITH ITS OWN
//             OPERATOR AND THE SAME DEFAULTS.
//
//             DISCRETE MAXIMUM PRINCIPLE (DMP): WITH LUMPED C AND THETA = 1 THE
//             STEP MATRIX A = C/dt - J IS AN M-MATRIX, AND THE UPDATE CANNOT
//             CREATE NEW EXTREMA FOR ANY dt, WHEN EVERY OFF-DIAGONAL ENTRY OF J
//             IS >= 0 (ROW SUMS OF J ARE ZERO).  GALERKIN CONVECTION, OBTUSE
//             TETRAHEDRA IN THE CONDUCTION TERM AND THE KADER LINK CAN GIVE
//             NEGATIVE ENTRIES; monotonicity() COUNTS THEM.
//             CBS3D_TRANSIENT_ENERGY_LOW_ORDER=1 ADDS THE DISCRETE-UPWIND
//             DIFFUSION OF ALGEBRAIC FLUX CORRECTION (KUZMIN) ELEMENT BY ELEMENT,
//                 d_ab = max(0, -J_ab, -J_ba),  J_ab += d_ab, J_aa -= d_ab,
//             WHICH REMOVES THE NEGATIVE ELEMENT ENTRIES (FIRST ORDER, MORE
//             DIFFUSIVE; OFF BY DEFAULT, A SAFEGUARD ONLY).
// ================================

#include "cbs/core/Array.hpp"
#include "cbs/core/CBSStateSI.hpp"

#include <memory>

namespace cbs
{
    class TransientEnergySolver
    {
    public:
        struct StepReport
        {
            Int krylov_iterations = 0;
            bool converged = false;
            Real stored_power = 0.0;     // SUM C (U^{n+1} - U^n)/dt OVER FREE ROWS [W]
            Real heat_input = 0.0;       // f(t^{n+1}) x SUM r_heat [W]
            Real t_min = 0.0;
            Real t_max = 0.0;
            Real tf_max = 0.0;           // MAXIMUM T_f (SPLIT MODE), ELSE T MAXIMUM OF FLUID NODES
        };

        struct MonotonicityReport
        {
            long long free_rows = 0;
            long long rows_with_negative_offdiagonal = 0;   // J_ij < 0, i != j
            long long fluid_rows_with_negative_offdiagonal = 0;
            Real worst_ratio = 0.0;                         // max(-J_ij / |J_ii|)
            bool low_order = false;
        };

        TransientEnergySolver(CBSStateSI& s,
                              const Array1D<Int>& fixed,
                              const Array1D<Real>& value,
                              const Array1D<Real>& heat_flux_load);
        ~TransientEnergySolver();

        TransientEnergySolver(const TransientEnergySolver&) = delete;
        TransientEnergySolver& operator=(const TransientEnergySolver&) = delete;

        // STEADY STATE AT POWER FACTOR f: -J U = r_base + f r_heat.
        StepReport solveSteady(Real f);

        // U FROM THE STATE (T; T_f = T AT INTERFACE NODES).
        void loadFromState();

        // ONE THETA STEP FROM POWER FACTOR f_old TO f_new.
        StepReport step(Real dt, Real theta, Real f_old, Real f_new);

        // WRITES T (AND T_f) BACK TO THE STATE, OWNED AND GHOST NODES.
        void storeToState();

        // MAXIMUM RELATIVE |R(U)| OF THE PRODUCTION STEP-4 CODE AT THE
        // CURRENT STEADY U (A MATRIX CHECK).  IN SPLIT MODE THE PRODUCTION
        // SPLIT ASSEMBLY IS USED AND lastFluidTemperatureChange() RETURNS THE
        // CHANGE OF T_f ITS EXPLICIT UPDATE WOULD MAKE (ZERO AT A FIXED POINT).
        Real explicitResidualCheck(Real f);
        Real lastFluidTemperatureChange() const;

        bool split() const;
        const MonotonicityReport& monotonicity() const;
        Real heatInputAtFullPower() const;

    private:
        struct Impl;
        std::unique_ptr<Impl> impl_;
        Real last_tf_change_ = 0.0;
        MonotonicityReport monotonicity_;
    };
}
