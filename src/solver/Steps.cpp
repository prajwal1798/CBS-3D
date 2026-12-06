// ================================
// CBS3D
//
// HIGH-LEVEL EXECUTION OF THE SEMI-IMPLICIT CBS STEPS AND THE OPTIONAL
// SPALART-ALLMARAS TURBULENCE TRANSPORT STEP.
//
// THE SEQUENCE IS:
//
//     STEP 1   BUILD THE MOMENTUM RESIDUAL AND CALCULATE THE PREDICTED VELOCITY.
//
//     STEP 2   BUILD AND SOLVE THE PRESSURE EQUATION.
//
//     STEP 3   CORRECT THE VELOCITY USING THE NEW PRESSURE GRADIENT.
//
//     STEP SA  ADVANCE THE SPALART-ALLMARAS WORKING VARIABLE WHEN TURBULENCE IS
//              ENABLED.  THIS STEP USES THE CORRECTED VELOCITY FROM STEP 3.
//
//     STEP 4   ADVANCE THE TEMPERATURE EQUATION WHEN THERMAL CALCULATION IS
//              ENABLED.
//
// STEP SA IS NOT CALLED STEP 5 BECAUSE IT IS NOT A FIFTH CBS SPLITTING STEP.  IT
// IS A TRANSPORTED TURBULENCE SCALAR INSERTED BETWEEN VELOCITY CORRECTION AND
// ENERGY UPDATE.
// ================================

#include "cbs/solver/Steps.hpp"

#include "cbs/assembly/EnergyAssembly.hpp"
#include "cbs/assembly/MomentumAssembly.hpp"
#include "cbs/assembly/PressureAssembly.hpp"
#include "cbs/turbulence/WallModelHooks.hpp"
#include "cbs/assembly/SpalartAllmarasAssembly.hpp"
#include "cbs/boundary/Boundary.hpp"
#include "cbs/boundary/TurbulenceBoundary.hpp"
#include "cbs/linalg/ConjugateGradient.hpp"
#include "cbs/parallel/HaloExchange.hpp"

#ifdef CBS3D_USE_MPI
#include "cbs/parallel/HaloExchange.hpp"
#endif

#ifdef CBS3D_USE_PETSC
#include "cbs/linalg/PetscPressureSolver.hpp"
#endif

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace cbs
{
    namespace
    {
        // RETURNS THE ONE-DIMENSIONAL STORAGE POSITION OF:
        //
        //     dN_local_node / dx_dim
        //
        // FOR TETRAHEDRAL ELEMENT ie.
        Int dNkdx_index(
            const CBSStateSI& s,
            Int ie,
            Int dim,
            Int local_node)
        {
            return (ie - 1) * s.cfg.ndim * s.cfg.nep
                + (dim - 1) * s.cfg.nep
                + local_node;
        }


        // PRESSURE AND MOMENTUM ARE ASSEMBLED ONLY ON FLUID ELEMENTS.


        // CHECKS THE FIXED DIMENSIONS REQUIRED BY THE CURRENT CBS3D
        // P1-tetrahedral FORMULATION.
        void validate_step_dimensions(const CBSStateSI& s)
        {
            if (s.cfg.ndim != 3 ||
                s.cfg.nep != 4 ||
                s.cfg.gdim != 13)
            {
                throw std::runtime_error(
                    "Steps - CBS3D solver steps require ndim=3, nep=4, gdim=13");
            }
        }


        // RETURNS ONE CARTESIAN DERIVATIVE OF A TETRAHEDRAL SHAPE FUNCTION:
        //
        //     grad(N_a)_dim
        Real grad(
            const CBSStateSI& s,
            Int ie,
            Int dim,
            Int local_node)
        {
            return s.dNkdx(dNkdx_index(s, ie, dim, local_node));
        }


        // ENFORCES THE ZERO-VELOCITY CONDITION IN THE SOLID DOMAIN:
        //
        //     u = v = w = 0
        //
        // NODES SHARED BY FLUID AND SOLID ELEMENTS ARE ALSO SET TO ZERO,
        // WHICH GIVES THE NO-SLIP CONDITION AT THE CONFORMAL CHT INTERFACE.
        void enforce_zero_velocity_in_solid(CBSStateSI& s)
        {
            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                if (is_fluid_element(s, ie))
                {
                    continue;
                }

                for (Int in = 1; in <= s.cfg.nep; ++in)
                {
                    const Int ip = s.intma(in, ie);

                    for (Int idim = 1; idim <= s.cfg.ndim; ++idim)
                    {
                        s.unkno(idim, ip) = 0.0;
                    }
                }
            }
        }


        // APPLIES THE STEP 1 NODAL PREDICTOR:
        //
        //     u* = u^n + D_u^(-1) r_m
        //
        // WHERE:
        //
        //     D_u^(-1) = elcoe2
        //     r_m       = RHS
        void update_velocity_from_rhs_using_predictor_mass(CBSStateSI& s)
        {
#ifdef CBS3D_USE_MPI
            if (s.mpi_enabled)
            {
                // SHARED-NODE RESIDUALS HAVE ALREADY BEEN REVERSE-ASSEMBLED
                // ONTO THEIR OWNERS. THEREFORE ONLY OWNERS ADVANCE THE
                // PREDICTOR EQUATION.
                for (const Int ip : s.owned_nodes)
                {
                    for (Int idim = 1;
                         idim <= s.cfg.ndim;
                         ++idim)
                    {
                        s.unkno(idim, ip) =
                            s.unkn1(idim, ip)
                            + s.rhs(idim, ip) * s.elcoe2(ip);
                    }
                }

                return;
            }
#endif

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                for (Int idim = 1; idim <= s.cfg.ndim; ++idim)
                {
                    s.unkno(idim, ip) =
                        s.unkn1(idim, ip)
                        + s.rhs(idim, ip) * s.elcoe2(ip);
                }
            }
        }


        // APPLIES THE STEP 3 NODAL VELOCITY CORRECTION:
        //
        //     u^(n+1) = u* + D_u^(-1) r_p
        //
        // WHERE r_p CONTAINS THE ASSEMBLED PRESSURE-GRADIENT CONTRIBUTION.
        void add_velocity_correction_from_rhs(CBSStateSI& s)
        {
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                for (Int idim = 1; idim <= s.cfg.ndim; ++idim)
                {
                    s.unkno(idim, ip) += s.rhs(idim, ip) * s.elcoe2(ip);
                }
            }
        }


        // REAPPLIES ALL VELOCITY CONSTRAINTS AFTER STEPS 1 AND 3.
        //
        // THE ORDER IS IMPORTANT:
        //
        //     1. SYMMETRY PROJECTION
        //     2. PRESCRIBED VELOCITY AND WALL CONDITIONS
        //     3. OUTLET BACKFLOW CONTROL
        //     4. ZERO VELOCITY IN THE MATERIAL SOLID
        void apply_velocity_boundary_package(CBSStateSI& s)
        {
            Boundary::applySymmetry(s);
            WallModelHooks::applyVelocity(s);
            WallModelHooks::applyOutletBackflowControl(s);
            enforce_zero_velocity_in_solid(s);
        }
    }


    // ================================
    // STOPS EXECUTION WHEN THE UNAVAILABLE EXPLICIT CBS PATH IS REQUESTED.
    // ================================
    void Steps::rejectExplicitMode(const char* step_name)
    {
        throw std::runtime_error(
            std::string(step_name)
            + " - fully explicit CBS3D mode was requested, but explicit step kernels are not yet ported.");
    }


    // ================================
    // SELECTS AND EXECUTES CBS STEP 1.
    // ================================
    void Steps::step1(CBSStateSI& s)
    {
        if (s.cfg.cbs_scheme == 1)
        {
            step1SemiImplicit(s);
            return;
        }

        if (s.cfg.cbs_scheme == 0)
        {
            rejectExplicitMode("Steps::step1");
        }

        throw std::runtime_error("Steps::step1 - cbs_scheme must be 1 or 0");
    }


    // ================================
    // SELECTS AND EXECUTES CBS STEP 2.
    // ================================
    void Steps::step2(CBSStateSI& s)
    {
        if (s.cfg.cbs_scheme == 1)
        {
            step2SemiImplicit(s);
            return;
        }

        if (s.cfg.cbs_scheme == 0)
        {
            rejectExplicitMode("Steps::step2");
        }

        throw std::runtime_error("Steps::step2 - cbs_scheme must be 1 or 0");
    }


    // ================================
    // SELECTS AND EXECUTES CBS STEP 3.
    // ================================
    void Steps::step3(CBSStateSI& s)
    {
        if (s.cfg.cbs_scheme == 1)
        {
            step3SemiImplicit(s);
            return;
        }

        if (s.cfg.cbs_scheme == 0)
        {
            rejectExplicitMode("Steps::step3");
        }

        throw std::runtime_error("Steps::step3 - cbs_scheme must be 1 or 0");
    }


    // ================================
    // EXECUTES THE OPTIONAL SPALART-ALLMARAS TURBULENCE TRANSPORT STEP.
    //
    // THIS STEP IS DELIBERATELY PLACED AFTER STEP 3.  THE SA EQUATION REQUIRES
    // THE CORRECTED VELOCITY FIELD FOR BOTH ADVECTION AND VORTICITY PRODUCTION.
    // AFTER nu_tilde IS UPDATED, THE EDDY VISCOSITY AND EFFECTIVE MATERIAL
    // PROPERTIES ARE REFRESHED BEFORE STEP 4 USES THE THERMAL CONDUCTIVITY.
    // ================================
    void Steps::stepSpalartAllmaras(CBSStateSI& s)
    {
        if (s.cfg.turbulence_on < 1)
        {
            return;
        }

        validate_step_dimensions(s);

        SpalartAllmarasAssembly::assembleTransportRhs(s);

        // A NODE ON A PARTITION INTERFACE IS SHARED BY ELEMENTS ON BOTH SIDES
        // OF THE CUT, SO AFTER THE LOCAL ELEMENT LOOP IT HOLDS ONLY PART OF ITS
        // FINITE-ELEMENT RESIDUAL.  THE NODAL UPDATE DIVIDES BY elcoe2, WHICH IS
        // THE FULLY ASSEMBLED LUMPED MASS, SO THE RESIDUAL HAS TO BE COMPLETED
        // FIRST OR EVERY INTERFACE NODE IS ADVANCED WITH A FRACTION OF ITS TRUE
        // RIGHT-HAND SIDE.  BOTH ACCUMULATORS ARE ELEMENT-ASSEMBLED AND BOTH
        // THEREFORE NEED THE SUM-TO-OWNER REDUCTION:
        //
        //     sa_rhs              EXPLICIT RESIDUAL R_SA
        //     sa_destruction_lhs  SEMI-IMPLICIT DESTRUCTION COEFFICIENT
        //
        // THE DIAGNOSTIC ACCUMULATORS ARE REDUCED AS WELL SO THAT THE SA
        // PRODUCTION, DESTRUCTION AND DIFFUSION WRITTEN TO THE VTU OUTPUT ARE
        // THE TRUE NODAL VALUES RATHER THAN PARTIAL SUMS THAT CHANGE WITH THE
        // PARTITION COUNT.
#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled && s.mpi_size > 1)
        {
            HaloExchange::sumGhostContributionsToOwners(
                s.sa_rhs,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                s.sa_destruction_lhs,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                s.sa_production,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                s.sa_destruction,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                s.sa_diffusion,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                s.sa_source,
                s.partition_metadata,
                MPI_COMM_WORLD);
        }
#endif

        SpalartAllmarasAssembly::updateNuTilde(s);

        TurbulenceBoundary::applyWallValues(s);
        TurbulenceBoundary::applyInletValues(s);

        // THE UPDATE AND THE STRONG BOUNDARY CONDITIONS ARE APPLIED ON OWNED
        // NODES.  GHOST COPIES MUST BE REFRESHED BEFORE THE NEXT STEP, BECAUSE
        // THE FOLLOWING ASSEMBLY READS nu_tilde ON EVERY NODE OF EVERY LOCAL
        // ELEMENT, INCLUDING THE GHOST LAYER.
#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled && s.mpi_size > 1)
        {
            HaloExchange::broadcastOwnedToGhosts(
                s.nu_tilde,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::broadcastOwnedToGhosts(
                s.sa_residual,
                s.partition_metadata,
                MPI_COMM_WORLD);
        }
#endif

        // updateEddyViscosity PERFORMS ITS OWN INTERFACE REDUCTION OF THE NODAL
        // AVERAGES.  mu_eff_e AND k_eff_e ARE ELEMENT QUANTITIES OWNED BY THE
        // RANK THAT OWNS THE ELEMENT AND NEED NO EXCHANGE.
        SpalartAllmarasAssembly::updateEddyViscosity(s);
    }


    // ================================
    // EXECUTES CBS STEP 4 WHEN TEMPERATURE CALCULATION IS ENABLED.
    // ================================
    void Steps::step4(CBSStateSI& s)
    {
        step4Energy(s);
    }


    // ================================
    // CBS STEP 1: MOMENTUM PREDICTOR.
    // ================================
    void Steps::step1SemiImplicit(CBSStateSI& s)
    {
        validate_step_dimensions(s);

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            // THE DISTRIBUTED PATH SUPPORTS STRONG DIRICHLET VELOCITY CONDITIONS.
            // SYMMETRY REQUIRES A SEPARATELY RECONCILED NODAL NORMAL OPERATOR.
            // DO NOT SILENTLY APPLY AN INCOMPLETE RANK-LOCAL FACE PROJECTION.
            for (const Int ip : s.owned_nodes)
            {
                if (s.node_symmetry(ip) != 0)
                {
                    throw std::runtime_error(
                        "Steps::step1SemiImplicit - distributed symmetry "
                        "projection requires a persistent nodal symmetry normal");
                }
            }

            // ELEMENT KERNELS READ u^n AT ALL FOUR LOCAL ELEMENT NODES.
            // GHOST COPIES MUST THEREFORE CONTAIN THE CURRENT OWNER VALUE.
            HaloExchange::broadcastOwnedToGhosts(
                s.unkn1,
                s.partition_metadata);

            // EVERY RANK INTEGRATES ONLY ITS OWNED TETRAHEDRA. CONTRIBUTIONS
            // AT SHARED NODES ARE INITIALLY STORED IN LOCAL GHOST ENTRIES.
            WallModelHooks::assembleStep1Rhs(s);

            // PERFORM DISTRIBUTED FINITE-ELEMENT VECTOR ASSEMBLY:
            //
            //     r_i = sum OVER ALL INCIDENT OWNED ELEMENTS r_i^(e)
            //
            // THE COMPLETED RESIDUAL IS RETAINED ON THE NODE OWNER.
            HaloExchange::sumGhostContributionsToOwners(
                s.rhs,
                s.partition_metadata);

            // ADVANCE ONLY THE UNIQUE OWNER COPY OF EACH GLOBAL NODE.
            update_velocity_from_rhs_using_predictor_mass(s);

            // STRONG VELOCITY CONSTRAINTS ARE ALSO OWNER-AUTHORITATIVE.
            WallModelHooks::applyOwnedVelocityConstraints(s);

            // MAKE u* AVAILABLE TO EVERY RANK CONTAINING A NEIGHBOURING
            // TETRAHEDRON BEFORE THE NEXT CBS OPERATOR IS EVALUATED.
            HaloExchange::broadcastOwnedToGhosts(
                s.unkno,
                s.partition_metadata);

            return;
        }
#endif

        WallModelHooks::assembleStep1Rhs(s);

        update_velocity_from_rhs_using_predictor_mass(s);

        apply_velocity_boundary_package(s);
    }


    // ================================
    // CBS STEP 2: PRESSURE-SYSTEM ASSEMBLY AND SOLUTION.
    // ================================
    void Steps::step2SemiImplicit(CBSStateSI& s)
    {
        validate_step_dimensions(s);

        PressureAssembly::assembleStep2Rhs(s);

        ConjugateGradient::Result result;

        if (s.cfg.solver_opt == 1)
        {
            result = ConjugateGradient::solvePressure(s);
        }
        else if (s.cfg.solver_opt == 3)
        {
#ifdef CBS3D_USE_PETSC
            result = PetscPressureSolver::solvePressure(s);
#else
            throw std::runtime_error(
                "Steps::step2SemiImplicit - solver_opt=3 requests PETSc, but this executable was built without CBS3D_USE_PETSC");
#endif
        }
        else
        {
            throw std::runtime_error(
                "Steps::step2SemiImplicit - unknown pressure solver option");
        }

        s.last_cg_iterations  = result.iterations;
        s.last_cg_initial_l2  = result.initial_l2;
        s.last_cg_final_l2    = result.final_l2;
        s.last_cg_relative_l2 = result.final_relative_l2;
        s.last_cg_max_abs     = result.final_max_abs;

        if (!result.converged)
        {
            throw std::runtime_error(
                "Steps::step2SemiImplicit - pressure solver failed to converge");
        }

        Boundary::applyPressure(s);
    }


    // ================================
    // CBS STEP 3: PRESSURE-GRADIENT VELOCITY CORRECTION.
    // ================================
    void Steps::step3SemiImplicit(CBSStateSI& s)
    {
        validate_step_dimensions(s);

        s.rhs.fill(0.0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }

            if (s.detJ(ie) <= 0.0 || !std::isfinite(s.detJ(ie)))
            {
                throw std::runtime_error(
                    "Steps::step3SemiImplicit - invalid detJ at element "
                    + std::to_string(ie));
            }

            Real grad_pres[4] = { 0.0, 0.0, 0.0, 0.0 };

            for (Int idim = 1; idim <= s.cfg.ndim; ++idim)
            {
                for (Int a = 1; a <= s.cfg.nep; ++a)
                {
                    const Int ip = s.intma(a, ie);
                    grad_pres[idim] += grad(s, ie, idim, a) * s.pres(ip);
                }
            }

            const Real vol4 = s.detJ(ie) * s.cfg.fcon[1];

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                const Int ip = s.intma(a, ie);

                for (Int idim = 1; idim <= s.cfg.ndim; ++idim)
                {
                    s.rhs(idim, ip) -= vol4 * grad_pres[idim];
                }
            }
        }

        add_velocity_correction_from_rhs(s);

        apply_velocity_boundary_package(s);
    }


    // ================================
    // CBS STEP 4: TEMPERATURE UPDATE.
    // ================================
    void Steps::step4Energy(CBSStateSI& s)
    {
        if (s.cfg.temp_calc < 1)
        {
            return;
        }

        WallModelHooks::assembleStep4Rhs(s);

#pragma omp parallel for schedule(static)
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            s.temperature(ip) =
                s.temperature1(ip) + s.rhs1(ip) * s.elcoe2p(ip);
        }

        Boundary::applyTemperature(s);
    }
}