// ================================
// CBS3D
//
// MAIN DRIVER FOR THE THREE-DIMENSIONAL SEMI-IMPLICIT
// CHARACTERISTIC-BASED SPLIT FINITE-ELEMENT SOLVER.
//
// THIS FILE CONTROLS THE ORDER OF THE COMPLETE NUMERICAL CALCULATION:
//
//     1. READ THE CASE FILES.
//     2. PREPROCESS THE MESH AND BOUNDARY DATA.
//     3. ASSEMBLE THE PRESSURE OPERATOR.
//     4. ADVANCE THE CBS EQUATIONS THROUGH STEPS 1 TO 4.
//     5. EVALUATE CONVERGENCE.
//     6. WRITE RESIDUALS AND SOLUTION FILES.
//
// THE DETAILED FINITE-ELEMENT CALCULATIONS ARE PERFORMED BY THE SPECIALISED
// MODULES CALLED FROM THIS DRIVER.
// ================================

#include "cbs/solver/Solver.hpp"

#include "cbs/assembly/PressureAssembly.hpp"
#include "cbs/boundary/Boundary.hpp"
#include "cbs/io/WallForce.hpp"
#include "cbs/io/MeshIO.hpp"
#include "cbs/io/Post.hpp"
#include "cbs/parallel/Coloring.hpp"
#include "cbs/parallel/HaloExchange.hpp"
#include "cbs/parallel/PartitionMetadata.hpp"
#include "cbs/preprocess/NuclearHeating.hpp"
#include "cbs/preprocess/Preprocess.hpp"
#include "cbs/solver/Convergence.hpp"
#include "cbs/solver/Steps.hpp"
#include "cbs/timestep/TimeStep.hpp"
#include "cbs/turbulence/TurbulencePreprocess.hpp"

#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

#ifdef CBS3D_USE_MPI
#include <mpi.h>
#endif

namespace cbs
{
#ifdef CBS3D_USE_MPI
    namespace
    {
        void checkMpi(const int error_code, const char* operation)
        {
            if (error_code != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    std::string("Solver MPI failure in ") + operation);
            }
        }
    }
#endif
    // ================================
    // STORES THE CASE NAME USED TO LOCATE THE SOLVER INPUT AND OUTPUT FILES.
    // ================================
    Solver::Solver(std::string case_name)
        : case_name_(std::move(case_name))
    {
    }


    // ================================
    // RETURNS READ-ONLY ACCESS TO THE COMPLETE SOLVER STATE.
    // ================================
    const CBSStateSI& Solver::state() const noexcept
    {
        return s_;
    }


    // ================================
    // RETURNS MODIFIABLE ACCESS TO THE COMPLETE SOLVER STATE.
    // ================================
    CBSStateSI& Solver::state() noexcept
    {
        return s_;
    }


    // ================================
    // STORES THE MPI PROCESS INFORMATION IN THE SOLVER STATE.
    //
    // THE NUMERICAL SOLVER REMAINS IN SERIAL MODE WHEN SIZE IS EQUAL TO ONE.
    // ================================
    void Solver::setMpiContext(const Int rank, const Int size) noexcept
    {
        s_.mpi_rank = rank;
        s_.mpi_size = size;
        s_.mpi_enabled = size > 1;
    }




    // ================================
    // READS ONE RANK-LOCAL CBS CASE AND VERIFIES THE ASSOCIATED MPI METADATA.
    //
    // THIS IS THE FIRST DISTRIBUTED-SOLVER INTEGRATION STAGE. THE ROUTINE DOES
    // NOT PREPROCESS THE FINITE-ELEMENT OPERATORS AND DOES NOT ADVANCE CBS
    // STEPS 1 TO 4. IT VERIFIES ONLY:
    //
    //     RANK-LOCAL INPUT FILES
    //     global/local OWNERSHIP MAPS
    //     GLOBAL PARTITION TOTALS
    //     OWNER-TO-GHOST HALO COMMUNICATION
    // ================================
    void Solver::runPartitionInitialisation()
    {
        if (!s_.mpi_enabled)
        {
            throw std::runtime_error(
                "Solver::runPartitionInitialisation requires more than one MPI rank");
        }

        MeshIO::readAll(case_name_, s_);
        readPartitionMetadata();
        auditPartitionHalo();
    }



    // ================================
    // EXECUTES THE FIR
    //
    // GEOMETRIC QUANTITIES ARE CALCULATED INDEPENDENTLY FROM EACH rank's OWNED
    // TETRAHEDRA. SHARED NODAL MASS QUANTITIES ARE RECONCILED BY massMatrix().
    //
    // THIS MILESTONE INTENTIONALLY STOPS BEFORE PRESSURE ASSEMBLY AND CBS
    // STEPS 1 TO 4.
    // ================================
    void Solver::runDistributedPreprocessing()
    {
        if (!s_.mpi_enabled)
        {
            throw std::runtime_error(
                "Solver::runDistributedPreprocessing requires more than one MPI rank");
        }

        MeshIO::readAll(case_name_, s_);
        readPartitionMetadata();

        // THESE OPERATIONS USE ONLY OWNED TETRAHEDRA OR RANK-LOCAL PHYSICAL
        // BOUNDARY FACES.
        Preprocess::validateBoundaryFlags(s_);
        Preprocess::shapeFunctionDerivatives(s_);
        Preprocess::assignBoundaryFaceNumbers(s_);
        Preprocess::getNormals(s_);

        // WHOLE-DOMAIN HEAT INPUT (VOLUMETRIC + BC 532), REDUCED OVER RANKS.
        NuclearHeating::reportHeatInput(s_);

        // THE FIRST NUMERICALLY MEANINGFUL REVERSE-ADD AND FORWARD HALO STAGE.
        Preprocess::massMatrix(s_);

        // RECONCILE THE fluid/solid CLASSIFICATION OF EVERY SHARED NODE.
        Preprocess::buildMaterialNodeMasks(s_);

        // RECONCILE PHYSICAL-WALL FLAGS, CONFORMAL-INTERFACE FLAGS AND
        // AREA-WEIGHTED WALL-NORMAL CONTRIBUTIONS ACROSS SHARED NODES.
        Preprocess::wallDetermination(s_);

        // RECONCILE ALL BC 520 PRESSURE NODES AND REBUILD EACH rank's LOCAL
        // PRESCRIBED-PRESSURE LIST.
        Preprocess::detectPressureBoundaryNodes(s_);

        // CONSTRUCT THE FINAL owner/ghost-consistent VELOCITY-BOUNDARY STATE
        // BEFORE NORMALISING BC 511. THIS IDENTIFIES THE INLET NODES REMOVED
        // BY wall/material/interface PRIORITY.
        Preprocess::buildVelocityBoundaryState(s_);

        // SCALE THE FINAL DISCRETE P1 BC 511 PROFILE AND VERIFY THAT ITS
        // INTEGRATED MASS FLOW EQUALS THE REQUESTED VALUE.
        Preprocess::computeMassFlowInletVelocity(s_);
    }


    // ================================
    // EXECUTES ONE COMPLETE DISTRIBUTED CBS STEP 1.
    //
    // THE DISTRIBUTED FINITE-ELEMENT SEQUENCE IS:
    //
    //     1. COMPLETE RANK-LOCAL GEOMETRY AND COLOURING.
    //     2. APPLY INITIAL STRONG VELOCITY VALUES ON OWNERS.
    //     3. BROADCAST OWNER VELOCITY TO GHOSTS.
    //     4. COMPUTE ONE COMMUNICATOR-WIDE GLOBAL TIME STEP.
    //     5. ASSEMBLE THE FLUID MOMENTUM DIA
    //     6. EXECUTE THE DISTRIBUTED MOMENTUM PREDICTOR.
    //
    // Ste
    // MPI_COMM_WORLD AND A GLOBAL PRESSURE NUMBERING.
    // ================================
    void Solver::runDistributedStep1()
    {
#ifdef CBS3D_USE_MPI
        if (!s_.mpi_enabled)
        {
            throw std::runtime_error(
                "Solver::runDistributedStep1 requires more than one MPI rank");
        }

        runDistributedPreprocessing();

        // Step-1 ELEMENT KERNELS REQUIRE EXTERIOR-FACE CLASSIFICATION,
        // CHARACTERISTIC LENGTHS AND RACE-FREE LOCAL OpenMP COLOURING.
        Preprocess::classifyFaceEdges(s_);
        Preprocess::elementSize(s_);
        Coloring::build(s_);

        // ESTABLISH ONE AUTHORITATIVE INITIAL VELOCITY VALUE PER GLOBAL NODE.
        Boundary::applyOwnedVelocityConstraints(s_);

        HaloExchange::broadcastOwnedToGhosts(
            s_.unkno,
            s_.partition_metadata,
            MPI_COMM_WORLD);

        updateVelocityMagnitude();
        s_.velocity_old = s_.velocity;

        // STORE u^n BEFORE CALCULATING THE PREDICTOR.
        s_.unkn1 = s_.unkno;

        // CALCULATE RANK-LOCAL STABILITY LIMITS. A COMMUNICATOR-WIDE MINIMUM
        // IS THEN USED FOR THIS FIRST DISTRIBUTED SOLVER MILESTONE.
        TimeStep::computeTimeStep(s_, 1);

        Real local_dt_min =
            std::numeric_limits<Real>::max();

        for (Int ie = 1; ie <= s_.cfg.nelem; ++ie)
        {
            if (s_.delte(ie) < local_dt_min)
            {
                local_dt_min = s_.delte(ie);
            }
        }

        Real global_dt = 0.0;

        checkMpi(
            MPI_Allreduce(
                &local_dt_min,
                &global_dt,
                1,
                MPI_DOUBLE,
                MPI_MIN,
                MPI_COMM_WORLD),
            "MPI_Allreduce distributed Step-1 timestep");

        if (global_dt <= 0.0 || !std::isfinite(global_dt))
        {
            throw std::runtime_error(
                "Solver::runDistributedStep1 obtained an invalid global timestep");
        }

        // THE DISTRIBUTED SOLVER USES ONE COMMUNICATOR-WIDE TIME STEP. THIS GIVES ONE IDENTICAL
        // DISCRETE MOMENTUM DIAGONAL DEFINITION ON ALL SUBDOMAINS AND MATCHES
        // THE GLOBAL-TIME-STEP SEMI-IMPLICIT CBS FORMULATION.
        for (Int ie = 1; ie <= s_.cfg.nelem; ++ie)
        {
            s_.delte(ie) = global_dt;
        }

        for (Int ip = 1; ip <= s_.cfg.npoin; ++ip)
        {
            s_.deltp(ip) = global_dt;
            s_.deltp1(ip) = global_dt;
            s_.deltp2(ip) = global_dt;
        }

        s_.cfg.dtreal = global_dt;

        // ASSEMBLE THE FLUID-ONLY MOMENTUM TIME DIAGONAL:
        //
        //     D_i = sum_{fluid e INCIDENT ON i} m_i^(e) / dt_e
        //
        // EACH RANK CONTRIBUTES ONLY ITS OWNED TETRAHEDRA. SHARED-NODE
        // CONTRIBUTIONS ARE REVERSE-SUMMED ONTO THE NODE OWNER.
        Array1D<Real> momentum_diagonal(s_.cfg.npoin);
        momentum_diagonal.fill(0.0);

        for (Int ie = 1; ie <= s_.cfg.nelem; ++ie)
        {
            if (s_.mat_elem(ie) != 0)
            {
                continue;
            }

            const Real dt = s_.delte(ie);

            for (Int in = 1; in <= s_.cfg.nep; ++in)
            {
                const Int ip = s_.intma(in, ie);

                const Int coefficient_index =
                    (ie - 1) * s_.cfg.nep + in;

                const Real mass =
                    s_.elcoe_e(coefficient_index);

                if (mass <= 0.0 || !std::isfinite(mass))
                {
                    throw std::runtime_error(
                        "Solver::runDistributedStep1 found an invalid "
                        "fluid element-node mass");
                }

                momentum_diagonal(ip) += mass / dt;
            }
        }

        HaloExchange::sumGhostContributionsToOwners(
            momentum_diagonal,
            s_.partition_metadata,
            MPI_COMM_WORLD);

        s_.elcoe2.fill(0.0);

        for (const Int ip : s_.owned_nodes)
        {
            const bool touches_fluid =
                (s_.node_material_mask(ip) &
                 CBSStateSI::node_touches_fluid) != 0;

            if (!touches_fluid)
            {
                // SOLID-ONLY NODES HAVE NO MOMENTUM EQUATION.
                s_.elcoe2(ip) = 0.0;
                continue;
            }

            const Real diagonal =
                momentum_diagonal(ip);

            if (diagonal <= 0.0 || !std::isfinite(diagonal))
            {
                throw std::runtime_error(
                    "Solver::runDistributedStep1 found a non-positive "
                    "owned momentum diagonal");
            }

            s_.elcoe2(ip) = 1.0 / diagonal;
        }

        HaloExchange::broadcastOwnedToGhosts(
            s_.elcoe2,
            s_.partition_metadata,
            MPI_COMM_WORLD);

        // EXECUTE THE REAL DISTRIBUTED FINITE-ELEMENT MOMENTUM PREDICTOR.
        Steps::step1(s_);

        updateVelocityMagnitude();

        // SOLVER DIAGNOSTICS ARE EVALUATED ONCE PER UNIQUE GLOBAL NODE.
        Real local_velocity_squared = 0.0;
        Real local_velocity_max = 0.0;

        for (const Int ip : s_.owned_nodes)
        {
            const Real u = s_.unkno(1, ip);
            const Real v = s_.unkno(2, ip);
            const Real w = s_.unkno(3, ip);

            if (!std::isfinite(u) ||
                !std::isfinite(v) ||
                !std::isfinite(w))
            {
                throw std::runtime_error(
                    "Solver::runDistributedStep1 produced a non-finite velocity");
            }

            const Real speed_squared =
                u * u + v * v + w * w;

            local_velocity_squared += speed_squared;

            const Real speed =
                std::sqrt(speed_squared);

            if (speed > local_velocity_max)
            {
                local_velocity_max = speed;
            }
        }

        Real global_velocity_squared = 0.0;
        Real global_velocity_max = 0.0;

        checkMpi(
            MPI_Allreduce(
                &local_velocity_squared,
                &global_velocity_squared,
                1,
                MPI_DOUBLE,
                MPI_SUM,
                MPI_COMM_WORLD),
            "MPI_Allreduce Step-1 velocity L2 norm");

        checkMpi(
            MPI_Allreduce(
                &local_velocity_max,
                &global_velocity_max,
                1,
                MPI_DOUBLE,
                MPI_MAX,
                MPI_COMM_WORLD),
            "MPI_Allreduce Step-1 velocity maximum");

        if (s_.mpi_rank == 0)
        {
            std::cout
                << "============================================================\n"
                << "CBS3D DISTRIBUTED STEP 1 COMPLETE\n"
                << "============================================================\n"
                << "MPI ranks            : " << s_.mpi_size << "\n"
                << "global timestep      : " << global_dt << "\n"
                << "velocity L2 norm     : "
                << std::sqrt(global_velocity_squared) << "\n"
                << "maximum velocity     : "
                << global_velocity_max << "\n"
                << "next solver stage    : distributed pressure RHS/PETSc\n"
                << "============================================================\n";
        }
#else
        throw std::runtime_error(
            "Solver::runDistributedStep1 requires an MPI-enabled build");
#endif
    }


    // ================================
    // EXECUTES THE COMPLETE CBS SOLUTION PROCEDURE.
    //
    // THE SOLVER IS FIRST INITIALISED AND THE PRESSURE SYSTEM IS ASSEMBLED.
    // THE MAIN LOOP THEN ADVANCES THE SOLUTION BY ONE CBS ITERATION AT A TIME,
    // WRITES THE REQUESTED OUTPUT AND CHECKS THE STOPPING CONDITIONS.
    // ================================
    void Solver::run()
    {
        // PRINT THE PROGRAM TITLE AND SOLVER IDENTIFICATION.
        Post::printBanner();

        // READ AND PREPROCESS THE COMPLETE PROBLEM DEFINITION.
        initialise();

        // ASSEMBLE THE PRESSURE OPERATOR BEFORE ENTERING THE CBS LOOP.
        preparePressureSystem();

        // PRINT THE COMPLETE RUN CONFIGURATION AND INITIALISE OUTPUT FILES.
        Post::printRunSummary(s_, case_name_);
        Post::initialiseRunOutputs(s_, case_name_);

        // STORE THE FINAL COMPLETED ITERATION AND THE REASON FOR TERMINATION.
        Int last_iteration = 0;
        std::string stop_reason = "maximum iteration count reached";

        Post::printStageDone("Solver loop", "starting CBS iterations");

        // FORCE HISTORY ON SELECTED BOUNDARY FACES (CBS3D_FORCE_BC; OFF BY DEFAULT)
        WallForce::initialise(s_, case_name_);

        // MAIN CBS ITERATION LOOP.
        for (Int iitime = 1; iitime <= s_.cfg.ntime; ++iitime)
        {
            last_iteration = iitime;

            // COMPLETE CBS STEPS 1 TO 4 AND EVALUATE THE NEW RESIDUALS.
            advanceOneStep(iitime);

            // WRITE RESIDUALS, CONSOLE INFORMATION AND VTU SOLUTION FILES.
            {
                auto timer = profiler_.time(SolverProfiler::Section::PostOutput);

                Post::writeResidualRow(s_, case_name_, iitime);
                WallForce::sample(s_, iitime);
                Post::printProgressLine(s_, iitime, false);

                if (Post::shouldWriteVTU(s_, iitime))
                {
                    Post::writeSolution(s_, case_name_, iitime);
                }
            }

            // PRINT THE TIMING INFORMATION FOR THE COMPLETED CBS ITERATION.
            profiler_.printIteration(std::cout, iitime, s_.cfg.console_log_every);

            // STOP A TRANSIENT CALCULATION WHEN THE REQUESTED PHYSICAL TIME
            // HAS BEEN REACHED.
            if (s_.cfg.transient_on > 0 && transientEndTimeReached())
            {
                stop_reason = "transient end time reached";
                break;
            }

            // STOP A STEADY CALCULATION WHEN ALL CONVERGENCE CRITERIA HAVE
            // BEEN SATISFIED.
            if (s_.cfg.transient_on < 1 && steadyStateReached(iitime))
            {
                stop_reason = "steady-state convergence reached";
                break;
            }
        }

        // PRINT THE FINAL RESIDUAL INFORMATION EVEN WHEN THE USUAL CONSOLE
        // OUTPUT INTERVAL DOES NOT COINCIDE WITH THE LAST ITERATION.
        Post::printProgressLine(s_, last_iteration, true);

        // ENSURE THAT THE FINAL SOLUTION IS WRITTEN EXACTLY ONCE.
        if (s_.cfg.vtu_output_enabled > 0)
        {
            const bool already_written =
                !s_.output_iterations.empty() &&
                s_.output_iterations.back() == last_iteration;

            if (!already_written)
            {
                Post::writeSolution(s_, case_name_, last_iteration);
            }
        }

        // PRINT THE FINAL CONVERGENCE AND TERMINATION SUMMARY.
        Post::printFinalSummary(s_, last_iteration, stop_reason);
    }


    // ================================
    // READS AND PREPROCESSES THE COMPLETE NUMERICAL PROBLEM.
    //
    // THE ROUTINE PERFORMS THE FOLLOWING OPERATIONS:
    //
    //     1. READ MESH, BOUNDARY-CONDITION, PARAMETER AND MATERIAL FILES.
    //     2. VALIDATE THE BOUNDARY-CONDITION IDENTIFIERS.
    //     3. CALCULATE TETRAHEDRAL SHAPE-FUNCTION DERIVATIVES.
    //     4. IDENTIFY BOUNDARY FACES AND CALCULATE OUTWARD NORMALS.
    //     5. ASSEMBLE THE LUMPED MOMENTUM AND THERMAL MASS TERMS.
    //     6. CLASSIFY WALLS, PRESSURE BOUNDARIES AND SPECIAL FACE EDGES.
    //     7. BUILD OpenMP ELEMENT-COLOURING GROUPS.
    //     8. APPLY THE INITIAL VELOCITY, PRESSURE AND TEMPERATURE CONDITIONS.
//     9. IF REQUESTED, PREPROCESS THE SPALART-ALLMARAS TURBULENCE MODEL.
    // ================================
    void Solver::initialise()
    {
        // READ THE COMPLETE PROBLEM DEFINITION.
        Post::printStage("Input", "reading .plt/.bco/.par/material controls");
        MeshIO::readAll(case_name_, s_);

        if (s_.mpi_enabled)
        {
            readPartitionMetadata();
        }

        Post::printStageDone("Input", "case files loaded");

        // CHECK THAT EVERY BOUNDARY IDENTIFIER IS SUPPORTED BY THE SOLVER.
        Post::printStage("Preprocess", "validating BC flags");
        Preprocess::validateBoundaryFlags(s_);
        Post::printStageDone("Preprocess", "BC flags accepted");

        // CALCULATE ELEMENT VOLUMES AND CARTESIAN DERIVATIVES OF THE
        // TETRAHEDRAL SHAPE FUNCTIONS.
        Post::printStage("Geometry", "shape derivatives");
        Preprocess::shapeFunctionDerivatives(s_);
        Post::printStageDone("Geometry", "shape derivatives ready");

        // MATCH EVERY BOUNDARY TRIANGLE TO ITS TETRAHEDRAL FACE AND CALCULATE
        // THE CORRESPONDING UNIT NORMAL.
        Post::printStage("Boundary geometry", "face numbers and normals");
        Preprocess::assignBoundaryFaceNumbers(s_);
        Preprocess::getNormals(s_);
        NuclearHeating::reportHeatInput(s_);
        Post::printStageDone("Boundary geometry", "normals ready");

        // ASSEMBLE THE LUMPED NODAL MASS USED BY THE MOMENTUM EQUATION AND THE
        // THERMAL CAPACITANCE USED BY THE ENERGY EQUATION.
        Post::printStage("Mass matrix", "momentum and thermal capacitance");
        Preprocess::massMatrix(s_);

        // ESTABLISH ONE PERSISTENT MATERIAL CLASSIFICATION FOR EVERY NODE.
        // IN MPI MODE THIS RECONCILES OWNER AND GHOST COPIES USING BITWISE OR.
        Preprocess::buildMaterialNodeMasks(s_);

        Post::printStageDone("Mass matrix", "lumped diagonals and material masks ready");

        // IDENTIFY ALL NODAL AND FACIAL BOUNDARY GROUPS REQUIRED BY THE
        // MOMENTUM, PRESSURE AND ENERGY EQUATIONS.
        Post::printStage("Boundary classification", "fedge, walls, pressure nodes");
        Preprocess::classifyFaceEdges(s_);
        Preprocess::elementSize(s_);
        Preprocess::wallDetermination(s_);
        Preprocess::buildVelocityBoundaryState(s_);
        Preprocess::computeMassFlowInletVelocity(s_);
        Preprocess::initialiseVelocityMagnitude(s_);
        Preprocess::detectPressureBoundaryNodes(s_);

        // DIVIDE THE ELEMENTS INTO INDEPENDENT COLOUR GROUPS SO THAT OpenMP
        // THREADS CAN ASSEMBLE NODAL CONTRIBUTIONS WITHOUT WRITE CONFLICTS.
        Coloring::build(s_);   // element coloring for race-free OpenMP scatter
        std::cout << "  colors     : " << s_.ncolor << " (parallel scatter groups)\n";
        Post::printStageDone("Boundary classification", "solver boundary state ready");

        // APPLY THE PRESCRIBED INITIAL AND BOUNDARY VALUES TO THE SOLUTION.
        Post::printStage("Initial boundary values", "velocity, pressure, temperature");
        Boundary::applyTemperature(s_);
        Boundary::applyVelocity(s_);
        Boundary::applyPressure(s_);
        updateVelocityMagnitude();
        Post::printStageDone("Initial boundary values", "initial field constrained");


        // PRECOMPUTE ALL GEOMETRY-DEPENDENT SPALART-ALLMARAS QUANTITIES BEFORE
        // THE CBS TIME LOOP.  IN THE CURRENT MILESTONE THIS INCLUDES THE
        // OpenMP WALL-DISTANCE SEARCH AND THE INITIAL EDDY-VISCOSITY FIELD.
        if (s_.cfg.turbulence_on > 0)
        {
            Post::printStage(
                "Turbulence preprocessing",
                "Spalart-Allmaras wall distance");

            TurbulencePreprocess::prepareSpalartAllmaras(s_);

            Post::printStageDone(
                "Turbulence preprocessing",
                "SA wall distance ready");
        }
    }




    // ================================
    // READS AND VALIDATES THE RANK-LOCAL PARTITION METADATA.
    // ================================
    void Solver::readPartitionMetadata()
    {
        const std::string metadata_path = case_name_ + ".mpi";
        s_.partition_metadata = PartitionMetadataIO::read(metadata_path);

        const PartitionMetadata& metadata = s_.partition_metadata;

        if (metadata.mpi_rank != s_.mpi_rank)
        {
            throw std::runtime_error(
                "Partition MPI rank does not match the executing MPI rank");
        }

        if (metadata.mpi_size != s_.mpi_size)
        {
            throw std::runtime_error(
                "Partition MPI size does not match the executing communicator size");
        }

        if (metadata.partition_id != s_.mpi_rank + 1)
        {
            throw std::runtime_error(
                "Partition ID does not satisfy partition_id = MPI rank + 1");
        }

        if (metadata.local_nelem != s_.cfg.nelem ||
            metadata.local_npoin != s_.cfg.npoin ||
            metadata.local_nboun != s_.cfg.nboun)
        {
            throw std::runtime_error(
                "Partition metadata does not match the rank-local CBS mesh sizes");
        }

        if (metadata.global_nelem > std::numeric_limits<Int>::max() ||
            metadata.global_npoin > std::numeric_limits<Int>::max() ||
            metadata.global_nboun > std::numeric_limits<Int>::max())
        {
            throw std::runtime_error(
                "Global partition size exceeds the CBS Int index range");
        }

        // ALL TETRAHEDRA STORED IN A RANK-LOCAL .plt FILE ARE OWNED BY THAT
        // MPI RANK. THE EXPORTER DOES NOT DUPLICATE GHOST TETRAHEDRA.
        s_.owned_elements.resize(static_cast<Size>(s_.cfg.nelem));
        std::iota(s_.owned_elements.begin(), s_.owned_elements.end(), 1);
        s_.ghost_elements.clear();

        // THE EXPORTER WRITES OWNED NODES FIRST AND GHOST NODES AFTERWARDS.
        s_.owned_nodes.resize(static_cast<Size>(metadata.owned_nodes));
        std::iota(s_.owned_nodes.begin(), s_.owned_nodes.end(), 1);

        s_.ghost_nodes.resize(static_cast<Size>(metadata.ghost_nodes));
        std::iota(
            s_.ghost_nodes.begin(),
            s_.ghost_nodes.end(),
            metadata.owned_nodes + 1);

        s_.node_owner_rank = metadata.node_owner_rank;

        s_.local_to_global_node.assign(
            static_cast<Size>(metadata.local_npoin) + 1U,
            0);

        s_.local_to_global_element.assign(
            static_cast<Size>(metadata.local_nelem) + 1U,
            0);

        s_.global_to_local_node.assign(
            static_cast<Size>(metadata.global_npoin) + 1U,
            -1);

        for (Int local_node = 1;
             local_node <= metadata.local_npoin;
             ++local_node)
        {
            const std::int64_t global_node_64 =
                metadata.local_to_global_node[static_cast<Size>(local_node)];

            if (global_node_64 < 1 ||
                global_node_64 > metadata.global_npoin)
            {
                throw std::runtime_error(
                    "Global node ID is outside the partition range");
            }

            const Int global_node = static_cast<Int>(global_node_64);
            s_.local_to_global_node[static_cast<Size>(local_node)] = global_node;
            s_.global_to_local_node[static_cast<Size>(global_node)] = local_node;

            const Int owner_rank =
                s_.node_owner_rank[static_cast<Size>(local_node)];

            if (owner_rank < 0 || owner_rank >= s_.mpi_size)
            {
                throw std::runtime_error(
                    "Node owner rank is outside the MPI communicator");
            }
        }

        for (Int local_element = 1;
             local_element <= metadata.local_nelem;
             ++local_element)
        {
            const std::int64_t global_element_64 =
                metadata.local_to_global_element[static_cast<Size>(local_element)];

            if (global_element_64 < 1 ||
                global_element_64 > metadata.global_nelem)
            {
                throw std::runtime_error(
                    "Global element ID is outside the partition range");
            }

            s_.local_to_global_element[static_cast<Size>(local_element)] =
                static_cast<Int>(global_element_64);
        }

        s_.element_owner_rank.assign(
            static_cast<Size>(s_.cfg.nelem) + 1U,
            s_.mpi_rank);

        s_.pressure_global_to_local.assign(
            static_cast<Size>(metadata.global_npoin) + 1U,
            -1);
    }


    // ================================
    // VERIFIES GLOBAL PARTITION TOTALS AND OWNER-TO-GHOST COMMUNICATION.
    // ================================
    void Solver::auditPartitionHalo() const
    {
#ifdef CBS3D_USE_MPI
        const PartitionMetadata& metadata = s_.partition_metadata;

        Array1D<Real> global_id_value(s_.cfg.npoin);
        global_id_value.fill(0.0);

        for (const Int local_node : s_.owned_nodes)
        {
            global_id_value(local_node) = static_cast<Real>(
                s_.local_to_global_node[static_cast<Size>(local_node)]);
        }

        HaloExchange::broadcastOwnedToGhosts(
            global_id_value,
            metadata,
            MPI_COMM_WORLD);

        long long local_halo_failures = 0;

        for (Int local_node = 1;
             local_node <= s_.cfg.npoin;
             ++local_node)
        {
            const Real expected = static_cast<Real>(
                s_.local_to_global_node[static_cast<Size>(local_node)]);

            if (global_id_value(local_node) != expected)
            {
                ++local_halo_failures;
            }
        }

        const long long local_owned_elements = s_.cfg.nelem;
        const long long local_owned_nodes = metadata.owned_nodes;
        const long long local_boundary_faces = s_.cfg.nboun;

        long long global_owned_elements = 0;
        long long global_owned_nodes = 0;
        long long global_boundary_faces = 0;
        long long global_halo_failures = 0;

        checkMpi(
            MPI_Allreduce(
                &local_owned_elements,
                &global_owned_elements,
                1,
                MPI_LONG_LONG,
                MPI_SUM,
                MPI_COMM_WORLD),
            "MPI_Allreduce owned elements");

        checkMpi(
            MPI_Allreduce(
                &local_owned_nodes,
                &global_owned_nodes,
                1,
                MPI_LONG_LONG,
                MPI_SUM,
                MPI_COMM_WORLD),
            "MPI_Allreduce owned nodes");

        checkMpi(
            MPI_Allreduce(
                &local_boundary_faces,
                &global_boundary_faces,
                1,
                MPI_LONG_LONG,
                MPI_SUM,
                MPI_COMM_WORLD),
            "MPI_Allreduce boundary faces");

        checkMpi(
            MPI_Allreduce(
                &local_halo_failures,
                &global_halo_failures,
                1,
                MPI_LONG_LONG,
                MPI_SUM,
                MPI_COMM_WORLD),
            "MPI_Allreduce halo failures");

        int local_cells = s_.cfg.nelem;
        int min_cells = 0;
        int max_cells = 0;

        checkMpi(
            MPI_Allreduce(
                &local_cells,
                &min_cells,
                1,
                MPI_INT,
                MPI_MIN,
                MPI_COMM_WORLD),
            "MPI_Allreduce minimum cells");

        checkMpi(
            MPI_Allreduce(
                &local_cells,
                &max_cells,
                1,
                MPI_INT,
                MPI_MAX,
                MPI_COMM_WORLD),
            "MPI_Allreduce maximum cells");

        const bool totals_match =
            global_owned_elements == metadata.global_nelem &&
            global_owned_nodes == metadata.global_npoin &&
            global_boundary_faces == metadata.global_nboun;

        if (!totals_match || global_halo_failures != 0)
        {
            throw std::runtime_error(
                "Integrated MPI partition initialisation failed");
        }

        if (s_.mpi_rank == 0)
        {
            std::cout
                << "============================================================\n"
                << "CBS3D MPI PARTITION INITIALISATION\n"
                << "============================================================\n"
                << "MPI ranks                    : " << s_.mpi_size << "\n"
                << "owned tetrahedra             : " << global_owned_elements << "\n"
                << "unique owned nodes           : " << global_owned_nodes << "\n"
                << "physical boundary triangles  : " << global_boundary_faces << "\n"
                << "cells per rank min/max        : "
                << min_cells << " / " << max_cells << "\n"
                << "halo global-ID exchange      : PASS\n"
                << "RESULT                        : PASS\n"
                << "============================================================\n";
        }
#else
        throw std::runtime_error(
            "Solver::auditPartitionHalo requires an MPI build");
#endif
    }



    // ================================
    // BUILDS THE PRESSURE OPERATOR REQUIRED BY CBS STEP 2.
    //
    // ELEMENT PRESSURE TERMS ARE CALCULATED FIRST AND THEN ASSEMBLED INTO THE
    // GLOBAL PRESSURE SYSTEM USED BY THE PRESSURE-CORRECTION SOLVER.
    // ================================
    void Solver::preparePressureSystem()
    {
        Post::printStage("Pressure operator", "building element/global pressure terms");
        PressureAssembly::buildElementPressureTerms(s_);
        PressureAssembly::buildGlobalPressureTerms(s_);
        Post::printStageDone("Pressure operator", "pressure system ready");
    }


    // ================================
    // ADVANCES THE SOLUTION THROUGH ONE COMPLETE CBS ITERATION.
    //
    // THE CALCULATION FOLLOWS THE STANDARD SEMI-IMPLICIT CBS SEQUENCE:
    //
    //     STEP 1  CALCULATE THE INTERMEDIATE VELOCITY INCREMENT.
    //     STEP 2  SOLVE THE PRESSURE-CORRECTION EQUATION.
    //     STEP 3  CORRECT THE VELOCITY FIELD.
    //     STEP 4  ADVANCE THE TEMPERATURE FIELD WHEN ENERGY IS ENABLED.
    //
    // THE PREVIOUS SOLUTION IS STORED BEFORE THE NEW ITERATION BEGINS SO THAT
    // RESIDUALS CAN BE EVALUATED AFTER ALL CBS STEPS ARE COMPLETE.
    // ================================
    void Solver::advanceOneStep(const Int iitime)
    {
        profiler_.resetIteration();

        // STORE THE PREVIOUS ITERATION VALUES FOR RESIDUAL EVALUATION.
        s_.unkn1 = s_.unkno;
        s_.pres1 = s_.pres;
        s_.temperature1 = s_.temperature;

        // STORE THE SA WORKING VARIABLE AT THE BEGINNING OF THE CURRENT
        // ITERATION.  THE SA RESIDUAL ASSEMBLY IS EXPLICIT IN nu_tilde AND
        // THEREFORE USES nu_tilde1 AS q^n.
        if (s_.cfg.turbulence_on > 0)
        {
            s_.nu_tilde1 = s_.nu_tilde;
        }

        // CALCULATE THE PHYSICAL OR PSEUDO-TIME STEP USED BY THIS ITERATION.
        {
            auto timer = profiler_.time(SolverProfiler::Section::TimeStepCompute);
            TimeStep::computeTimeStep(s_, iitime);
        }

        // ADVANCE THE ACCUMULATED PHYSICAL TIME FOR TRANSIENT CALCULATIONS.
        if (s_.cfg.transient_on > 0)
        {
            s_.cfg.rtime += s_.cfg.dtreal;
        }

        // UPDATE THE DIAGONAL LEFT-HAND-SIDE COEFFICIENTS THAT DEPEND ON THE
        // CURRENT TIME-STEP SIZE.
        {
            auto timer = profiler_.time(SolverProfiler::Section::LhsDiagonal);
            TimeStep::updateLhsDiagonal(s_);
        }

        // CBS STEP 1: CALCULATE THE INTERMEDIATE MOMENTUM CONTRIBUTION.
        {
            auto timer = profiler_.time(SolverProfiler::Section::Step1Momentum);
            Steps::step1(s_);
        }

        // OPTIONALLY CORRECT THE TIME STEP USING THE STEP 2 PRESSURE CONDITION.
        if (s_.cfg.step2_check > 0)
        {
            auto timer = profiler_.time(SolverProfiler::Section::Step2TimeStepCorrection);
            TimeStep::applyStep2PressureTimeStepCorrection(s_);
            TimeStep::updateLhsDiagonal(s_);
        }

        // CBS STEP 2: ASSEMBLE AND SOLVE THE PRESSURE-CORRECTION EQUATION.
        {
            auto timer = profiler_.time(SolverProfiler::Section::Step2PressureRhs);
            Steps::step2(s_);
        }

        // CBS STEP 3: CORRECT THE NODAL VELOCITY USING THE PRESSURE INCREMENT.
        {
            auto timer = profiler_.time(SolverProfiler::Section::Step3VelocityCorrection);
            Steps::step3(s_);
        }

        // OPTIONAL SPALART-ALLMARAS TRANSPORT STEP.  IT IS PLACED AFTER
        // STEP 3 BECAUSE THE SA ADVECTION AND PRODUCTION TERMS USE THE CORRECTED
        // VELOCITY FIELD.  IT IS PLACED BEFORE STEP 4 SO THAT THE ENERGY EQUATION
        // CAN USE THE UPDATED TURBULENT THERMAL CONDUCTIVITY.
        if (s_.cfg.turbulence_on > 0)
        {
            auto timer = profiler_.time(SolverProfiler::Section::StepSpalartAllmaras);
            Steps::stepSpalartAllmaras(s_);
        }

        // CBS STEP 4: ADVANCE THE ENERGY EQUATION WHEN TEMPERATURE IS ENABLED.
        {
            auto timer = profiler_.time(SolverProfiler::Section::Step4Energy);
            Steps::step4(s_);
        }

        // UPDATE THE SCALAR VELOCITY MAGNITUDE USED BY OUTPUT AND MONITORING.
        {
            auto timer = profiler_.time(SolverProfiler::Section::VelocityMagnitude);
            updateVelocityMagnitude();
        }

        // CALCULATE THE RELATIVE AND ABSOLUTE RESIDUAL MEASURES.
        {
            auto timer = profiler_.time(SolverProfiler::Section::Convergence);
            Convergence::evaluate(s_);
        }
    }


    // ================================
    // CALCULATES THE MAGNITUDE OF THE THREE-DIMENSIONAL NODAL VELOCITY.
    //
    // A VERY SMALL POSITIVE VALUE IS INCLUDED INSIDE THE SQUARE ROOT TO AVOID
    // AN EXACTLY ZERO ARGUMENT IN LATER CALCULATIONS THAT MAY USE VELOCITY.
    // ================================
    void Solver::updateVelocityMagnitude()
    {
        for (Int ip = 1; ip <= s_.cfg.npoin; ++ip)
        {
            const Real u = s_.unkno(1, ip);
            const Real v = s_.unkno(2, ip);
            const Real w = s_.unkno(3, ip);

            s_.velocity(ip) = std::sqrt(u * u + v * v + w * w + 1.0e-16);
        }
    }


    // ================================
    // CHECKS WHETHER THE STEADY-STATE SOLUTION HAS CONVERGED.
    //
    // CONVERGENCE IS NOT ACCEPTED UNTIL THE SPECIFIED MINIMUM NUMBER OF CBS
    // ITERATIONS HAS BEEN COMPLETED.
    // ================================
    bool Solver::steadyStateReached(const Int iitime) const
    {
        if (iitime < s_.cfg.steady_min_iterations)
        {
            return false;
        }

        return Convergence::steadyStateReached(s_);
    }


    // ================================
    // CHECKS WHETHER THE REQUESTED PHYSICAL END TIME HAS BEEN REACHED.
    // ================================
    bool Solver::transientEndTimeReached() const
    {
        return s_.cfg.end_rtime > 0.0 &&
               s_.cfg.rtime >= s_.cfg.end_rtime;
    }
}