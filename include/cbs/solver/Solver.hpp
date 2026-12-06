#pragma once

// ================================
// CBS3D
//
// MAIN DRIVER FOR THE THREE-DIMENSIONAL SEMI-IMPLICIT
// CHARACTERISTIC-BASED SPLIT FINITE-ELEMENT SOLVER.
//
// THE SOLVER CLASS CONTROLS THE COMPLETE CALCULATION. IT READS THE PROBLEM
// DATA, PREPARES THE FINITE-ELEMENT QUANTITIES, ADVANCES THE CBS EQUATIONS,
// CHECKS CONVERGENCE AND WRITES THE NUMERICAL RESULTS.
//
// THE DETAILED NUMERICAL CALCULATIONS ARE PERFORMED BY THE SPECIALISED
// PREPROCESSING, ASSEMBLY, BOUNDARY-CONDITION, TIME-STEP AND OUTPUT MODULES.
// ================================

#include "cbs/core/Types.hpp"
#include "cbs/core/CBSStateSI.hpp"
#include "cbs/utils/SolverProfiler.hpp"

#include <string>

namespace cbs
{
    class Solver
    {
    public:
        // CREATES A SOLVER FOR THE SELECTED CASE.
        //
        // THE CASE NAME IS USED AS THE COMMON BASE NAME OF THE INPUT AND
        // OUTPUT FILES.
        explicit Solver(std::string case_name);

        // EXECUTES THE COMPLETE CBS SOLUTION PROCEDURE.
        void run();

        // READS AND VALIDATES ONE RANK-LOCAL PARTITION WITHOUT ADVANCING THE
        // CBS EQUATIONS. THIS IS THE FIRST DISTRIBUTED-MPI INTEGRATION STAGE.
        void runPartitionInitialisation();

        // EXECUTES RANK-LOCAL GEOMETRIC PREPROCESSING AND RECONCILES SHARED
        // NODAL MASS QUANTITIES ACROSS MPI PARTITION INTERFACES. CBS STEPS
        // 1 TO 4 AND THE PRESSURE SOLVE ARE NOT ADVANCED BY THIS MILESTONE.
        void runDistributedPreprocessing();

        // PREPROCESSES THE DISTRIBUTED MESH AND EXECUTES ONE COMPLETE
        // owner/ghost-consistent CBS MOMENTUM-PREDICTOR STEP.
        void runDistributedStep1();

        // EXECUTES DISTRIBUTED STEP 1 FOLLOWED BY THE MPI/PETSc PRESSURE STEP.
        void runDistributedStep2();

        // EXECUTES DISTRIBUTED STEPS 1 TO 3 AND MEASURES THE POST-CORRECTION
        // WEAK-DIVERGENCE RESIDUAL ON UNCONSTRAINED PRESSURE ROWS.
        void runDistributedStep3();

        // EXECUTES THE DISTRIBUTED PRODUCTION LOOP WITH GLOBALLY REDUCED
        // COMPONENT-WISE CONVERGENCE, EARLY STOPPING, RANK-ZERO RESIDUAL CSV,
        // AND PER-RANK VTU PLUS RANK-ZERO PVTU/PVD OUTPUT.
        void runDistributedProductionLoop();

        // RETURNS READ-ONLY ACCESS TO THE COMPLETE SOLVER STATE.
        [[nodiscard]] const CBSStateSI& state() const noexcept;

        // RETURNS MODIFIABLE ACCESS TO THE COMPLETE SOLVER STATE.
        [[nodiscard]] CBSStateSI& state() noexcept;

        // STORES THE MPI RANK AND NUMBER OF MPI PROCESSES IN THE SOLVER STATE.
        //
        // THIS METHOD ALREADY EXISTS IN Solver.cpp AND IS DECLARED HERE SO
        // THAT THE HEADER AND SOURCE FILE REMAIN CONSISTENT.
        void setMpiContext(Int rank, Int size) noexcept;

    private:
        // BASE NAME OF THE PROBLEM INPUT AND OUTPUT FILES.
        std::string case_name_;

        // COMPLETE MESH, PHYSICAL PARAMETERS, SOLUTION VARIABLES AND
        // NUMERICAL WORK ARRAYS USED BY THE CBS SOLVER.
        CBSStateSI s_;

        // MEASURES THE COMPUTATIONAL TIME SPENT IN THE MAIN SOLVER STAGES.
        SolverProfiler profiler_;

        // READS THE INPUT FILES AND PREPARES THE MESH, GEOMETRY, BOUNDARY
        // CONDITIONS AND INITIAL SOLUTION FIELDS.
        void initialise();

        // READS THE RANK-LOCAL .mpi FILE AND BUILDS ownership/global MAPS.
        void readPartitionMetadata();

        // VERIFIES THE INTEGRATED OWNER-TO-GHOST HALO COMMUNICATION.
        void auditPartitionHalo() const;

        // INDEPENDENTLY VALIDATES THE PERSISTENT DISTRIBUTED NODAL VELOCITY-
        // BOUNDARY TYPES, PRIORITIES, VALUES, TOPOLOGY FLAGS AND INLET NORMALS.
        void auditDistributedVelocityBoundaryState() const;

        // BUILDS THE ELEMENT AND GLOBAL PRESSURE OPERATORS USED IN CBS STEP 2.
        void preparePressureSystem();

        // ADVANCES THE SOLUTION THROUGH ONE COMPLETE CBS ITERATION.
        void advanceOneStep(Int iitime);

        // CALCULATES THE VELOCITY MAGNITUDE AT EVERY MESH NODE.
        void updateVelocityMagnitude();

        // CHECKS THE STEADY-STATE CONVERGENCE CRITERION AFTER THE PRESCRIBED
        // MINIMUM NUMBER OF CBS ITERATIONS.
        [[nodiscard]] bool steadyStateReached(Int iitime) const;

        // CHECKS WHETHER THE REQUESTED TRANSIENT END TIME HAS BEEN REACHED.
        [[nodiscard]] bool transientEndTimeReached() const;

        // PARTS OF runDistributedProductionLoop: THE CBS TIME LOOP ITSELF, AND
        // PREPROCESSING FOLLOWED BY THE OPTIONAL RESTART IMPORT.
        void runDistributedProductionLoopImpl();
        void runDistributedPreprocessingWithRestart();
    };
}
