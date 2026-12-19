#pragma once

// ================================
// CBS3D
//
// DISTRIBUTED-MEMORY RESIDUAL AND ParaView OUTPUT.
//
// EVERY MPI RANK WRITES ONE VTU PIECE CONTAINING ITS OWNED TETRAHEDRA AND
// RANK-LOCAL NODE SET. RANK ZERO WRITES THE PVTU DESCRIPTOR, THE PVD TIME-SERIES
// COLLECTION AND THE GLOBALLY REDUCED RESIDUAL CSV.
// ================================

#include "cbs/core/CBSStateSI.hpp"
#include "cbs/solver/Convergence.hpp"
#include "cbs/core/Types.hpp"

#include <string>

namespace cbs
{
    class DistributedPost
    {
    public:
        // DERIVES THE COMMON DISTRIBUTED CASE NAME FROM A RANK-LOCAL CASE PATH.
        [[nodiscard]] static std::string distributedCaseName(
            const std::string& rank_local_case_name);

        // CREATES THE DISTRIBUTED OUTPUT DIRECTORY, RESIDUAL CSV AND OPTIONAL
        // ITERATION-ZERO PVTU/PVD SOLUTION.
        static void initialise(
            CBSStateSI& s,
            const std::string& rank_local_case_name);

        // RETURNS TRUE WHEN THE CURRENT ITERATION SATISFIES AN ITERATION-BASED
        // OR PHYSICAL-TIME-BASED DISTRIBUTED OUTPUT TRIGGER.
        [[nodiscard]] static bool shouldWriteSolution(
            CBSStateSI& s,
            Int iteration);

        // WRITES ONE VTU PIECE PER RANK, THEN A RANK-ZERO PVTU DESCRIPTOR AND
        // UPDATED PVD COLLECTION.
        static void writeSolution(
            CBSStateSI& s,
            const std::string& rank_local_case_name,
            Int iteration);

        // NATIVE HDF5 ARCHIVE (CBS3D_H5_OUTPUT=1, NativeArchive.hpp): TRUE WHEN
        // REQUESTED. writeSolution THEN WRITES /steps/<iteration> INSTEAD OF
        // VTU. THE FROZEN-FLOW PAIR IS FOR THE IMPLICIT ENERGY TRANSIENT: THE
        // FLOW STATE ONCE, THEN TEMPERATURES AND THE POWER FACTOR PER STEP.
        [[nodiscard]] static bool nativeArchiveRequested();
        static void writeFrozenFlowArchive(
            CBSStateSI& s,
            const std::string& rank_local_case_name,
            Int source_iteration);
        static void writeFrozenFlowStep(
            CBSStateSI& s,
            const std::string& rank_local_case_name,
            Int step,
            Real power_factor);

        // APPENDS ONE GLOBALLY REDUCED CONVERGENCE ROW ON RANK ZERO.
        //
        // THE TURBULENCE DIAGNOSTICS ARE PASSED IN RATHER THAN RECOMPUTED HERE,
        // BECAUSE THEY ARE PRODUCED BY MPI COLLECTIVES THAT EVERY RANK MUST
        // ENTER.  COMPUTING THEM INSIDE A RANK-ZERO-ONLY WRITER WOULD DEADLOCK.
        static void writeResidualRow(
            const CBSStateSI& s,
            const std::string& rank_local_case_name,
            Int iteration,
            Real continuity_rms,
            Real continuity_max,
            Real maximum_velocity,
            Real maximum_velocity_correction,
            Real iteration_wall_seconds,
            const Convergence::TurbulenceDiagnostics& turbulence);

        // TESTS WHETHER THE REQUESTED ITERATION HAS ALREADY BEEN RECORDED IN
        // THE DISTRIBUTED PVD HISTORY.
        [[nodiscard]] static bool solutionAlreadyWritten(
            const CBSStateSI& s,
            Int iteration);
    };
}
