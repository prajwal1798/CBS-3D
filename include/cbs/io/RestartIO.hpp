#pragma once

// ================================
// CBS3D
//
// DISTRIBUTED restart/checkpoint SUPPORT.
//
// THE NATIVE RESTART FORMAT STORES THE COMPLETE RANK-LOCAL SOLUTION STATE FOR
// THE CURRENT MPI PARTITION.  A ONE-TIME LEGACY IMPORTER IS ALSO PROVIDED FOR
// THE EXISTING ASCII VTU PIECES WRITTEN BY DistributedPost.
//
// THE FIRST IMPLEMENTATION INTENTIONALLY REQUIRES THE SAME MESH,
// local/global NUMBERING, MPI PROCESS COUNT AND DOMAIN DECOMPOSITION.
// ================================

#include "cbs/core/CBSStateSI.hpp"
#include "cbs/core/Types.hpp"

#include <algorithm>
#include <string>

namespace cbs
{
    class RestartIO
    {
    public:
        struct LoadResult
        {
            bool loaded = false;
            bool imported_from_legacy_vtu = false;
            Int completed_iteration = 0;
            Real physical_time = 0.0;
            Real time_step = 0.0;
        };

        // LOADS A RESTART WHEN EITHER RESTART_OPT=1 IN THE .par FILE OR THE
        // CBS3D_RESTART ENVIRONMENT FLAG IS ENABLED.
        //
        // ENVIRONMENT CONTROLS:
        //
        //   CBS3D_RESTART=1
        //   CBS3D_RESTART_FORMAT=native | legacy_vtu
        //   CBS3D_RESTART_ROOT=<checkpoint DIRECTORY OR LEGACY VTU directory>
        //   CBS3D_RESTART_ITERATION=<required FOR legacy_vtu>
        [[nodiscard]] static LoadResult loadIfRequested(
            CBSStateSI& s,
            const std::string& rank_local_case_name);

        // WRITES ONE FAILURE-SAFE NATIVE MPI CHECKPOINT.  EACH RANK WRITES ONE
        // BINARY FILE; RANK ZERO COMMITS THE MANIFEST ONLY AFTER EVERY RANK
        // FILE HAS BEEN WRITTEN AND RENAMED SUCCESSFULLY.
        static void writeCheckpoint(
            const CBSStateSI& s,
            const std::string& rank_local_case_name,
            Int completed_iteration);

        // RETURNS CBS3D_CHECKPOINT_EVERY.  ZERO DISABLES PERIODIC CHECKPOINTS.
        [[nodiscard]] static Int checkpointInterval();

        // RETURNS THE CONFIGURED CHECKPOINT ROOT.  WHEN
        // CBS3D_CHECKPOINT_ROOT IS NOT SET, THE DEFAULT IS:
        //
        //   output/<distributed-case>/restart
        [[nodiscard]] static std::string checkpointRoot(
            const std::string& rank_local_case_name);
    };
}
