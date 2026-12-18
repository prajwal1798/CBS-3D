#include "cbs/turbulence/TurbulencePreprocess.hpp"

#include "cbs/assembly/SpalartAllmarasAssembly.hpp"
#include "cbs/boundary/TurbulenceBoundary.hpp"
#include "cbs/parallel/HaloExchange.hpp"
#include "cbs/turbulence/ReynoldsStressModel.hpp"
#include "cbs/turbulence/TurbulenceWallTopology.hpp"
#include "cbs/turbulence/WallDistance.hpp"

#include <cctype>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>

#ifdef CBS3D_USE_MPI
#include <mpi.h>
#endif

namespace cbs
{
    namespace
    {
        bool legacy_vtu_restart_requested()
        {
            const char* value = std::getenv("CBS3D_RESTART_FORMAT");

            if (value == nullptr || value[0] == '\0')
            {
                return false;
            }

            std::string format(value);

            for (char& character : format)
            {
                character = static_cast<char>(
                    std::tolower(static_cast<unsigned char>(character)));
            }

            return
                format == "legacy_vtu" ||
                format == "vtu" ||
                format == "legacy";
        }

        bool contains_solid_elements(const CBSStateSI& s)
        {
            int local_has_solid = 0;

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                if (s.mat_elem(ie) != 0)
                {
                    local_has_solid = 1;
                    break;
                }
            }

#ifdef CBS3D_USE_MPI
            if (s.mpi_enabled && s.mpi_size > 1)
            {
                int global_has_solid = 0;

                const int error_code = MPI_Allreduce(
                    &local_has_solid,
                    &global_has_solid,
                    1,
                    MPI_INT,
                    MPI_MAX,
                    MPI_COMM_WORLD);

                if (error_code != MPI_SUCCESS)
                {
                    throw std::runtime_error(
                        "TurbulencePreprocess - MPI_Allreduce failed while detecting global CHT materials");
                }

                return global_has_solid != 0;
            }
#endif

            return local_has_solid != 0;
        }
    }

    // ================================
    // PREPARES THE SPALART-ALLMARAS TURBULENCE MODEL BEFORE TIME ADVANCEMENT.
    // ================================
    void TurbulencePreprocess::prepareSpalartAllmaras(CBSStateSI& s)
    {
        SpalartAllmarasAssembly::resetEffectiveProperties(s);

        if (s.cfg.turbulence_on < 1)
        {
            return;
        }

        // BUILD THE ORDINARY SA active/inlet FLAGS FIRST AND RECONCILE THEM
        // ACROSS THE PARTITION. THE MATERIAL NODE MASK WAS ALREADY RECONCILED
        // BY PREPROCESSING, SO THE AUTHORITATIVE WALL TOPOLOGY CAN THEN REPLACE
        // THE OLD BOUNDARY-ID-ONLY WALL CLASSIFICATION DETERMINISTICALLY.
        TurbulenceBoundary::classifyNodes(s);
        TurbulenceBoundary::synchroniseClassification(s);
        turbulence::TurbulenceWallTopology::reconcileWallNodeClassification(s);
        TurbulenceBoundary::synchroniseClassification(s);

        turbulence::WallDistanceStats stats;

        // PRESERVE THE ALREADY VALIDATED AND HIGHLY OPTIMISED PURE-FLUID
        // WALL-DISTANCE PATH (BVH PRUNING + MORTON ORDERING). THE CORRECTED
        // MATERIAL-TOPOLOGY RECONSTRUCTION IS REQUIRED ONLY WHEN SOLID
        // TETRAHEDRA EXIST ANYWHERE IN THE GLOBAL MPI PROBLEM, i.e. WHEN A
        // CONFORMAL CHT INTERFACE CAN BE INTERNAL AND A THERMAL BC SUCH AS 532
        // CAN BELONG TO THE SOLID EXTERIOR. THE COMMUNICATOR-WIDE MATERIAL
        // TEST GUARANTEES THAT EVERY RANK TAKES THE SAME PREPROCESSING PATH.
        if (contains_solid_elements(s))
        {
            turbulence::TurbulenceWallTopology::computeWallDistance(s, stats);
        }
        else
        {
            turbulence::WallDistance::compute(s, stats);
        }

        if (s.mpi_rank == 0)
        {
            std::cout
                << "  Spalart-Allmaras wall distance\n"
                << "    local wall triangles     "
                << stats.local_wall_triangles << "\n"
                << "    global wall triangles    "
                << stats.global_wall_triangles << "\n"
                << "    searched wall triangles  "
                << stats.searched_wall_triangles << "\n"
                << "    BVH nodes / depth        "
                << stats.bvh_nodes << " / " << stats.bvh_depth << "\n"
                << "    queried mesh nodes       "
                << stats.queried_nodes << "\n"
                << "    gather / build / query   "
                << stats.gather_seconds << " / "
                << stats.build_seconds << " / "
                << stats.query_seconds << " s\n"
                << "    min / max distance       "
                << stats.min_distance << " / "
                << stats.max_distance << "\n";
        }

        // SSG/LRR-OMEGA USES THE SAME CLASSIFICATION AND WALL DISTANCE AND
        // INITIALISES ITS OWN FIELDS; THE SA WORKING VARIABLE STAYS ZERO.
        if (s.cfg.turbulence_model == 2)
        {
            ReynoldsStressModel::prepare(s);
            return;
        }

        // NATIVE RESTART SAFETY.
        //
        // NATIVE .cbsrst CHECKPOINTS CONTAIN nu_tilde AND THEREFORE PRESERVE IT.
        // THE LEGACY VTU IMPORTER DELIBERATELY DOES NOT CONTAIN AN SA HISTORY;
        // RestartIO SETS nu_tilde TO ZERO ON THAT PATH, SO TREATING EVERY
        // istart>1 STATE AS A NATIVE RESTART WOULD SILENTLY START SA FROM AN
        // INVALID ZERO FIELD. DISTINGUISH THE EXPLICITLY SELECTED LEGACY
        // IMPORTER AND INITIALISE SA FROM THE CONFIGURED FREESTREAM VALUE THERE.
        const bool loaded_restart_state = s.cfg.istart > 1;
        const bool legacy_vtu_restart =
            loaded_restart_state && legacy_vtu_restart_requested();
        const bool native_restart =
            loaded_restart_state && !legacy_vtu_restart;

        if (native_restart)
        {
            // KEEP THE CHECKPOINT FIELD AND RE-ENFORCE ONLY STRONG SA BCs.
            TurbulenceBoundary::applyWallValues(s);
            TurbulenceBoundary::applyInletValues(s);
        }
        else
        {
            // FRESH CALCULATION OR velocity/pressure-only LEGACY VTU IMPORT.
            // initialiseNuTilde CURRENTLY RE-RUNS THE LEGACY LOCAL CLASSIFIER,
            // SO THE AUTHORITATIVE TOPOLOGY IS RESTORED IMMEDIATELY BELOW
            // BEFORE THE FIELD IS EXPOSED TO THE MOMENTUM EQUATION.
            TurbulenceBoundary::initialiseNuTilde(s);
        }

        // RESTORE GLOBALLY CONSISTENT active/inlet FLAGS, THEN REPLACE THE
        // LEGACY WALL FLAG WITH THE MATERIAL-AWARE TOPOLOGY AGAIN. THIS IS
        // REQUIRED AFTER initialiseNuTilde(), WHICH DELIBERATELY PERFORMS ITS
        // OWN LOCAL CLASSIFICATION. REAPPLYING wall/inlet VALUES GUARANTEES
        // nu_tilde=0 ON EVERY RECONSTRUCTED FLUID-SOLID INTERFACE NODE.
        TurbulenceBoundary::synchroniseClassification(s);
        turbulence::TurbulenceWallTopology::reconcileWallNodeClassification(s);
        TurbulenceBoundary::synchroniseClassification(s);
        TurbulenceBoundary::applyWallValues(s);
        TurbulenceBoundary::applyInletValues(s);

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled && s.mpi_size > 1)
        {
            HaloExchange::broadcastOwnedToGhosts(
                s.nu_tilde,
                s.partition_metadata,
                MPI_COMM_WORLD);
        }
#endif

        // THE FIRST CONTINUATION RESIDUAL MUST BE MEASURED AGAINST THE RESTORED
        // STATE, NOT AGAINST THE ORIGINAL FREESTREAM INITIALISATION.
        s.nu_tilde1 = s.nu_tilde;

        if (s.mpi_rank == 0)
        {
            if (native_restart)
            {
                std::cout
                    << "  Spalart-Allmaras: nu_tilde restored from native checkpoint\n";
            }
            else if (legacy_vtu_restart)
            {
                std::cout
                    << "  Spalart-Allmaras: legacy VTU imported; nu_tilde reinitialised from freestream\n";
            }
            else
            {
                std::cout
                    << "  Spalart-Allmaras: nu_tilde initialised from freestream\n";
            }
        }

        // REBUILD ALL DERIVED turbulent/effective MATERIAL PROPERTIES FROM THE
        // AUTHORITATIVE nu_tilde FIELD BEFORE THE FIRST MOMENTUM TIMESTEP.
        SpalartAllmarasAssembly::updateEddyViscosity(s);
    }
}
