// ================================
// CBS3D
//
// DISTRIBUTED (MPI + PETSc) PRODUCTION TIME LOOP.
//
//   runDistributedProductionLoop           ENTRY POINT: LOOP, FINAL CHECKPOINT
//   runDistributedPreprocessingWithRestart PREPROCESSING, THEN RESTART IMPORT
//   runDistributedProductionLoopImpl       CBS STEPS 1-4, SA, AFC, OUTPUT
//
// ITERATION NUMBERS IN OUTPUT AND CHECKPOINT FILES ARE GLOBAL: A RESTARTED
// RUN CONTINUES THE NUMBERING OF THE RUN IT WAS STARTED FROM.
// ================================

#include "cbs/solver/Solver.hpp"

#include "cbs/assembly/ContinuityDiagnostics.hpp"
#include "cbs/assembly/EnergyAssembly.hpp"
#include "cbs/assembly/HeatPulse.hpp"
#include "cbs/assembly/MomentumAssembly.hpp"
#include "cbs/assembly/PressureAssembly.hpp"
#include "cbs/assembly/TemperatureAFC.hpp"
#include "cbs/assembly/VelocityCorrectionAssembly.hpp"
#include "cbs/boundary/BfsInletProfile.hpp"
#include "cbs/boundary/Boundary.hpp"
#include "cbs/boundary/DistributedSymmetry.hpp"
#include "cbs/io/DistributedPost.hpp"
#include "cbs/io/PointSampler.hpp"
#include "cbs/io/RestartIO.hpp"
#include "cbs/io/TimeAverage.hpp"
#include "cbs/io/WallForce.hpp"
#include "cbs/linalg/PetscPersistentDistributedPressureSystem.hpp"
#include "cbs/parallel/Coloring.hpp"
#include "cbs/parallel/HaloExchange.hpp"
#include "cbs/preprocess/Preprocess.hpp"
#include "cbs/solver/Steps.hpp"
#include "cbs/solver/SteadyEnergySolver.hpp"
#include "cbs/solver/TransientEnergySolver.hpp"
#include "cbs/timestep/TimeStep.hpp"
#include "cbs/turbulence/CHTWallModelCoupling.hpp"
#include "cbs/turbulence/TurbulencePreprocess.hpp"
#include "cbs/turbulence/ReynoldsStressModel.hpp"
#include "cbs/turbulence/WallModelHooks.hpp"

#include <algorithm>
#include <iomanip>
#include <fstream>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <streambuf>
#include <string>

#ifdef CBS3D_USE_MPI
#include <mpi.h>
#endif

namespace cbs
{
    namespace
    {
        // ================================
        // SA PREPROCESSING FOR THE PRODUCTION LOOP
        // ================================
        // REBUILDS nu_t AND k_eff FROM nu_tilde, THEN LETS THE CHT WALL MODEL
        // RAISE THE WALL-ADJACENT CONDUCTIVITY TO ITS STABILITY BOUND BEFORE
        // THE FIRST TIME STEP IS COMPUTED. THE CHT WALL MODEL AND THE
        // TEMPERATURE LIMITER USE DIFFERENT THERMAL OPERATORS AND ARE NOT
        // ALLOWED TOGETHER.
        [[maybe_unused]] void prepare_spalart_allmaras_for_production(CBSStateSI& s)
        {
            TurbulencePreprocess::prepareSpalartAllmaras(s);

            if (turbulence::CHTWallModelCoupling::enabled(s) && TemperatureAFC::enabled())
            {
                throw std::runtime_error(
                    "CBS3D_CHT_WALL_TREATMENT cannot be combined with CBS3D_TEMPERATURE_AFC: "
                    "AFC uses an isotropic k_eff operator, the Kader wall treatment an "
                    "anisotropic wall-normal conductivity");
            }

            turbulence::CHTWallModelCoupling::prepareThermalStabilityConductivity(s);
        }
    }
}

namespace cbs
{
    namespace
    {
        Int continuation_iteration_override()
        {
            const char* value =
                std::getenv("CBS3D_CONTINUATION_ITERATIONS");

            if (value == nullptr || value[0] == '\0')
            {
                return 0;
            }

            const std::string text(value);
            std::size_t parsed = 0;
            long long iterations = 0;

            try
            {
                iterations = std::stoll(text, &parsed, 10);
            }
            catch (const std::exception&)
            {
                throw std::runtime_error(
                    "CBS3D_CONTINUATION_ITERATIONS is not a valid integer");
            }

            if (parsed != text.size() ||
                iterations < 1 ||
                iterations > std::numeric_limits<Int>::max())
            {
                throw std::runtime_error(
                    "CBS3D_CONTINUATION_ITERATIONS must be in the positive "
                    "CBS3D Int range");
            }

            return static_cast<Int>(iterations);
        }


        bool distributed_lts_requested(const CBSStateSI& s)
        {
            return
                (s.cfg.ilots == 1 || s.cfg.ilots == 2) &&
                s.cfg.transient_on == 0 &&
                s.cfg.dtfixed == 0;
        }


        class RestartTimeStep
        {
        public:
            static void computeTimeStep(
                CBSStateSI& s,
                const Int global_iteration)
            {
                // SolverDistributedProductionLoop.cpp HAS ALREADY CONVERTED THE
                // SEGMENT-LOCAL COUNTER TO iiter_total + local_iteration.  KEEP
                // EXACTLY THAT VALUE SO dtfix_end AND OTHER ITERATION-DEPENDENT
                // CONTROLS REMAIN CONTINUOUS ACROSS NATIVE RESTARTS.
                TimeStep::computeTimeStep(s, global_iteration);
            }
        };


        class RestartDistributedPost
        {
        public:
            static void reset()
            {
                last_completed_iteration_ = 0;
                last_checkpoint_iteration_ = -1;
            }

            [[nodiscard]] static std::string distributedCaseName(
                const std::string& rank_local_case_name)
            {
                return DistributedPost::distributedCaseName(
                    rank_local_case_name);
            }

            static void initialise(
                CBSStateSI& s,
                const std::string& rank_local_case_name)
            {
                last_completed_iteration_ = s.cfg.iiter_total;
                last_checkpoint_iteration_ = -1;

                if (s.cfg.iiter_total <= 0)
                {
                    DistributedPost::initialise(
                        s,
                        rank_local_case_name);
                    return;
                }

                // INITIALISE A NEW CONTINUATION OUTPUT DIRECTORY AND RESIDUAL
                // CSV WITHOUT CREATING A MISLEADING ITERATION-ZERO FIELD.
                const Int saved_vtu_output = s.cfg.vtu_output_enabled;
                s.cfg.vtu_output_enabled = 0;

                DistributedPost::initialise(
                    s,
                    rank_local_case_name);

                s.cfg.vtu_output_enabled = saved_vtu_output;

                // RECORD THE imported/restarted STATE AS THE FIRST FIELD IN THE
                // NEW CONTINUATION PVD USING ITS TRUE GLOBAL ITERATION NUMBER.
                if (saved_vtu_output > 0)
                {
                    DistributedPost::writeSolution(
                        s,
                        rank_local_case_name,
                        s.cfg.iiter_total);
                }
            }

            [[nodiscard]] static bool shouldWriteSolution(
                CBSStateSI& s,
                const Int local_iteration)
            {
                return DistributedPost::shouldWriteSolution(
                    s,
                    globalIteration(s, local_iteration));
            }

            static void writeSolution(
                CBSStateSI& s,
                const std::string& rank_local_case_name,
                const Int local_iteration)
            {
                DistributedPost::writeSolution(
                    s,
                    rank_local_case_name,
                    globalIteration(s, local_iteration));
            }

            static void writeResidualRow(
                const CBSStateSI& s,
                const std::string& rank_local_case_name,
                const Int local_iteration,
                const Real continuity_rms,
                const Real continuity_max,
                const Real maximum_velocity,
                const Real maximum_velocity_correction,
                const Real iteration_wall_seconds,
                const Convergence::TurbulenceDiagnostics& turbulence)
            {
                const Int global_iteration =
                    globalIteration(s, local_iteration);

                last_completed_iteration_ = global_iteration;

                DistributedPost::writeResidualRow(
                    s,
                    rank_local_case_name,
                    global_iteration,
                    continuity_rms,
                    continuity_max,
                    maximum_velocity,
                    maximum_velocity_correction,
                    iteration_wall_seconds,
                    turbulence);

                const Int checkpoint_interval =
                    RestartIO::checkpointInterval();

                if (checkpoint_interval > 0 &&
                    (global_iteration % checkpoint_interval) == 0)
                {
                    RestartIO::writeCheckpoint(
                        s,
                        rank_local_case_name,
                        global_iteration);

                    last_checkpoint_iteration_ = global_iteration;
                }
            }

            [[nodiscard]] static bool solutionAlreadyWritten(
                const CBSStateSI& s,
                const Int local_iteration)
            {
                return DistributedPost::solutionAlreadyWritten(
                    s,
                    globalIteration(s, local_iteration));
            }

            [[nodiscard]] static Int lastCompletedIteration()
            {
                return last_completed_iteration_;
            }

            [[nodiscard]] static Int lastCheckpointIteration()
            {
                return last_checkpoint_iteration_;
            }

            static void markCheckpoint(const Int iteration)
            {
                last_checkpoint_iteration_ = iteration;
            }

        private:
            [[nodiscard]] static Int globalIteration(
                const CBSStateSI& s,
                const Int local_iteration)
            {
                return s.cfg.iiter_total + local_iteration;
            }

            inline static Int last_completed_iteration_ = 0;
            inline static Int last_checkpoint_iteration_ = -1;
        };
    }
}

// COMPILE THE VALIDATED PRODUCTION IMPLEMENTATION UNDER PRIVATE METHOD AND
// HELPER NAMES.  THE PUBLIC WRAPPER BELOW PERFORMS THE RESTART-SPECIFIC WORK.

namespace cbs
{
#if defined(CBS3D_USE_MPI) && defined(CBS3D_USE_PETSC)
    namespace
    {
        constexpr Real residual_epsilon = 1.0e-30;

        class NullStreamBuffer final : public std::streambuf
        {
        protected:
            int overflow(const int character) override
            {
                return traits_type::not_eof(character);
            }
        };


        class ScopedStdoutSilence final
        {
        public:
            explicit ScopedStdoutSilence(const bool suppress)
            {
                if (suppress)
                {
                    previous_ = std::cout.rdbuf(&null_buffer_);
                }
            }

            ~ScopedStdoutSilence()
            {
                if (previous_ != nullptr)
                {
                    std::cout.rdbuf(previous_);
                }
            }

            ScopedStdoutSilence(const ScopedStdoutSilence&) = delete;
            ScopedStdoutSilence& operator=(const ScopedStdoutSilence&) = delete;

        private:
            NullStreamBuffer null_buffer_;
            std::streambuf* previous_ = nullptr;
        };


        bool environment_flag_enabled(const char* name)
        {
            const char* value = std::getenv(name);

            return value != nullptr &&
                   value[0] != '\0' &&
                   std::string(value) != "0";
        }

        void check_mpi(const int error_code, const char* operation)
        {
            if (error_code != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    std::string(
                        "Solver::runDistributedProductionLoop MPI failure in ")
                    + operation);
            }
        }

        bool touches_fluid(const CBSStateSI& s, const Int ip)
        {
            return
                (s.node_material_mask(ip) &
                 CBSStateSI::node_touches_fluid) != 0;
        }

        bool touches_solid(const CBSStateSI& s, const Int ip)
        {
            return
                (s.node_material_mask(ip) &
                 CBSStateSI::node_touches_solid) != 0;
        }

        bool velocity_active(const CBSStateSI& s, const Int ip)
        {
            return touches_fluid(s, ip) && !touches_solid(s, ip);
        }

        Real fixed_pressure_value(const CBSStateSI& s, const Int ip)
        {
            for (Int i = 1; i <= s.cfg.bc_fixed; ++i)
            {
                if (s.bc_list(i) == ip)
                {
                    const Real value = s.bc_values(i);

                    if (!std::isfinite(value))
                    {
                        throw std::runtime_error(
                            "Distributed fixed pressure is non-finite");
                    }

                    return value;
                }
            }

            throw std::runtime_error(
                "Distributed fixed pressure node is absent from bc_list");
        }

        bool temperature_dirichlet_value(
            const CBSStateSI& s,
            const Int bc,
            Real& value)
        {
            if (bc == s.cfg.bc_temperature_one_noslip)
            {
                value = 1.0;
                return true;
            }

            if (bc == s.cfg.bc_temperature_zero_noslip ||
                bc == s.cfg.bc_temperature_zero_prescribed_velocity ||
                bc == s.cfg.bc_parabolic_inlet)
            {
                value = 0.0;
                return true;
            }

            if (bc == s.cfg.bc_velocity_temperature_inlet ||
                bc == s.cfg.bc_massflow_temperature_inlet)
            {
                value = s.cfg.inlet_temperature;
                return true;
            }

            return false;
        }

        struct ThermalBoundaryState
        {
            explicit ThermalBoundaryState(const Int npoin)
                : fixed(npoin),
                  value(npoin),
                  heat_flux_load(npoin)
            {
                fixed.fill(0);
                value.fill(0.0);
                heat_flux_load.fill(0.0);
            }

            Array1D<Int> fixed;
            Array1D<Real> value;
            Array1D<Real> heat_flux_load;
        };

        ThermalBoundaryState build_thermal_boundary_state(CBSStateSI& s)
        {
            ThermalBoundaryState state(s.cfg.npoin);

            Array1D<Real> count(s.cfg.npoin);
            Array1D<Real> sum(s.cfg.npoin);
            Array1D<Real> sum_squared(s.cfg.npoin);

            count.fill(0.0);
            sum.fill(0.0);
            sum_squared.fill(0.0);

            for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
            {
                const Int bc = s.iside(s.cfg.bsid, ib);
                Real prescribed_temperature = 0.0;

                if (temperature_dirichlet_value(
                        s,
                        bc,
                        prescribed_temperature))
                {
                    if (!std::isfinite(prescribed_temperature))
                    {
                        throw std::runtime_error(
                            "Distributed prescribed temperature is non-finite");
                    }

                    for (Int in = 1; in <= s.cfg.nsidp; ++in)
                    {
                        const Int ip = s.iside(in, ib);

                        count(ip) += 1.0;
                        sum(ip) += prescribed_temperature;
                        sum_squared(ip) +=
                            prescribed_temperature * prescribed_temperature;
                    }
                }

                if (bc == s.cfg.bc_noslip_heatflux_wall &&
                    s.cfg.heat_flux_bc != 0.0)
                {
                    const Real area = s.face_norm(4, ib);

                    if (area <= 0.0 || !std::isfinite(area))
                    {
                        throw std::runtime_error(
                            "Distributed heat-flux boundary has invalid area");
                    }

                    const Real contribution =
                        s.cfg.heat_flux_bc * area /
                        static_cast<Real>(s.cfg.nsidp);

                    for (Int in = 1; in <= s.cfg.nsidp; ++in)
                    {
                        state.heat_flux_load(
                            s.iside(in, ib)) += contribution;
                    }
                }
            }

            HaloExchange::sumGhostContributionsToOwners(
                count,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                sum,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                sum_squared,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                state.heat_flux_load,
                s.partition_metadata,
                MPI_COMM_WORLD);

            for (const Int ip : s.owned_nodes)
            {
                if (count(ip) <= 0.0)
                {
                    continue;
                }

                const Real mean = sum(ip) / count(ip);
                const Real variance =
                    std::max(
                        0.0,
                        sum_squared(ip) / count(ip) - mean * mean);

                const Real tolerance =
                    1.0e-12 * std::max(1.0, mean * mean);

                if (variance > tolerance)
                {
                    throw std::runtime_error(
                        "Conflicting distributed prescribed temperatures meet "
                        "at one global node");
                }

                state.fixed(ip) = 1;
                state.value(ip) = mean;
            }

            HaloExchange::broadcastOwnedToGhosts(
                state.fixed,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::broadcastOwnedToGhosts(
                state.value,
                s.partition_metadata,
                MPI_COMM_WORLD);

            return state;
        }

        void apply_owned_temperature_constraints(
            CBSStateSI& s,
            const ThermalBoundaryState& boundary)
        {
            for (const Int ip : s.owned_nodes)
            {
                // SPLIT CHT WALL MODEL: AN INTERFACE NODE ON THE INLET FACE IS
                // THE SOLID SURFACE; ITS FLUID SIDE T_f TAKES THE INLET VALUE
                // (CHTWallModelCoupling). PINNING THE SOLID TO THE COOLANT
                // INLET TEMPERATURE WOULD BE AN ARTIFICIAL HEAT SINK.
                if (boundary.fixed(ip) != 0 &&
                    !turbulence::CHTWallModelCoupling::isSplitInterfaceNode(s, ip))
                {
                    s.temperature(ip) = boundary.value(ip);
                }
            }
        }

        void apply_owned_pressure_constraints(CBSStateSI& s)
        {
            for (const Int ip : s.owned_nodes)
            {
                if (s.node_pressure_fixed(ip) != 0)
                {
                    s.pres(ip) = fixed_pressure_value(s, ip);
                }
            }
        }

        void reject_unsupported_options(const CBSStateSI& s)
        {
            if (s.cfg.cbs_scheme != 1)
            {
                throw std::runtime_error(
                    "Distributed production loop requires semi-implicit CBS");
            }

            if (s.cfg.ntime < 1)
            {
                throw std::runtime_error(
                    "Distributed production loop requires ntime >= 1");
            }

            // SPALART-ALLMARAS IS SUPPORTED IN THE DISTRIBUTED LOOP.  THE
            // WALL-DISTANCE SEARCH GATHERS THE GLOBAL WALL SURFACE, THE SA
            // CLASSIFICATION IS REDUCED OVER SHARED NODES, AND THE TRANSPORT
            // STEP EXCHANGES ITS ELEMENT-ASSEMBLED ACCUMULATORS BEFORE THE NODAL
            // UPDATE.  ONLY THE NON-DIMENSIONAL PATH IS REJECTED: SA COMPUTES AN
            // EDDY VISCOSITY FROM cfg.ani THERE, BUT MomentumAssembly IGNORES
            // mu_eff_e UNLESS DIMENSIONAL MATERIAL PROPERTIES ARE ACTIVE, SO THE
            // TURBULENCE WOULD BE COMPUTED AND THEN SILENTLY DISCARDED.
            if (s.cfg.turbulence_on > 0 &&
                !(s.cfg.dimensional_mode > 0 &&
                  s.cfg.material_properties_enabled > 0))
            {
                throw std::runtime_error(
                    "Spalart-Allmaras requires dimensional_mode and "
                    "material_properties_enabled; in non-dimensional mode the "
                    "momentum assembly ignores the turbulent viscosity");
            }

            if (s.cfg.step2_check > 0)
            {
                throw std::runtime_error(
                    "Distributed pressure-based timestep correction is not yet "
                    "implemented");
            }

            if (s.cfg.htype == 2)
            {
                throw std::runtime_error(
                    "Distributed htype=2 requires a shared-node minimum-length "
                    "halo operation");
            }
        }

        // ================================
        // ESTABLISHS THE TIMESTEP FIELD FOR ONE DISTRIBUTED ITERATION.
        //
        // LOCAL PSEUDO-TIMESTEPPING IS ALLOWED ONLY FOR A STEADY SEMI-IMPLICIT
        // RUN WITH ilots=1/2 AND WITHOUT A FIXED dt REQUEST.  TimeStep FIRST
        // COMPUTES THE CURRENTLY STABLE CANDIDATE FIELD, INCLUDING THE SA
        // DIFFUSION RESTRICTION.  A FROZEN FIELD IS THEN USED BY ALL CBS
        // SUBSTEPS AND BY THE PRESSURE OPERATOR.
        //
        // lts_refresh_margin IS A TRUE SAFETY RESERVE: ON EVERY REFRESH THE
        // FROZEN FIELD IS SET TO
        //
        //     dt_frozen = MARGIN * dt_stable,current,  0 < MARGIN <= 1.
        //
        // THE OPERATOR IS REFRESHED ONLY WHEN A FUTURE STABILITY EVALUATION
        // FALLS BELOW THE FROZEN VALUE.  HENCE margin=0.8 PROVIDES 20% HEADROOM
        // WITHOUT THE FORMER LOGIC ERROR THAT CAUSED A REBUILD EVERY ITERATION.
        // ================================
        bool distributed_local_timestep_enabled(const CBSStateSI& s)
        {
            if (s.cfg.ilots != 1 && s.cfg.ilots != 2)
            {
                return false;
            }

            if (s.cfg.transient_on > 0 ||
                s.cfg.solver_opt > 1 ||
                s.cfg.dtfixed > 0 ||
                s.cfg.dtfixed == -1 ||
                s.cfg.ilots <= -1)
            {
                return false;
            }

            return true;
        }

        Real compute_communicator_timestep(
            CBSStateSI& s,
            const Int global_iteration)
        {
            RestartTimeStep::computeTimeStep(s, global_iteration);

            const bool fixed_startup_window =
                s.cfg.dtfix_end > 0 &&
                global_iteration <= s.cfg.dtfix_end;

            const bool local_regime =
                distributed_local_timestep_enabled(s) &&
                !fixed_startup_window;

            if (local_regime)
            {
                HaloExchange::minGhostContributionsToOwners(
                    s.deltp,
                    s.partition_metadata,
                    MPI_COMM_WORLD);

                HaloExchange::broadcastOwnedToGhosts(
                    s.deltp,
                    s.partition_metadata,
                    MPI_COMM_WORLD);

                HaloExchange::minGhostContributionsToOwners(
                    s.deltp2,
                    s.partition_metadata,
                    MPI_COMM_WORLD);

                HaloExchange::broadcastOwnedToGhosts(
                    s.deltp2,
                    s.partition_metadata,
                    MPI_COMM_WORLD);

                Real margin = s.cfg.lts_refresh_margin;

                // OPTIONAL OVERRIDE OF THE SAFETY RESERVE, e.g. 0.6.
                if (const char* text = std::getenv("CBS3D_LTS_REFRESH_MARGIN"))
                {
                    if (text[0] != '\0')
                    {
                        margin = std::stod(text);
                    }
                }

                // CBS3D_LTS_MONOTONE=1: A REFRESH MAY ONLY LOWER AN element's
                // (OR node's) FROZEN STEP, NEVER RAISE IT. WITH THE DEFAULT
                // FULL REFRESH EVERY ELEMENT IS RESET TO MARGIN x ITS CURRENT
                // STABLE STEP, SO ON A LARGE MESH ONE FLUCTUATING ELEMENT
                // RE-TRIGGERS A REFRESH EVERY FEW ITERATIONS (BLANKET SLICE,
                // 3.2 M TETS: 11 446 REFRESHES IN 28 614 ITERATIONS, EACH ONE A
                // NEW PSEUDO-TIME OPERATOR AND PRESSURE-MATRIX REBUILD) AND THE
                // ITERATION CYCLES INSTEAD OF CONVERGING. MONOTONE REFRESHES
                // LET THE STEP FIELD SETTLE; ANY POSITIVE STABLE STEP FIELD
                // HAS THE SAME STEADY SOLUTION UP TO THE DT-DEPENDENT CBS
                // STABILISATION.
                const bool monotone =
                    environment_flag_enabled("CBS3D_LTS_MONOTONE");

                if (!(margin > 0.0) ||
                    margin > 1.0 ||
                    !std::isfinite(margin))
                {
                    throw std::runtime_error(
                        "LTS refresh margin must satisfy 0 < margin <= 1");
                }

                Int refresh_needed = s.lts_frozen_valid ? 0 : 1;

                if (s.lts_frozen_valid)
                {
                    for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
                    {
                        const Real current_stable = s.delte(ie);
                        const Real frozen = s.lts_delte_frozen(ie);

                        if (!(current_stable > 0.0) ||
                            !std::isfinite(current_stable) ||
                            !(frozen > 0.0) ||
                            !std::isfinite(frozen))
                        {
                            throw std::runtime_error(
                                "Invalid candidate/frozen element timestep in LTS monitor");
                        }

                        // THE FROZEN VALUE ALREADY CONTAINS THE REQUESTED SAFETY
                        // RESERVE.  REFRESH EXACTLY WHEN THAT RESERVED VALUE IS
                        // NO LONGER WITHIN THE CURRENT STABILITY BOUND.
                        if (frozen > current_stable)
                        {
                            refresh_needed = 1;
                            break;
                        }
                    }
                }

                Int global_refresh = 0;

                check_mpi(
                    MPI_Allreduce(
                        &refresh_needed,
                        &global_refresh,
                        1,
                        MPI_INT,
                        MPI_MAX,
                        MPI_COMM_WORLD),
                    "MPI_Allreduce local timestep refresh decision");

                if (global_refresh != 0)
                {
                    const bool keep_lower =
                        monotone && s.lts_frozen_valid;

                    for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
                    {
                        const Real candidate = margin * s.delte(ie);

                        s.lts_delte_frozen(ie) = keep_lower
                            ? std::min(s.lts_delte_frozen(ie), candidate)
                            : candidate;
                    }

                    for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
                    {
                        const Real candidate = margin * s.deltp(ip);
                        const Real candidate2 = margin * s.deltp2(ip);

                        s.lts_deltp_frozen(ip) = keep_lower
                            ? std::min(s.lts_deltp_frozen(ip), candidate)
                            : candidate;
                        s.lts_deltp2_frozen(ip) = keep_lower
                            ? std::min(s.lts_deltp2_frozen(ip), candidate2)
                            : candidate2;
                    }

                    // ================================
                    // CBS3D_LTS_MAX_RATIO = R (>= 1): NO ELEMENT OR NODE STEP
                    // ABOVE R x THE GLOBAL MINIMUM OF THE NEW FROZEN FIELD.
                    // AT STEADY STATE THE CBS PROJECTION LEAVES A CONTINUITY
                    // ERROR OF ORDER grad(dt) . grad(p); A LARGE STEP RATIO
                    // WITH A LARGE PRESSURE GRADIENT LOSES MASS (HELIUM
                    // CHANNEL, Re 1.3e5, RATIO 5e4: 0.050 -> 0.009 kg/s ALONG
                    // 1 m; RATIO 2.9: WITHIN 2 %; GLOBAL STEP: WITHIN 1.3 %).
                    // APPLIED ONLY ON A REFRESH, SO THE PRESSURE OPERATOR IS
                    // ALWAYS REBUILT WITH THE CAPPED FIELD.
                    // ================================
                    if (const char* text = std::getenv("CBS3D_LTS_MAX_RATIO"))
                    {
                        if (text[0] != '\0')
                        {
                            const Real ratio = std::stod(text);

                            if (!(ratio >= 1.0) || !std::isfinite(ratio))
                            {
                                throw std::runtime_error(
                                    "CBS3D_LTS_MAX_RATIO must be a finite number >= 1");
                            }

                            Real frozen_minimum = std::numeric_limits<Real>::max();

                            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
                            {
                                frozen_minimum = std::min(frozen_minimum, s.lts_delte_frozen(ie));
                            }

                            Real global_frozen_minimum = frozen_minimum;

                            check_mpi(
                                MPI_Allreduce(
                                    &frozen_minimum,
                                    &global_frozen_minimum,
                                    1,
                                    MPI_DOUBLE,
                                    MPI_MIN,
                                    MPI_COMM_WORLD),
                                "MPI_Allreduce LTS ratio-cap minimum");

                            const Real cap = ratio * global_frozen_minimum;

                            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
                            {
                                s.lts_delte_frozen(ie) = std::min(s.lts_delte_frozen(ie), cap);
                            }

                            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
                            {
                                s.lts_deltp_frozen(ip) = std::min(s.lts_deltp_frozen(ip), cap);
                                s.lts_deltp2_frozen(ip) = std::min(s.lts_deltp2_frozen(ip), cap);
                            }
                        }
                    }

                    s.lts_frozen_valid = true;
                    ++s.cfg.lts_refresh_count;
                }

                // INSTALL ONE INTERNALLY CONSISTENT FROZEN FIELD.  MOMENTUM,
                // SA CHARACTERISTIC STABILISATION, THERMAL TIME DIAGONALS AND
                // THE PRESSURE OPERATOR ALL SEE THE SAME ELEMENT PSEUDO-DT.
                for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
                {
                    s.delte(ie) = s.lts_delte_frozen(ie);
                }

                for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
                {
                    s.deltp(ip) = s.lts_deltp_frozen(ip);
                    s.deltp1(ip) = s.lts_deltp_frozen(ip);
                    s.deltp2(ip) = s.lts_deltp2_frozen(ip);
                }

                Real local_minimum =
                    std::numeric_limits<Real>::max();
                Real local_maximum = 0.0;

                for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
                {
                    const Real dt = s.delte(ie);

                    if (dt <= 0.0 || !std::isfinite(dt))
                    {
                        throw std::runtime_error(
                            "Distributed production loop obtained an invalid "
                            "local element timestep");
                    }

                    local_minimum = std::min(local_minimum, dt);
                    local_maximum = std::max(local_maximum, dt);
                }

                Real extrema[2] = { -local_minimum, local_maximum };
                Real global_extrema[2] = { 0.0, 0.0 };

                check_mpi(
                    MPI_Allreduce(
                        extrema,
                        global_extrema,
                        2,
                        MPI_DOUBLE,
                        MPI_MAX,
                        MPI_COMM_WORLD),
                    "MPI_Allreduce local timestep extrema");

                const Real global_minimum = -global_extrema[0];

                if (global_minimum <= 0.0 ||
                    !std::isfinite(global_minimum) ||
                    global_extrema[1] < global_minimum ||
                    !std::isfinite(global_extrema[1]))
                {
                    throw std::runtime_error(
                        "Distributed production loop obtained invalid LTS extrema");
                }

                s.cfg.dtreal = global_minimum;
                s.cfg.lts_dt_min = global_minimum;
                s.cfg.lts_dt_max = global_extrema[1];
                s.lts_operator_stale = global_refresh != 0;

                return global_minimum;
            }

            // GLOBAL UNIFORM PATH.  THE PRESSURE MATRIX IS ASSEMBLED IN THE
            // NORMALISED FORM (dt_e/dt_ref)H.  SINCE dt_e == dt_ref HERE, ITS
            // VALUES REMAIN THE GEOMETRY-ONLY OPERATOR EVEN IF THIS ADAPTIVE
            // GLOBAL dt CHANGES BETWEEN ITERATIONS; ONLY THE RHS SCALING CHANGES.
            Real local_minimum =
                std::numeric_limits<Real>::max();

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                local_minimum =
                    std::min(local_minimum, s.delte(ie));
            }

            Real global_minimum = 0.0;

            check_mpi(
                MPI_Allreduce(
                    &local_minimum,
                    &global_minimum,
                    1,
                    MPI_DOUBLE,
                    MPI_MIN,
                    MPI_COMM_WORLD),
                "MPI_Allreduce global timestep");

            if (global_minimum <= 0.0 ||
                !std::isfinite(global_minimum))
            {
                throw std::runtime_error(
                    "Distributed production loop obtained invalid timestep");
            }

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                s.delte(ie) = global_minimum;
            }

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                s.deltp(ip) = global_minimum;
                s.deltp1(ip) = global_minimum;
                s.deltp2(ip) = global_minimum;
            }

            s.cfg.dtreal = global_minimum;
            s.lts_operator_stale = false;
            return global_minimum;
        }

        void build_distributed_time_diagonals(CBSStateSI& s)
        {
            Array1D<Real> momentum_diagonal(s.cfg.npoin);
            Array1D<Real> thermal_diagonal(s.cfg.npoin);

            momentum_diagonal.fill(0.0);
            thermal_diagonal.fill(0.0);

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                const Real dt = s.delte(ie);

                if (dt <= 0.0 || !std::isfinite(dt))
                {
                    throw std::runtime_error(
                        "Invalid element timestep in distributed diagonal assembly");
                }

                const bool fluid_element = s.mat_elem(ie) == 0;

                for (Int in = 1; in <= s.cfg.nep; ++in)
                {
                    const Int ip = s.intma(in, ie);
                    const Int coefficient_index =
                        (ie - 1) * s.cfg.nep + in;

                    const Real mass = s.elcoe_e(coefficient_index);

                    if (mass <= 0.0 || !std::isfinite(mass))
                    {
                        throw std::runtime_error(
                            "Invalid element-node mass in distributed diagonal "
                            "assembly");
                    }

                    if (fluid_element)
                    {
                        momentum_diagonal(ip) += mass / dt;
                    }

                    thermal_diagonal(ip) +=
                        s.rho_cp_e(ie) * mass / dt;
                }
            }

            HaloExchange::sumGhostContributionsToOwners(
                momentum_diagonal,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::sumGhostContributionsToOwners(
                thermal_diagonal,
                s.partition_metadata,
                MPI_COMM_WORLD);

            s.elcoe2.fill(0.0);
            s.elcoe2p.fill(0.0);

            for (const Int ip : s.owned_nodes)
            {
                if (touches_fluid(s, ip))
                {
                    if (momentum_diagonal(ip) <= 0.0 ||
                        !std::isfinite(momentum_diagonal(ip)))
                    {
                        throw std::runtime_error(
                            "Non-positive owned momentum time diagonal");
                    }

                    s.elcoe2(ip) = 1.0 / momentum_diagonal(ip);
                }

                if (thermal_diagonal(ip) <= 0.0 ||
                    !std::isfinite(thermal_diagonal(ip)))
                {
                    throw std::runtime_error(
                        "Non-positive owned thermal time diagonal");
                }

                s.elcoe2p(ip) = 1.0 / thermal_diagonal(ip);
            }

            HaloExchange::broadcastOwnedToGhosts(
                s.elcoe2,
                s.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::broadcastOwnedToGhosts(
                s.elcoe2p,
                s.partition_metadata,
                MPI_COMM_WORLD);
        }

        struct ContinuityMetrics
        {
            Real l2_squared = 0.0;
            Real max_abs = 0.0;
            long long count = 0;
        };

        ContinuityMetrics global_preprojection_continuity(
            const CBSStateSI& s)
        {
            ContinuityMetrics local;

            for (const Int ip : s.owned_nodes)
            {
                if (!touches_fluid(s, ip) ||
                    s.node_pressure_fixed(ip) != 0)
                {
                    continue;
                }

                const Real value = s.rhs1(ip);

                if (!std::isfinite(value))
                {
                    throw std::runtime_error(
                        "Non-finite distributed continuity residual");
                }

                local.l2_squared += value * value;
                local.max_abs =
                    std::max(local.max_abs, std::abs(value));
                ++local.count;
            }

            ContinuityMetrics global;

            check_mpi(
                MPI_Allreduce(
                    &local.l2_squared,
                    &global.l2_squared,
                    1,
                    MPI_DOUBLE,
                    MPI_SUM,
                    MPI_COMM_WORLD),
                "MPI_Allreduce continuity L2");

            check_mpi(
                MPI_Allreduce(
                    &local.max_abs,
                    &global.max_abs,
                    1,
                    MPI_DOUBLE,
                    MPI_MAX,
                    MPI_COMM_WORLD),
                "MPI_Allreduce continuity maximum");

            check_mpi(
                MPI_Allreduce(
                    &local.count,
                    &global.count,
                    1,
                    MPI_LONG_LONG,
                    MPI_SUM,
                    MPI_COMM_WORLD),
                "MPI_Allreduce continuity count");

            return global;
        }

        struct IterationMetrics
        {
            Real relative_u = 0.0;
            Real relative_v = 0.0;
            Real relative_w = 0.0;
            Real relative_velocity = 0.0;
            Real relative_pressure = 0.0;
            Real relative_temperature = 0.0;
            Real maximum_velocity = 0.0;
            Real maximum_velocity_correction = 0.0;
            Real minimum_temperature = 0.0;
            Real maximum_temperature = 0.0;
        };

        Real rhs_scale_residual(
            const Real difference,
            const Real inverse_diagonal,
            const char* field_name)
        {
            if (inverse_diagonal <= 0.0 ||
                !std::isfinite(inverse_diagonal))
            {
                throw std::runtime_error(
                    std::string("Invalid inverse diagonal in distributed ")
                    + field_name + " convergence");
            }

            return difference / inverse_diagonal;
        }

        void finalise_residual_triplet(
            CBSStateSI& s,
            const std::array<Real, 15>& sums,
            const Int base)
        {
            s.hb[static_cast<std::size_t>(base)] =
                std::sqrt(
                    sums[static_cast<std::size_t>(base)] /
                    (sums[static_cast<std::size_t>(base + 1)] +
                     residual_epsilon));

            s.hb[static_cast<std::size_t>(base + 1)] =
                std::sqrt(sums[static_cast<std::size_t>(base + 1)]);

            s.hb[static_cast<std::size_t>(base + 2)] =
                std::sqrt(sums[static_cast<std::size_t>(base + 2)]);
        }

        IterationMetrics evaluate_global_convergence(
            CBSStateSI& s,
            const Real local_maximum_velocity_correction)
        {
            std::array<Real, 15> local_sums{};
            std::array<Real, 15> global_sums{};

            Real local_maximum_velocity = 0.0;
            Real local_minimum_temperature =
                std::numeric_limits<Real>::max();
            Real local_maximum_temperature =
                -std::numeric_limits<Real>::max();

            for (const Int ip : s.owned_nodes)
            {
                const Real u = s.unkno(1, ip);
                const Real v = s.unkno(2, ip);
                const Real w = s.unkno(3, ip);

                if (!std::isfinite(u) ||
                    !std::isfinite(v) ||
                    !std::isfinite(w))
                {
                    throw std::runtime_error(
                        "Distributed loop produced non-finite velocity");
                }

                if (velocity_active(s, ip))
                {
                    for (Int dim = 1; dim <= s.cfg.ndim; ++dim)
                    {
                        const Int base = (dim - 1) * 3;
                        const Real current = s.unkno(dim, ip);
                        const Real difference =
                            current - s.unkn1(dim, ip);

                        const Real rhs_residual =
                            rhs_scale_residual(
                                difference,
                                s.elcoe2(ip),
                                "velocity");

                        local_sums[static_cast<std::size_t>(base)] +=
                            difference * difference;

                        local_sums[static_cast<std::size_t>(base + 1)] +=
                            current * current;

                        local_sums[static_cast<std::size_t>(base + 2)] +=
                            rhs_residual * rhs_residual;
                    }

                    local_maximum_velocity =
                        std::max(
                            local_maximum_velocity,
                            std::sqrt(u * u + v * v + w * w));
                }

                if (touches_fluid(s, ip))
                {
                    const Real pressure = s.pres(ip);
                    const Real pressure_difference =
                        pressure - s.pres1(ip);

                    if (!std::isfinite(pressure))
                    {
                        throw std::runtime_error(
                            "Distributed loop produced non-finite pressure");
                    }

                    local_sums[9] +=
                        pressure_difference * pressure_difference;
                    local_sums[10] += pressure * pressure;
                    local_sums[11] +=
                        pressure_difference * pressure_difference;
                }

                if (s.cfg.temp_calc > 0)
                {
                    const Real temperature = s.temperature(ip);
                    const Real temperature_difference =
                        temperature - s.temperature1(ip);

                    if (!std::isfinite(temperature))
                    {
                        throw std::runtime_error(
                            "Distributed loop produced non-finite temperature");
                    }

                    const Real rhs_residual =
                        rhs_scale_residual(
                            temperature_difference,
                            s.elcoe2p(ip),
                            "temperature");

                    local_sums[12] +=
                        temperature_difference * temperature_difference;
                    local_sums[13] += temperature * temperature;
                    local_sums[14] += rhs_residual * rhs_residual;

                    local_minimum_temperature =
                        std::min(local_minimum_temperature, temperature);
                    local_maximum_temperature =
                        std::max(local_maximum_temperature, temperature);
                }
            }

            check_mpi(
                MPI_Allreduce(
                    local_sums.data(),
                    global_sums.data(),
                    static_cast<int>(global_sums.size()),
                    MPI_DOUBLE,
                    MPI_SUM,
                    MPI_COMM_WORLD),
                "MPI_Allreduce distributed convergence sums");

            finalise_residual_triplet(s, global_sums, 0);
            finalise_residual_triplet(s, global_sums, 3);
            finalise_residual_triplet(s, global_sums, 6);
            finalise_residual_triplet(s, global_sums, 9);

            if (s.cfg.temp_calc > 0)
            {
                finalise_residual_triplet(s, global_sums, 12);
            }
            else
            {
                s.hb[12] = 0.0;
                s.hb[13] = 0.0;
                s.hb[14] = 0.0;
            }

            IterationMetrics metrics;
            metrics.relative_u = s.hb[0];
            metrics.relative_v = s.hb[3];
            metrics.relative_w = s.hb[6];
            metrics.relative_velocity =
                std::max({
                    metrics.relative_u,
                    metrics.relative_v,
                    metrics.relative_w});
            metrics.relative_pressure = s.hb[9];
            metrics.relative_temperature = s.hb[12];

            check_mpi(
                MPI_Allreduce(
                    &local_maximum_velocity,
                    &metrics.maximum_velocity,
                    1,
                    MPI_DOUBLE,
                    MPI_MAX,
                    MPI_COMM_WORLD),
                "MPI_Allreduce maximum velocity");

            check_mpi(
                MPI_Allreduce(
                    &local_maximum_velocity_correction,
                    &metrics.maximum_velocity_correction,
                    1,
                    MPI_DOUBLE,
                    MPI_MAX,
                    MPI_COMM_WORLD),
                "MPI_Allreduce maximum velocity correction");

            if (s.cfg.temp_calc > 0)
            {
                check_mpi(
                    MPI_Allreduce(
                        &local_minimum_temperature,
                        &metrics.minimum_temperature,
                        1,
                        MPI_DOUBLE,
                        MPI_MIN,
                        MPI_COMM_WORLD),
                    "MPI_Allreduce minimum temperature");

                check_mpi(
                    MPI_Allreduce(
                        &local_maximum_temperature,
                        &metrics.maximum_temperature,
                        1,
                        MPI_DOUBLE,
                        MPI_MAX,
                        MPI_COMM_WORLD),
                    "MPI_Allreduce maximum temperature");
            }

            return metrics;
        }

        bool steady_state_reached(
            const CBSStateSI& s,
            const Real turbulence_residual)
        {
            const Real velocity_residual =
                std::max({s.hb[0], s.hb[3], s.hb[6]});

            const bool velocity_ok =
                s.cfg.vel_check < 1 ||
                velocity_residual < s.cfg.l2norm_vel_tolerance;

            const bool temperature_ok =
                s.cfg.temp_check < 1 ||
                s.cfg.temp_calc < 1 ||
                s.hb[12] < s.cfg.l2norm_temp_tolerance;

            const bool pressure_ok =
                s.cfg.l2norm_pres_tolerance <= 0.0 ||
                s.hb[9] < s.cfg.l2norm_pres_tolerance;

            const bool turbulence_ok =
                s.cfg.sa_check < 1 ||
                s.cfg.turbulence_on < 1 ||
                turbulence_residual < s.cfg.l2norm_sa_tolerance;

            return
                velocity_ok &&
                temperature_ok &&
                pressure_ok &&
                turbulence_ok;
        }

        bool transient_end_time_reached(const CBSStateSI& s)
        {
            if (s.cfg.transient_on < 1 || s.cfg.end_rtime <= 0.0)
            {
                return false;
            }

            const Real tolerance =
                1.0e-12 * std::max(1.0, std::abs(s.cfg.end_rtime));

            return s.cfg.rtime + tolerance >= s.cfg.end_rtime;
        }

        class ScopedHeatFluxSuppression
        {
        public:
            explicit ScopedHeatFluxSuppression(CBSStateSI& s)
                : state_(s),
                  saved_value_(s.cfg.heat_flux_bc)
            {
                state_.cfg.heat_flux_bc = 0.0;
            }

            ~ScopedHeatFluxSuppression()
            {
                state_.cfg.heat_flux_bc = saved_value_;
            }

            ScopedHeatFluxSuppression(
                const ScopedHeatFluxSuppression&) = delete;

            ScopedHeatFluxSuppression& operator=(
                const ScopedHeatFluxSuppression&) = delete;

        private:
            CBSStateSI& state_;
            Real saved_value_;
        };
    }
#endif

    // ================================
    // EXECUTES THE DISTRIBUTED PRODUCTION LOOP.
    // ================================
    void Solver::runDistributedProductionLoopImpl()
    {
#if defined(CBS3D_USE_MPI) && defined(CBS3D_USE_PETSC)
        if (!s_.mpi_enabled)
        {
            throw std::runtime_error(
                "Solver::runDistributedProductionLoop requires more than one "
                "MPI rank");
        }

        const double setup_start = MPI_Wtime();

        ThermalBoundaryState thermal_boundary(s_.cfg.npoin);
        PetscPersistentDistributedPressureSystem pressure_system;
        DistributedSymmetryProjector symmetry_projector;

        {
            const ScopedStdoutSilence setup_stdout(
                s_.mpi_rank != 0 ||
                !environment_flag_enabled("CBS3D_VERBOSE"));

            runDistributedPreprocessingWithRestart();

            Preprocess::classifyFaceEdges(s_);
            Preprocess::elementSize(s_);
            Coloring::build(s_);

            reject_unsupported_options(s_);

            PressureAssembly::buildElementPressureTerms(s_);
            symmetry_projector.initialise(s_);

            if (s_.cfg.temp_calc > 0)
            {
                thermal_boundary = build_thermal_boundary_state(s_);
            }

            WallModelHooks::applyOwnedVelocityConstraints(s_);
            symmetry_projector.applyOwned(s_);
            apply_owned_pressure_constraints(s_);

            if (s_.cfg.temp_calc > 0)
            {
                apply_owned_temperature_constraints(s_, thermal_boundary);
            }

            HaloExchange::broadcastOwnedToGhosts(
                s_.unkno,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            HaloExchange::broadcastOwnedToGhosts(
                s_.pres,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            if (s_.cfg.temp_calc > 0)
            {
                HaloExchange::broadcastOwnedToGhosts(
                    s_.temperature,
                    s_.partition_metadata,
                    MPI_COMM_WORLD);
            }

            updateVelocityMagnitude();

            if (s_.mpi_rank == 0)
            {
                if (distributed_local_timestep_enabled(s_))
                {
                    std::cout
                        << "  Timestep regime : LOCAL (ilots="
                        << s_.cfg.ilots << ")\n"
                        << "    Element-local pseudo-time is used only for"
                           " steady relaxation.\n"
                        << "    The frozen field carries an explicit safety"
                           " reserve and is refreshed only\n"
                        << "    when the current momentum/thermal/SA stability"
                           " bound becomes tighter.\n";
                }
                else
                {
                    std::cout
                        << "  Timestep regime : GLOBAL UNIFORM\n"
                        << "    Every element advances with one communicator-wide"
                           " timestep.\n";
                }
            }

            // SA PREPROCESSING MUST PRECEDE THE FIRST TIMESTEP CALCULATION: THE
            // STABILITY BOUND USES nu_tilde_e AND mu_eff_e.  CONVERSELY THE
            // TIMESTEP MUST PRECEDE PRESSURE-SYSTEM INITIALISATION BECAUSE THE
            // LOCAL PRESSURE OPERATOR USES dt_e/dt_ref WEIGHTS.
            prepare_spalart_allmaras_for_production(s_);

            const Int first_global_iteration =
                s_.cfg.iiter_total + 1;

            compute_communicator_timestep(
                s_,
                first_global_iteration);

            pressure_system.initialise(s_);

            // INITIALISE() ASSEMBLED THE OPERATOR FROM THE FIELD ESTABLISHED
            // IMMEDIATELY ABOVE, SO THAT INITIAL REFRESH HAS ALREADY BEEN
            // CONSUMED AND MUST NOT TRIGGER A REDUNDANT AMG REBUILD AT ITER 1.
            s_.lts_operator_stale = false;
        }

        double local_setup_seconds = MPI_Wtime() - setup_start;
        double global_setup_seconds = 0.0;

        check_mpi(
            MPI_Allreduce(
                &local_setup_seconds,
                &global_setup_seconds,
                1,
                MPI_DOUBLE,
                MPI_MAX,
                MPI_COMM_WORLD),
            "MPI_Allreduce setup time");

        const std::string distributed_case_name =
            RestartDistributedPost::distributedCaseName(case_name_);

        if (s_.mpi_rank == 0)
        {
            std::cout
                << "Run configuration\n"
                << "  mesh       : "
                << s_.partition_metadata.global_nelem << " tetrahedra, "
                << s_.partition_metadata.global_npoin << " nodes\n"
                << "  parallel   : " << s_.mpi_size << " MPI ranks\n"
                << "  iterations : " << s_.cfg.ntime << "\n"
                << "  energy     : "
                << (s_.cfg.temp_calc > 0 ? "ON" : "OFF") << "\n"
                << "  residuals  : "
                << (s_.cfg.residual_log_enabled > 0 ? "ON" : "OFF") << "\n"
                << "  VTU/PVD    : "
                << (s_.cfg.vtu_output_enabled > 0 ? "ON" : "OFF") << "\n"
                << "  setup time : " << global_setup_seconds << " s\n";
        }

        // TIME AVERAGES (OFF UNLESS CBS3D_AVERAGE_START_* IS SET); BEFORE
        // THE FIRST VTU SO THAT A RESTARTED WINDOW IS ALREADY LOADED.
        TimeAverage::initialise(s_);

        RestartDistributedPost::initialise(s_, case_name_);

        // PLASMA PULSE f(t) (CBS3D_HEAT_PULSE_FILE) AND POINT SAMPLING
        // (CBS3D_PROBE_FILE, CBS3D_GRID_DIMS); BOTH OFF UNLESS REQUESTED.
        HeatPulse::initialise(s_);
        PointSampler::initialise(s_, distributed_case_name);
        WallForce::initialise(s_, distributed_case_name);

        if (s_.mpi_rank == 0 && BfsInletProfile::tabulated())
        {
            std::cout << "BC 507 INLET : " << BfsInletProfile::summary() << "\n";
        }

        // ================================
        // IMPLICIT STEADY ENERGY FOR THE CURRENT (FROZEN) VELOCITY INSTEAD OF
        // THE ITERATION LOOP: CBS3D_STEADY_ENERGY=1 (SteadyEnergySolver.hpp).
        // WRITES ONE VTU AT ITERATION (RESTART + 1) AND RETURNS.
        // ================================
        if (environment_flag_enabled("CBS3D_STEADY_ENERGY"))
        {
            if (s_.cfg.temp_calc < 1)
            {
                throw std::runtime_error(
                    "CBS3D_STEADY_ENERGY needs the energy equation (temp_calc = 1)");
            }

            const SteadyEnergySolver::Result energy =
                SteadyEnergySolver::solve(
                    s_,
                    thermal_boundary.fixed,
                    thermal_boundary.value,
                    thermal_boundary.heat_flux_load);

            RestartDistributedPost::writeSolution(s_, case_name_, 1);

            if (s_.mpi_rank == 0)
            {
                std::cout
                    << "Steady energy (implicit, frozen velocity)\n"
                    << "  Krylov iterations : " << energy.iterations
                    << (energy.converged ? " (converged)" : " (NOT CONVERGED)") << "\n"
                    << "  ||b - A T|| / ||b||: " << energy.ksp_relative_residual << "\n"
                    << "  AFC               : "
                    << (energy.afc ? "ON, " + std::to_string(energy.afc_iterations)
                                     + " defect-correction iterations, last max|dT| = "
                                     + std::to_string(energy.afc_change) + " K"
                                   : std::string("OFF")) << "\n"
                    << "  explicit residual : ";
                if (energy.afc)
                {
                    std::cout << "n/a with AFC (limited fluxes)\n";
                }
                else
                {
                    std::cout << "max|R(T)| / max|c + q| = " << energy.residual_check
                              << (energy.residual_check < 1.0e-6 ? "  (MATRIX CHECK PASS)\n"
                                                                 : "  (MATRIX CHECK FAIL)\n");
                }
                std::cout
                    << "  temperature range : " << energy.t_min << " .. "
                    << energy.t_max << " K\n"
                    << "  solve time        : " << energy.seconds << " s\n"
                    << "Run complete\n"
                    << "  stop reason   : steady energy solved\n";
            }
            return;
        }

        // ================================
        // IMPLICIT TRANSIENT ENERGY ON THE FROZEN FLOW INSTEAD OF THE
        // ITERATION LOOP: CBS3D_TRANSIENT_ENERGY=1 (TransientEnergySolver.hpp).
        //
        //   CBS3D_TRANSIENT_ENERGY_DT       TIME STEP [s]             (0.1)
        //   CBS3D_TRANSIENT_ENERGY_END      END TIME [s]              (end_rtime)
        //   CBS3D_TRANSIENT_ENERGY_THETA    1 BACKWARD EULER, 0.5 CN  (1)
        //   CBS3D_TRANSIENT_ENERGY_INITIAL  steady | restart          (steady)
        //   CBS3D_TRANSIENT_ENERGY_PRINT    CONSOLE EVERY N STEPS     (10)
        //   CBS3D_TRANSIENT_ENERGY_LOW_ORDER 1 DISCRETE UPWINDING     (0)
        //   CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY FIELD OUTPUT EVERY N STEPS
        //                                   (VTU vtu_output_every_sim_time,
        //                                    ELSE EVERY 50 STEPS)
        //   CBS3D_H5_OUTPUT=1               fields.h5 IN FROZEN-FLOW MODE:
        //                                   FLOW STATE ONCE, T AND T_f PER
        //                                   OUTPUT STEP (NO VTU)
        //
        // DMP MONITOR: LOWER BOUND = INLET TEMPERATURE (NO HEAT SINKS);
        // UPPER BOUND = MAXIMUM OF THE INITIAL STEADY STATE WHEN f(0) IS THE
        // LARGEST FACTOR OF THE RUN (A MONOTONE SCHEME CANNOT EXCEED THE
        // STEADY STATE AT FULL POWER). EXCURSIONS GO TO transient_energy.csv.
        //
        // THE INITIAL FIELD IS THE IMPLICIT STEADY STATE AT f(0) (steady), OR
        // THE LOADED TEMPERATURE (restart, T_f = T). VTU EVERY
        // vtu_output_every_sim_time [s] (OTHERWISE EVERY 50 STEPS), AND AT THE
        // END; PROBES/GRID FROM PointSampler; ONE CSV ROW PER STEP.
        // ================================
        if (environment_flag_enabled("CBS3D_TRANSIENT_ENERGY"))
        {
            const auto env_real = [](const char* name, const Real fallback)
            {
                const char* v = std::getenv(name);
                return (v == nullptr || v[0] == '\0') ? fallback : std::stod(v);
            };
            const Real dt = env_real("CBS3D_TRANSIENT_ENERGY_DT", 0.1);
            const Real end_time = env_real("CBS3D_TRANSIENT_ENERGY_END", s_.cfg.end_rtime);
            const Real theta = env_real("CBS3D_TRANSIENT_ENERGY_THETA", 1.0);
            const Int print_every = static_cast<Int>(env_real("CBS3D_TRANSIENT_ENERGY_PRINT", 10.0));
            const char* initial_text = std::getenv("CBS3D_TRANSIENT_ENERGY_INITIAL");
            const std::string initial = initial_text == nullptr ? "steady" : initial_text;

            if (!(dt > 0.0) || !(end_time > 0.0) || !(theta >= 0.5 && theta <= 1.0) ||
                print_every < 1 || (initial != "steady" && initial != "restart"))
            {
                throw std::runtime_error(
                    "CBS3D_TRANSIENT_ENERGY: need DT > 0, END > 0 (or end_rtime), "
                    "0.5 <= THETA <= 1, PRINT >= 1, INITIAL steady|restart");
            }
            if (s_.cfg.temp_calc < 1)
            {
                throw std::runtime_error(
                    "CBS3D_TRANSIENT_ENERGY needs the energy equation (temp_calc = 1)");
            }

            const double energy_start = MPI_Wtime();
            TransientEnergySolver energy(
                s_,
                thermal_boundary.fixed,
                thermal_boundary.value,
                thermal_boundary.heat_flux_load);

            s_.cfg.rtime = 0.0;
            HeatPulse::update(s_);
            Real f_old = s_.heat_source_scale;

            const TransientEnergySolver::MonotonicityReport& mono = energy.monotonicity();
            if (s_.mpi_rank == 0)
            {
                std::cout << "  M-matrix check of J : " << mono.rows_with_negative_offdiagonal << " of "
                          << mono.free_rows << " free rows have a negative off-diagonal entry ("
                          << mono.fluid_rows_with_negative_offdiagonal << " fluid), worst -J_ij/|J_ii| = "
                          << mono.worst_ratio
                          << (mono.low_order ? "  [DISCRETE UPWINDING ON]\n" : "\n");
            }

            const Int nsteps = static_cast<Int>(std::ceil(end_time / dt - 1.0e-9));
            Real f_max = f_old;
            for (Int k = 1; k <= nsteps; ++k)
            {
                f_max = std::max(f_max, HeatPulse::factor(std::min(end_time, static_cast<Real>(k) * dt)));
            }
            const Real t_lower = s_.cfg.inlet_temperature;
            Real t_upper = std::numeric_limits<Real>::quiet_NaN();

            if (initial == "steady")
            {
                const TransientEnergySolver::StepReport steady = energy.solveSteady(f_old);
                if (f_old >= f_max - 1.0e-12)
                {
                    t_upper = steady.t_max;
                }
                const Real check = energy.explicitResidualCheck(f_old);
                if (s_.mpi_rank == 0)
                {
                    std::cout
                        << "Transient energy (implicit, frozen flow"
                        << (energy.split() ? ", split CHT wall" : "") << ")\n"
                        << "  heat input at f = 1 : " << energy.heatInputAtFullPower() << " W\n"
                        << "  initial steady at f = " << f_old << ": Krylov " << steady.krylov_iterations
                        << (steady.converged ? " (converged)" : " (NOT CONVERGED)")
                        << ", T " << steady.t_min << " .. " << steady.t_max
                        << " K, coolant max " << steady.tf_max << " K\n";
                    std::cout << "  explicit residual check max|R|/max|r| = " << check;
                    if (energy.split())
                    {
                        std::cout << ", explicit T_f update max|dT_f| = "
                                  << energy.lastFluidTemperatureChange() << " K";
                    }
                    if (energy.monotonicity().low_order)
                    {
                        std::cout << "  (NOT COMPARABLE: DISCRETE UPWINDING CHANGES THE OPERATOR)\n";
                    }
                    else
                    {
                        std::cout << (check < 1.0e-6 && energy.lastFluidTemperatureChange() < 1.0e-6
                                          ? "  (MATRIX CHECK PASS)\n" : "  (MATRIX CHECK FAIL)\n");
                    }
                }
                if (!steady.converged)
                {
                    throw std::runtime_error("CBS3D_TRANSIENT_ENERGY: initial steady solve did not converge");
                }
            }
            else
            {
                energy.loadFromState();
            }
            energy.storeToState();
            if (s_.mpi_rank == 0)
            {
                std::cout << "  DMP bounds          : T >= " << t_lower << " K (inlet)";
                if (std::isfinite(t_upper))
                {
                    std::cout << ", T <= " << t_upper << " K (steady at f = " << f_max << ")\n";
                }
                else
                {
                    std::cout << ", upper bound not checked (f(0) < max f)\n";
                }
            }
            Real max_under = 0.0;
            Real max_over = 0.0;

            const Real vtu_dt = s_.cfg.vtu_output_every_sim_time;
            Real next_vtu = vtu_dt > 0.0 ? vtu_dt : 0.0;

            const Int output_every =
                static_cast<Int>(env_real("CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY", 0.0));
            if (output_every < 0)
            {
                throw std::runtime_error("CBS3D_TRANSIENT_ENERGY_OUTPUT_EVERY must be >= 0");
            }
            const bool archive = DistributedPost::nativeArchiveRequested();
            auto write_fields = [&](const Int step)
            {
                if (archive)
                {
                    DistributedPost::writeFrozenFlowStep(s_, case_name_, step, s_.heat_source_scale);
                }
                else
                {
                    RestartDistributedPost::writeSolution(s_, case_name_, step);
                }
            };
            if (archive)
            {
                DistributedPost::writeFrozenFlowArchive(s_, case_name_, s_.cfg.iiter_total);
            }
            write_fields(0);
            PointSampler::sample(s_, distributed_case_name, 0);

            std::ofstream csv;
            if (s_.mpi_rank == 0)
            {
                csv.open("transient_energy.csv", std::ios::trunc);
                csv << "step,time_s,power_factor,heat_input_W,stored_power_W,removed_power_W,"
                       "t_min_K,t_max_K,coolant_t_max_K,krylov,undershoot_K,overshoot_K\n";
                csv << std::setprecision(10);
            }

            for (Int k = 1; k <= nsteps; ++k)
            {
                const Real t_new = std::min(end_time, static_cast<Real>(k) * dt);
                const Real step_dt = t_new - s_.cfg.rtime;
                s_.cfg.rtime = t_new;
                HeatPulse::update(s_);
                const Real f_new = s_.heat_source_scale;

                const TransientEnergySolver::StepReport r = energy.step(step_dt, theta, f_old, f_new);
                if (!r.converged)
                {
                    throw std::runtime_error(
                        "CBS3D_TRANSIENT_ENERGY: Krylov solve did not converge at t = "
                        + std::to_string(t_new) + " s");
                }
                energy.storeToState();
                f_old = f_new;

                PointSampler::sample(s_, distributed_case_name, k);

                const Real under = std::max(0.0, t_lower - r.t_min);
                const Real over = std::isfinite(t_upper) ? std::max(0.0, r.t_max - t_upper) : 0.0;
                max_under = std::max(max_under, under);
                max_over = std::max(max_over, over);

                if (s_.mpi_rank == 0)
                {
                    csv << k << ',' << t_new << ',' << f_new << ',' << r.heat_input << ','
                        << r.stored_power << ',' << (r.heat_input - r.stored_power) << ','
                        << r.t_min << ',' << r.t_max << ',' << r.tf_max << ','
                        << r.krylov_iterations << ',' << under << ',' << over << '\n';
                    if (k % print_every == 0 || k == nsteps)
                    {
                        std::cout << "t=" << t_new << " s  f=" << f_new
                                  << "  Q_in=" << r.heat_input << " W  dE/dt=" << r.stored_power
                                  << " W  T=[" << r.t_min << "," << r.t_max << "] K  coolant max="
                                  << r.tf_max << " K  Krylov=" << r.krylov_iterations << "\n"
                                  << std::flush;
                    }
                }

                const bool vtu_due = output_every > 0
                    ? (k % output_every == 0)
                    : (vtu_dt > 0.0 ? (t_new + 1.0e-9 * dt >= next_vtu) : (k % 50 == 0));
                if (vtu_due || k == nsteps)
                {
                    write_fields(k);
                    while (vtu_dt > 0.0 && next_vtu <= t_new + 1.0e-9 * dt)
                    {
                        next_vtu += vtu_dt;
                    }
                }
            }

            if (s_.mpi_rank == 0)
            {
                std::cout
                    << "Run complete\n"
                    << "  steps         : " << nsteps << " (dt " << dt << " s, theta " << theta << ")\n"
                    << "  physical time : " << s_.cfg.rtime << " s\n"
                    << "  solve time    : " << (MPI_Wtime() - energy_start) << " s\n"
                    << "  DMP           : max undershoot below inlet " << max_under
                    << " K, max overshoot above steady full power "
                    << (std::isfinite(t_upper) ? std::to_string(max_over) + " K" : std::string("not checked"))
                    << "\n"
                    << "  stop reason   : transient energy end time reached\n";
            }
            return;
        }

        const double loop_start = MPI_Wtime();

        Int last_iteration = 0;
        std::string stop_reason = "maximum iteration count reached";

        for (Int iteration = 1;
             iteration <= s_.cfg.ntime;
             ++iteration)
        {
            const double iteration_start = MPI_Wtime();
            last_iteration = iteration;

            s_.unkn1 = s_.unkno;
            s_.pres1 = s_.pres;
            s_.temperature1 = s_.temperature;
            s_.velocity_old = s_.velocity;

            HaloExchange::broadcastOwnedToGhosts(
                s_.unkn1,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            if (s_.cfg.temp_calc > 0)
            {
                HaloExchange::broadcastOwnedToGhosts(
                    s_.temperature1,
                    s_.partition_metadata,
                    MPI_COMM_WORLD);
            }

            const Int global_iteration =
                s_.cfg.iiter_total + iteration;

            const Real global_dt =
                compute_communicator_timestep(
                    s_,
                    global_iteration);

            if (s_.cfg.transient_on > 0)
            {
                s_.cfg.rtime += global_dt;
            }

            // PLASMA-POWER FACTOR AT THE NEW TIME LEVEL (1 WITHOUT A PULSE)
            HeatPulse::update(s_);

            if (s_.lts_operator_stale)
            {
                pressure_system.rebuildOperator(s_);
                s_.lts_operator_stale = false;

                if (s_.mpi_rank == 0)
                {
                    std::cout
                        << "  [LTS] timestep field refreshed at global iteration "
                        << global_iteration
                        << " (refresh " << s_.cfg.lts_refresh_count
                        << "); pressure operator and preconditioner rebuilt\n";
                }
            }

            build_distributed_time_diagonals(s_);

            // CBS STEP 1: LOCAL OWNED-ELEMENT MOMENTUM ASSEMBLY, REVERSE-ADD,
            // OWNER-ONLY PREDICTOR UPDATE AND STRONG VELOCITY CONSTRAINTS.
            WallModelHooks::assembleStep1Rhs(s_);

            HaloExchange::sumGhostContributionsToOwners(
                s_.rhs,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            for (const Int ip : s_.owned_nodes)
            {
                if (!touches_fluid(s_, ip))
                {
                    continue;
                }

                for (Int dim = 1; dim <= s_.cfg.ndim; ++dim)
                {
                    s_.unkno(dim, ip) =
                        s_.unkn1(dim, ip) +
                        s_.rhs(dim, ip) * s_.elcoe2(ip);
                }
            }

            WallModelHooks::applyOwnedVelocityConstraints(s_);
            symmetry_projector.applyOwned(s_);

            HaloExchange::broadcastOwnedToGhosts(
                s_.unkno,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            // CBS STEP 2: DISTRIBUTED CONTINUITY RHS AND PERSISTENT PETSc SOLVE.
            PressureAssembly::assembleStep2Rhs(s_);

            HaloExchange::sumGhostContributionsToOwners(
                s_.rhs1,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            const ContinuityMetrics continuity =
                global_preprojection_continuity(s_);

            const ConjugateGradient::Result pressure_result =
                pressure_system.solve(s_);

            s_.last_cg_iterations = pressure_result.iterations;
            s_.last_cg_initial_l2 = pressure_result.initial_l2;
            s_.last_cg_final_l2 = pressure_result.final_l2;
            s_.last_cg_relative_l2 =
                pressure_result.final_relative_l2;
            s_.last_cg_max_abs = pressure_result.final_max_abs;

            if (!pressure_result.converged)
            {
                std::ostringstream message;
                message
                    << "Persistent distributed pressure solve failed to converge"
                    << ": reason=" << pressure_result.solver_reason
                    << ", iterations=" << pressure_result.iterations
                    << ", r0_l2=" << pressure_result.initial_l2
                    << ", rf_l2=" << pressure_result.final_l2
                    << ", CGrel=" << pressure_result.final_relative_l2
                    << ", target_l2=" << pressure_result.acceptance_l2
                    << ", rf_inf=" << pressure_result.final_max_abs
                    << ", roundoff_floor_inf="
                    << pressure_result.roundoff_floor_inf
                    << ", rtol=" << s_.cfg.relToler
                    << ", atol=" << s_.cfg.absToler;

                throw std::runtime_error(message.str());
            }

            HaloExchange::broadcastOwnedToGhosts(
                s_.pres,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            // CBS STEP 3: PRESSURE-GRADIENT CORRECTION, REVERSE-ADD, OWNER-ONLY
            // VELOCITY UPDATE AND STRONG CONSTRAINTS.
            VelocityCorrectionAssembly::assembleStep3Rhs(s_);

            HaloExchange::sumGhostContributionsToOwners(
                s_.rhs,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            Real local_maximum_velocity_correction = 0.0;

            for (const Int ip : s_.owned_nodes)
            {
                if (!touches_fluid(s_, ip))
                {
                    continue;
                }

                for (Int dim = 1; dim <= s_.cfg.ndim; ++dim)
                {
                    const Real correction =
                        s_.rhs(dim, ip) * s_.elcoe2(ip);

                    if (!std::isfinite(correction))
                    {
                        throw std::runtime_error(
                            "Distributed loop produced non-finite velocity "
                            "correction");
                    }

                    s_.unkno(dim, ip) += correction;

                    local_maximum_velocity_correction =
                        std::max(
                            local_maximum_velocity_correction,
                            std::abs(correction));
                }
            }

            WallModelHooks::applyOwnedVelocityConstraints(s_);
            symmetry_projector.applyOwned(s_);

            HaloExchange::broadcastOwnedToGhosts(
                s_.unkno,
                s_.partition_metadata,
                MPI_COMM_WORLD);

            if (s_.cfg.turbulence_on > 0 && s_.cfg.turbulence_model == 2)
            {
                ReynoldsStressModel::advance(s_, &symmetry_projector);
            }
            else if (s_.cfg.turbulence_on > 0)
            {
                s_.nu_tilde1 = s_.nu_tilde;
                Steps::stepSpalartAllmaras(s_);
            }

            if (s_.cfg.temp_calc > 0)
            {
                {
                    ScopedHeatFluxSuppression suppress_heat_flux(s_);
                    // ================================
                    // SPLIT INTERFACE TEMPERATURE (DEFAULT WITH THE CHT WALL
                    // MODEL): SOLID SURFACE AND FLUID WALL NODE ARE SEPARATE
                    // UNKNOWNS COUPLED BY THE KADER FLUX. A SHARED INTERFACE
                    // NODE LETS THE SLIPPING WALL NODE CARRY THE SOLID
                    // TEMPERATURE INTO THE FLOW (FIRST-WALL CHANNEL: Nu 610-650
                    // AGAINST GNIELINSKI 207 WITH THE FRICTION EXACT).
                    // ================================
                    if (turbulence::CHTWallModelCoupling::splitEnabled(s_))
                    {
                        turbulence::CHTWallModelCoupling::assembleSplitEnergy(s_);
                    }
                    else
                    {
                        WallModelHooks::assembleStep4Rhs(s_);

                        if (TemperatureAFC::enabled())
                        {
                            TemperatureAFC::limitDistributedResidual(s_);
                        }
                    }
                }

                HaloExchange::sumGhostContributionsToOwners(
                    s_.rhs1,
                    s_.partition_metadata,
                    MPI_COMM_WORLD);

                for (const Int ip : s_.owned_nodes)
                {
                    s_.rhs1(ip) +=
                        s_.heat_source_scale *
                        thermal_boundary.heat_flux_load(ip);

                    s_.temperature(ip) =
                        s_.temperature1(ip) +
                        s_.rhs1(ip) * s_.elcoe2p(ip);
                }

                apply_owned_temperature_constraints(
                    s_,
                    thermal_boundary);

                HaloExchange::broadcastOwnedToGhosts(
                    s_.temperature,
                    s_.partition_metadata,
                    MPI_COMM_WORLD);
            }

            updateVelocityMagnitude();

            // ADD THIS STEP TO THE TIME AVERAGES (BEFORE THE CHECKPOINT AND
            // VTU OF THIS ITERATION). ALL LOCAL NODES ARE CURRENT HERE.
            TimeAverage::accumulate(s_, global_iteration, global_dt);

            // PROBE TRACES AND REGULAR-GRID SAMPLES DUE AT THIS TIME
            PointSampler::sample(s_, distributed_case_name, global_iteration);
            WallForce::sample(s_, global_iteration);

            const IterationMetrics metrics =
                evaluate_global_convergence(
                    s_,
                    local_maximum_velocity_correction);

            const Convergence::TurbulenceDiagnostics turbulence_diagnostics =
                Convergence::turbulenceDiagnostics(s_);

            const Real continuity_l2 =
                std::sqrt(continuity.l2_squared);

            const Real continuity_rms =
                continuity.count > 0
                    ? continuity_l2 /
                        std::sqrt(static_cast<Real>(continuity.count))
                    : 0.0;

            double local_iteration_seconds =
                MPI_Wtime() - iteration_start;
            double global_iteration_seconds = 0.0;

            check_mpi(
                MPI_Allreduce(
                    &local_iteration_seconds,
                    &global_iteration_seconds,
                    1,
                    MPI_DOUBLE,
                    MPI_MAX,
                    MPI_COMM_WORLD),
                "MPI_Allreduce iteration time");

            RestartDistributedPost::writeResidualRow(
                s_,
                case_name_,
                iteration,
                continuity_rms,
                continuity.max_abs,
                metrics.maximum_velocity,
                metrics.maximum_velocity_correction,
                global_iteration_seconds,
                turbulence_diagnostics);

            if (RestartDistributedPost::shouldWriteSolution(s_, iteration))
            {
                RestartDistributedPost::writeSolution(
                    s_,
                    case_name_,
                    iteration);
            }

            bool stop_now = false;

            if (transient_end_time_reached(s_))
            {
                stop_reason = "transient end time reached";
                stop_now = true;
            }
            else if (s_.cfg.transient_on < 1 &&
                     iteration >= s_.cfg.steady_min_iterations &&
                     steady_state_reached(
                         s_,
                         turbulence_diagnostics.residual))
            {
                stop_reason = "steady-state convergence reached";
                stop_now = true;
            }

            const Int console_interval =
                std::max<Int>(1, s_.cfg.console_log_every);

            const bool print_iteration =
                iteration == 1 ||
                (iteration % console_interval) == 0 ||
                stop_now ||
                iteration == s_.cfg.ntime;

            // MEASURE THE FINAL VELOCITY, AFTER STEP 3 CONSTRAINTS AND HALO
            // UPDATE. ONLY AT CONSOLE CADENCE; NOT A CONVERGENCE CRITERION.
            cbs::continuity::Metrics physical_continuity{};
            if (print_iteration)
            {
                const auto local = cbs::continuity::evaluateLocal(s_);
                check_mpi(
                    MPI_Allreduce(local.data(), physical_continuity.data(),
                        static_cast<int>(local.size()), MPI_DOUBLE, MPI_SUM,
                        MPI_COMM_WORLD),
                    "MPI_Allreduce physical continuity");
            }

            if (s_.mpi_rank == 0 && print_iteration)
            {
                std::cout
                    << "Iteration " << iteration
                    << "/" << s_.cfg.ntime
                    << "  dt=" << global_dt
                    << "  CG=" << pressure_result.iterations
                    << "  CGrel=" << pressure_result.final_relative_l2
                    << "  CGfloor=" << (pressure_result.roundoff_limited ? 1 : 0)
                    << "  RelU=" << metrics.relative_u
                    << "  RelV=" << metrics.relative_v
                    << "  RelW=" << metrics.relative_w
                    << "  RelP=" << metrics.relative_pressure;

                if (s_.cfg.temp_calc > 0)
                {
                    std::cout
                        << "  RelT=" << metrics.relative_temperature
                        << "  Tmin=" << metrics.minimum_temperature
                        << "  Tmax=" << metrics.maximum_temperature;
                }

                if (distributed_local_timestep_enabled(s_))
                {
                    const Real ratio = s_.cfg.lts_dt_min > 0.0
                        ? s_.cfg.lts_dt_max / s_.cfg.lts_dt_min
                        : 0.0;

                    std::cout
                        << "  LTSdt=[" << s_.cfg.lts_dt_min
                        << "," << s_.cfg.lts_dt_max << "]"
                        << "  LTSratio=" << ratio
                        << "  LTSrefresh=" << s_.cfg.lts_refresh_count;
                }

                if (s_.cfg.turbulence_on > 0 && s_.cfg.turbulence_model == 2)
                {
                    std::cout
                        << "  RelRSM=" << turbulence_diagnostics.residual
                        << "  k=[" << turbulence_diagnostics.rsm_k_min
                        << "," << turbulence_diagnostics.rsm_k_max << "]"
                        << "  omega=[" << turbulence_diagnostics.rsm_omega_min
                        << "," << turbulence_diagnostics.rsm_omega_max << "]"
                        << "  NuTmax=" << turbulence_diagnostics.nu_t_max
                        << "  clips=" << turbulence_diagnostics.rsm_clips[0]
                        << "/" << turbulence_diagnostics.rsm_clips[1]
                        << "/" << turbulence_diagnostics.rsm_clips[2]
                        << "/" << turbulence_diagnostics.rsm_clips[3];
                }
                else if (s_.cfg.turbulence_on > 0)
                {
                    std::cout
                        << "  RelSA=" << turbulence_diagnostics.residual
                        << "  NuTilde=[" << turbulence_diagnostics.nu_tilde_min
                        << "," << turbulence_diagnostics.nu_tilde_max << "]"
                        << "  NuT=[" << turbulence_diagnostics.nu_t_min
                        << "," << turbulence_diagnostics.nu_t_max << "]"
                        << "  MuTmax=" << turbulence_diagnostics.mu_t_max
                        << "  MuEffmax=" << turbulence_diagnostics.mu_eff_max;
                }

                std::cout
                    << "  DivRMS=" << continuity_rms
                    << "  Umax=" << metrics.maximum_velocity
                    << "  dUmax="
                    << metrics.maximum_velocity_correction
                    << "  wall=" << global_iteration_seconds
                    << " s\n";

                const auto& m = physical_continuity;
                if (m[0] > 0.0)
                {
                    const Real net = m[5] - m[4];
                    std::cout << "CONTINUITY_POST"
                        << " Qin_m3s=" << m[4]
                        << " Qout_m3s=" << m[5]
                        << " Qnet_m3s=" << net
                        << " divIntegral_m3s=" << m[1]
                        << " divL1_m3s=" << m[2]
                        << " divRMS_1s=" << std::sqrt(m[3] / m[0])
                        << " divMinusExterior_m3s=" << m[1] - net;
                    if (m[4] > 0.0)
                        std::cout << " relImbalance=" << std::abs(net) / m[4];
                    else
                        std::cout << " relImbalance=NA";
                    std::cout << '\n';
                }
            }

            if (stop_now)
            {
                break;
            }
        }

        if (s_.cfg.vtu_output_enabled > 0 &&
            !RestartDistributedPost::solutionAlreadyWritten(
                s_,
                last_iteration))
        {
            RestartDistributedPost::writeSolution(
                s_,
                case_name_,
                last_iteration);
        }

        double local_loop_seconds = MPI_Wtime() - loop_start;
        double global_loop_seconds = 0.0;

        check_mpi(
            MPI_Allreduce(
                &local_loop_seconds,
                &global_loop_seconds,
                1,
                MPI_DOUBLE,
                MPI_MAX,
                MPI_COMM_WORLD),
            "MPI_Allreduce loop time");

        if (s_.mpi_rank == 0)
        {
            std::cout
                << "Run complete\n"
                << "  iterations    : " << last_iteration << "\n"
                << "  stop reason   : " << stop_reason << "\n"
                << "  physical time : " << s_.cfg.rtime << "\n"
                << "  loop time     : " << global_loop_seconds << " s\n"
                << "  output case   : " << distributed_case_name << "\n";
        }
#else
        throw std::runtime_error(
            "Solver::runDistributedProductionLoop requires MPI and PETSc support");
#endif
    }
}

namespace cbs
{
    void Solver::runDistributedPreprocessingWithRestart()
    {
        // RECONSTRUCT THE EXACT RANK-LOCAL MESH, OWNERSHIP MAPS, GEOMETRY,
        // MATERIAL MASKS AND BOUNDARY STATE BEFORE ANY SOLUTION IS IMPORTED.
        runDistributedPreprocessing();

        const Int requested_segment_iterations =
            continuation_iteration_override();

        if (requested_segment_iterations > 0)
        {
            s_.cfg.ntime = requested_segment_iterations;
        }

        const RestartIO::LoadResult restart =
            RestartIO::loadIfRequested(s_, case_name_);

        if (s_.mpi_rank == 0 && requested_segment_iterations > 0)
        {
            std::cout
                << "Continuation segment override\n"
                << "  additional iterations: "
                << requested_segment_iterations << "\n";
        }

        if (restart.loaded && s_.mpi_rank == 0)
        {
            std::cout
                << "Restart loaded\n"
                << "  source      : "
                << (restart.imported_from_legacy_vtu
                    ? "legacy distributed VTU"
                    : "native CBS3D checkpoint")
                << "\n"
                << "  completed   : "
                << restart.completed_iteration << " iterations\n"
                << "  continuation: "
                << restart.completed_iteration + 1
                << " to "
                << restart.completed_iteration + s_.cfg.ntime
                << "\n";
        }

        if (restart.loaded && restart.imported_from_legacy_vtu)
        {
            // IMMEDIATELY CONVERT THE velocity/pressure/temperature VTU STATE
            // TO THE NATIVE FORMAT.  THE LEGACY FILE HAS NO TRUSTWORTHY SA
            // HISTORY; TurbulencePreprocess WILL REINITIALISE nu_tilde FROM THE
            // CONFIGURED FREESTREAM VALUE BEFORE THE FIRST CONTINUATION STEP.
            RestartIO::writeCheckpoint(
                s_,
                case_name_,
                restart.completed_iteration);

            RestartDistributedPost::markCheckpoint(
                restart.completed_iteration);
        }

        // THE PRODUCTION DISTRIBUTED PATH IS HARD-WIRED TO THE PERSISTENT
        // PETSc PRESSURE SYSTEM.  HISTORICAL .par FILES CAN STILL CARRY
        // solver_opt=2/3, AND TimeStep INTERPRETS THOSE VALUES AS REQUIRING A
        // GLOBAL TIMESTEP.  THAT INTERPRETATION IS CORRECT FOR THE LEGACY
        // SERIAL PRESSURE PATHS BUT WOULD SILENTLY DEFEAT LTS HERE.  NORMALISE
        // THE UNUSED SELECTOR ONLY WHEN THE USER HAS EXPLICITLY REQUESTED THE
        // STEADY LOCAL-TIME REGIME.
        if (distributed_lts_requested(s_) && s_.cfg.solver_opt != 1)
        {
            if (s_.mpi_rank == 0)
            {
                std::cout
                    << "Distributed LTS: normalising legacy solver_opt="
                    << s_.cfg.solver_opt
                    << " to 1; MPI production pressure is persistent PETSc\n";
            }

            s_.cfg.solver_opt = 1;
        }

        // A NATIVE CHECKPOINT STORES THE physical/solution STATE, NOT THE
        // TRANSIENT LTS PRECONDITIONER.  ALWAYS CONSTRUCT A FRESH FROZEN FIELD
        // FROM THE RESTORED VELOCITY AND SA PROPERTIES.  THIS ALSO MAKES A
        // SOLVER INSTANCE SAFE IF PREPROCESSING IS INVOKED AGAIN FOR ANOTHER
        // CONTINUATION SEGMENT.
        s_.lts_frozen_valid = false;
        s_.lts_operator_stale = false;
        s_.cfg.lts_refresh_count = 0;
        s_.cfg.lts_dt_min = 0.0;
        s_.cfg.lts_dt_max = 0.0;
        s_.lts_delte_frozen.fill(0.0);
        s_.lts_deltp_frozen.fill(0.0);
        s_.lts_deltp2_frozen.fill(0.0);
    }


    void Solver::runDistributedProductionLoop()
    {
        RestartDistributedPost::reset();

        runDistributedProductionLoopImpl();

        const Int checkpoint_interval =
            RestartIO::checkpointInterval();

        const Int last_completed_iteration =
            RestartDistributedPost::lastCompletedIteration();

        if (checkpoint_interval > 0 &&
            last_completed_iteration > 0 &&
            last_completed_iteration !=
                RestartDistributedPost::lastCheckpointIteration())
        {
            // PRESERVE A FINAL CHECKPOINT EVEN WHEN A SHORT VALIDATION JOB OR
            // AN EARLY CONVERGENCE STOP DOES NOT COINCIDE WITH THE INTERVAL.
            RestartIO::writeCheckpoint(
                s_,
                case_name_,
                last_completed_iteration);

            RestartDistributedPost::markCheckpoint(
                last_completed_iteration);
        }

        if (s_.mpi_rank == 0 && s_.cfg.iiter_total > 0)
        {
            std::cout
                << "Restart note: console iteration counters above are local "
                << "to this submitted segment; residual and solution files "
                << "use global continuation iterations.\n";
        }
    }
}
