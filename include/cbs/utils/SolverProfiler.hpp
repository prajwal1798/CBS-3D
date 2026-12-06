#pragma once

// ================================
// CBS3D
//
// PER-ITERATION WALL-CLOCK PROFILER FOR THE MAIN SOLVER STAGES.
//
// THE PROFILER MEASURES THE ELAPSED TIME OF SELECTED PARTS OF ONE SOLVER
// ITERATION:
//
//     TIME-STEP CALCULATION
//     LEFT-HAND-SIDE DIAGONAL CONSTRUCTION
//     CBS STEPS 1 TO 4
//     OPTIONAL SPALART-ALLMARAS TURBULENCE STEP
//     CONVERGENCE EVALUATION
//     POST-PROCESSING AND SOLUTION OUTPUT
//
// A TIMED SCOPE IS CREATED IN THE SOLVER AS:
//
//     AUTO TIMER = profiler.time(section);
//
// THE TIMER RECORDS THE STARTING WALL-CLOCK TIME WHEN IT IS CREATED. WHEN THE
// PROGRAM LEAVES THE SURROUNDING SCOPE, ITS DESTRUCTOR CALCULATES:
//
//     ELAPSED TIME = FINISH TIME - START TIME
//
// AND ADDS THE RESULT TO THE SELECTED SECTION.
// ================================

#include "cbs/core/Types.hpp"

#include <array>
#include <chrono>
#include <iosfwd>
#include <string_view>

namespace cbs
{
    class SolverProfiler
    {
    public:
        // TIMED SECTIONS LISTED IN THE SAME GENERAL ORDER AS ONE SOLVER
        // ITERATION. COUNT IS USED ONLY TO DETERMINE THE ARRAY SIZE.
        enum class Section : std::size_t
        {
            TimeStepCompute = 0,
            LhsDiagonal,
            Step1Momentum,
            Step2TimeStepCorrection,
            Step2PressureRhs,
            Step2PressureSolve,
            Step3VelocityCorrection,
            StepSpalartAllmaras,
            Step4Energy,
            VelocityMagnitude,
            Convergence,
            PostOutput,
            Count
        };


        // RECORDS THE WALL-CLOCK TIME SPENT INSIDE ONE C++ SCOPE.
        class ScopedTimer
        {
        public:
            ScopedTimer(
                SolverProfiler& profiler,
                Section section) noexcept;

            ScopedTimer(const ScopedTimer&) = delete;
            ScopedTimer& operator=(const ScopedTimer&) = delete;

            ScopedTimer(ScopedTimer&& other) noexcept;
            ScopedTimer& operator=(ScopedTimer&& other) = delete;

            ~ScopedTimer();

        private:
            SolverProfiler* profiler_;
            Section section_;
            std::chrono::steady_clock::time_point start_;
            bool active_;
        };


        SolverProfiler();

        void resetIteration();

        ScopedTimer time(Section section) noexcept;

        void addElapsed(
            Section section,
            double seconds) noexcept;

        void setCgIterations(Int iterations) noexcept;
        void setCgInitialResidual(Real value) noexcept;
        void setCgFinalResidual(Real value) noexcept;
        void setCgRelativeResidual(Real value) noexcept;

        void printIteration(
            std::ostream& os,
            Int iteration,
            Int print_every) const;

        double totalMeasuredSeconds() const noexcept;

        static std::string_view sectionName(Section section) noexcept;

    private:
        static constexpr std::size_t nsection_ =
            static_cast<std::size_t>(Section::Count);

        std::array<double, nsection_> seconds_;
        std::array<Int, nsection_> calls_;

        Int cg_iterations_;
        Real cg_initial_residual_;
        Real cg_final_residual_;
        Real cg_relative_residual_;
    };
}
