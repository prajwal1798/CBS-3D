// ================================
// CBS3D
//
// PER-ITERATION WALL-CLOCK PROFILER FOR THE MAIN SOLVER STAGES.
// ================================

#include "cbs/utils/SolverProfiler.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <ostream>

namespace cbs
{
    // ================================
    // STARTS TIMING ONE SOLVER SECTION.
    // ================================
    SolverProfiler::ScopedTimer::ScopedTimer(
        SolverProfiler& profiler,
        const Section section) noexcept
        : profiler_(&profiler),
          section_(section),
          start_(std::chrono::steady_clock::now()),
          active_(true)
    {
    }


    // ================================
    // TRANSFERS OWNERSHIP OF AN ACTIVE TIMER.
    // ================================
    SolverProfiler::ScopedTimer::ScopedTimer(ScopedTimer&& other) noexcept
        : profiler_(other.profiler_),
          section_(other.section_),
          start_(other.start_),
          active_(other.active_)
    {
        other.profiler_ = nullptr;
        other.active_ = false;
    }


    // ================================
    // STOPS THE TIMER AND ADDS ITS ELAPSED WALL-CLOCK TIME TO THE SELECTED
    // PROFILER SECTION.
    // ================================
    SolverProfiler::ScopedTimer::~ScopedTimer()
    {
        if (!active_ || profiler_ == nullptr)
        {
            return;
        }

        const auto finish = std::chrono::steady_clock::now();
        const std::chrono::duration<double> elapsed = finish - start_;
        profiler_->addElapsed(section_, elapsed.count());
    }


    // ================================
    // CREATES A PROFILER WITH ALL PER-ITERATION VALUES SET TO ZERO.
    // ================================
    SolverProfiler::SolverProfiler()
        : seconds_{},
          calls_{},
          cg_iterations_(0),
          cg_initial_residual_(0.0),
          cg_final_residual_(0.0),
          cg_relative_residual_(0.0)
    {
        resetIteration();
    }


    // ================================
    // CLEARS ALL TIMING AND PRESSURE CG INFORMATION BEFORE THE NEXT ITERATION.
    // ================================
    void SolverProfiler::resetIteration()
    {
        seconds_.fill(0.0);
        calls_.fill(0);

        cg_iterations_ = 0;
        cg_initial_residual_ = 0.0;
        cg_final_residual_ = 0.0;
        cg_relative_residual_ = 0.0;
    }


    // ================================
    // CREATES ONE SCOPE TIMER FOR THE REQUESTED SOLVER SECTION.
    // ================================
    SolverProfiler::ScopedTimer SolverProfiler::time(const Section section) noexcept
    {
        return ScopedTimer(*this, section);
    }


    // ================================
    // ADDS ONE MEASURED DURATION TO A PROFILING SECTION.
    // ================================
    void SolverProfiler::addElapsed(
        const Section section,
        const double seconds) noexcept
    {
        const auto idx = static_cast<std::size_t>(section);

        if (idx >= nsection_)
        {
            return;
        }

        seconds_[idx] += seconds;
        ++calls_[idx];
    }


    void SolverProfiler::setCgIterations(const Int iterations) noexcept
    {
        cg_iterations_ = iterations;
    }


    void SolverProfiler::setCgInitialResidual(const Real value) noexcept
    {
        cg_initial_residual_ = value;
    }


    void SolverProfiler::setCgFinalResidual(const Real value) noexcept
    {
        cg_final_residual_ = value;
    }


    void SolverProfiler::setCgRelativeResidual(const Real value) noexcept
    {
        cg_relative_residual_ = value;
    }


    // ================================
    // RETURNS THE TOTAL MEASURED TIME FOR THE CURRENT SOLVER ITERATION.
    // ================================
    double SolverProfiler::totalMeasuredSeconds() const noexcept
    {
        double total = 0.0;

        for (const double value : seconds_)
        {
            total += value;
        }

        return total;
    }


    // ================================
    // RETURNS THE TERMINAL LABEL ASSOCIATED WITH ONE PROFILER SECTION.
    // ================================
    std::string_view SolverProfiler::sectionName(const Section section) noexcept
    {
        switch (section)
        {
        case Section::TimeStepCompute:
            return "TimeStep::computeTimeStep";
        case Section::LhsDiagonal:
            return "TimeStep::updateLhsDiagonal";
        case Section::Step1Momentum:
            return "Steps::step1 momentum";
        case Section::Step2TimeStepCorrection:
            return "Step2 pressure dt correction";
        case Section::Step2PressureRhs:
            return "Steps::step2 pressure RHS/CG";
        case Section::Step2PressureSolve:
            return "Steps::step2 pressure solve";
        case Section::Step3VelocityCorrection:
            return "Steps::step3 velocity correction";
        case Section::StepSpalartAllmaras:
            return "Steps::stepSpalartAllmaras";
        case Section::Step4Energy:
            return "Steps::step4 energy";
        case Section::VelocityMagnitude:
            return "Solver::updateVelocityMagnitude";
        case Section::Convergence:
            return "Convergence::evaluate";
        case Section::PostOutput:
            return "Post::writeSolution";
        case Section::Count:
            return "invalid";
        }

        return "unknown";
    }


    // ================================
    // PRINTS THE TIMING PROFILE AT THE REQUESTED ITERATION INTERVAL.
    // ================================
    void SolverProfiler::printIteration(
        std::ostream& os,
        const Int iteration,
        const Int print_every) const
    {
        if (print_every <= 0 || iteration <= 0 || (iteration % print_every) != 0)
        {
            return;
        }

        const double total = totalMeasuredSeconds();

        os << "\n[Profiler] iteration " << iteration
           << "  total_measured=" << std::fixed << std::setprecision(6)
           << total << " s\n";

        os << "  "
           << std::left << std::setw(36) << "section"
           << std::right << std::setw(14) << "seconds"
           << std::setw(12) << "percent"
           << std::setw(10) << "calls"
           << "\n";

        for (std::size_t i = 0; i < nsection_; ++i)
        {
            if (calls_[i] == 0)
            {
                continue;
            }

            const auto section = static_cast<Section>(i);
            const double pct = (total > 0.0) ? (100.0 * seconds_[i] / total) : 0.0;

            os << "  "
               << std::left << std::setw(36) << sectionName(section)
               << std::right << std::setw(14) << std::fixed << std::setprecision(6)
               << seconds_[i]
               << std::setw(11) << std::fixed << std::setprecision(2)
               << pct << "%"
               << std::setw(10) << calls_[i]
               << "\n";
        }

        if (cg_iterations_ > 0)
        {
            os << "  CG summary:"
               << " iterations=" << cg_iterations_
               << " initial_l2=" << std::scientific << std::setprecision(6)
               << cg_initial_residual_
               << " final_l2=" << cg_final_residual_
               << " relative=" << cg_relative_residual_
               << std::fixed << "\n";
        }

        os << std::flush;
    }
}
