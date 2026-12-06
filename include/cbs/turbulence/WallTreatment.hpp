#pragma once

// ================================
// CBS3D
//
// ALGEBRAIC FOUNDATION FOR WALL-MODELLED MOMENTUM BOUNDARY CONDITIONS.
//
// THIS MODULE DELIBERATELY HAS NO MESH, MPI OR CBS-STAGE DEPENDENCY. IT TURNS
// ONE OFF-WALL VELOCITY SAMPLE INTO A WALL SHEAR TRACTION. KEEPING THIS KERNEL
// INDEPENDENT LETS THE LAW-OF-THE-WALL MATHEMATICS BE VERIFIED BEFORE ANY
// EXISTING WALL BOUNDARY SEMANTICS ARE CHANGED.
// ================================

#include "cbs/core/Types.hpp"

#include <array>

namespace cbs
{
    namespace turbulence
    {
        struct WallTreatmentOptions
        {
            // SMOOTH-WALL SPALDING CONSTANTS.
            Real kappa = 0.41;
            Real log_intercept = 5.2;

            // SAFEGUARDED Newton/bisection CONVERGENCE CONTROLS FOR u+.
            Real root_relative_tolerance = 1.0e-13;
            Int root_max_iterations = 80;

            // BELOW THIS TANGENTIAL SPEED THE WALL SHEAR IS EXACTLY ZERO.
            Real tangential_speed_floor = 1.0e-14;
        };

        struct WallTreatmentResult
        {
            std::array<Real, 3> tangential_velocity = { 0.0, 0.0, 0.0 };
            std::array<Real, 3> unit_tangent = { 0.0, 0.0, 0.0 };

            // DYNAMIC TRACTION EXERTED BY THE WALL ON THE FLUID [Pa].
            // IT OPPOSES THE SAMPLED TANGENTIAL VELOCITY.
            std::array<Real, 3> wall_shear_on_fluid = { 0.0, 0.0, 0.0 };

            // wall_shear_on_fluid / rho [m^2/s^2]. THIS HAS THE SAME UNITS AS
            // nu * du/dn IN THE CURRENT KINEMATIC Step-1 DIFFUSION WEAK FORM.
            std::array<Real, 3> kinematic_wall_traction = { 0.0, 0.0, 0.0 };

            Real tangential_speed = 0.0;
            Real friction_velocity = 0.0;
            Real u_plus = 0.0;
            Real y_plus = 0.0;
            Real wall_shear_magnitude = 0.0;
            Int root_iterations = 0;
        };

        class WallTreatment
        {
        public:
            // QUARTIC-SUBTRACTION SPALDING SMOOTH-WALL RELATION:
            //
            // y+ = u+ + exp(-kappa B)
            //      [exp(kappa u+) - sum_{n=0}^4 (kappa u+)^n/n!].
            //
            // THE IMPLEMENTATION EVALUATES THE EXPONENTIAL REMAINDER WITH A
            // CANCELLATION-SAFE SERIES NEAR THE VISCOUS SUBLAYER.
            static Real spaldingYPlus(
                Real u_plus,
                const WallTreatmentOptions& options = WallTreatmentOptions());

            // REMOVES THE VELOCITY COMPONENT NORMAL TO THE SUPPLIED WALL NORMAL.
            static std::array<Real, 3> tangentialVelocity(
                const std::array<Real, 3>& velocity,
                const std::array<Real, 3>& wall_normal);

            // EVALUATES THE CONTINUOUS WALL LAW FROM ONE OFF-WALL SAMPLE.
            //
            // Re_y = |u_t| y / nu = u+ y+
            //
            // IS USED TO SOLVE A MONOTONE SCALAR EQUATION FOR u+. THE RETURNED
            // TRACTION IS PURELY TANGENTIAL AND DISSIPATIVE:
            //
            // wall_shear_on_fluid . u_t <= 0.
            static WallTreatmentResult evaluateSpalding(
                const std::array<Real, 3>& sample_velocity,
                const std::array<Real, 3>& wall_normal,
                Real wall_distance,
                Real density,
                Real molecular_nu,
                const WallTreatmentOptions& options = WallTreatmentOptions());
        };
    }
}
