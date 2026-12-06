#pragma once

// ================================
// CBS3D
//
// PRODUCTION COUPLING BETWEEN THE VERIFIED SPALDING WALL LAW AND THE CBS
// MOMENTUM EQUATION.  THE COUPLING IS OPT-IN THROUGH
//
//     CBS3D_SA_WALL_TREATMENT=1
//
// AND IS DELIBERATELY RESTRICTED TO PURE-FLUID SA CALCULATIONS UNTIL THE
// thermal/CHT WALL TREATMENT HAS BEEN DERIVED AND VERIFIED.
// ================================

#include "cbs/core/CBSStateSI.hpp"

#include <array>
#include <vector>

namespace cbs
{
    namespace turbulence
    {
        struct CapturedWallVelocity
        {
            std::vector<Int> nodes;
            std::vector<std::array<Real, 3>> values;
        };

        struct WallModelMomentumDiagnostics
        {
            long long local_faces = 0;
            Real local_area = 0.0;
            Real minimum_y_plus = 0.0;
            Real maximum_y_plus = 0.0;
            Real modeled_wall_work = 0.0;

            // KINEMATIC FORCE-LIKE INTEGRALS [m^4/s^2] FOR THE RESIDUAL FORM:
            //     integral_Gamma tau_w/rho dA.
            std::array<Real, 3> modeled_surface_load = {0.0, 0.0, 0.0};
            std::array<Real, 3> assembled_nodal_load = {0.0, 0.0, 0.0};
        };

        class WallModelCoupling
        {
        public:
            // TRUE ONLY WHEN THE PRODUCTION WALL TREATMENT WAS EXPLICITLY
            // REQUESTED.  A REQUESTED BUT INVALID CONFIGURATION THROWS RATHER
            // THAN SILENTLY FALLING BACK TO WALL-RESOLVED BEHAVIOUR.
            static bool enabled(const CBSStateSI& s);

            // CAPTURE THE UNCONSTRAINED VELOCITY PRODUCED BY STEP 1 OR STEP 3
            // BEFORE THE LEGACY NO-SLIP PACKAGE ZEROS WALL NODES.
            static CapturedWallVelocity captureVelocity(
                const CBSStateSI& s,
                bool owned_only);

            // RESTORE ONLY THE TANGENT-SPACE COMPONENT OF THE CAPTURED VELOCITY.
            // THE NORMAL-SPACE PROJECTOR IS CONSTRUCTED FROM THE SPAN OF ALL
            // INCIDENT MODELLED-WALL NORMALS, SO EDGES AND CORNERS ARE HANDLED
            // WITHOUT AVERAGING NORMALS.
            static void restoreTangentialAndEnforceImpermeability(
                CBSStateSI& s,
                const CapturedWallVelocity& captured);

            // RE-PROJECT THE CURRENT VELOCITY WITHOUT RESTORING A PREVIOUS VALUE.
            static void enforceImpermeability(
                CBSStateSI& s,
                bool owned_only);

            // REPLACE THE NATURAL VISCOUS BOUNDARY TERM ALREADY ASSEMBLED BY
            // MomentumAssembly ON MODELLED WALL FACES:
            //
            //   R <- R - INTEGRAL N (nu_eff grad(u).n) dA
            //          + INTEGRAL N (tau_w/rho) dA.
            //
            // THIS MUST BE CALLED BEFORE MPI GHOST-TO-OWNER RESIDUAL SUMMATION.
            static WallModelMomentumDiagnostics replaceMomentumWallFlux(
                CBSStateSI& s);

            // Test/audit QUERIES.  THEY TRIGGER THE SAME VALIDATED CACHE BUILD
            // USED BY PRODUCTION COUPLING.
            static long long globalWallFaceCount(const CBSStateSI& s);
            static bool isModelWallNode(const CBSStateSI& s, Int ip);
        };
    }
}
