// ================================
// CBS3D
//
// STEP OPERATORS WITH THE OPTIONAL WALL-MODEL CORRECTIONS (SEE THE HEADER).
// ================================

#include "cbs/turbulence/WallModelHooks.hpp"

#include "cbs/assembly/EnergyAssembly.hpp"
#include "cbs/assembly/MomentumAssembly.hpp"
#include "cbs/boundary/Boundary.hpp"
#include "cbs/turbulence/CHTWallModelCoupling.hpp"
#include "cbs/turbulence/WallModelCoupling.hpp"

namespace cbs
{
    // ================================
    // STEP 1: MOMENTUM RESIDUAL
    // ================================
    void WallModelHooks::assembleStep1Rhs(CBSStateSI& s)
    {
        MomentumAssembly::assembleStep1Rhs(s);

        // THE TWO WALL MODES ARE INDEPENDENT; THE CHT MODULE REJECTS
        // SIMULTANEOUS ACTIVATION, SO A DOUBLE WALL LOAD CANNOT OCCUR.
        (void)turbulence::WallModelCoupling::replaceMomentumWallFlux(s);
        (void)turbulence::CHTWallModelCoupling::addMomentumWallFlux(s);
    }

    // ================================
    // STEP 4: ENERGY RESIDUAL
    // ================================
    void WallModelHooks::assembleStep4Rhs(CBSStateSI& s)
    {
        turbulence::CHTWallModelCoupling::prepareThermalStabilityConductivity(s);
        EnergyAssembly::assembleStep4Rhs(s);
        (void)turbulence::CHTWallModelCoupling::correctThermalWallDiffusion(s);
    }

    // ================================
    // VELOCITY BOUNDARY CONDITIONS
    // ================================
    void WallModelHooks::applyOwnedVelocityConstraints(CBSStateSI& s)
    {
        const auto captured_pure = turbulence::WallModelCoupling::captureVelocity(s, false);
        const auto captured_cht = turbulence::CHTWallModelCoupling::captureVelocity(s, false);

        Boundary::applyOwnedVelocityConstraints(s);

        turbulence::WallModelCoupling::restoreTangentialAndEnforceImpermeability(s, captured_pure);
        turbulence::CHTWallModelCoupling::restoreTangentialAndEnforceImpermeability(s, captured_cht);
    }

    void WallModelHooks::applyVelocity(CBSStateSI& s)
    {
        const auto captured_pure = turbulence::WallModelCoupling::captureVelocity(s, false);
        const auto captured_cht = turbulence::CHTWallModelCoupling::captureVelocity(s, false);

        Boundary::applyVelocity(s);

        turbulence::WallModelCoupling::restoreTangentialAndEnforceImpermeability(s, captured_pure);
        turbulence::CHTWallModelCoupling::restoreTangentialAndEnforceImpermeability(s, captured_cht);
    }

    void WallModelHooks::applyOutletBackflowControl(CBSStateSI& s)
    {
        Boundary::applyOutletBackflowControl(s);
        turbulence::WallModelCoupling::enforceImpermeability(s, false);
        turbulence::CHTWallModelCoupling::enforceImpermeability(s, false);
    }
}
