// ================================
// CBS3D
//
// STEP OPERATORS WITH THE OPTIONAL WALL-MODEL CORRECTIONS APPLIED IN THE
// REQUIRED ORDER. WITH CBS3D_SA_WALL_TREATMENT AND CBS3D_CHT_WALL_TREATMENT
// UNSET (THE DEFAULT, WALL-RESOLVED MESHES) EVERY CORRECTION IS A NO-OP AND
// EACH FUNCTION REDUCES TO THE PLAIN ASSEMBLY OR BOUNDARY CALL IT WRAPS.
//
//   PURE-FLUID WALL MODEL : turbulence::WallModelCoupling   (SPALDING)
//   CONJUGATE WALL MODEL  : turbulence::CHTWallModelCoupling (Spalding/Kader)
// ================================

#ifndef CBS3D_TURBULENCE_WALL_MODEL_HOOKS_HPP
#define CBS3D_TURBULENCE_WALL_MODEL_HOOKS_HPP

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class WallModelHooks
    {
    public:
        // STEP 1 MOMENTUM RESIDUAL, THEN THE WALL-MODEL SHEAR-STRESS FLUX.
        static void assembleStep1Rhs(CBSStateSI& s);

        // STEP 4 ENERGY RESIDUAL. THE CHT WALL MODEL FIRST INSTALLS AN
        // ISOTROPIC UPPER BOUND OF THE WALL-NORMAL CONDUCTIVITY (EXPLICIT
        // STABILITY), THEN REPLACES IT BY THE WALL-NORMAL KADER TENSOR.
        static void assembleStep4Rhs(CBSStateSI& s);

        // VELOCITY BOUNDARY CONDITIONS. WALL-MODEL NODES KEEP THEIR TANGENTIAL
        // VELOCITY; ONLY THE WALL-NORMAL COMPONENT IS SET TO ZERO.
        static void applyOwnedVelocityConstraints(CBSStateSI& s);
        static void applyVelocity(CBSStateSI& s);
        static void applyOutletBackflowControl(CBSStateSI& s);
    };
}

#endif
