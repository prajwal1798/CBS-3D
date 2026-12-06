#pragma once

// ================================
// CBS3D
//
// BOUNDARY AND INITIAL-VALUE HANDLING FOR THE SPALART-ALLMARAS WORKING VARIABLE.
// PARTITION BOUNDARIES ARE NEVER TREATED AS TURBULENCE WALLS.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class TurbulenceBoundary
    {
    public:
        static void classifyNodes(CBSStateSI& s);

        // MAKES THE SA NODE CLASSIFICATION IDENTICAL ON EVERY RANK THAT HOLDS A
        // COPY OF A SHARED NODE.
        //
        // classifyNodes DERIVES THE FLAGS FROM THE LOCALLY VISIBLE ELEMENT AND
        // BOUNDARY-FACE LISTS.  A NODE LYING ON A PHYSICAL WALL WHOSE WALL FACE
        // IS OWNED BY A NEIGHBOURING RANK IS THEREFORE NOT MARKED AS A WALL NODE
        // HERE, SO THE SAME NODE WOULD BE A WALL NODE ON ONE RANK AND AN
        // ORDINARY FLUID NODE ON ANOTHER.  THE TWO RANKS WOULD THEN DISAGREE ON
        // WHETHER TO HOLD nu_tilde AT ZERO AND ON WHETHER TO FLOOR ITS WALL
        // DISTANCE, AND THE DISAGREEMENT WOULD ENTER THE HALO EXCHANGE EVERY
        // STEP.  THIS ROUTINE PERFORMS A LOGICAL-OR REDUCTION OF THE THREE FLAGS
        // OVER ALL COPIES OF EACH SHARED NODE.  IT IS A NO-OP IN SERIAL.
        static void synchroniseClassification(CBSStateSI& s);
        static void initialiseNuTilde(CBSStateSI& s);
        static void applyWallValues(CBSStateSI& s);
        static void applyInletValues(CBSStateSI& s);
    };
}
