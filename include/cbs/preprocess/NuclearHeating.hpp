#pragma once

// ================================
// CBS3D
//
// DEPTH-DEPENDENT VOLUMETRIC HEAT SOURCE (NUCLEAR HEATING IN A BLANKET).
//
// NEUTRON AND GAMMA HEATING IN A FUSION BLANKET IS LARGEST JUST BEHIND THE
// FIRST WALL AND DECAYS ROUGHLY EXPONENTIALLY WITH DEPTH. FOR EVERY MATERIAL
// m LISTED IN THE OPTIONAL .par BLOCK THE ELEMENT SOURCE IS
//
//     Q_e = A_m exp(-d_e / lambda_m)                        [W/m^3]
//
//     d_e = max(0, (x_c,e - x_0) . n)                       [m]
//
// OR, FOR A TABULATED PROFILE, THE LINEAR INTERPOLATION OF (d_k, Q_k) AT
// d_e (E.G. THE PUBLISHED WCLL RADIAL FITS SAMPLED BY
// tools/wcll_nuclear_table.py).
//
// WHERE x_c,e IS THE ELEMENT CENTROID, x_0 ANY POINT ON THE FIRST-WALL PLANE
// AND n THE UNIT NORMAL FROM THAT PLANE INTO THE BLANKET. THE VALUE IS STORED
// IN Qvol_e ONCE, BEFORE THE TIME LOOP, SO THE Step-4 ASSEMBLY AND ITS COST
// ARE UNCHANGED.
//
// ELEMENT SIZES IN THE BLANKET MESHES ARE 0.75-12.5 MM AND LAMBDA IS ABOUT
// 150 MM, SO ONE CENTROID VALUE PER P1 ELEMENT IS ACCURATE TO A FRACTION OF A
// PERCENT WHERE THE HEATING IS STRONGEST.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class NuclearHeating
    {
    public:
        // FILL Qvol_e FROM THE PROFILES (CALLED AFTER THE .matprop IS READ).
        // REJECTS A PROFILE ON A MATERIAL THAT ALSO HAS A CONSTANT QVOL OR,
        // FOR SOLIDS, A NON-ZERO .par source_solid.
        static void applyProfiles(CBSStateSI& s);

        // PRINT THE TOTAL HEAT INPUT OF THE WHOLE (ALL-RANK) DOMAIN:
        // VOLUMETRIC SOURCE PER MATERIAL AND PRESCRIBED BC 532 FLUX.
        // NEEDS detJ AND face_norm, i.e. CALL AFTER SHAPE DERIVATIVES AND
        // BOUNDARY NORMALS. COLLECTIVE IN MPI RUNS.
        static void reportHeatInput(const CBSStateSI& s);

        // Q = A exp(-d / LAMBDA), OR THE LINEARLY INTERPOLATED TABLE AT d,
        // AT POINT x FOR ONE PROFILE.
        static Real profileValue(
            const RunConfig& cfg,
            const NuclearHeatingProfile& profile,
            Real x,
            Real y,
            Real z);
    };
}
