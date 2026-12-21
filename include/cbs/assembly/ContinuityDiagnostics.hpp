#pragma once

// ================================
// CBS3D
// PHYSICAL CONTINUITY DIAGNOSTICS FOR THE CORRECTED P1 VELOCITY FIELD.
// NO CHANGE TO THE CBS OPERATORS OR TO THE SOLUTION.
// ALL FLUXES ARE VOLUMETRIC (m^3/s), FOR THE CONSTANT-DENSITY MODEL.
// ================================

#include "cbs/core/CBSStateSI.hpp"

#include <array>
#include <cmath>

namespace cbs::continuity
{
    // ADDITIVE METRICS: volume, signed divergence integral, L1 divergence
    // integral, squared L2 divergence integral, exterior inflow, exterior
    // outflow. Positive/negative splitting is by signed FACE INTEGRAL,
    // not pointwise; inflow and outflow on a single face can cancel.
    using Metrics = std::array<Real, 6>;

    inline Metrics evaluateLocal(const CBSStateSI& s)
    {
        Metrics m{};
        // RANK-LOCAL PRODUCTION MESHES CONTAIN OWNED TETRAHEDRA ONLY.
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (s.mat_elem(ie) != 0)
                continue;

            const Real volume = s.detJ(ie) / 6.0;
            Real divergence = 0.0;
            for (Int dim = 1; dim <= 3; ++dim)
            {
                // SUBTRACT A CONSTANT VELOCITY TO AVOID CANCELLATION
                // ERROR; SUM_a grad(N_a) = 0.
                const Real u0 = s.unkno(dim, s.intma(1, ie));
                for (Int a = 2; a <= 4; ++a)
                {
                    const Int index = (ie - 1) * 12 + (dim - 1) * 4 + a;
                    divergence += s.dNkdx(index) *
                        (s.unkno(dim, s.intma(a, ie)) - u0);
                }
            }
            m[0] += volume;
            m[1] += volume * divergence;
            m[2] += volume * std::abs(divergence);
            m[3] += volume * divergence * divergence;
        }

        // ACTUAL EXTERIOR BOUNDARY TRIANGLES, NOT PARTITION CUTS.
        // face_norm(1:3,ib) IS THE AREA-WEIGHTED OUTWARD NORMAL.
        // MATERIAL INTERFACES NOT IN iside ARE NOT COUNTED HERE.
        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int parent = s.iside(s.cfg.nsidpe, ib);
            if (s.mat_elem(parent) != 0)
                continue;

            Real flux = 0.0;
            for (Int a = 1; a <= 3; ++a)
            {
                const Int ip = s.iside(a, ib);
                for (Int dim = 1; dim <= 3; ++dim)
                    flux += s.unkno(dim, ip) * s.face_norm(dim, ib) / 3.0;
            }
            if (flux < 0.0)
                m[4] -= flux;
            else
                m[5] += flux;
        }
        return m;
    }
}
