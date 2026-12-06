#pragma once

// ================================
// CBS3D
//
// DISTRIBUTED ALGEBRAIC FLUX CORRECTION (AFC) FOR THE EXPLICIT Step-4
// TEMPERATURE UPDATE.
//
// THE HIGH-ORDER THERMAL RESIDUAL IS FIRST AUGMENTED BY A SYMMETRIC GRAPH-
// VISCOSITY OPERATOR THAT MAKES EVERY ELEMENTAL OFF-DIAGONAL TRANSPORT
// COEFFICIENT NON-NEGATIVE.  THE RESULTING LOW-ORDER UPDATE IS THEN CORRECTED
// BY LIMITED PAIRWISE ANTIDIFFUSIVE FLUXES USING A ZALESAK-STYLE NODAL LIMITER.
//
// THIS MODULE OPERATES ON THE ALREADY ASSEMBLED RANK-LOCAL HIGH-ORDER RESIDUAL
// IN rhs1.  IT PERFORMS ALL owner/ghost REDUCTIONS REQUIRED BY THE LIMITER AND
// RETURNS A GLOBALLY ASSEMBLED LIMITED RESIDUAL ON OWNER NODES.  GHOST rhs1
// ENTRIES ARE ZEROED SO THE ESTABLISHED OUTER REVERSE-ADD OPERATION IS A NO-OP
// FOR THE AFC PATH.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class TemperatureAFC
    {
    public:
        struct Diagnostics
        {
            long long elemental_edges = 0;
            long long limited_edges = 0;
            Real minimum_alpha = 1.0;
            Real minimum_low_order_temperature = 0.0;
            Real minimum_limited_temperature = 0.0;
            Real maximum_limited_temperature = 0.0;
            Real global_correction_balance = 0.0;
        };

        // ENVIRONMENT CONTROL:
        //
        //     CBS3D_TEMPERATURE_AFC=1
        //
        // OPTIONAL STRICT PHYSICAL LOWER BOUND:
        //
        //     CBS3D_AFC_MIN_TEMPERATURE=<Kelvin>
        //
        // OPTIONAL DIAGNOSTIC CADENCE, DEFAULT 1000 CALLS:
        //
        //     CBS3D_AFC_LOG_EVERY=<positive integer>
        static bool enabled();

        // CONVERTS THE RANK-LOCAL HIGH-ORDER RESIDUAL IN rhs1 INTO A
        // DISTRIBUTED AFC-LIMITED RESIDUAL.  THE CALLER MUST HAVE ALREADY
        // BROADCAST temperature1 AND THE CORRECTED VELOCITY TO GHOSTS.
        static Diagnostics limitDistributedResidual(CBSStateSI& s);
    };
}
