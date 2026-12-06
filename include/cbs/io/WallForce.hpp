// ================================
// CBS3D
//
// FILE      : WallForce.hpp
// PURPOSE   : FORCE EXERTED BY THE FLUID ON A SET OF BOUNDARY FACES (FOR
//             EXAMPLE A CYLINDER), WRITTEN AS A TIME HISTORY.
//
//             F = SUM OVER FACES f OF  rho_e [ p n_f - nu_e (grad u + grad u^T) n_f ] A_f
//
//             n_f     UNIT NORMAL OF FACE f POINTING OUT OF THE FLUID (INTO THE BODY)
//             A_f     AREA OF FACE f
//             p       NODAL KINEMATIC PRESSURE (p/rho), AVERAGED OVER THE FACE
//             grad u  VELOCITY GRADIENT OF THE PARENT TETRAHEDRON (CONSTANT FOR P1)
//             nu_e    KINEMATIC VISCOSITY OF THE PARENT ELEMENT, THE SAME VALUE
//                     THE MOMENTUM EQUATION USES (1/Re, mu/rho OR mu_eff/rho)
//             rho_e   DENSITY OF THE PARENT ELEMENT (1 IN NON-DIMENSIONAL RUNS)
//
// SWITCHES  : CBS3D_FORCE_BC     BOUNDARY CODE OF THE FACES (E.G. 530); ON WHEN SET
//             CBS3D_FORCE_BOX    OPTIONAL "x0 x1 y0 y1 z0 z1": ONLY FACES WHOSE
//                                CENTROID LIES IN THE BOX (E.G. THE CYLINDER ONLY,
//                                NOT THE CHANNEL WALLS WITH THE SAME CODE)
//             CBS3D_FORCE_EVERY  WRITE EVERY N ITERATIONS (DEFAULT 1)
//
// OUTPUT    : output/<case>/<case>_forces.csv
//             iteration,time,Fx,Fy,Fz,Fpx,Fpy,Fpz,area
//             (Fp = PRESSURE PART; F - Fp = VISCOUS PART; area = TOTAL FACE AREA)
// ================================

#ifndef CBS3D_IO_WALL_FORCE_HPP
#define CBS3D_IO_WALL_FORCE_HPP

#include "cbs/core/CBSStateSI.hpp"

#include <string>

namespace cbs
{
    class WallForce
    {
    public:
        // READS THE SWITCHES, SELECTS THE FACES, OPENS THE CSV (RANK 0)
        static void initialise(CBSStateSI& s, const std::string& case_name);

        // INTEGRATES AND WRITES ONE ROW WHEN THE ITERATION IS DUE
        static void sample(const CBSStateSI& s, Int iteration);
    };
}

#endif
