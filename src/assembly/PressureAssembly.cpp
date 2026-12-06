// ================================
// CBS3D
//
// PRESSURE ASSEMBLY FOR THE SEMI-IMPLICIT CBS PRESSURE-CORRECTION STEP.
//
// THIS FILE PERFORMS TWO OPERATIONS:
//
//     1. CALCULATE THE ELEMENT PRESSURE STIFFNESS MATRIX.
//
//            H_ij^(e) = V_e grad(N_i) . grad(N_j)
//
//     2. ASSEMBLE THE STEP 2 PRESSURE RIGHT-HAND SIDE FROM THE WEAK DIVERGENCE
//        OF THE PREDICTED VELOCITY FIELD.
//
// PRESSURE IS ACTIVE ONLY IN FLUID ELEMENTS, IDENTIFIED BY:
//
//     mat_elem(e) = 0
// ================================

#include "cbs/assembly/PressureAssembly.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace cbs
{
    namespace
    {
        // RETURNS THE ONE-DIMENSIONAL STORAGE POSITION OF
        //
        //     dN_local_node / dx_dim
        //
        // FOR ELEMENT ie.
        Int dNkdx_index(
            const CBSStateSI& s,
            Int ie,
            Int dim,
            Int local_node)
        {
            return (ie - 1) * s.cfg.ndim * s.cfg.nep
                + (dim - 1) * s.cfg.nep
                + local_node;
        }


        // RETURNS THE COMPACT STORAGE POSITION OF A LOCAL TETRAHEDRAL NODE.
        Int element_node_index(
            const CBSStateSI& s,
            Int ie,
            Int local_node)
        {
            return (ie - 1) * s.cfg.nep + local_node;
        }


        // RETURNS THE COMPACT STORAGE POSITION OF ONE OFF-DIAGONAL
        // TETRAHEDRAL NODE PAIR.
        Int offdiag_index(
            const CBSStateSI& s,
            Int ie,
            Int pair_id)
        {
            return (ie - 1) * s.cfg.gsdim + pair_id;
        }


        // PRESSURE IS ASSEMBLED ONLY ON FLUID ELEMENTS.


        // CHECKS THE FIXED DIMENSIONS REQUIRED BY THE CBS3D P1 TETRAHEDRAL
        // PRESSURE FORMULATION.
        void validate_pressure_dimensions(const CBSStateSI& s)
        {
            if (s.cfg.ndim != 3 ||
                s.cfg.nep != 4 ||
                s.cfg.gsdim != 6 ||
                s.cfg.gdim != 13)
            {
                throw std::runtime_error(
                    "PressureAssembly - CBS3D pressure assembly requires ndim=3, nep=4, gsdim=6, gdim=13");
            }
        }


        // CALCULATES
        //
        //     grad(N_a) . grad(N_b)
        //
        // FOR ONE LINEAR TETRAHEDRAL ELEMENT.
        Real grad_dot(
            const CBSStateSI& s,
            Int ie,
            Int a,
            Int b)
        {
            return
                s.dNkdx(dNkdx_index(s, ie, 1, a)) * s.dNkdx(dNkdx_index(s, ie, 1, b)) +
                s.dNkdx(dNkdx_index(s, ie, 2, a)) * s.dNkdx(dNkdx_index(s, ie, 2, b)) +
                s.dNkdx(dNkdx_index(s, ie, 3, a)) * s.dNkdx(dNkdx_index(s, ie, 3, b));
        }
    }


    // ================================
    // CALCULATES THE COMPACT PRESSURE-STIFFNESS MATRIX FOR EVERY FLUID
    // TETRAHEDRON.
    //
    // GOVERNING ELEMENT EXPRESSION:
    //
    //     H_ab^(e) = integral(V_e) grad(N_a) . grad(N_b) dV
    //
    // FOR A P1 TETRAHEDRON, grad(N_a) IS CONSTANT. THEREFORE:
    //
    //     H_ab^(e) = V_e grad(N_a) . grad(N_b)
    //
    // THE TETRAHEDRAL VOLUME IS:
    //
    //     V_e = det(J_e) / 6
    //
    // INPUTS:
    //     detJ(e)       tetrahedral Jacobian determinant
    //     dNkdx         CARTESIAN SHAPE-FUNCTION DERIVATIVES
    //     mat_elem(e)   MATERIAL NUMBER
    //
    // OUTPUTS:
    //     pdiagE        FOUR ELEMENT DIAGONAL ENTRIES
    //     gstifE        SIX ELEMENT OFF-DIAGONAL ENTRIES
    // ================================
    void PressureAssembly::buildElementPressureTerms(CBSStateSI& s)
    {
        validate_pressure_dimensions(s);

        s.pdiagE.fill(0.0);
        s.gstifE.fill(0.0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }

            if (s.detJ(ie) <= 0.0 || !std::isfinite(s.detJ(ie)))
            {
                throw std::runtime_error(
                    "PressureAssembly::buildElementPressureTerms - invalid detJ at element "
                    + std::to_string(ie));
            }

            const Real volume = s.detJ(ie) / 6.0;

            for (Int a = 1; a <= s.cfg.nep; ++a)
            {
                s.pdiagE(element_node_index(s, ie, a)) =
                    volume * grad_dot(s, ie, a, a);
            }

            // COMPACT UPPER-TRIANGULAR ORDERING:
            //
            //     (1,2), (1,3), (1,4), (2,3), (2,4), (3,4)
            //
            // THIS ORDERING MUST REMAIN CONSISTENT WITH THE PRESSURE
            // MATRIX-VECTOR MULTIPLICATION.
            s.gstifE(offdiag_index(s, ie, 1)) = volume * grad_dot(s, ie, 1, 2);
            s.gstifE(offdiag_index(s, ie, 2)) = volume * grad_dot(s, ie, 1, 3);
            s.gstifE(offdiag_index(s, ie, 3)) = volume * grad_dot(s, ie, 1, 4);
            s.gstifE(offdiag_index(s, ie, 4)) = volume * grad_dot(s, ie, 2, 3);
            s.gstifE(offdiag_index(s, ie, 5)) = volume * grad_dot(s, ie, 2, 4);
            s.gstifE(offdiag_index(s, ie, 6)) = volume * grad_dot(s, ie, 3, 4);
        }
    }


    // ================================
    // INITIALISES THE GLOBAL PRESSURE ARRAYS.
    //
    // THE FINAL ACTIVE PRESSURE OPERATOR IS NOT ASSEMBLED HERE. THE ELEMENT
    // COEFFICIENTS pdiagE AND gstifE ARE MULTIPLIED BY THE LOCAL CBS TIME STEP
    // INSIDE TimeStep::updateLhsDiagonal().
    //
    // NO CSR OR BANDED MATRIX IS CONSTRUCTED IN THE MATRIX-FREE PRESSURE PATH.
    // ================================
    void PressureAssembly::buildGlobalPressureTerms(CBSStateSI& s)
    {
        s.pdiag.fill(0.0);
        s.gstif.fill(0.0);
    }


    // ================================
    // ASSEMBLES THE PRESSURE RIGHT-HAND SIDE FOR CBS STEP 2.
    //
    // THE VOLUME CONTRIBUTION REPRESENTS THE WEAK DIVERGENCE OF THE PREDICTED
    // VELOCITY:
    //
    //     b_a^(e) = integral(V_e) grad(N_a) . u* dV
    //
    // USING THE P1 TETRAHEDRAL NODAL QUADRATURE EMPLOYED BY THE LEGACY METHOD:
    //
    //     integral(V_e) u* dV
    //         APPROXIMATELY (V_e / 4) sum_b u_b*
    //
    // GIVING:
    //
    //     b_a^(e) =
    //         grad(N_a) . [(V_e / 4) sum_b u_b*]
    //
    // BOUNDARY-FACE TERMS USE THE PREVIOUS VELOCITY AND THE AREA-WEIGHTED
    // OUTWARD NORMAL. FOR A TRIANGULAR P1 FACE, fcon[2] = 1/12 IS THE
    // CONSISTENT INTEGRATION FACTOR.
    //
    // IMPORTANT TIME-STEP CONVENTION:
    //
    //     RHS      = RAW WEAK DIVERGENCE
    //     OPERATOR = dt_e K
    //     STEP 3   = u* - dt_e M_L^(-1) G delta_p
    //
    // THEREFORE THE RHS MUST NOT BE DIVIDED BY DTREAL IN THIS ROUTINE.
    //
    // INPUTS:
    //     UNKNO    PREDICTED VELOCITY
    //     unkn1    PREVIOUS VELOCITY USED BY BOUNDARY-FACE TERMS
    //     dNkdx    SHAPE-FUNCTION GRADIENTS
    //     ANNXF    AREA-WEIGHTED BOUNDARY NORMALS
    //
    // OUTPUT:
    //     rhs1     ASSEMBLED NODAL PRESSURE RHS
    // ================================
    void PressureAssembly::assembleStep2Rhs(CBSStateSI& s)
    {
        validate_pressure_dimensions(s);

        if (s.cfg.dtreal <= 0.0 || !std::isfinite(s.cfg.dtreal))
        {
            throw std::runtime_error(
                "PressureAssembly::assembleStep2Rhs - dtreal must be positive before Step 2 RHS assembly");
        }

        s.rhs1.fill(0.0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (!is_fluid_element(s, ie))
            {
                continue;
            }

            if (s.detJ(ie) <= 0.0 || !std::isfinite(s.detJ(ie)))
            {
                throw std::runtime_error(
                    "PressureAssembly::assembleStep2Rhs - invalid detJ at element "
                    + std::to_string(ie));
            }

            const Real vol4 = s.detJ(ie) * s.cfg.fcon[1];

            Real u_sum[4] = { 0.0, 0.0, 0.0, 0.0 };

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);

                u_sum[1] += s.unkno(1, ip);
                u_sum[2] += s.unkno(2, ip);
                u_sum[3] += s.unkno(3, ip);
            }

            u_sum[1] *= vol4;
            u_sum[2] *= vol4;
            u_sum[3] *= vol4;

            Real lrhs[5] = { 0.0, 0.0, 0.0, 0.0, 0.0 };

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                lrhs[in] =
                    s.dNkdx(dNkdx_index(s, ie, 1, in)) * u_sum[1] +
                    s.dNkdx(dNkdx_index(s, ie, 2, in)) * u_sum[2] +
                    s.dNkdx(dNkdx_index(s, ie, 3, in)) * u_sum[3];
            }

            // ADD THE BOUNDARY-FACE CONTRIBUTION ON MARKED ELEMENT FACES.
            for (Int is = 1; is <= s.cfg.nsid; ++is)
            {
                if (s.fedge(is, ie) != 1)
                {
                    continue;
                }

                Real face_u_sum[4] = { 0.0, 0.0, 0.0, 0.0 };

                for (Int i = 1; i <= s.cfg.nsidp; ++i)
                {
                    const Int local_node = s.ippn1(is, i);
                    const Int ip = s.intma(local_node, ie);

                    face_u_sum[1] += s.unkn1(1, ip);
                    face_u_sum[2] += s.unkn1(2, ip);
                    face_u_sum[3] += s.unkn1(3, ip);
                }

                for (Int idim = 1; idim <= s.cfg.ndim; ++idim)
                {
                    const Real normal_factor =
                        s.annxf(idim, is, ie) * s.cfg.fcon[2];

                    for (Int i = 1; i <= s.cfg.nsidp; ++i)
                    {
                        const Int local_node = s.ippn1(is, i);
                        const Int ip = s.intma(local_node, ie);

                        const Real node_u_old = s.unkn1(idim, ip);

                        lrhs[local_node] -=
                            (face_u_sum[idim] + node_u_old) * normal_factor;
                    }
                }
            }

            // ASSEMBLE THE LOCAL TETRAHEDRAL CONTRIBUTION INTO THE GLOBAL
            // NODAL PRESSURE RHS.
            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);
                s.rhs1(ip) += lrhs[in];
            }
        }
    }


}
