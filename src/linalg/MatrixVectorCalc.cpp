// ================================
// CBS3D
//
// MATRIX-VECTOR PRODUCTS FOR THE COMPACT TETRAHEDRAL PRESSURE OPERATOR.
//
// THE SCALAR OPERATION IS:
//
//     y = A x
//
// WHERE A IS ASSEMBLED FROM:
//
//     1. SIX OFF-DIAGONAL COEFFICIENTS STORED FOR EACH TETRAHEDRON;
//     2. ONE ASSEMBLED DIAGONAL COEFFICIENT STORED AT EACH MESH NODE.
//
// FOR ONE TETRAHEDRAL ELEMENT:
//
//     y_1^(e) = A_12 x_2 + A_13 x_3 + A_14 x_4
//
//     y_2^(e) = A_12 x_1 + A_23 x_3 + A_24 x_4
//
//     y_3^(e) = A_13 x_1 + A_23 x_2 + A_34 x_4
//
//     y_4^(e) = A_14 x_1 + A_24 x_2 + A_34 x_3
//
// AFTER ALL ELEMENT CONTRIBUTIONS ARE ASSEMBLED:
//
//     y_i = y_i + A_ii x_i
//
// PRESSURE IS ACTIVE ONLY IN FLUID ELEMENTS. PRESCRIBED-PRESSURE ROWS ARE
// REPLACED BY IDENTITY ROWS SO THAT:
//
//     y_i = x_i
//
// ON EVERY FIXED-PRESSURE NODE.
// ================================

#include "cbs/linalg/MatrixVectorCalc.hpp"

#include <stdexcept>
#include <string>

namespace cbs
{
    namespace
    {
        // CHECKS THE ELEMENT DIMENSIONS REQUIRED BY THE COMPACT FOUR-NODE
        // TETRAHEDRAL PRESSURE OPERATOR.
        void validate_pressure_operator_dimensions(const CBSStateSI& s)
        {
            if (s.cfg.nep != 4 || s.cfg.gsdim != 6)
            {
                throw std::runtime_error(
                    "MatrixVectorCalc - pressureMultiply requires tetrahedral nep=4 and gsdim=6");
            }
        }


        // REPLACES EVERY PRESCRIBED-PRESSURE ROW BY AN IDENTITY ROW:
        //
        //     y_i = x_i
        //
        // THE FIXED-NODE LIST IS USED DIRECTLY, AVOIDING A SEARCH THROUGH ALL
        // MESH NODES DURING EVERY PRESSURE CG MATRIX-VECTOR PRODUCT.
        void enforce_fixed_pressure_rows(
            const CBSStateSI& s,
            const Array1D<Real>& x,
            Array1D<Real>& y)
        {
            // FIXED pressure/reference ROWS ARE IDENTITY ROWS.
            //
            // THE OLD IMPLEMENTATION SCANNED EVERY NODE AND, FOR EACH NODE,
            // SEARCHED THE WHOLE bc_list.  ON LARGE CHT MESHES THIS MADE EVERY
            // PRESSURE MATVEC PERFORM O(npoin * bc_fixed) UNNECESSARY WORK.
            // THE FIXED PRESSURE LIST IS ALREADY AVAILABLE, SO APPLY ONLY THOSE
            // ROWS DIRECTLY.
            for (Int i = 1; i <= s.cfg.bc_fixed; ++i)
            {
                const Int ip = s.bc_list(i);

                if (ip < 1 || ip > s.cfg.npoin)
                {
                    throw std::runtime_error(
                        "MatrixVectorCalc::pressureMultiply - fixed pressure node out of range");
                }

                y(ip) = x(ip);
            }
        }
    }


    // ================================
    // CALCULATES THE SCALAR PRESSURE MATRIX-VECTOR PRODUCT:
    //
    //     y = A x
    //
    // THE OPERATION IS PERFORMED IN THREE STAGES:
    //
    //     1. ADD ELEMENT OFF-DIAGONAL CONTRIBUTIONS.
    //     2. ADD THE ASSEMBLED NODAL DIAGONAL CONTRIBUTION.
    //     3. IMPOSE PRESCRIBED-PRESSURE IDENTITY ROWS.
    //
    // THE COMPACT OFF-DIAGONAL ORDERING IS:
    //
    //     1 -> (1,2)
    //     2 -> (1,3)
    //     3 -> (1,4)
    //     4 -> (2,3)
    //     5 -> (2,4)
    //     6 -> (3,4)
    //
    // ELEMENTS ARE PROCESSED COLOUR BY COLOUR. WITHIN ONE COLOUR, NO TWO
    // TETRAHEDRA SHARE A NODE, SO THE NODAL SCATTER IS RACE-FREE UNDER OpenMP.
    //
    // INPUTS:
    //     x          INPUT PRESSURE VECTOR
    //     GSTIF      ELEMENT OFF-DIAGONAL PRESSURE COEFFICIENTS
    //     PDIAG      ASSEMBLED PRESSURE DIAGONAL
    //     intma      tetrahedral connectivity
    //     mat_elem   MATERIAL NUMBER
    //
    // OUTPUT:
    //     y          PRESSURE MATRIX-VECTOR PRODUCT
    // ================================
    void MatrixVectorCalc::pressureMultiply(
        const CBSStateSI& s,
        const Array1D<Real>& x,
        Array1D<Real>& y)
    {
        validate_pressure_operator_dimensions(s);

        y.fill(0.0);

        // ---------------------------------------------------------------------
        // ELEMENT OFF-DIAGONAL ACTION FOR THE PRESSURE POISSON OPERATOR.
        //
        // IMPORTANT CHT RULE:
        //     Pressure/momentum EXIST ONLY IN THE FLUID DOMAIN.
        //
        // THE CHT MESH CONTAINS MANY SOLID TETRAHEDRA.  EVEN IF THEIR PRESSURE
        // STIFFNESS ENTRIES ARE ZEROED ELSEWHERE, LOOPING OVER SOLID ELEMENTS IN
        // EVERY CG MATVEC IS A MAJOR WASTE.  THE PRESSURE OPERATOR MUST THEREFORE
        // SKIP mat_elem != 0 DIRECTLY INSIDE THE HOT MATVEC LOOP.
        //
        // COMPACT PAIR ORDERING INHERITED FROM LEGACY multi4nPdiag FOR ndim=3:
        //   1 : (1,2)
        //   2 : (1,3)
        //   3 : (1,4)
        //   4 : (2,3)
        //   5 : (2,4)
        //   6 : (3,4)
        // ---------------------------------------------------------------------
        for (Int c = 0; c < s.ncolor; ++c)
        {
            const Int beg = s.color_ptr[static_cast<std::size_t>(c)];
            const Int end = s.color_ptr[static_cast<std::size_t>(c) + 1];

#pragma omp parallel for schedule(static)
            for (Int k = beg; k < end; ++k)
            {
                const Int ie = s.color_elem[static_cast<std::size_t>(k)];

                if (s.mat_elem(ie) != 0)
                {
                    continue;
                }

                const Int i1 = s.intma(1, ie);
                const Int i2 = s.intma(2, ie);
                const Int i3 = s.intma(3, ie);
                const Int i4 = s.intma(4, ie);

                const Real x1 = x(i1);
                const Real x2 = x(i2);
                const Real x3 = x(i3);
                const Real x4 = x(i4);

                const Int base = (ie - 1) * s.cfg.gsdim;

                const Real a12 = s.gstif(base + 1);
                const Real a13 = s.gstif(base + 2);
                const Real a14 = s.gstif(base + 3);
                const Real a23 = s.gstif(base + 4);
                const Real a24 = s.gstif(base + 5);
                const Real a34 = s.gstif(base + 6);

                // RACE-FREE: WITHIN A COLOR NO TWO ELEMENTS SHARE A NODE.
                y(i1) += a12 * x2 + a13 * x3 + a14 * x4;
                y(i2) += a12 * x1 + a23 * x3 + a24 * x4;
                y(i3) += a13 * x1 + a23 * x2 + a34 * x4;
                y(i4) += a14 * x1 + a24 * x2 + a34 * x3;
            }
        }

        // DIAGONAL ACTION IS ASSEMBLED NODALLY IN PDIAG.  SOLID-ONLY NODES HAVE
        // PDIAG = 0 IN THE CORRECTED CHT preprocessing/time-step PATH, SO THIS
        // LOOP IS SAFE OVER ALL NODES.
#pragma omp parallel for schedule(static)
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            y(ip) += s.pdiag(ip) * x(ip);
        }

        enforce_fixed_pressure_rows(s, x, y);
    }


}
