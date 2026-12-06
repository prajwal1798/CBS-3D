#pragma once

// ================================
// CBS3D
//
// MATRIX-VECTOR PRODUCTS FOR THE COMPACT TETRAHEDRAL PRESSURE OPERATOR.
//
// THE PRESSURE MATRIX IS NOT STORED AS A GLOBAL DENSE OR CSR MATRIX. INSTEAD,
// ITS COEFFICIENTS ARE KEPT IN THE ORIGINAL FINITE-ELEMENT FORM:
//
//     pdiag(i)   ASSEMBLED DIAGONAL COEFFICIENT A_ii
//
//     gstif(6(e-1)+1) = A_12^(e)
//     gstif(6(e-1)+2) = A_13^(e)
//     gstif(6(e-1)+3) = A_14^(e)
//     gstif(6(e-1)+4) = A_23^(e)
//     gstif(6(e-1)+5) = A_24^(e)
//     gstif(6(e-1)+6) = A_34^(e)
//
// FOR ONE FOUR-NODE TETRAHEDRON:
//
//           [ A11  A12  A13  A14 ]
//     A_e = [ A12  A22  A23  A24 ]
//           [ A13  A23  A33  A34 ]
//           [ A14  A24  A34  A44 ]
//
// THE OFF-DIAGONAL TERMS ARE APPLIED ELEMENT BY ELEMENT. THE ASSEMBLED NODAL
// DIAGONAL IS APPLIED AFTERWARDS THROUGH PDIAG.
//
// PRESSURE EXISTS ONLY IN THE FLUID DOMAIN:
//
//     mat_elem(e) = 0
//
// PRESCRIBED-PRESSURE ROWS ARE TREATED AS IDENTITY EQUATIONS:
//
//     y_i = x_i
//
// THIS MATRIX-FREE FORM IS USED BY THE NATIVE PRESSURE CG SOLVER.
// ================================

#include "cbs/core/CBSStateSI.hpp"

namespace cbs
{
    class MatrixVectorCalc
    {
    public:
        // CALCULATES:
        //
        //     y = A x
        //
        // FOR A SCALAR PRESSURE VECTOR.
        static void pressureMultiply(
            const CBSStateSI& s,
            const Array1D<Real>& x,
            Array1D<Real>& y);

    };
}
