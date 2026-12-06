#pragma once

// ================================
// CBS3D
//
// COMPRESSED SPARSE ROW STORAGE FOR A REAL RECTANGULAR MATRIX.
//
// A SPARSE MATRIX A WITH NROWS ROWS AND NCOLS COLUMNS IS REPRESENTED BY:
//
//     row_ptr[i-1] <= k < row_ptr[i]
//
// FOR ALL STORED COEFFICIENTS IN MATRIX ROW I. THE CORRESPONDING COLUMN AND
// VALUE ARE:
//
//     j      = col_ind[k]
//     A(i,j) = values[k]
//
// INDEXING CONVENTIONS:
//
//     MATRIX ROWS AND COLUMNS     ONE-BASED
//     Array1D VECTORS             ONE-BASED
//     std::vector STORAGE INDEX   ZERO-BASED
//
// THEREFORE row_ptr HAS NROWS + 1 ENTRIES:
//
//     row_ptr[0]       = 0
//     row_ptr[nrows]   = NUMBER OF STORED COEFFICIENTS
//
// TRIPLET CONSTRUCTION ACCEPTS ENTRIES:
//
//     (row[k], column[k], value[k])
//
// THE ENTRIES ARE SORTED BY ROW AND THEN COLUMN. REPEATED COORDINATES ARE
// COMBINED BY ADDITION:
//
//     A(i,j) = sum OF ALL SUPPLIED VALUES AT COORDINATE (i,j)
//
// MATRIX-VECTOR MULTIPLICATION EVALUATES:
//
//     y_i = sum_j A(i,j) x_j
//
// THIS CLASS IS CURRENTLY RETAINED AS A GENERAL SPARSE-MATRIX UTILITY. THE
// ACTIVE CBS PRESSURE OPERATOR USES ITS SPECIALISED COMPACT TETRAHEDRAL STORAGE
// OR PETSc MATRIX ASSEMBLY.
// ================================

#include "cbs/core/Array.hpp"
#include "cbs/core/Types.hpp"

#include <vector>

namespace cbs
{
    class CSRMatrix
    {
    public:
        CSRMatrix() = default;

        // REMOVES THE DIMENSIONS AND ALL SPARSE STORAGE.
        void clear();

        // SETS THE MATRIX DIMENSIONS AND CREATES AN EMPTY CSR ROW-POINTER
        // STRUCTURE. NO COEFFICIENTS ARE STORED.
        void setSize(
            Int nrows,
            Int ncols);

        // BUILDS THE COMPLETE CSR MATRIX FROM ONE-BASED COORDINATE TRIPLETS.
        // DUPLICATE COORDINATES ARE SUMMED.
        void setFromTriplets(
            Int nrows,
            Int ncols,
            const std::vector<Int>& rows,
            const std::vector<Int>& cols,
            const std::vector<Real>& vals);

        Int nrows() const;
        Int ncols() const;
        Int nnz() const;

        // READ-ONLY ACCESS TO THE CSR ARRAYS.
        const std::vector<Int>& rowPtr() const;
        const std::vector<Int>& colInd() const;
        const std::vector<Real>& values() const;

        // WRITABLE ACCESS IS RETAINED FOR EXTERNAL SPARSE-MATRIX ASSEMBLY.
        // THE CALLER IS RESPONSIBLE FOR PRESERVING ALL CSR INVARIANTS.
        std::vector<Int>& rowPtr();
        std::vector<Int>& colInd();
        std::vector<Real>& values();

        // CALCULATES y = A x.
        void matVec(
            const Array1D<Real>& x,
            Array1D<Real>& y) const;

    private:
        Int nrows_ = 0;
        Int ncols_ = 0;

        // CSR ROW OFFSETS. SIZE IS NROWS + 1.
        std::vector<Int> row_ptr_;

        // ONE-BASED MATRIX COLUMN NUMBER FOR EACH STORED COEFFICIENT.
        std::vector<Int> col_ind_;

        // NUMERICAL VALUE OF EACH STORED COEFFICIENT.
        std::vector<Real> values_;
    };
}
