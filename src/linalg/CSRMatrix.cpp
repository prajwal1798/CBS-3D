// ================================
// CBS3D
//
// COMPRESSED SPARSE ROW MATRIX CONSTRUCTION AND MULTIPLICATION.
//
// FOR ROW I, STORED COEFFICIENTS OCCUPY:
//
//     row_ptr[i-1] <= k < row_ptr[i]
//
// AND THE MATRIX-VECTOR PRODUCT IS:
//
//     y_i = sum_k values[k] x(col_ind[k])
//
// MATRIX ROW AND COLUMN NUMBERS REMAIN ONE-BASED, WHILE THE UNDERLYING
// std::vector POSITIONS ARE ZERO-BASED.
// ================================

#include "cbs/linalg/CSRMatrix.hpp"

#include <algorithm>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace cbs
{
    // ================================
    // REMOVES ALL DIMENSIONS AND SPARSE COEFFICIENTS.
    // ================================
    void CSRMatrix::clear()
    {
        nrows_ = 0;
        ncols_ = 0;
        row_ptr_.clear();
        col_ind_.clear();
        values_.clear();
    }


    // ================================
    // CREATES AN EMPTY NROWS x NCOLS CSR MATRIX.
    //
    // THE ROW-POINTER ARRAY IS INITIALISED AS:
    //
    //     row_ptr[0:nrows] = 0
    //
    // AND NO COLUMN INDICES OR NUMERICAL VALUES ARE STORED.
    // ================================
    void CSRMatrix::setSize(const Int nrows, const Int ncols)
    {
        if (nrows < 0 || ncols < 0)
        {
            throw std::runtime_error("CSRMatrix::setSize - negative dimension");
        }

        nrows_ = nrows;
        ncols_ = ncols;

        row_ptr_.assign(static_cast<Size>(nrows_) + 1U, 0);
        col_ind_.clear();
        values_.clear();
    }


    // ================================
    // BUILDS CSR STORAGE FROM ONE-BASED COORDINATE TRIPLETS.
    //
    // INPUT ARRAYS:
    //
    //     rows[k]   MATRIX ROW
    //     cols[k]   MATRIX COLUMN
    //     vals[k]   COEFFICIENT VALUE
    //
    // CONSTRUCTION SEQUENCE:
    //
    //     1. VALIDATE DIMENSIONS AND TRIPLET INDICES.
    //     2. SORT ENTRIES BY ROW AND THEN COLUMN.
    //     3. Sum REPEATED COORDINATES.
    //     4. COUNT ENTRIES IN EVERY ROW.
    //     5. PREFIX-SUM THE ROW COUNTS TO OBTAIN row_ptr.
    //     6. COPY THE SORTED COLUMNS AND VALUES INTO CSR STORAGE.
    //
    // REPEATED COORDINATES SATISFY:
    //
    //     A(i,j) = sum_m value_m(i,j)
    // ================================
    void CSRMatrix::setFromTriplets(const Int nrows,
        const Int ncols,
        const std::vector<Int>& rows,
        const std::vector<Int>& cols,
        const std::vector<Real>& vals)
    {
        if (rows.size() != cols.size() || rows.size() != vals.size())
        {
            throw std::runtime_error("CSRMatrix::setFromTriplets - inconsistent triplet sizes");
        }

        if (nrows < 0 || ncols < 0)
        {
            throw std::runtime_error("CSRMatrix::setFromTriplets - negative dimension");
        }

        nrows_ = nrows;
        ncols_ = ncols;

        std::vector<std::tuple<Int, Int, Real>> triplets;
        triplets.reserve(rows.size());

        // VALIDATE AND COLLECT ONE-BASED COORDINATE ENTRIES.
        for (Size k = 0; k < rows.size(); ++k)
        {
            const Int r = rows[k];
            const Int c = cols[k];
            const Real v = vals[k];

            if (r < 1 || r > nrows_ || c < 1 || c > ncols_)
            {
                throw std::runtime_error("CSRMatrix::setFromTriplets - triplet index out of bounds");
            }

            triplets.emplace_back(r, c, v);
        }

        // CSR REQUIRES ENTRIES TO BE GROUPED BY ROW. SORTING BY COLUMN INSIDE
        // EACH ROW ALSO MAKES DUPLICATE COORDINATES ADJACENT.
        std::sort(triplets.begin(), triplets.end(),
            [](const auto& a, const auto& b)
            {
                if (std::get<0>(a) != std::get<0>(b))
                {
                    return std::get<0>(a) < std::get<0>(b);
                }
                return std::get<1>(a) < std::get<1>(b);
            });

        std::vector<Int> rows_u;
        std::vector<Int> cols_u;
        std::vector<Real> vals_u;

        rows_u.reserve(triplets.size());
        cols_u.reserve(triplets.size());
        vals_u.reserve(triplets.size());

        // MERGE REPEATED MATRIX COORDINATES BY SUMMING THEIR VALUES.
        for (const auto& t : triplets)
        {
            const Int r = std::get<0>(t);
            const Int c = std::get<1>(t);
            const Real v = std::get<2>(t);

            if (!rows_u.empty() && rows_u.back() == r && cols_u.back() == c)
            {
                vals_u.back() += v;
            }
            else
            {
                rows_u.push_back(r);
                cols_u.push_back(c);
                vals_u.push_back(v);
            }
        }

        row_ptr_.assign(static_cast<Size>(nrows_) + 1U, 0);

        // COUNT THE NUMBER OF STORED COEFFICIENTS IN EVERY MATRIX ROW.
        //
        // COUNT FOR ONE-BASED ROW r IS TEMPORARILY STORED AT row_ptr[r].
        for (const Int r : rows_u)
        {
            ++row_ptr_[static_cast<Size>(r)];
        }

        // PREFIX sum:
        //
        //     row_ptr[i] =
        //         TOTAL NUMBER OF STORED COEFFICIENTS IN ROWS 1 ... I
        for (Int i = 1; i <= nrows_; ++i)
        {
            row_ptr_[static_cast<Size>(i)] += row_ptr_[static_cast<Size>(i - 1)];
        }

        col_ind_.assign(cols_u.begin(), cols_u.end());
        values_.assign(vals_u.begin(), vals_u.end());
    }


    // ================================
    // RETURNS THE NUMBER OF MATRIX ROWS.
    // ================================
    Int CSRMatrix::nrows() const
    {
        return nrows_;
    }


    // ================================
    // RETURNS THE NUMBER OF MATRIX COLUMNS.
    // ================================
    Int CSRMatrix::ncols() const
    {
        return ncols_;
    }


    // ================================
    // RETURNS THE NUMBER OF COEFFICIENTS STORED IN CSR FORM.
    // ================================
    Int CSRMatrix::nnz() const
    {
        return static_cast<Int>(values_.size());
    }


    // ================================
    // RETURNS READ-ONLY ACCESS TO THE CSR ROW-POINTER ARRAY.
    // ================================
    const std::vector<Int>& CSRMatrix::rowPtr() const
    {
        return row_ptr_;
    }


    // ================================
    // RETURNS READ-ONLY ACCESS TO THE STORED ONE-BASED COLUMN INDICES.
    // ================================
    const std::vector<Int>& CSRMatrix::colInd() const
    {
        return col_ind_;
    }


    // ================================
    // RETURNS READ-ONLY ACCESS TO THE STORED COEFFICIENT VALUES.
    // ================================
    const std::vector<Real>& CSRMatrix::values() const
    {
        return values_;
    }


    // ================================
    // RETURNS WRITABLE ACCESS TO THE CSR ROW-POINTER ARRAY.
    //
    // THE CALLER MUST PRESERVE MONOTONIC ROW OFFSETS AND THE FINAL NNZ VALUE.
    // ================================
    std::vector<Int>& CSRMatrix::rowPtr()
    {
        return row_ptr_;
    }


    // ================================
    // RETURNS WRITABLE ACCESS TO THE STORED COLUMN INDICES.
    //
    // EVERY COLUMN NUMBER MUST REMAIN IN THE ONE-BASED RANGE 1 ... NCOLS.
    // ================================
    std::vector<Int>& CSRMatrix::colInd()
    {
        return col_ind_;
    }


    // ================================
    // RETURNS WRITABLE ACCESS TO THE STORED NUMERICAL COEFFICIENTS.
    // ================================
    std::vector<Real>& CSRMatrix::values()
    {
        return values_;
    }


    // ================================
    // CALCULATES THE SPARSE MATRIX-VECTOR PRODUCT:
    //
    //     y = A x
    //
    // FOR MATRIX ROW I:
    //
    //     y_i =
    //         sum_(k=row_ptr[i-1])^(row_ptr[i]-1)
    //         values[k] x(col_ind[k])
    //
    // INPUT:
    //     x   ONE-BASED VECTOR OF LENGTH NCOLS
    //
    // OUTPUT:
    //     y   ONE-BASED VECTOR RESIZED TO NROWS
    // ================================
    void CSRMatrix::matVec(const Array1D<Real>& x, Array1D<Real>& y) const
    {
        if (x.size() != ncols_)
        {
            throw std::runtime_error("CSRMatrix::matVec - input vector size mismatch");
        }

        y.resize(nrows_);
        y.fill(0.0);

        for (Int i = 1; i <= nrows_; ++i)
        {
            const Int k0 = row_ptr_[static_cast<Size>(i - 1)];
            const Int k1 = row_ptr_[static_cast<Size>(i)];

            Real sum = 0.0;

            for (Int k = k0; k < k1; ++k)
            {
                const Int j = col_ind_[static_cast<Size>(k)];
                sum += values_[static_cast<Size>(k)] * x(j);
            }

            y(i) = sum;
        }
    }
}
