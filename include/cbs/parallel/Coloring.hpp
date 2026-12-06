#pragma once

// ================================
// CBS3D_SI
// GREEDY ELEMENT COLORING FOR RACE-FREE OpenMP SCATTER ASSEMBLY.
//
// TWO ELEMENTS THAT SHARE ANY NODE MUST GET DIFFERENT COLORS. WITHIN A SINGLE
// COLOR, EVERY NODE IS TOUCHED BY AT MOST ONE ELEMENT, SO THE PER-ELEMENT
// SCATTER (rhs(.,ip) += ..., y(ip) += ...) CAN RUN IN PARALLEL WITH NO DATA
// RACE AND NO ATOMICS. COLORS ARE PROCESSED SEQUENTIALLY; ELEMENTS WITHIN A
// COLOR RUN IN PARALLEL.
//
// FILLS s.ncolor, s.color_ptr (SIZE ncolor+1), s.color_elem (SIZE NELEM).
// ALSO FILLS PRESSURE-ONLY COLOUR ARRAYS CONTAINING ONLY mat_elem == 0 ELEMENTS.
// BUILD ONCE AFTER CONNECTIVITY AND MATERIAL IDs ARE KNOWN.
// ================================

#include "cbs/core/CBSStateSI.hpp"

#include <vector>

namespace cbs
{
    class Coloring
    {
    public:
        static void build(CBSStateSI& s)
        {
            const Int nelem = s.cfg.nelem;
            const Int npoin = s.cfg.npoin;
            const Int nep = s.cfg.nep;

            // NODE -> INCIDENT ELEMENTS (CSR)
            std::vector<Int> cnt(static_cast<std::size_t>(npoin) + 2, 0);
            for (Int ie = 1; ie <= nelem; ++ie)
                for (Int in = 1; in <= nep; ++in)
                    ++cnt[static_cast<std::size_t>(s.intma(in, ie))];
            std::vector<Int> n2e_ptr(static_cast<std::size_t>(npoin) + 2, 0);
            for (Int ip = 1; ip <= npoin; ++ip)
                n2e_ptr[static_cast<std::size_t>(ip) + 1] =
                    n2e_ptr[static_cast<std::size_t>(ip)] + cnt[static_cast<std::size_t>(ip)];
            std::vector<Int> n2e(static_cast<std::size_t>(n2e_ptr[static_cast<std::size_t>(npoin) + 1]));
            std::vector<Int> fill(static_cast<std::size_t>(npoin) + 2, 0);
            for (Int ie = 1; ie <= nelem; ++ie)
                for (Int in = 1; in <= nep; ++in)
                {
                    const Int ip = s.intma(in, ie);
                    const std::size_t pos =
                        static_cast<std::size_t>(n2e_ptr[static_cast<std::size_t>(ip)] + fill[static_cast<std::size_t>(ip)]);
                    n2e[pos] = ie;
                    ++fill[static_cast<std::size_t>(ip)];
                }

            // GREEDY COLORING
            std::vector<Int> color(static_cast<std::size_t>(nelem) + 1, -1);
            std::vector<Int> used;            // color-id marks, stamped per element
            std::vector<Int> stamp;           // forbidden[c]==ie when neighbour uses c
            Int ncolor = 0;

            for (Int ie = 1; ie <= nelem; ++ie)
            {
                // MARK COLORS USED BY NODE-NEIGHBOURS OF ie
                for (Int in = 1; in <= nep; ++in)
                {
                    const Int ip = s.intma(in, ie);
                    for (Int k = n2e_ptr[static_cast<std::size_t>(ip)];
                         k < n2e_ptr[static_cast<std::size_t>(ip) + 1]; ++k)
                    {
                        const Int je = n2e[static_cast<std::size_t>(k)];
                        const Int cj = color[static_cast<std::size_t>(je)];
                        if (cj >= 0)
                        {
                            if (cj >= static_cast<Int>(stamp.size())) stamp.resize(cj + 1, -1);
                            stamp[static_cast<std::size_t>(cj)] = ie;
                        }
                    }
                }
                Int c = 0;
                while (c < static_cast<Int>(stamp.size()) && stamp[static_cast<std::size_t>(c)] == ie) ++c;
                color[static_cast<std::size_t>(ie)] = c;
                if (c + 1 > ncolor) ncolor = c + 1;
            }

            // GROUP ELEMENTS BY COLOR (COUNTING SORT)
            s.ncolor = ncolor;
            s.color_ptr.assign(static_cast<std::size_t>(ncolor) + 1, 0);
            for (Int ie = 1; ie <= nelem; ++ie)
                ++s.color_ptr[static_cast<std::size_t>(color[static_cast<std::size_t>(ie)]) + 1];
            for (Int c = 0; c < ncolor; ++c)
                s.color_ptr[static_cast<std::size_t>(c) + 1] += s.color_ptr[static_cast<std::size_t>(c)];
            s.color_elem.assign(static_cast<std::size_t>(nelem), 0);
            std::vector<Int> off(s.color_ptr.begin(), s.color_ptr.end());
            for (Int ie = 1; ie <= nelem; ++ie)
            {
                const Int c = color[static_cast<std::size_t>(ie)];
                s.color_elem[static_cast<std::size_t>(off[static_cast<std::size_t>(c)]++)] = ie;
            }

            // BUILD THE PRESSURE-ONLY COLOURED LIST USED IN THE PRESSURE CG
            // MATRIX-VECTOR PRODUCT.  CHT pressure/momentum ARE FLUID-ONLY, SO
            // VISITING SOLID TETRAHEDRA IN EVERY PRESSURE MATVEC IS PURE COST.
            // WE KEEP THE SAME COLOURS AS THE FULL LIST; THEREFORE THE RACE-FREE
            // NODAL SCATTER PROPERTY IS PRESERVED WITHOUT RECOLOURING.
            s.pressure_ncolor = ncolor;
            s.pressure_color_ptr.assign(static_cast<std::size_t>(ncolor) + 1, 0);

            for (Int c = 0; c < ncolor; ++c)
            {
                const Int beg = s.color_ptr[static_cast<std::size_t>(c)];
                const Int end = s.color_ptr[static_cast<std::size_t>(c) + 1];

                for (Int k = beg; k < end; ++k)
                {
                    const Int ie = s.color_elem[static_cast<std::size_t>(k)];

                    if (s.mat_elem(ie) == 0)
                    {
                        ++s.pressure_color_ptr[static_cast<std::size_t>(c) + 1];
                    }
                }
            }

            for (Int c = 0; c < ncolor; ++c)
            {
                s.pressure_color_ptr[static_cast<std::size_t>(c) + 1] +=
                    s.pressure_color_ptr[static_cast<std::size_t>(c)];
            }

            s.pressure_nelem = s.pressure_color_ptr[static_cast<std::size_t>(ncolor)];
            s.pressure_color_elem.assign(static_cast<std::size_t>(s.pressure_nelem), 0);

            std::vector<Int> pressure_off(s.pressure_color_ptr.begin(), s.pressure_color_ptr.end());

            for (Int c = 0; c < ncolor; ++c)
            {
                const Int beg = s.color_ptr[static_cast<std::size_t>(c)];
                const Int end = s.color_ptr[static_cast<std::size_t>(c) + 1];

                for (Int k = beg; k < end; ++k)
                {
                    const Int ie = s.color_elem[static_cast<std::size_t>(k)];

                    if (s.mat_elem(ie) == 0)
                    {
                        const std::size_t pos =
                            static_cast<std::size_t>(pressure_off[static_cast<std::size_t>(c)]++);
                        s.pressure_color_elem[pos] = ie;
                    }
                }
            }

            (void)used;
        }
    };
}
