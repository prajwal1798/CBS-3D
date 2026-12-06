// ================================
// CBS3D
//
// FINITE-ELEMENT PREPROCESSING FOR THE THREE-DIMENSIONAL SEMI-IMPLICIT
// CHARACTERISTIC-BASED SPLIT SOLVER.
//
// THE ROUTINES IN THIS FILE PREPARE THE MESH GEOMETRY, MASS COEFFICIENTS,
// BOUNDARY-FACE DATA AND NODAL BOUNDARY LISTS REQUIRED BEFORE THE CBS
// ITERATIONS BEGIN. THE SPATIAL DISCRETISATION USES FOUR-NODE LINEAR
// TETRAHEDRAL ELEMENTS WITH ONE-BASED ELEMENT AND NODE NUMBERING.
// ================================

#include "cbs/preprocess/Preprocess.hpp"
#include "cbs/boundary/BfsInletProfile.hpp"

#ifdef CBS3D_USE_MPI
#include "cbs/parallel/HaloExchange.hpp"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace cbs
{
    namespace
    {
        // BOUNDARY IDENTIFIERS RECOGNISED BY THE CURRENT SOLVER. THE IDENTIFIERS
        // BELOW 511 ARE RETAINED FOR LEGACY VALIDATION CASES. THE CHT BLANKET
        // CASES PRIMARILY USE 511, 520, 530, 532 AND 901.
        //
        // BC 902 IS A LEGACY HEAT-FLUX MARKER. IT IS NOT A FLUID-SOLID INTERFACE.
        constexpr Int BC_MOVING_WALL = 500;
        constexpr Int BC_T_HOT_WALL  = 501;
        constexpr Int BC_T_COLD_WALL = 502;
        constexpr Int BC_LEGACY_VEL  = 503;
        constexpr Int BC_PRESSURE    = 504;
        constexpr Int BC_SYMMETRY    = 506;
        constexpr Int BC_BFS_INLET   = 507;
        constexpr Int BC_PARAB_INLET = 508;
        constexpr Int BC_VEL_TEMP    = 510;
        constexpr Int BC_INLET       = 511;
        constexpr Int BC_OUTLET      = 520;
        constexpr Int BC_ADIABATIC   = 530;
        constexpr Int BC_HEATFLUX    = 532;
        constexpr Int BC_INTERFACE   = 901;
        constexpr Int BC_HFLUX_MARK  = 902;

        //-------------------------------------------------------------------------
        // RETURNS TRUE WHEN THE BOUNDARY IDENTIFIER IS RECOGNISED BY THE SOLVER.
        //
        // THIS FUNCTION ONLY CLASSIFIES IDENTIFIERS. THE PHYSICAL ACTION
        // ASSOCIATED WITH EACH IDENTIFIER IS APPLIED LATER BY BOUNDARY AND THE
        // CBS ASSEMBLY ROUTINES.
        //-------------------------------------------------------------------------
        bool is_supported_cbs3d_bc(Int bc)
        {
            switch (bc)
            {
                case BC_MOVING_WALL:
                case BC_T_HOT_WALL:
                case BC_T_COLD_WALL:
                case BC_LEGACY_VEL:
                case BC_PRESSURE:
                case BC_SYMMETRY:
                case BC_BFS_INLET:
                case BC_PARAB_INLET:
                case BC_VEL_TEMP:
                case BC_INLET:
                case BC_OUTLET:
                case BC_ADIABATIC:
                case BC_HEATFLUX:
                case BC_INTERFACE:
                case BC_HFLUX_MARK:
                    return true;

                default:
                    return false;
            }
        }

        // RETURNS TRUE FOR THE PRESSURE-OUTLET BOUNDARY USED TO PRESCRIBE
        // THE PRESSURE correction/reference VALUE.
        bool is_pressure_outlet_bc(Int bc)
        {
            return bc == BC_OUTLET;
        }

        // RETURNS TRUE FOR THE INLET WHERE THE VELOCITY MAGNITUDE IS OBTAINED
        // FROM THE PRESCRIBED MASS-FLOW RATE.
        bool is_mass_flow_inlet_bc(Int bc)
        {
            return bc == BC_INLET;
        }

        //-------------------------------------------------------------------------
        // IDENTIFIES BOUNDARY FACES WHOSE NODES BELONG TO THE STRICT NO-SLIP LIST.
        //
        // MOVING-WALL BC 500 IS DELIBERATELY EXCLUDED BECAUSE ITS NON-ZERO
        // VELOCITY IS IMPOSED SEPARATELY BY Boundary::applyVelocity().
        //-------------------------------------------------------------------------
        bool is_no_slip_wall_bc(Int bc)
        {
            return bc == BC_T_HOT_WALL ||
                   bc == BC_T_COLD_WALL ||
                   bc == BC_ADIABATIC ||
                   bc == BC_HEATFLUX ||
                   bc == BC_INTERFACE;
        }

        //-------------------------------------------------------------------------
        // IDENTIFIES FACES ON WHICH VELOCITY IS IMPOSED STRONGLY.
        //
        // FEDGE = 1  PRESCRIBED-VELOCITY FACE
        // FEDGE = 2  OTHER EXTERIOR FACE
        // FEDGE = 0  INTERIOR FACE
        //-------------------------------------------------------------------------
        bool is_prescribed_velocity_face_bc(Int bc)
        {
            return bc == BC_MOVING_WALL ||
                   bc == BC_T_HOT_WALL ||
                   bc == BC_T_COLD_WALL ||
                   bc == BC_LEGACY_VEL ||
                   bc == BC_BFS_INLET ||
                   bc == BC_PARAB_INLET ||
                   bc == BC_VEL_TEMP ||
                   bc == BC_INLET ||
                   bc == BC_ADIABATIC ||
                   bc == BC_HEATFLUX ||
                   bc == BC_INTERFACE;
        }

        //-------------------------------------------------------------------------
        // CONVERTS (ELEMENT, CARTESIAN DIRECTION, LOCAL NODE) INTO THE ONE-BASED
        // STORAGE POSITION USED BY dNkdx.
        //
        // FOR EACH ELEMENT, THE ARRAY STORES:
        //
        //     dN_1/dx ... dN_4/dx
        //     dN_1/dy ... dN_4/dy
        //     dN_1/dz ... dN_4/dz
        //-------------------------------------------------------------------------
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

        // CONVERTS (ELEMENT, LOCAL NODE) INTO THE ONE-BASED POSITION USED BY
        // ELEMENT-NODE ARRAYS SUCH AS elcoe_e.
        Int element_node_index(
            const CBSStateSI& s,
            Int ie,
            Int local_node)
        {
            return (ie - 1) * s.cfg.nep + local_node;
        }

        // RETURNS THE THREE GLOBAL NODE NUMBERS OF A TRIANGULAR FACE IN
        // ASCENDING ORDER SO THAT FACE MATCHING IS INDEPENDENT OF ORIENTATION.
        std::array<Int, 3> sorted_face_nodes(
            Int a,
            Int b,
            Int c)
        {
            std::array<Int, 3> nodes = { a, b, c };
            std::sort(nodes.begin(), nodes.end());
            return nodes;
        }

        // RETURNS TRUE WHEN TWO SORTED TRIANGULAR FACES CONTAIN THE SAME NODES.
        bool same_face_nodes(
            const std::array<Int, 3>& a,
            const std::array<Int, 3>& b)
        {
            return a[0] == b[0] && a[1] == b[1] && a[2] == b[2];
        }

        //-------------------------------------------------------------------------
        // CALCULATES THE DETERMINANT OF A 3 x 3 MATRIX:
        //
        //     |a11 a12 a13|
        //     |a21 a22 a23|
        //     |a31 a32 a33|
        //
        // THE DETERMINANT IS USED TO CALCULATE det(J) FOR A TETRAHEDRAL ELEMENT.
        //-------------------------------------------------------------------------
        Real determinant3(
            Real a11, Real a12, Real a13,
            Real a21, Real a22, Real a23,
            Real a31, Real a32, Real a33)
        {
            return a11 * (a22 * a33 - a23 * a32)
                - a12 * (a21 * a33 - a23 * a31)
                + a13 * (a21 * a32 - a22 * a31);
        }

        //-------------------------------------------------------------------------
        // VERIFIES THE FIXED TOPOLOGY USED BY THE PRESENT DISCRETISATION:
        //
        //     SPATIAL DIMENSIONS             NDIM   = 3
        //     NODES PER TETRAHEDRON           NEP    = 4
        //     FACES PER TETRAHEDRON           NSID   = 4
        //     NODES PER TRIANGULAR FACE       NSIDP  = 3
        //     FACE-NORMAL ENTRIES             ndim1  = 4
        //     NODE PAIRS PER TETRAHEDRON      GSDIM  = 6
        //     BOUNDARY-FACE RECORD ENTRIES    BSID   = 6
        //-------------------------------------------------------------------------
        void validate_core_dimensions(const CBSStateSI& s)
        {
            if (s.cfg.ndim != 3 ||
                s.cfg.nep != 4 ||
                s.cfg.nsid != 4 ||
                s.cfg.nsidp != 3 ||
                s.cfg.ndim1 != 4 ||
                s.cfg.gsdim != 6 ||
                s.cfg.bsid != 6)
            {
                throw std::runtime_error(
                    "Preprocess - CBS3D CHT preprocess requires ndim=3, nep=4, nsid=4, nsidp=3, ndim1=4, gsdim=6, bsid=6");
            }
        }

        //-------------------------------------------------------------------------
        // RETURNS THE VALIDATED PERSISTENT MATERIAL-CONNECTIVITY MASK FOR ONE
        // NODE.
        //
        // THE MASK MUST ALREADY HAVE BEEN BUILT BY
        // Preprocess::buildMaterialNodeMasks(). IN AN MPI CALCULATION THAT
        // ROUTINE RECONCILES OWNER AND GHOST COPIES BEFORE THESE PREDICATES ARE
        // USED.
        //-------------------------------------------------------------------------
        Int material_node_mask(
            const CBSStateSI& s,
            Int ip,
            const char* context)
        {
            if (ip < 1 || ip > s.cfg.npoin)
            {
                throw std::runtime_error(
                    std::string(context) + " - node index out of range");
            }

            const Int mask = s.node_material_mask(ip);
            const Int valid_mask =
                CBSStateSI::node_touches_fluid |
                CBSStateSI::node_touches_solid;

            if (mask < CBSStateSI::node_touches_fluid ||
                mask > valid_mask)
            {
                throw std::runtime_error(
                    std::string(context)
                    + " - material node mask has not been built or is invalid");
            }

            return mask;
        }

        // RETURNS TRUE WHEN THE NODE BELONGS TO AT LEAST ONE FLUID ELEMENT.
        bool touches_fluid_domain(
            const CBSStateSI& s,
            Int ip)
        {
            return
                (material_node_mask(
                    s,
                    ip,
                    "Preprocess::touches_fluid_domain")
                 & CBSStateSI::node_touches_fluid) != 0;
        }

        // RETURNS TRUE WHEN THE NODE IS SHARED BY FLUID AND SOLID ELEMENTS.
        bool is_conformal_fluid_solid_interface_node(
            const CBSStateSI& s,
            Int ip)
        {
            const Int interface_mask =
                CBSStateSI::node_touches_fluid |
                CBSStateSI::node_touches_solid;

            return
                material_node_mask(
                    s,
                    ip,
                    "Preprocess::is_conformal_fluid_solid_interface_node")
                == interface_mask;
        }
    }

    // ================================
    // VALIDATES THE FIXED TETRAHEDRAL DIMENSIONS AND CHECKS EVERY BOUNDARY ID.
    //
    // UNKNOWN IDENTIFIERS ARE REPORTED ONCE AND ARE LEFT WITHOUT A STRONG
    // BOUNDARY CONSTRAINT. THEY THEREFORE RECEIVE THE NATURAL FINITE-ELEMENT
    // BOUNDARY TREATMENT IN THE DOWNSTREAM ASSEMBLY.
    //
    // INPUT:
    //     s.iside(bsid, IB)   SOLVER BOUNDARY IDENTIFIER OF BOUNDARY FACE IB
    //
    // OUTPUT:
    //     NO SOLVER ARRAY IS MODIFIED.
    // ================================
    void Preprocess::validateBoundaryFlags(CBSStateSI& s)
    {
        validate_core_dimensions(s);

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (!is_supported_cbs3d_bc(bc))
            {
                // REPORT EACH UNKNOWN IDENTIFIER ONCE. THE DOWNSTREAM SOLVER
                // APPLIES NO STRONG BOUNDARY CONDITION TO AN UNKNOWN IDENTIFIER,
                // SO IT RECEIVES THE NATURAL FINITE-ELEMENT BOUNDARY TREATMENT.
                static std::set<Int> warned;
                if (warned.insert(bc).second)
                {
                    std::cerr << "WARNING: Preprocess::validateBoundaryFlags - unrecognized BC_ID "
                              << bc << " (first seen at boundary face " << ib
                              << "). It will receive the default natural boundary treatment. "
                                 "Recognized CBS3D BC_IDs: 500, 501, 502, 503, 504, 506, 507, 508, "
                                 "510, 511, 520, 530, 532, 901, 902.\n";
                }
            }
        }
    }

    // ================================
    // CALCULATES THE SHAPE-FUNCTION GRADIENTS AND JACOBIAN DETERMINANT FOR
    // EVERY FOUR-NODE LINEAR TETRAHEDRAL ELEMENT.
    //
    // THE PHYSICAL COORDINATES ARE OBTAINED FROM THE REFERENCE TETRAHEDRON BY
    //
    //     x = x_1 + J [xi, ETA, zeta]^T
    //
    // WITH
    //
    //         |x_2-x_1  x_3-x_1  x_4-x_1|
    //     J = |y_2-y_1  y_3-y_1  y_4-y_1|
    //         |z_2-z_1  z_3-z_1  z_4-z_1|
    //
    // THE PHYSICAL GRADIENTS OF THE P1 SHAPE FUNCTIONS ARE CONSTANT WITHIN
    // EACH TETRAHEDRON:
    //
    //     grad(N_2) = ROW 1 OF J^(-1)
    //     grad(N_3) = ROW 2 OF J^(-1)
    //     grad(N_4) = ROW 3 OF J^(-1)
    //     grad(N_1) = -grad(N_2) - grad(N_3) - grad(N_4)
    //
    // THE ELEMENT VOLUME IS
    //
    //     V_e = det(J_e) / 6
    //
    // A POSITIVE det(J) IS REQUIRED, SO THE TETRAHEDRAL CONNECTIVITY MUST USE
    // A CONSISTENT POSITIVE ORIENTATION.
    //
    // OUTPUT:
    //     s.dNkdx   CARTESIAN SHAPE-FUNCTION GRADIENTS
    //     s.detJ    JACOBIAN DETERMINANT, EQUAL TO 6 V_e
    // ================================
    void Preprocess::shapeFunctionDerivatives(CBSStateSI& s)
    {
        validate_core_dimensions(s);

        Real max_volume = 0.0;
        Real min_volume = std::numeric_limits<Real>::max();

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            const Int i1 = s.intma(1, ie);
            const Int i2 = s.intma(2, ie);
            const Int i3 = s.intma(3, ie);
            const Int i4 = s.intma(4, ie);

            const Real x1 = s.coord(1, i1);
            const Real y1 = s.coord(2, i1);
            const Real z1 = s.coord(3, i1);

            const Real x2 = s.coord(1, i2);
            const Real y2 = s.coord(2, i2);
            const Real z2 = s.coord(3, i2);

            const Real x3 = s.coord(1, i3);
            const Real y3 = s.coord(2, i3);
            const Real z3 = s.coord(3, i3);

            const Real x4 = s.coord(1, i4);
            const Real y4 = s.coord(2, i4);
            const Real z4 = s.coord(3, i4);

            const Real j11 = x2 - x1;
            const Real j21 = y2 - y1;
            const Real j31 = z2 - z1;

            const Real j12 = x3 - x1;
            const Real j22 = y3 - y1;
            const Real j32 = z3 - z1;

            const Real j13 = x4 - x1;
            const Real j23 = y4 - y1;
            const Real j33 = z4 - z1;

            const Real detJ = determinant3(
                j11, j12, j13,
                j21, j22, j23,
                j31, j32, j33);

            if (detJ <= 0.0 || !std::isfinite(detJ))
            {
                throw std::runtime_error(
                    "Preprocess::shapeFunctionDerivatives - non-positive tetrahedron volume at element "
                    + std::to_string(ie)
                    + ". Tetrahedral connectivity must be consistently positively oriented.");
            }

            const Real inv_det = 1.0 / detJ;

            const Real inv11 = (j22 * j33 - j23 * j32) * inv_det;
            const Real inv12 = (j13 * j32 - j12 * j33) * inv_det;
            const Real inv13 = (j12 * j23 - j13 * j22) * inv_det;

            const Real inv21 = (j23 * j31 - j21 * j33) * inv_det;
            const Real inv22 = (j11 * j33 - j13 * j31) * inv_det;
            const Real inv23 = (j13 * j21 - j11 * j23) * inv_det;

            const Real inv31 = (j21 * j32 - j22 * j31) * inv_det;
            const Real inv32 = (j12 * j31 - j11 * j32) * inv_det;
            const Real inv33 = (j11 * j22 - j12 * j21) * inv_det;

            const Real gx2 = inv11;
            const Real gy2 = inv12;
            const Real gz2 = inv13;

            const Real gx3 = inv21;
            const Real gy3 = inv22;
            const Real gz3 = inv23;

            const Real gx4 = inv31;
            const Real gy4 = inv32;
            const Real gz4 = inv33;

            const Real gx1 = -(gx2 + gx3 + gx4);
            const Real gy1 = -(gy2 + gy3 + gy4);
            const Real gz1 = -(gz2 + gz3 + gz4);

            s.dNkdx(dNkdx_index(s, ie, 1, 1)) = gx1;
            s.dNkdx(dNkdx_index(s, ie, 2, 1)) = gy1;
            s.dNkdx(dNkdx_index(s, ie, 3, 1)) = gz1;

            s.dNkdx(dNkdx_index(s, ie, 1, 2)) = gx2;
            s.dNkdx(dNkdx_index(s, ie, 2, 2)) = gy2;
            s.dNkdx(dNkdx_index(s, ie, 3, 2)) = gz2;

            s.dNkdx(dNkdx_index(s, ie, 1, 3)) = gx3;
            s.dNkdx(dNkdx_index(s, ie, 2, 3)) = gy3;
            s.dNkdx(dNkdx_index(s, ie, 3, 3)) = gz3;

            s.dNkdx(dNkdx_index(s, ie, 1, 4)) = gx4;
            s.dNkdx(dNkdx_index(s, ie, 2, 4)) = gy4;
            s.dNkdx(dNkdx_index(s, ie, 3, 4)) = gz4;

            s.detJ(ie) = detJ;

            const Real volume = detJ / 6.0;
            max_volume = std::max(max_volume, volume);
            min_volume = std::min(min_volume, volume);
        }

        std::cout << "Maximum Volume      " << max_volume << "\n";
        std::cout << "Minimum Volume      " << min_volume << "\n";

        if (min_volume > 0.0)
        {
            std::cout << "Ratio of Max to Min " << (max_volume / min_volume) << "\n";
        }
    }

    // ================================
    // MATCHES EACH TRIANGULAR BOUNDARY FACE TO ONE LOCAL FACE OF ITS PARENT
    // TETRAHEDRAL ELEMENT.
    //
    // THE THREE BOUNDARY NODE NUMBERS ARE SORTED AND COMPARED WITH THE FOUR
    // LOCAL TETRAHEDRAL FACES DEFINED BY ippn1. SORTING REMOVES ANY DEPENDENCE
    // ON THE NODE ORDER USED IN THE INPUT BOUNDARY-FACE RECORD.
    //
    // INPUT:
    //     s.iside(1:3, IB)     BOUNDARY-FACE NODE NUMBERS
    //     s.iside(nsidpe, IB)  PARENT TETRAHEDRAL ELEMENT
    //     s.intma              TETRAHEDRAL CONNECTIVITY
    //
    // OUTPUT:
    //     s.iside(nsidpl, IB)  MATCHED LOCAL FACE NUMBER, 1 TO 4
    // ================================
    void Preprocess::assignBoundaryFaceNumbers(CBSStateSI& s)
    {
        validate_core_dimensions(s);
        validateBoundaryFlags(s);

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int parent = s.iside(s.cfg.nsidpe, ib);

            if (parent < 1 || parent > s.cfg.nelem)
            {
                throw std::runtime_error(
                    "Preprocess::assignBoundaryFaceNumbers - invalid parent tetrahedron at boundary face "
                    + std::to_string(ib));
            }

            const std::array<Int, 3> boundary_face =
                sorted_face_nodes(
                    s.iside(1, ib),
                    s.iside(2, ib),
                    s.iside(3, ib));

            Int matched_face = 0;

            for (Int is = 1; is <= s.cfg.nsid; ++is)
            {
                const Int p1 = s.intma(s.ippn1(is, 1), parent);
                const Int p2 = s.intma(s.ippn1(is, 2), parent);
                const Int p3 = s.intma(s.ippn1(is, 3), parent);

                const std::array<Int, 3> element_face =
                    sorted_face_nodes(p1, p2, p3);

                if (same_face_nodes(boundary_face, element_face))
                {
                    matched_face = is;
                    break;
                }
            }

            if (matched_face == 0)
            {
                throw std::runtime_error(
                    "Preprocess::assignBoundaryFaceNumbers - boundary face "
                    + std::to_string(ib)
                    + " does not match any face of parent tetrahedron "
                    + std::to_string(parent));
            }

            s.iside(s.cfg.nsidpl, ib) = matched_face;
        }
    }

    // ================================
    // CALCULATES OUTWARD AREA-WEIGHTED NORMALS AND AREAS FOR TETRAHEDRAL FACES.
    //
    // FOR FACE NODES x_1, x_2 AND x_3:
    //
    //     A = x_2 - x_1
    //     b = x_3 - x_1
    //     c = A x b
    //
    // THE TRIANGLE AREA IS
    //
    //     A_f = |c| / 2
    //
    // AND THE AREA-WEIGHTED NORMAL IS
    //
    //     n_A = c / 2 = A_f n
    //
    // WHERE n IS THE UNIT NORMAL. THE SIGN IS REVERSED WHEN c POINTS TOWARDS
    // THE TETRAHEDRAL NODE OPPOSITE THE FACE, ENSURING AN OUTWARD DIRECTION.
    //
    // OUTPUT:
    //     s.annxf(1:3, FACE, ELEMENT)  AREA-WEIGHTED OUTWARD NORMAL
    //     s.annxf(4,   FACE, ELEMENT)  FACE AREA
    //     s.face_norm(:, BOUNDARY)     CORRESPONDING BOUNDARY-FACE VALUES
    // ================================
    void Preprocess::getNormals(CBSStateSI& s)
    {
        validate_core_dimensions(s);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            for (Int is = 1; is <= s.cfg.nsid; ++is)
            {
                const Int p1 = s.intma(s.ippn1(is, 1), ie);
                const Int p2 = s.intma(s.ippn1(is, 2), ie);
                const Int p3 = s.intma(s.ippn1(is, 3), ie);
                const Int popp = s.intma(is, ie);

                const Real e1x = s.coord(1, p2) - s.coord(1, p1);
                const Real e1y = s.coord(2, p2) - s.coord(2, p1);
                const Real e1z = s.coord(3, p2) - s.coord(3, p1);

                const Real e2x = s.coord(1, p3) - s.coord(1, p1);
                const Real e2y = s.coord(2, p3) - s.coord(2, p1);
                const Real e2z = s.coord(3, p3) - s.coord(3, p1);

                Real ax = e1y * e2z - e1z * e2y;
                Real ay = e1z * e2x - e1x * e2z;
                Real az = e1x * e2y - e1y * e2x;

                const Real amag = std::sqrt(ax * ax + ay * ay + az * az);

                if (amag <= 0.0 || !std::isfinite(amag))
                {
                    throw std::runtime_error(
                        "Preprocess::getNormals - zero-area face at element "
                        + std::to_string(ie)
                        + ", face "
                        + std::to_string(is));
                }

                const Real fx =
                    (s.coord(1, p1) + s.coord(1, p2) + s.coord(1, p3)) / 3.0;
                const Real fy =
                    (s.coord(2, p1) + s.coord(2, p2) + s.coord(2, p3)) / 3.0;
                const Real fz =
                    (s.coord(3, p1) + s.coord(3, p2) + s.coord(3, p3)) / 3.0;

                const Real vx = s.coord(1, popp) - fx;
                const Real vy = s.coord(2, popp) - fy;
                const Real vz = s.coord(3, popp) - fz;

                if (ax * vx + ay * vy + az * vz > 0.0)
                {
                    ax = -ax;
                    ay = -ay;
                    az = -az;
                }

                s.annxf(1, is, ie) = 0.5 * ax;
                s.annxf(2, is, ie) = 0.5 * ay;
                s.annxf(3, is, ie) = 0.5 * az;
                s.annxf(4, is, ie) = 0.5 * amag;
            }
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int parent = s.iside(s.cfg.nsidpe, ib);
            const Int local_face = s.iside(s.cfg.nsidpl, ib);

            if (parent < 1 || parent > s.cfg.nelem ||
                local_face < 1 || local_face > s.cfg.nsid)
            {
                throw std::runtime_error(
                    "Preprocess::getNormals - boundary local face numbers must be assigned before boundary normal extraction");
            }

            for (Int idim = 1; idim <= s.cfg.ndim1; ++idim)
            {
                s.face_norm(idim, ib) = s.annxf(idim, local_face, parent);
            }
        }
    }

    // ================================
    // ASSEMBLES NODAL LUMPED MASS, THERMAL CAPACITANCE AND THE CORRECTION
    // BETWEEN LUMPED AND CONSISTENT P1 TETRAHEDRAL MASS MATRICES.
    //
    // THE CONSISTENT SCALAR ELEMENT MASS MATRIX IS
    //
    //     M_ij^(e) = integral(V_e) N_i N_j dV
    //
    // FOR A FOUR-NODE LINEAR TETRAHEDRON:
    //
    //     M_ii^(e) = V_e / 10 = det(J_e) / 60
    //     M_ij^(e) = V_e / 20 = det(J_e) / 120,  I != j
    //
    // THE CODE STORES THE LUMPED NODAL CONTRIBUTION AS
    //
    //     m_i^(e) = det(J_e) * mass_factor
    //
    // WITH THE STANDARD VALUE mass_factor = 1/24, THIS GIVES V_e/4.
    //
    // THERMAL CAPACITANCE IS
    //
    //     c_i^(e) = (rho cp)_e m_i^(e)
    //
    // THE ARRAYS M_diag AND MCONSIST STORE THE MATRIX CORRECTION
    //
    //     M_L - M_C
    //
    // USED BY THE CHARACTERISTIC FORMULATION:
    //
    //     DIAGONAL     m_i^(e) - V_e/10
    //     OFF-DIAGONAL            -V_e/20
    //
    // OUTPUT:
    //     s.Mdiag_real  ASSEMBLED LUMPED NODAL MASS
    //     s.elcoe_e     ELEMENT-NODE LUMPED MASS CONTRIBUTION
    //     s.elcoe2      INVERSE LUMPED NODAL MASS
    //     s.elcoe2p     INVERSE LUMPED NODAL THERMAL CAPACITANCE
    //     s.M_diag      DIAGONAL OF M_L - M_C
    //     s.Mconsist    OFF-DIAGONALS OF M_L - M_C
    // ================================
    void Preprocess::massMatrix(CBSStateSI& s)
    {
        validate_core_dimensions(s);

        s.Mdiag_real.fill(0.0);
        s.elcoe_e.fill(0.0);
        s.elcoe2.fill(0.0);
        s.elcoe2p.fill(0.0);
        s.M_diag.fill(0.0);
        s.Mconsist.fill(0.0);

        Array1D<Real> thermal_lumped;
        thermal_lumped.resize(s.cfg.npoin);
        thermal_lumped.fill(0.0);

        // EVERY RANK STORES ONLY OWNED TETRAHEDRA. THEREFORE EACH ELEMENT
        // CONTRIBUTION IS ASSEMBLED EXACTLY ONCE GLOBALLY.
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (s.detJ(ie) <= 0.0 || !std::isfinite(s.detJ(ie)))
            {
                throw std::runtime_error(
                    "Preprocess::massMatrix - invalid detJ at element "
                    + std::to_string(ie));
            }

            if (s.rho_cp_e(ie) <= 0.0 || !std::isfinite(s.rho_cp_e(ie)))
            {
                throw std::runtime_error(
                    "Preprocess::massMatrix - invalid rho*cp at element "
                    + std::to_string(ie));
            }

            const Real nodal_mass =
                s.detJ(ie) * s.cfg.mass_factor;

            const Real nodal_capacity =
                s.rho_cp_e(ie) * nodal_mass;

            const Real consistent_diag =
                s.detJ(ie) / 60.0;

            const Real correction_off =
                -s.detJ(ie) / 120.0;

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);

                s.Mdiag_real(ip) += nodal_mass;
                thermal_lumped(ip) += nodal_capacity;
                s.M_diag(ip) += consistent_diag;

                s.elcoe_e(
                    element_node_index(s, ie, in)) = nodal_mass;
            }

            const Int first_pair =
                (ie - 1) * s.cfg.gsdim + 1;

            for (Int ig = 0; ig < s.cfg.gsdim; ++ig)
            {
                s.Mconsist(first_pair + ig) = correction_off;
            }
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            // A RANK-OWNED TETRAHEDRON CAN CONTRIBUTE TO A NODE OWNED BY A
            // NEIGHBOURING RANK. SUCH CONTRIBUTIONS ARE STORED TEMPORARILY
            // IN THE LOCAL GHOST-NODE ENTRIES AND MUST BE ADDED TO THE OWNER.
            HaloExchange::sumGhostContributionsToOwners(
                s.Mdiag_real,
                s.partition_metadata);

            HaloExchange::sumGhostContributionsToOwners(
                thermal_lumped,
                s.partition_metadata);

            HaloExchange::sumGhostContributionsToOwners(
                s.M_diag,
                s.partition_metadata);

            // THE OWNER NOW CONTAINS THE COMPLETE SHARED-NODE COEFFICIENT.
            // BROADCAST IT BACK SO ALL GHOST COPIES CONTAIN IDENTICAL VALUES.
            HaloExchange::broadcastOwnedToGhosts(
                s.Mdiag_real,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                thermal_lumped,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.M_diag,
                s.partition_metadata);
        }
#else
        if (s.mpi_enabled)
        {
            throw std::runtime_error(
                "Preprocess::massMatrix - MPI state requires an MPI-enabled build");
        }
#endif

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (s.Mdiag_real(ip) <= 0.0 ||
                !std::isfinite(s.Mdiag_real(ip)))
            {
                throw std::runtime_error(
                    "Preprocess::massMatrix - non-positive lumped mass at node "
                    + std::to_string(ip));
            }

            if (thermal_lumped(ip) <= 0.0 ||
                !std::isfinite(thermal_lumped(ip)))
            {
                throw std::runtime_error(
                    "Preprocess::massMatrix - non-positive thermal capacitance at node "
                    + std::to_string(ip));
            }

            s.elcoe2(ip) =
                1.0 / s.Mdiag_real(ip);

            s.elcoe2p(ip) =
                1.0 / thermal_lumped(ip);

            s.M_diag(ip) =
                s.Mdiag_real(ip) - s.M_diag(ip);
        }
    }

    // ================================
    // BUILDS THE PERSISTENT NODAL MATERIAL-CONNECTIVITY MASK.
    //
    // EACH OWNED TETRAHEDRON CONTRIBUTES ONE BIT TO ALL FOUR OF ITS NODES:
    //
    //     node_touches_fluid = 1   mat_elem(e) == 0
    //     node_touches_solid = 2   mat_elem(e) > 0
    //
    // A CONFORMAL FLUID-SOLID INTERFACE NODE THEREFORE HAS MASK 3.
    //
    // IN DISTRIBUTED MEMORY, A SHARED NODE MAY SEE ITS FLUID TETRAHEDRA ON
    // ONE RANK AND ITS SOLID TETRAHEDRA ON ANOTHER RANK. GHOST CONTRIBUTIONS
    // ARE THEREFORE COMBINED ON THE OWNER WITH BITWISE OR AND THE COMPLETED
    // OWNER VALUE IS SUBSEQUENTLY BROADCAST TO ALL GHOST COPIES.
    // ================================
    void Preprocess::buildMaterialNodeMasks(CBSStateSI& s)
    {
        validate_core_dimensions(s);

        s.node_material_mask.fill(0);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            const Int material_bit =
                s.mat_elem(ie) == 0
                    ? CBSStateSI::node_touches_fluid
                    : CBSStateSI::node_touches_solid;

            for (Int in = 1; in <= s.cfg.nep; ++in)
            {
                const Int ip = s.intma(in, ie);

                if (ip < 1 || ip > s.cfg.npoin)
                {
                    throw std::runtime_error(
                        "Preprocess::buildMaterialNodeMasks - "
                        "element node is outside the local node range");
                }

                s.node_material_mask(ip) |= material_bit;
            }
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            HaloExchange::orGhostMasksToOwners(
                s.node_material_mask,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_material_mask,
                s.partition_metadata);
        }
#endif

        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Int mask = s.node_material_mask(ip);

            if (mask < CBSStateSI::node_touches_fluid ||
                mask >
                    (CBSStateSI::node_touches_fluid |
                     CBSStateSI::node_touches_solid))
            {
                throw std::runtime_error(
                    "Preprocess::buildMaterialNodeMasks - "
                    "invalid reconciled material mask at node "
                    + std::to_string(ip));
            }
        }
    }


    // ================================
    // CLASSIFIES EVERY TETRAHEDRAL FACE FOR THE CBS BOUNDARY CORRECTION TERMS.
    //
    //     FEDGE = 0   INTERIOR FACE
    //     FEDGE = 1   EXTERIOR FACE WITH STRONGLY PRESCRIBED VELOCITY
    //     FEDGE = 2   OTHER EXTERIOR FACE
    //
    // ONLY FACES LISTED IN THE BOUNDARY-FACE ARRAY ARE CHANGED FROM ZERO.
    // ================================
    void Preprocess::classifyFaceEdges(CBSStateSI& s)
    {
        validate_core_dimensions(s);
        validateBoundaryFlags(s);

        s.fedge.fill(0);

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int parent = s.iside(s.cfg.nsidpe, ib);
            const Int local_face = s.iside(s.cfg.nsidpl, ib);
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (parent < 1 || parent > s.cfg.nelem ||
                local_face < 1 || local_face > s.cfg.nsid)
            {
                throw std::runtime_error(
                    "Preprocess::classifyFaceEdges - boundary face number not assigned");
            }

            s.fedge(local_face, parent) =
                is_prescribed_velocity_face_bc(bc) ? 1 : 2;
        }
    }

    // ================================
    // CALCULATES THE CHARACTERISTIC LENGTH OF EVERY TETRAHEDRAL ELEMENT.
    //
    // FOR EACH FACE f, THE ALTITUDE FROM THE OPPOSITE VERTEX IS
    //
    //     h_f = 3 V_e / A_f
    //
    // SINCE det(J_e) = 6 V_e, THE CODE EVALUATES
    //
    //     h_f = [det(J_e) / 2] / A_f
    //
    // THE ELEMENT LENGTH IS THE MINIMUM OF THE FOUR ALTITUDES:
    //
    //     h_e = min_f(h_f)
    //
    // OUTPUT:
    //     s.alen_e(e)  MINIMUM TETRAHEDRAL ALTITUDE
    // ================================
    void Preprocess::elementSize(CBSStateSI& s)
    {
        validate_core_dimensions(s);

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            if (s.detJ(ie) <= 0.0 || !std::isfinite(s.detJ(ie)))
            {
                throw std::runtime_error(
                    "Preprocess::elementSize - invalid element volume at element "
                    + std::to_string(ie));
            }

            const Real three_volume = 0.5 * s.detJ(ie);
            Real hmin = std::numeric_limits<Real>::max();

            for (Int is = 1; is <= s.cfg.nsid; ++is)
            {
                const Real face_area = s.annxf(4, is, ie);

                if (face_area <= 0.0 || !std::isfinite(face_area))
                {
                    throw std::runtime_error(
                        "Preprocess::elementSize - invalid face area at element "
                        + std::to_string(ie)
                        + ", face "
                        + std::to_string(is));
                }

                const Real h = three_volume / face_area;
                hmin = std::min(hmin, h);
            }

            if (hmin <= 0.0 || !std::isfinite(hmin))
            {
                throw std::runtime_error(
                    "Preprocess::elementSize - invalid characteristic length at element "
                    + std::to_string(ie));
            }

            s.alen_e(ie) = hmin;
        }
    }

    // ================================
    // BUILDS THE NODAL NO-SLIP LIST FROM PHYSICAL WALL FACES AND THE CONFORMAL
    // FLUID-SOLID MATERIAL INTERFACE.
    //
    // BOUNDARY-WALL NODES ARE COLLECTED FROM NO-SLIP BOUNDARY FACES. THEIR
    // AREA-WEIGHTED FACE NORMALS ARE SUMMED AND THEN NORMALISED:
    //
    //     n_i = [sum_f A_f n_f] / |sum_f A_f n_f|
    //
    // A CONFORMAL CHT INTERFACE IS AN INTERNAL MESH SURFACE AND THEREFORE MAY
    // NOT APPEAR IN THE EXTERNAL BOUNDARY-FACE LIST. INTERFACE NODES ARE ALSO
    // DETECTED FROM MATERIAL ADJACENCY:
    //
    //     INTERFACE NODE = TOUCHES FLUID AND TOUCHES SOLID
    //
    // THESE NODES ARE ADDED TO wall_node_list SO THAT THE FLUID VELOCITY IS
    // CONSTRAINED TO ZERO AT THE SOLID SURFACE. INTERNAL INTERFACE NODES DO
    // NOT HAVE ONE UNIQUE EXTERNAL WALL NORMAL, SO ONLY THEIR NO-SLIP STATUS IS
    // REQUIRED HERE.
    //
    // OUTPUT:
    //     s.wall_node_list
    //     s.wall_node_norm
    //     s.cfg.npoin_wall
    // ================================
    void Preprocess::wallDetermination(CBSStateSI& s)
    {
        validate_core_dimensions(s);
        validateBoundaryFlags(s);

        const Int physical_wall_bit =
            CBSStateSI::node_on_physical_wall;

        const Int material_interface_bit =
            CBSStateSI::node_on_material_interface;

        const Int valid_wall_mask =
            physical_wall_bit |
            material_interface_bit;

        s.cfg.npoin_wall = 0;
        s.wall_node_list.fill(0);
        s.wall_node_norm.fill(0.0);
        s.node_wall_mask.fill(0);
        s.node_wall_normal_sum.fill(0.0);

        // -------------------------------------------------------------
        // RANK-LOCAL PHYSICAL-BOUNDARY CONTRIBUTION.
        //
        // PHYSICAL BOUNDARY FACES OCCUR EXACTLY ONCE IN THE DISTRIBUTED
        // MESH. THEIR NODAL FLAGS AND AREA-WEIGHTED NORMAL CONTRIBUTIONS
        // ARE INITIALLY ACCUMULATED ON THE RANK THAT OWNS THE FACE.
        // -------------------------------------------------------------
        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (!is_no_slip_wall_bc(bc))
            {
                continue;
            }

            const Real area = s.face_norm(4, ib);

            if (area <= 0.0 || !std::isfinite(area))
            {
                throw std::runtime_error(
                    "Preprocess::wallDetermination - "
                    "invalid physical-wall face area");
            }

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);

                if (ip < 1 || ip > s.cfg.npoin)
                {
                    throw std::runtime_error(
                        "Preprocess::wallDetermination - "
                        "physical-wall node out of range");
                }

                s.node_wall_mask(ip) |= physical_wall_bit;

                s.node_wall_normal_sum(1, ip) +=
                    s.face_norm(1, ib);

                s.node_wall_normal_sum(2, ip) +=
                    s.face_norm(2, ib);

                s.node_wall_normal_sum(3, ip) +=
                    s.face_norm(3, ib);
            }
        }

        // -------------------------------------------------------------
        // CONFORMAL CHT INTERFACES ARE DETECTED FROM THE PERSISTENT
        // MATERIAL-CONNECTIVITY MASK. THIS MASK WAS RECONCILED BEFORE
        // wallDetermination() WAS CALLED.
        // -------------------------------------------------------------
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (is_conformal_fluid_solid_interface_node(s, ip))
            {
                s.node_wall_mask(ip) |= material_interface_bit;
            }
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            // A SHARED NODE MAY BE MARKED BY A PHYSICAL WALL FACE OR MATERIAL
            // INTERFACE DETECTED ON A NEIGHBOURING RANK. COMBINE ALL WALL BITS
            // ON THE OWNER AND THEN BROADCAST THE FINAL CLASSIFICATION.
            HaloExchange::orGhostMasksToOwners(
                s.node_wall_mask,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_wall_mask,
                s.partition_metadata);

            // Sum ALL AREA-WEIGHTED PHYSICAL-WALL NORMAL CONTRIBUTIONS ON THE
            // OWNER AND COPY THE COMPLETE VECTOR BACK TO EVERY GHOST.
            HaloExchange::sumGhostContributionsToOwners(
                s.node_wall_normal_sum,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_wall_normal_sum,
                s.partition_metadata);
        }
#endif

        Int material_interface_nodes_added = 0;

        // -------------------------------------------------------------
        // REBUILD THE RANK-LOCAL WALL LIST AFTER owner/ghost
        // RECONCILIATION. EVERY LOCAL COPY OF A SHARED NODE THEREFORE RECEIVES
        // THE SAME WALL CLASSIFICATION AND PHYSICAL-WALL NORMAL.
        // -------------------------------------------------------------
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Int wall_mask = s.node_wall_mask(ip);

            if (wall_mask < 0 || wall_mask > valid_wall_mask)
            {
                throw std::runtime_error(
                    "Preprocess::wallDetermination - "
                    "invalid reconciled wall mask at node "
                    + std::to_string(ip));
            }

            if (wall_mask == 0)
            {
                continue;
            }

            ++s.cfg.npoin_wall;

            const Int iw = s.cfg.npoin_wall;
            s.wall_node_list(iw) = ip;

            const bool physical_wall =
                (wall_mask & physical_wall_bit) != 0;

            const bool material_interface =
                (wall_mask & material_interface_bit) != 0;

            if (material_interface && !physical_wall)
            {
                ++material_interface_nodes_added;
            }

            const Real nx = s.node_wall_normal_sum(1, ip);
            const Real ny = s.node_wall_normal_sum(2, ip);
            const Real nz = s.node_wall_normal_sum(3, ip);

            if (!std::isfinite(nx) ||
                !std::isfinite(ny) ||
                !std::isfinite(nz))
            {
                throw std::runtime_error(
                    "Preprocess::wallDetermination - "
                    "non-finite reconciled wall normal");
            }

            const Real length =
                std::sqrt(nx * nx + ny * ny + nz * nz);

            if (physical_wall && length > 0.0)
            {
                s.wall_node_norm(1, iw) = nx / length;
                s.wall_node_norm(2, iw) = ny / length;
                s.wall_node_norm(3, iw) = nz / length;
            }
            else
            {
                // INTERFACE-ONLY NODES HAVE NO EXTERNAL BOUNDARY NORMAL.
                // AT GEOMETRIC CORNERS, PHYSICAL-FACE CONTRIBUTIONS CAN ALSO
                // CANCEL. PRESERVE THE ESTABLISHED ZERO-VECTOR BEHAVIOUR.
                s.wall_node_norm(1, iw) = 0.0;
                s.wall_node_norm(2, iw) = 0.0;
                s.wall_node_norm(3, iw) = 0.0;
            }
        }

        // THESE ARE MEANINGFUL GLOBAL VALUES ONLY IN A SERIAL CALCULATION.
        // DISTRIBUTED GLOBAL TOTALS ARE PRINTED
        if (!s.mpi_enabled)
        {
            std::cout
                << "Wall/interface no-slip nodes detected: "
                << s.cfg.npoin_wall << "\n"
                << "Conformal material-interface nodes added to "
                   "no-slip list: "
                << material_interface_nodes_added << "\n";
        }
    }


    // ================================
    // NORMALISES THE FINAL DISCRETE BC 511 INLET PROFILE TO THE REQUESTED
    // MASS-FLOW RATE.
    //
    // FOR ONE LINEAR TRIANGULAR BOUNDARY FACE f,
    //
    //     integral_f u_h . n_f dA
    //         = (1/3) sum_{a=1}^3 u_a . (A_f n_f)
    //
    // THE FINAL PRIORITY-RESOLVED NODAL STATE IS USED. ACTIVE BC 511 NODES
    // CARRY THE UNIT INWARD PROFILE
    //
    //     phi_i = -n_i,
    //
    // WHILE wall/material/interface OVERRIDES REMAIN ZERO. ANY NON-ZERO
    // HIGHER-PRIORITY VELOCITY ON A BC 511 NODE IS TREATED AS A FIXED FLUX
    // CONTRIBUTION. THE SCALAR AMPLITUDE U IS THEREFORE CALCULATED FROM
    //
    //     m_dot_target = m_dot_fixed + C_h U,
    //
    // WHERE C_h IS ASSEMBLED FROM THE ACTUAL P1 FACE INTERPOLATION. THIS MAKES
    // THE IMPOSED MASS FLOW INDEPENDENT OF HOW MANY INLET-RIM NODES ARE REMOVED
    // BY THE FINAL NO-SLIP PRIORITY.
    //
    // OUTPUTS:
    //     s.cfg.inlet_u_from_massflow
    //     s.node_velocity_bc_value(1:3, ACTIVE BC 511 NODES)
    // ================================
    void Preprocess::computeMassFlowInletVelocity(CBSStateSI& s)
    {
        validateBoundaryFlags(s);

        if (s.cfg.mass_flow_inlet_enabled < 1)
        {
            return;
        }

        if (s.cfg.inlet_density <= 0.0 ||
            !std::isfinite(s.cfg.inlet_density))
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "inlet density must be positive");
        }

        if (s.cfg.inlet_mass_flow_rate <= 0.0 ||
            !std::isfinite(s.cfg.inlet_mass_flow_rate))
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "target inlet mass-flow rate must be positive");
        }

        if (s.cfg.nsidp != 3)
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "BC 511 discrete normalisation requires triangular faces");
        }

        const Real face_weight =
            1.0 / static_cast<Real>(s.cfg.nsidp);

        Real local_geometric_area = 0.0;
        Real local_profile_area = 0.0;
        Real local_fixed_volume_flow = 0.0;
        Int local_inlet_faces = 0;

        // EACH PHYSICAL BC 511 FACE OCCURS ON EXACTLY ONE PARTITION. SHARED
        // NODAL STATE HAS ALREADY BEEN RECONCILED BY
        // buildVelocityBoundaryState().
        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (!is_mass_flow_inlet_bc(bc))
            {
                continue;
            }

            const Real area = s.face_norm(4, ib);

            if (area <= 0.0 ||
                !std::isfinite(area) ||
                !std::isfinite(s.face_norm(1, ib)) ||
                !std::isfinite(s.face_norm(2, ib)) ||
                !std::isfinite(s.face_norm(3, ib)))
            {
                throw std::runtime_error(
                    "Preprocess::computeMassFlowInletVelocity - "
                    "invalid BC 511 face geometry");
            }

            local_geometric_area += area;
            ++local_inlet_faces;

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);

                if (ip < 1 || ip > s.cfg.npoin)
                {
                    throw std::runtime_error(
                        "Preprocess::computeMassFlowInletVelocity - "
                        "BC 511 node is outside the local node range");
                }

                const Int active =
                    s.node_massflow_profile_active(ip);

                if (active < 0 || active > 1)
                {
                    throw std::runtime_error(
                        "Preprocess::computeMassFlowInletVelocity - "
                        "invalid BC 511 profile-support flag");
                }

                if (active != 0)
                {
                    // UNIT INWARD PROFILE: phi_i = -n_i. BECAUSE face_norm
                    // STORES A_f n_f, THE LEADING MINUS SIGN CONVERTS THE
                    // OUTWARD SURFACE FLUX INTO POSITIVE INWARD FLOW.
                    const Real profile_projection =
                        -s.node_inlet_normal(1, ip) *
                            s.face_norm(1, ib) +
                        -s.node_inlet_normal(2, ip) *
                            s.face_norm(2, ib) +
                        -s.node_inlet_normal(3, ip) *
                            s.face_norm(3, ib);

                    if (!std::isfinite(profile_projection))
                    {
                        throw std::runtime_error(
                            "Preprocess::computeMassFlowInletVelocity - "
                            "non-finite BC 511 profile projection");
                    }

                    local_profile_area -=
                        face_weight * profile_projection;
                }
                else
                {
                    // PRESERVE ANY NON-ZERO HIGHER-PRIORITY VELOCITY EXACTLY.
                    const Real fixed_projection =
                        s.node_velocity_bc_value(1, ip) *
                            s.face_norm(1, ib) +
                        s.node_velocity_bc_value(2, ip) *
                            s.face_norm(2, ib) +
                        s.node_velocity_bc_value(3, ip) *
                            s.face_norm(3, ib);

                    if (!std::isfinite(fixed_projection))
                    {
                        throw std::runtime_error(
                            "Preprocess::computeMassFlowInletVelocity - "
                            "non-finite fixed BC 511 flux contribution");
                    }

                    local_fixed_volume_flow -=
                        face_weight * fixed_projection;
                }
            }
        }

        Real geometric_area = local_geometric_area;
        Real profile_area = local_profile_area;
        Real fixed_volume_flow = local_fixed_volume_flow;
        Int inlet_faces = local_inlet_faces;

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            const Real local_metrics[3] =
            {
                local_geometric_area,
                local_profile_area,
                local_fixed_volume_flow
            };

            Real global_metrics[3] = {0.0, 0.0, 0.0};

            const int metric_error =
                MPI_Allreduce(
                    local_metrics,
                    global_metrics,
                    3,
                    MPI_DOUBLE,
                    MPI_SUM,
                    MPI_COMM_WORLD);

            if (metric_error != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    "Preprocess::computeMassFlowInletVelocity - "
                    "MPI_Allreduce failed for BC 511 metrics");
            }

            geometric_area = global_metrics[0];
            profile_area = global_metrics[1];
            fixed_volume_flow = global_metrics[2];

            const int face_error =
                MPI_Allreduce(
                    &local_inlet_faces,
                    &inlet_faces,
                    1,
                    MPI_INT,
                    MPI_SUM,
                    MPI_COMM_WORLD);

            if (face_error != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    "Preprocess::computeMassFlowInletVelocity - "
                    "MPI_Allreduce failed for BC 511 face count");
            }
        }
#endif

        if (inlet_faces < 1)
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "mass-flow inlet enabled but no BC 511 faces were found");
        }

        if (geometric_area <= 0.0 ||
            !std::isfinite(geometric_area))
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "global geometric inlet area is invalid");
        }

        if (profile_area <= 0.0 ||
            !std::isfinite(profile_area))
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "final BC 511 P1 profile has zero or invalid support");
        }

        if (profile_area >
            geometric_area * (1.0 + 1.0e-10))
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "discrete BC 511 support exceeds geometric inlet area");
        }

        const Real fixed_mass_flow =
            s.cfg.inlet_density * fixed_volume_flow;

        const Real required_profile_mass_flow =
            s.cfg.inlet_mass_flow_rate - fixed_mass_flow;

        const Real profile_mass_coefficient =
            s.cfg.inlet_density * profile_area;

        if (required_profile_mass_flow <= 0.0 ||
            !std::isfinite(required_profile_mass_flow) ||
            profile_mass_coefficient <= 0.0 ||
            !std::isfinite(profile_mass_coefficient))
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "target flow cannot be represented by the active BC 511 profile");
        }

        s.cfg.inlet_u_from_massflow =
            required_profile_mass_flow /
            profile_mass_coefficient;

        if (s.cfg.inlet_u_from_massflow <= 0.0 ||
            !std::isfinite(s.cfg.inlet_u_from_massflow))
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "computed BC 511 profile amplitude is invalid");
        }

        // SCALE ONLY THE FINAL PRIORITY-RESOLVED BC 511 PROFILE SUPPORT.
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (s.node_massflow_profile_active(ip) == 0)
            {
                continue;
            }

            s.node_velocity_bc_value(1, ip) =
                -s.cfg.inlet_u_from_massflow *
                s.node_inlet_normal(1, ip);

            s.node_velocity_bc_value(2, ip) =
                -s.cfg.inlet_u_from_massflow *
                s.node_inlet_normal(2, ip);

            s.node_velocity_bc_value(3, ip) =
                -s.cfg.inlet_u_from_massflow *
                s.node_inlet_normal(3, ip);
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            // OWNERS REMAIN AUTHORITATIVE FOR THE COMPLETED PRESCRIBED STATE.
            HaloExchange::broadcastOwnedToGhosts(
                s.node_velocity_bc_value,
                s.partition_metadata);
        }
#endif

        // INDEPENDENTLY INTEGRATE THE COMPLETED P1 BOUNDARY FIELD.
        Real local_integrated_mass_flow = 0.0;

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (!is_mass_flow_inlet_bc(bc))
            {
                continue;
            }

            Real nodal_projection_sum = 0.0;

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);

                nodal_projection_sum +=
                    s.node_velocity_bc_value(1, ip) *
                        s.face_norm(1, ib) +
                    s.node_velocity_bc_value(2, ip) *
                        s.face_norm(2, ib) +
                    s.node_velocity_bc_value(3, ip) *
                        s.face_norm(3, ib);
            }

            local_integrated_mass_flow -=
                s.cfg.inlet_density *
                face_weight *
                nodal_projection_sum;
        }

        Real integrated_mass_flow =
            local_integrated_mass_flow;

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            const int verification_error =
                MPI_Allreduce(
                    &local_integrated_mass_flow,
                    &integrated_mass_flow,
                    1,
                    MPI_DOUBLE,
                    MPI_SUM,
                    MPI_COMM_WORLD);

            if (verification_error != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    "Preprocess::computeMassFlowInletVelocity - "
                    "MPI_Allreduce failed for BC 511 verification");
            }
        }
#endif

        const Real relative_error =
            std::abs(
                integrated_mass_flow -
                s.cfg.inlet_mass_flow_rate) /
            std::abs(s.cfg.inlet_mass_flow_rate);

        if (!std::isfinite(relative_error) ||
            relative_error > 1.0e-10)
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "discrete BC 511 mass-flow verification failed");
        }

        long long local_topological_nodes = 0;
        long long local_active_nodes = 0;

        const auto count_node = [&](Int ip)
        {
            if (s.node_massflow_inlet(ip) != 0)
            {
                ++local_topological_nodes;
            }

            if (s.node_massflow_profile_active(ip) != 0)
            {
                ++local_active_nodes;
            }
        };

        if (s.mpi_enabled)
        {
            for (const Int ip : s.owned_nodes)
            {
                count_node(ip);
            }
        }
        else
        {
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                count_node(ip);
            }
        }

        long long topological_nodes = local_topological_nodes;
        long long active_nodes = local_active_nodes;

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            const long long local_counts[2] =
            {
                local_topological_nodes,
                local_active_nodes
            };

            long long global_counts[2] = {0, 0};

            const int count_error =
                MPI_Allreduce(
                    local_counts,
                    global_counts,
                    2,
                    MPI_LONG_LONG,
                    MPI_SUM,
                    MPI_COMM_WORLD);

            if (count_error != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    "Preprocess::computeMassFlowInletVelocity - "
                    "MPI_Allreduce failed for BC 511 node counts");
            }

            topological_nodes = global_counts[0];
            active_nodes = global_counts[1];
        }
#endif

        if (active_nodes < 1 ||
            active_nodes > topological_nodes)
        {
            throw std::runtime_error(
                "Preprocess::computeMassFlowInletVelocity - "
                "invalid global BC 511 profile-support inventory");
        }

        if (!s.mpi_enabled || s.mpi_rank == 0)
        {
            const std::ios::fmtflags old_flags =
                std::cout.flags();

            const std::streamsize old_precision =
                std::cout.precision();

            std::cout
                << std::scientific
                << std::setprecision(12)
                << "Mass-flow inlet faces              : "
                << inlet_faces << "\n"
                << "Mass-flow geometric area           : "
                << geometric_area << "\n"
                << "Mass-flow active P1 support area    : "
                << profile_area << "\n"
                << "Mass-flow fixed-priority contribution: "
                << fixed_mass_flow << "\n"
                << "Mass-flow topological inlet nodes   : "
                << topological_nodes << "\n"
                << "Mass-flow active profile nodes      : "
                << active_nodes << "\n"
                << "Mass-flow overridden inlet nodes    : "
                << (topological_nodes - active_nodes) << "\n"
                << "Mass-flow profile amplitude         : "
                << s.cfg.inlet_u_from_massflow << "\n"
                << "Mass-flow requested                 : "
                << s.cfg.inlet_mass_flow_rate << "\n"
                << "Mass-flow integrated P1 verification: "
                << integrated_mass_flow << "\n"
                << "Mass-flow relative verification error: "
                << relative_error << "\n";

            std::cout.flags(old_flags);
            std::cout.precision(old_precision);
        }
    }

    // ================================
    // BUILDS THE PERSISTENT DISTRIBUTED NODAL VELOCITY-BOUNDARY STATE.
    //
    // RANK-LOCAL PHYSICAL BOUNDARY FACES FIRST CONTRIBUTE INTEGER
    // CLASSIFICATION BITS AND, FOR BC 511, AREA-WEIGHTED OUTWARD NORMALS:
    //
    //     N_i = sum_{f INCIDENT ON i} A_f n_f
    //
    // SHARED-NODE INTEGER CLASSIFICATIONS ARE RECONCILED WITH BITWISE OR.
    // SHARED-NODE NORMAL CONTRIBUTIONS ARE RECONCILED WITH SUMMATION.
    //
    // THE FINAL STRONG VELOCITY PRIORITY IS:
    //
    //     ORDINARY PRESCRIBED VELOCITY
    //         -> PHYSICAL NO-SLIP WALL
    //         -> MOVING-WALL BC 500
    //         -> material-solid/interface NO-SLIP
    //
    // PRESSURE-OUTLET AND SYMMETRY MEMBERSHIP ARE RETAINED SEPARATELY BECAUSE
    // NEITHER REPRESENTS A FIXED THREE-COMPONENT VELOCITY VALUE.
    // ================================
    void Preprocess::buildVelocityBoundaryState(CBSStateSI& s)
    {
        validate_core_dimensions(s);
        validateBoundaryFlags(s);

        // RANK-INDEPENDENT BOUNDARY CANDIDATE BITS. THESE ARE COMBINED ON
        // SHARED-NODE OWNERS WITH BITWISE OR.
        constexpr Int candidate_moving_wall = 1 << 0;
        constexpr Int candidate_bc_503 = 1 << 1;
        constexpr Int candidate_bc_507 = 1 << 2;
        constexpr Int candidate_bc_508 = 1 << 3;
        constexpr Int candidate_bc_510 = 1 << 4;
        constexpr Int candidate_bc_511 = 1 << 5;
        constexpr Int candidate_pressure_outlet = 1 << 6;
        constexpr Int candidate_symmetry = 1 << 7;

        const Int ordinary_prescribed_mask =
            candidate_bc_503 |
            candidate_bc_507 |
            candidate_bc_508 |
            candidate_bc_510 |
            candidate_bc_511;

        Array1D<Int> candidate_mask;
        candidate_mask.resize(s.cfg.npoin);
        candidate_mask.fill(0);

        s.node_velocity_bc_type.fill(
            CBSStateSI::velocity_bc_free);

        s.node_velocity_bc_priority.fill(
            CBSStateSI::velocity_priority_free);

        s.node_velocity_bc_value.fill(0.0);
        s.node_inlet_normal_sum.fill(0.0);
        s.node_inlet_normal.fill(0.0);

        s.node_massflow_inlet.fill(0);
        s.node_massflow_profile_active.fill(0);
        s.node_pressure_outlet.fill(0);
        s.node_symmetry.fill(0);
        s.node_outlet_normal.fill(0.0);

        // -------------------------------------------------------------
        // RANK-LOCAL PHYSICAL-BOUNDARY CONTRIBUTIONS.
        //
        // EVERY PHYSICAL BOUNDARY TRIANGLE OCCURS ON EXACTLY ONE RANK.
        // ITS NODES MAY NEVERTHELESS BE OWNED BY ANOTHER RANK.
        // -------------------------------------------------------------
        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            Int boundary_bit = 0;

            if (bc == s.cfg.bc_adiabatic_prescribed_velocity)
            {
                boundary_bit = candidate_moving_wall;
            }
            else if (
                bc == s.cfg.bc_temperature_zero_prescribed_velocity)
            {
                boundary_bit = candidate_bc_503;
            }
            else if (bc == s.cfg.bc_bfs_parabolic_inlet)
            {
                boundary_bit = candidate_bc_507;
            }
            else if (bc == s.cfg.bc_parabolic_inlet)
            {
                boundary_bit = candidate_bc_508;
            }
            else if (bc == s.cfg.bc_velocity_temperature_inlet)
            {
                boundary_bit = candidate_bc_510;
            }
            else if (bc == s.cfg.bc_massflow_temperature_inlet)
            {
                boundary_bit = candidate_bc_511;
            }
            else if (bc == s.cfg.bc_pressure_outlet)
            {
                boundary_bit = candidate_pressure_outlet;
            }
            else if (bc == s.cfg.bc_symmetry_no_flux)
            {
                boundary_bit = candidate_symmetry;
            }
            else
            {
                // NO-SLIP STATE IS ALREADY REPRESENTED BY node_wall_mask.
                // MATERIAL-SOLID STATE IS REPRESENTED BY node_material_mask.
                // BC 504 AND BC 902 DO NOT IMPOSE STRONG VELOCITY VALUES.
                continue;
            }

            const bool massflow_face =
                bc == s.cfg.bc_massflow_temperature_inlet;

            if (massflow_face)
            {
                const Real area = s.face_norm(4, ib);

                if (area <= 0.0 ||
                    !std::isfinite(area) ||
                    !std::isfinite(s.face_norm(1, ib)) ||
                    !std::isfinite(s.face_norm(2, ib)) ||
                    !std::isfinite(s.face_norm(3, ib)))
                {
                    throw std::runtime_error(
                        "Preprocess::buildVelocityBoundaryState - "
                        "invalid BC 511 face normal");
                }
            }

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);

                if (ip < 1 || ip > s.cfg.npoin)
                {
                    throw std::runtime_error(
                        "Preprocess::buildVelocityBoundaryState - "
                        "boundary node is outside the local node range");
                }

                candidate_mask(ip) |= boundary_bit;

                if (bc == s.cfg.bc_pressure_outlet)
                {
                    // AREA-WEIGHTED OUTWARD OUTLET NORMAL, A_f n_f
                    for (Int d = 1; d <= s.cfg.ndim; ++d)
                    {
                        s.node_outlet_normal(d, ip) += s.face_norm(d, ib);
                    }
                }

                if (massflow_face)
                {
                    // face_norm(1:3,ib) ALREADY STORES A_f n_f.
                    s.node_inlet_normal_sum(1, ip) +=
                        s.face_norm(1, ib);

                    s.node_inlet_normal_sum(2, ip) +=
                        s.face_norm(2, ib);

                    s.node_inlet_normal_sum(3, ip) +=
                        s.face_norm(3, ib);
                }
            }
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            // RECONCILE BOUNDARY MEMBERSHIP ON SHARED-NODE OWNERS.
            HaloExchange::orGhostMasksToOwners(
                candidate_mask,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                candidate_mask,
                s.partition_metadata);

            // RECONCILE ALL BC 511 AREA-WEIGHTED NORMAL CONTRIBUTIONS.
            HaloExchange::sumGhostContributionsToOwners(
                s.node_inlet_normal_sum,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_inlet_normal_sum,
                s.partition_metadata);

            // RECONCILE THE OUTLET NORMAL: AN OUTLET NODE MAY BORDER OUTLET
            // FACES CARRIED BY SEVERAL RANKS.
            HaloExchange::sumGhostContributionsToOwners(
                s.node_outlet_normal,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_outlet_normal,
                s.partition_metadata);
        }
#else
        if (s.mpi_enabled)
        {
            throw std::runtime_error(
                "Preprocess::buildVelocityBoundaryState - "
                "MPI state requires an MPI-enabled build");
        }
#endif

        const auto count_bits = [](Int value) -> Int
        {
            Int count = 0;

            while (value != 0)
            {
                count += value & 1;
                value >>= 1;
            }

            return count;
        };

        // BC 507: LEGACY POLYNOMIAL OR CBS3D_INLET_PROFILE TABLE.
        // EVERY RANK LOADS THE TABLE HERE, NOT ONLY THE RANKS THAT OWN
        // INLET NODES: A BAD FILE THEN FAILS ON ALL RANKS (NO HANG IN A LATER
        // COLLECTIVE) AND RANK 0 REPORTS IT.
        (void) BfsInletProfile::tabulated();

        const auto bfs_profile = [](Real y) -> Real
        {
            return BfsInletProfile::u(y);
        };

        const auto rectangular_profile = [](Real y) -> Real
        {
            return 6.0 * y * (1.0 - y);
        };

        // -------------------------------------------------------------
        // DERIVE THE COMPLETE NODAL STATE FROM RECONCILED INPUT MASKS.
        // -------------------------------------------------------------
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Int candidates = candidate_mask(ip);

            const bool has_moving_wall =
                (candidates & candidate_moving_wall) != 0;

            const bool has_bc_503 =
                (candidates & candidate_bc_503) != 0;

            const bool has_bc_507 =
                (candidates & candidate_bc_507) != 0;

            const bool has_bc_508 =
                (candidates & candidate_bc_508) != 0;

            const bool has_bc_510 =
                (candidates & candidate_bc_510) != 0;

            const bool has_bc_511 =
                (candidates & candidate_bc_511) != 0;

            const bool has_pressure_outlet =
                (candidates & candidate_pressure_outlet) != 0;

            const bool has_symmetry =
                (candidates & candidate_symmetry) != 0;

            s.node_massflow_inlet(ip) =
                has_bc_511 ? 1 : 0;

            s.node_pressure_outlet(ip) =
                has_pressure_outlet ? 1 : 0;

            s.node_symmetry(ip) =
                has_symmetry ? 1 : 0;

            // UNIT OUTWARD OUTLET NORMAL (ZERO AWAY FROM OUTLETS).
            {
                Real mag2 = 0.0;
                for (Int d = 1; d <= s.cfg.ndim; ++d)
                {
                    mag2 += s.node_outlet_normal(d, ip) *
                            s.node_outlet_normal(d, ip);
                }
                const Real mag = std::sqrt(mag2);
                if (has_pressure_outlet && mag > 0.0 && std::isfinite(mag))
                {
                    for (Int d = 1; d <= s.cfg.ndim; ++d)
                    {
                        s.node_outlet_normal(d, ip) /= mag;
                    }
                }
                else
                {
                    for (Int d = 1; d <= s.cfg.ndim; ++d)
                    {
                        s.node_outlet_normal(d, ip) = 0.0;
                    }
                }
            }

            // ---------------------------------------------------------
            // NORMALISE THE GLOBALLY ASSEMBLED BC 511 NODAL NORMAL.
            // ---------------------------------------------------------
            if (has_bc_511)
            {
                const Real nx =
                    s.node_inlet_normal_sum(1, ip);

                const Real ny =
                    s.node_inlet_normal_sum(2, ip);

                const Real nz =
                    s.node_inlet_normal_sum(3, ip);

                const Real magnitude =
                    std::sqrt(
                        nx * nx +
                        ny * ny +
                        nz * nz);

                if (!std::isfinite(magnitude) ||
                    magnitude <= 1.0e-14)
                {
                    const Size local_index =
                        static_cast<Size>(ip);

                    long long global_node = -1;
                    Int owner_rank = -1;

                    if (local_index <
                        s.partition_metadata.local_to_global_node.size())
                    {
                        global_node = static_cast<long long>(
                            s.partition_metadata
                                .local_to_global_node[local_index]);
                    }

                    if (local_index <
                        s.partition_metadata.node_owner_rank.size())
                    {
                        owner_rank =
                            s.partition_metadata
                                .node_owner_rank[local_index];
                    }

                    std::cerr
                        << std::scientific
                        << std::setprecision(17)
                        << "DD-2D1A-2 BC 511 normal diagnostic:"
                        << " rank=" << s.mpi_rank
                        << " local_node=" << ip
                        << " global_node=" << global_node
                        << " owner_rank=" << owner_rank
                        << " candidate_mask=" << candidates
                        << " normal_sum=("
                        << nx << ","
                        << ny << ","
                        << nz << ")"
                        << " magnitude=" << magnitude
                        << " threshold=1.00000000000000000e-14"
                        << "\n";

                    throw std::runtime_error(
                        "Preprocess::buildVelocityBoundaryState - "
                        "BC 511 node has a zero or invalid resultant normal");
                }

                s.node_inlet_normal(1, ip) = nx / magnitude;
                s.node_inlet_normal(2, ip) = ny / magnitude;
                s.node_inlet_normal(3, ip) = nz / magnitude;
            }

            const Int material_mask =
                s.node_material_mask(ip);

            const Int valid_material_mask =
                CBSStateSI::node_touches_fluid |
                CBSStateSI::node_touches_solid;

            if (material_mask < CBSStateSI::node_touches_fluid ||
                material_mask > valid_material_mask)
            {
                throw std::runtime_error(
                    "Preprocess::buildVelocityBoundaryState - "
                    "invalid material node mask");
            }

            const Int wall_mask =
                s.node_wall_mask(ip);

            const Int valid_wall_mask =
                CBSStateSI::node_on_physical_wall |
                CBSStateSI::node_on_material_interface;

            if (wall_mask < 0 || wall_mask > valid_wall_mask)
            {
                throw std::runtime_error(
                    "Preprocess::buildVelocityBoundaryState - "
                    "invalid wall node mask");
            }

            const bool touches_solid =
                (material_mask &
                 CBSStateSI::node_touches_solid) != 0;

            const bool physical_wall =
                (wall_mask &
                 CBSStateSI::node_on_physical_wall) != 0;

            const Int ordinary_count =
                count_bits(
                    candidates &
                    ordinary_prescribed_mask);

            // ---------------------------------------------------------
            // PRIORITY 4: SOLID-ONLY AND FLUID-SOLID INTERFACE NODES.
            // ---------------------------------------------------------
            if (touches_solid)
            {
                s.node_velocity_bc_type(ip) =
                    CBSStateSI::velocity_bc_noslip;

                s.node_velocity_bc_priority(ip) =
                    CBSStateSI::velocity_priority_material_solid;
            }

            // ---------------------------------------------------------
            // PRIORITY 3: MOVING WALL BC 500.

            else if (has_moving_wall)
            {
                s.node_velocity_bc_type(ip) =
                    CBSStateSI::velocity_bc_moving_wall;

                s.node_velocity_bc_priority(ip) =
                    CBSStateSI::velocity_priority_moving_wall;

                s.node_velocity_bc_value(1, ip) =
                    s.cfg.inlet_u;

                s.node_velocity_bc_value(2, ip) =
                    s.cfg.inlet_v;

                s.node_velocity_bc_value(3, ip) =
                    s.cfg.inlet_w;
            }

            // ---------------------------------------------------------
            // PRIORITY 2: PHYSICAL NO-SLIP WALL.
            // ---------------------------------------------------------
            else if (physical_wall)
            {
                s.node_velocity_bc_type(ip) =
                    CBSStateSI::velocity_bc_noslip;

                s.node_velocity_bc_priority(ip) =
                    CBSStateSI::velocity_priority_physical_wall;
            }

            // ---------------------------------------------------------
            // PRIORITY 1: ORDINARY PRESCRIBED VELOCITY.
            // ---------------------------------------------------------
            else if (ordinary_count > 0)
            {
                if (ordinary_count != 1)
                {
                    throw std::runtime_error(
                        "Preprocess::buildVelocityBoundaryState - "
                        "multiple ordinary prescribed-velocity families "
                        "remain active at one unconstrained node");
                }

                s.node_velocity_bc_type(ip) =
                    CBSStateSI::velocity_bc_prescribed;

                s.node_velocity_bc_priority(ip) =
                    CBSStateSI::velocity_priority_prescribed;

                if (has_bc_503)
                {
                    s.node_velocity_bc_value(1, ip) = 1.0;
                }
                else if (has_bc_507)
                {
                    s.node_velocity_bc_value(1, ip) =
                        bfs_profile(s.coord(2, ip));
                }
                else if (has_bc_508)
                {
                    s.node_velocity_bc_value(1, ip) =
                        rectangular_profile(s.coord(2, ip));
                }
                else if (has_bc_510)
                {
                    s.node_velocity_bc_value(1, ip) =
                        s.cfg.inlet_u;

                    s.node_velocity_bc_value(2, ip) =
                        s.cfg.inlet_v;

                    s.node_velocity_bc_value(3, ip) =
                        s.cfg.inlet_w;
                }
                else if (has_bc_511)
                {
                    if (s.cfg.mass_flow_inlet_enabled > 0)
                    {
                        // THE FINAL PRIORITY HAS LEFT BC 511 ACTIVE AT THIS
                        // NODE. STORE A UNIT INWARD PROFILE; THE DISCRETE
                        // NORMALISATION ROUTINE SCALES IT AFTER ALL ACTIVE AND
                        // OVERRIDDEN INLET NODES ARE KNOWN.
                        s.node_massflow_profile_active(ip) = 1;

                        s.node_velocity_bc_value(1, ip) =
                            -s.node_inlet_normal(1, ip);

                        s.node_velocity_bc_value(2, ip) =
                            -s.node_inlet_normal(2, ip);

                        s.node_velocity_bc_value(3, ip) =
                            -s.node_inlet_normal(3, ip);
                    }
                    else
                    {
                        s.node_velocity_bc_value(1, ip) =
                            s.cfg.inlet_u;

                        s.node_velocity_bc_value(2, ip) =
                            s.cfg.inlet_v;

                        s.node_velocity_bc_value(3, ip) =
                            s.cfg.inlet_w;
                    }
                }
            }

            for (Int idim = 1;
                 idim <= s.cfg.ndim;
                 ++idim)
            {
                if (!std::isfinite(
                        s.node_velocity_bc_value(idim, ip)) ||
                    !std::isfinite(
                        s.node_inlet_normal(idim, ip)) ||
                    !std::isfinite(
                        s.node_inlet_normal_sum(idim, ip)))
                {
                    throw std::runtime_error(
                        "Preprocess::buildVelocityBoundaryState - "
                        "non-finite persistent nodal boundary state");
                }
            }
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            // THE OWNER IS AUTHORITATIVE FOR THE COMPLETED PERSISTENT STATE.
            HaloExchange::broadcastOwnedToGhosts(
                s.node_velocity_bc_type,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_velocity_bc_priority,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_velocity_bc_value,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_inlet_normal,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_massflow_inlet,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_massflow_profile_active,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_pressure_outlet,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_symmetry,
                s.partition_metadata);
        }
#endif
    }


    // ================================
    // INITIALISES THE SCALAR NODAL VELOCITY MAGNITUDE:
    //
    //     |u_i| = sqrt(u_i^2 + v_i^2 + w_i^2 + EPSILON)
    //
    // WHERE EPSILON = 10^(-16) PREVENTS AN EXACTLY ZERO SQUARE-ROOT ARGUMENT.
    // THE SAME VALUE IS COPIED TO velocity_old FOR THE FIRST RESIDUAL UPDATE.
    // ================================
    void Preprocess::initialiseVelocityMagnitude(CBSStateSI& s)
    {
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            s.velocity(ip) = std::sqrt(
                s.unkno(1, ip) * s.unkno(1, ip) +
                s.unkno(2, ip) * s.unkno(2, ip) +
                s.unkno(3, ip) * s.unkno(3, ip) +
                1.0e-16);

            s.velocity_old(ip) = s.velocity(ip);
        }
    }

    // ================================
    // BUILDS THE LIST OF NODES WITH PRESCRIBED PRESSURE.
    //
    // ALL NODES ON BC 520 PRESSURE-OUTLET FACES ARE ADDED ONCE, PROVIDED THEY
    // ARE CONNECTED TO THE FLUID DOMAIN. THEIR PRESCRIBED VALUE IS
    //
    //     p_i = outlet_pressure_gauge
    //
    // IF THE MESH CONTAINS NO PRESSURE-OUTLET FACE, ONE FLUID-CONNECTED NODE
    // IS SELECTED TO REMOVE THE CONSTANT-PRESSURE NULL SPACE. THE REQUESTED
    // PNODE IS USED WHEN VALID; OTHERWISE THE FIRST FLUID-CONNECTED NODE IS
    // SELECTED.
    //
    // OUTPUT:
    //     s.bc_list
    //     s.bc_values
    //     s.cfg.bc_fixed
    // ================================
    void Preprocess::detectPressureBoundaryNodes(CBSStateSI& s)
    {
        validateBoundaryFlags(s);

        s.node_pressure_fixed.fill(0);
        s.cfg.bc_fixed = 0;
        s.bc_list.fill(0);
        s.bc_values.fill(0.0);

        // -------------------------------------------------------------
        // MARK PRESSURE-OUTLET NODES FROM THIS rank's PHYSICAL BC 520
        // BOUNDARY FACES.
        // -------------------------------------------------------------
        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            const Int bc = s.iside(s.cfg.bsid, ib);

            if (!is_pressure_outlet_bc(bc))
            {
                continue;
            }

            for (Int in = 1; in <= s.cfg.nsidp; ++in)
            {
                const Int ip = s.iside(in, ib);

                if (ip < 1 || ip > s.cfg.npoin)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "pressure node out of range");
                }

                if (!touches_fluid_domain(s, ip))
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "pressure outlet node "
                        + std::to_string(ip)
                        + " is not connected to a fluid element");
                }

                s.node_pressure_fixed(ip) = 1;
            }
        }

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            // A SHARED PRESSURE-OUTLET NODE MAY BE VISIBLE ON ONLY THE RANK
            // CARRYING THE PHYSICAL BOUNDARY FACE. COMBINE FLAGS ON THE OWNER
            // AND BROADCAST THE FINAL VALUE TO EVERY GHOST COPY.
            HaloExchange::orGhostMasksToOwners(
                s.node_pressure_fixed,
                s.partition_metadata);

            HaloExchange::broadcastOwnedToGhosts(
                s.node_pressure_fixed,
                s.partition_metadata);
        }
#endif

        Int global_owned_fixed_nodes = 0;
        bool fallback_used = false;
        Int fallback_global_node = 0;

#ifdef CBS3D_USE_MPI
        if (s.mpi_enabled)
        {
            Int local_owned_fixed_nodes = 0;

            for (const Int ip : s.owned_nodes)
            {
                if (s.node_pressure_fixed(ip) != 0)
                {
                    ++local_owned_fixed_nodes;
                }
            }

            const int count_error =
                MPI_Allreduce(
                    &local_owned_fixed_nodes,
                    &global_owned_fixed_nodes,
                    1,
                    MPI_INT,
                    MPI_SUM,
                    MPI_COMM_WORLD);

            if (count_error != MPI_SUCCESS)
            {
                throw std::runtime_error(
                    "Preprocess::detectPressureBoundaryNodes - "
                    "MPI_Allreduce failed for pressure-fixed count");
            }

            // ---------------------------------------------------------
            // NO EXPLICIT OUTLET EXISTS. SELECT ONE DETERMINISTIC GLOBAL
            // FLUID-CONNECTED REFERENCE NODE.
            //
            // IN DISTRIBUTED INPUT, cfg.pnode IS INTERPRETED AS A GLOBAL
            // MESH-NODE ID. IF IT IS INVALID, USE THE MINIMUM GLOBAL ID
            // AMONG ALL OWNED FLUID-CONNECTED NODES.
            // ---------------------------------------------------------
            if (global_owned_fixed_nodes < 1)
            {
                fallback_used = true;

                Int requested_min = 0;
                Int requested_max = 0;
                const Int requested_global_node = s.cfg.pnode;

                const int requested_min_error =
                    MPI_Allreduce(
                        &requested_global_node,
                        &requested_min,
                        1,
                        MPI_INT,
                        MPI_MIN,
                        MPI_COMM_WORLD);

                const int requested_max_error =
                    MPI_Allreduce(
                        &requested_global_node,
                        &requested_max,
                        1,
                        MPI_INT,
                        MPI_MAX,
                        MPI_COMM_WORLD);

                if (requested_min_error != MPI_SUCCESS ||
                    requested_max_error != MPI_SUCCESS)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "MPI_Allreduce failed for requested pressure node");
                }

                if (requested_min != requested_max)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "inconsistent pnode values across MPI ranks");
                }

                const Int global_npoin =
                    static_cast<Int>(
                        s.partition_metadata.global_npoin);

                Int local_requested_valid = 0;

                if (requested_global_node >= 1 &&
                    requested_global_node <= global_npoin)
                {
                    for (const Int ip : s.owned_nodes)
                    {
                        const Size local_index =
                            static_cast<Size>(ip);

                        if (local_index >=
                            s.local_to_global_node.size())
                        {
                            throw std::runtime_error(
                                "Preprocess::detectPressureBoundaryNodes - "
                                "incomplete local-to-global node map");
                        }

                        if (s.local_to_global_node[local_index] ==
                                requested_global_node &&
                            touches_fluid_domain(s, ip))
                        {
                            local_requested_valid = 1;
                            break;
                        }
                    }
                }

                Int global_requested_valid = 0;

                const int requested_valid_error =
                    MPI_Allreduce(
                        &local_requested_valid,
                        &global_requested_valid,
                        1,
                        MPI_INT,
                        MPI_MAX,
                        MPI_COMM_WORLD);

                if (requested_valid_error != MPI_SUCCESS)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "MPI_Allreduce failed for pnode validation");
                }

                if (global_requested_valid != 0)
                {
                    fallback_global_node =
                        requested_global_node;
                }
                else
                {
                    Int local_minimum_global =
                        std::numeric_limits<Int>::max();

                    for (const Int ip : s.owned_nodes)
                    {
                        if (!touches_fluid_domain(s, ip))
                        {
                            continue;
                        }

                        const Size local_index =
                            static_cast<Size>(ip);

                        if (local_index >=
                            s.local_to_global_node.size())
                        {
                            throw std::runtime_error(
                                "Preprocess::detectPressureBoundaryNodes - "
                                "incomplete local-to-global node map");
                        }

                        local_minimum_global =
                            std::min(
                                local_minimum_global,
                                s.local_to_global_node[local_index]);
                    }

                    const int fallback_error =
                        MPI_Allreduce(
                            &local_minimum_global,
                            &fallback_global_node,
                            1,
                            MPI_INT,
                            MPI_MIN,
                            MPI_COMM_WORLD);

                    if (fallback_error != MPI_SUCCESS)
                    {
                        throw std::runtime_error(
                            "Preprocess::detectPressureBoundaryNodes - "
                            "MPI_Allreduce failed for fallback node");
                    }
                }

                if (fallback_global_node < 1 ||
                    fallback_global_node > global_npoin)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "no global fluid-connected pressure reference exists");
                }

                if (static_cast<Size>(fallback_global_node) <
                    s.global_to_local_node.size())
                {
                    const Int local_fallback_node =
                        s.global_to_local_node[
                            static_cast<Size>(fallback_global_node)];

                    if (local_fallback_node >= 1 &&
                        local_fallback_node <= s.cfg.npoin)
                    {
                        s.node_pressure_fixed(
                            local_fallback_node) = 1;
                    }
                }

                HaloExchange::orGhostMasksToOwners(
                    s.node_pressure_fixed,
                    s.partition_metadata);

                HaloExchange::broadcastOwnedToGhosts(
                    s.node_pressure_fixed,
                    s.partition_metadata);

                local_owned_fixed_nodes = 0;

                for (const Int ip : s.owned_nodes)
                {
                    if (s.node_pressure_fixed(ip) != 0)
                    {
                        ++local_owned_fixed_nodes;
                    }
                }

                const int fallback_count_error =
                    MPI_Allreduce(
                        &local_owned_fixed_nodes,
                        &global_owned_fixed_nodes,
                        1,
                        MPI_INT,
                        MPI_SUM,
                        MPI_COMM_WORLD);

                if (fallback_count_error != MPI_SUCCESS)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "MPI_Allreduce failed after fallback selection");
                }

                if (global_owned_fixed_nodes != 1)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "distributed fallback did not select exactly one "
                        "owned pressure node");
                }
            }
        }
        else
#endif
        {
            // SERIAL BEHAVIOUR: USE THE REQUESTED LOCAL NODE, OTHERWISE THE
            // FIRST FLUID-CONNECTED LOCAL NODE.
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                if (s.node_pressure_fixed(ip) != 0)
                {
                    ++global_owned_fixed_nodes;
                }
            }

            if (global_owned_fixed_nodes < 1)
            {
                fallback_used = true;

                Int ip = s.cfg.pnode;

                if (ip < 1 ||
                    ip > s.cfg.npoin ||
                    !touches_fluid_domain(s, ip))
                {
                    ip = 0;

                    for (Int candidate = 1;
                         candidate <= s.cfg.npoin;
                         ++candidate)
                    {
                        if (touches_fluid_domain(s, candidate))
                        {
                            ip = candidate;
                            break;
                        }
                    }
                }

                if (ip < 1 || ip > s.cfg.npoin)
                {
                    throw std::runtime_error(
                        "Preprocess::detectPressureBoundaryNodes - "
                        "no fluid-connected pressure reference exists");
                }

                s.node_pressure_fixed(ip) = 1;
                global_owned_fixed_nodes = 1;
                fallback_global_node = ip;
            }
        }

        // -------------------------------------------------------------
        // REBUILD THE RANK-LOCAL PRESCRIBED-PRESSURE LIST AFTER
        // RECONCILIATION. SHARED NODES APPEAR IN THE LIST ON EVERY RANK
        // CARRYING A LOCAL COPY.
        // -------------------------------------------------------------
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Int fixed_flag =
                s.node_pressure_fixed(ip);

            if (fixed_flag != 0 && fixed_flag != 1)
            {
                throw std::runtime_error(
                    "Preprocess::detectPressureBoundaryNodes - "
                    "invalid reconciled pressure-fixed flag");
            }

            if (fixed_flag == 0)
            {
                continue;
            }

            ++s.cfg.bc_fixed;
            s.bc_list(s.cfg.bc_fixed) = ip;
            s.bc_values(s.cfg.bc_fixed) =
                s.cfg.outlet_pressure_gauge;
        }

        if (!s.mpi_enabled || s.mpi_rank == 0)
        {
            std::cout
                << "Global pressure outlet/fixed nodes: "
                << global_owned_fixed_nodes << "\n";

            if (fallback_used)
            {
                std::cout
                    << "Pressure reference fallback global node: "
                    << fallback_global_node << "\n";
            }
            else
            {
                std::cout
                    << "Pressure reference fallback: NOT USED\n";
            }
        }
    }


}
