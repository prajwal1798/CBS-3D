// ================================
// SERIAL REGRESSION FOR THE MATERIAL-AWARE SA TURBULENCE-WALL TOPOLOGY.
// ================================

#include "cbs/turbulence/TurbulenceWallTopology.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <vector>

namespace
{
    using cbs::CBSStateSI;
    using cbs::Int;
    using cbs::Real;
    using cbs::turbulence::TurbulenceWallTopology;
    using cbs::turbulence::WallTriangle;

    void set_standard_tet_face_map(CBSStateSI& s)
    {
        s.ippn1.resize(4, 3);

        // FACE OPPOSITE LOCAL NODE 1.
        s.ippn1(1, 1) = 2;
        s.ippn1(1, 2) = 3;
        s.ippn1(1, 3) = 4;

        // FACE OPPOSITE LOCAL NODE 2.
        s.ippn1(2, 1) = 1;
        s.ippn1(2, 2) = 4;
        s.ippn1(2, 3) = 3;

        // FACE OPPOSITE LOCAL NODE 3.
        s.ippn1(3, 1) = 1;
        s.ippn1(3, 2) = 2;
        s.ippn1(3, 3) = 4;

        // FACE OPPOSITE LOCAL NODE 4.
        s.ippn1(4, 1) = 1;
        s.ippn1(4, 2) = 3;
        s.ippn1(4, 3) = 2;
    }

    bool contains_point(
        const WallTriangle& triangle,
        const std::array<Real, 3>& point)
    {
        const std::array<std::array<Real, 3>, 3> vertices =
        {
            triangle.a,
            triangle.b,
            triangle.c
        };

        for (const auto& vertex : vertices)
        {
            Real squared = 0.0;

            for (std::size_t k = 0; k < 3; ++k)
            {
                const Real delta = vertex[k] - point[k];
                squared += delta * delta;
            }

            if (squared < 1.0e-28)
            {
                return true;
            }
        }

        return false;
    }

    bool nearly_equal(
        const Real a,
        const Real b,
        const Real relative_tolerance,
        const Real absolute_tolerance = 0.0)
    {
        return std::fabs(a - b) <=
            absolute_tolerance +
            relative_tolerance * std::max(std::fabs(a), std::fabs(b));
    }
}

int main()
{
    try
    {
        CBSStateSI s;

        s.cfg.npoin = 6;
        s.cfg.nelem = 2;
        s.cfg.nboun = 2;
        s.cfg.ndim = 3;
        s.cfg.nep = 4;
        s.cfg.nsid = 4;
        s.cfg.nsidp = 3;
        s.cfg.bsid = 6;
        s.cfg.nsidpe = 5;

        s.intma.resize(4, 2);
        s.iside.resize(6, 2);
        s.coord.resize(3, 6);
        s.mat_elem.resize(2);
        s.node_material_mask.resize(6);
        s.sa_active_node.resize(6);
        s.sa_wall_node.resize(6);
        s.sa_inlet_node.resize(6);
        s.wall_distance.resize(6);

        set_standard_tet_face_map(s);

        // FLUID TETRAHEDRON: NODES 1,2,3,4.
        s.intma(1, 1) = 1;
        s.intma(2, 1) = 2;
        s.intma(3, 1) = 3;
        s.intma(4, 1) = 4;

        // SOLID TETRAHEDRON: NODES 5,2,3,4. THE SHARED INTERNAL FACE IS
        // EXACTLY {2,3,4}; THERE IS DELIBERATELY NO BC 901 RECORD FOR IT.
        s.intma(1, 2) = 5;
        s.intma(2, 2) = 2;
        s.intma(3, 2) = 3;
        s.intma(4, 2) = 4;

        s.mat_elem(1) = 0;
        s.mat_elem(2) = 1;

        // NODE 6 IS AN INTERIOR FLUID QUERY POINT USED ONLY TO VERIFY THE
        // CORRECTED NEAREST-WALL DISTANCE. IT IS NOT PART OF THE SYNTHETIC
        // TOPOLOGY BECAUSE THE TWO TETRAHEDRA ABOVE ALREADY DEFINE THE EXACT
        // WALL SURFACE UNDER TEST.
        const std::array<std::array<Real, 3>, 6> coordinates =
        {{
            {{0.0, 0.0, 0.0}},
            {{1.0, 0.0, 0.0}},
            {{0.0, 1.0, 0.0}},
            {{0.0, 0.0, 1.0}},
            {{1.0, 1.0, 1.0}},
            {{0.2, 0.2, 0.2}}
        }};

        for (Int ip = 1; ip <= 6; ++ip)
        {
            for (Int dim = 1; dim <= 3; ++dim)
            {
                s.coord(dim, ip) =
                    coordinates[static_cast<std::size_t>(ip - 1)]
                               [static_cast<std::size_t>(dim - 1)];
            }
        }

        s.node_material_mask(1) = CBSStateSI::node_touches_fluid;
        s.node_material_mask(2) =
            CBSStateSI::node_touches_fluid | CBSStateSI::node_touches_solid;
        s.node_material_mask(3) = s.node_material_mask(2);
        s.node_material_mask(4) = s.node_material_mask(2);
        s.node_material_mask(5) = CBSStateSI::node_touches_solid;
        s.node_material_mask(6) = CBSStateSI::node_touches_fluid;

        // FLUID TETRAHEDRON NODES PLUS THE INTERIOR QUERY POINT ARE SA ACTIVE.
        for (Int ip = 1; ip <= 6; ++ip)
        {
            s.sa_active_node(ip) = (ip <= 4 || ip == 6) ? 1 : 0;
            s.sa_wall_node(ip) = 0;
            s.sa_inlet_node(ip) = 0;
        }

        // EXPLICIT FLUID BC 530: FACE {1,4,3}, PARENT FLUID TETRAHEDRON 1.
        s.iside(1, 1) = 1;
        s.iside(2, 1) = 4;
        s.iside(3, 1) = 3;
        s.iside(4, 1) = 2;
        s.iside(5, 1) = 1;
        s.iside(6, 1) = s.cfg.bc_noslip_adiabatic_wall;

        // EXPLICIT SOLID BC 532: FACE {5,4,3}, PARENT SOLID TETRAHEDRON 2.
        // THIS IS ANALOGOUS TO A PLASMA-FACING HEAT-FLUX SURFACE AND MUST NOT
        // BECOME A HELIUM SA WALL MERELY BECAUSE ITS BC NUMBER IS 532.
        s.iside(1, 2) = 5;
        s.iside(2, 2) = 4;
        s.iside(3, 2) = 3;
        s.iside(4, 2) = 2;
        s.iside(5, 2) = 2;
        s.iside(6, 2) = s.cfg.bc_noslip_heatflux_wall;

        TurbulenceWallTopology::reconcileWallNodeClassification(s);

        // NODE 1 IS ON THE EXPLICIT FLUID WALL. NODES 2,3,4 ARE RECONSTRUCTED
        // MATERIAL-INTERFACE WALL NODES. NODE 5 IS SOLID-ONLY AND NODE 6 IS AN
        // INTERIOR FLUID POINT; NEITHER MAY BE CLASSIFIED AS AN SA WALL.
        if (s.sa_wall_node(1) != 1 ||
            s.sa_wall_node(2) != 1 ||
            s.sa_wall_node(3) != 1 ||
            s.sa_wall_node(4) != 1 ||
            s.sa_wall_node(5) != 0 ||
            s.sa_wall_node(6) != 0)
        {
            std::printf("FAIL: serial wall-node classification\n");
            return 1;
        }

        const std::vector<WallTriangle> walls =
            TurbulenceWallTopology::collectFluidWallTriangles(s);

        // EXPECTED SURFACE:
        //   1. EXPLICIT FLUID BC 530;
        //   2. INTERNAL FLUID-SOLID FACE {2,3,4} RECONSTRUCTED FROM mat_elem.
        // THE SOLID-PARENT BC 532 MUST BE ABSENT.
        if (walls.size() != 2U)
        {
            std::printf(
                "FAIL: expected 2 turbulence-wall triangles, found %zu\n",
                walls.size());
            return 1;
        }

        const std::array<Real, 3> solid_only_point = coordinates[4];

        for (const WallTriangle& wall : walls)
        {
            if (contains_point(wall, solid_only_point))
            {
                std::printf("FAIL: solid-parent BC 532 entered SA wall geometry\n");
                return 1;
            }
        }

        cbs::turbulence::WallDistanceStats stats;
        TurbulenceWallTopology::computeWallDistance(s, stats);

        if (stats.global_wall_triangles != 2U)
        {
            std::printf("FAIL: corrected wall-distance inventory count\n");
            return 1;
        }

        for (Int ip = 1; ip <= 4; ++ip)
        {
            // WALL NODES CARRY THE POSITIVE FLOOR, AS IN WallDistance::compute
            if (s.wall_distance(ip) != s.cfg.sa_min_wall_distance)
            {
                std::printf("FAIL: wall node distance is not sa_min_wall_distance\n");
                return 1;
            }
        }

        // THE NEAREST ACCEPTED WALL TO (0.2,0.2,0.2) IS THE EXPLICIT FLUID
        // TRIANGLE IN PLANE x=0, SO THE EXACT EUCLIDEAN DISTANCE IS 0.2. THE
        // RECONSTRUCTED FLUID-SOLID INTERFACE LIES ON x+y+z=1 AND IS FARTHER
        // AWAY: 0.4/sqrt(3) APPROXIMATELY 0.23094.
        if (!nearly_equal(s.wall_distance(6), 0.2, 2.0e-13, 1.0e-14))
        {
            std::printf(
                "FAIL: interior nearest-wall distance=% .17e expected=2.0e-1\n",
                s.wall_distance(6));
            return 1;
        }

        std::printf("PASS: serial CHT turbulence-wall topology\n");
        return 0;
    }
    catch (const std::exception& error)
    {
        std::printf("FAIL: unexpected exception: %s\n", error.what());
        return 1;
    }
}
