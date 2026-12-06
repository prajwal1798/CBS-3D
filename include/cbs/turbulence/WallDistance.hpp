#pragma once

// ================================
// CBS3D
//
// WALL-DISTANCE COMPUTATION FOR THE SPALART-ALLMARAS TURBULENCE MODEL.
//
// THE SA DESTRUCTION TERM DEPENDS ON
//
//     d = DISTANCE TO NEAREST NO-SLIP WALL
//
// THIS DISTANCE MUST BE THE TRUE MINIMUM EUCLIDEAN DISTANCE FROM A FLUID NODE TO
// A PHYSICAL WALL TRIANGLE.  IT MUST NOT BE APPROXIMATED BY NEAREST WALL NODE,
// GRID-LINE SEARCH, OR ARTIFICIAL PARTITION-BOUNDARY DISTANCE.
//
//-----------------------------------------------------------------------------
// ALGORITHM
//-----------------------------------------------------------------------------
//
// THE PREVIOUS IMPLEMENTATION COMPARED EVERY FLUID NODE AGAINST EVERY WALL
// TRIANGLE, GIVING O(npoin * NWALL) WORK.  FOR A FLAT-PLATE MESH WITH 1e6 NODES
// AND 2e4 WALL TRIANGLES THAT IS 2e10 POINT-TRIANGLE TESTS, WHICH DOMINATES
// PREPROCESSING.  THIS MODULE REPLACES THAT WITH A THREE-PART SCHEME:
//
//     1. BOUNDING VOLUME HIERARCHY (BVH).
//        THE WALL TRIANGLES ARE STORED IN AN AXIS-ALIGNED BOUNDING-BOX TREE
//        BUILT BY MEDIAN SPLITTING ON THE LONGEST AXIS OF THE CENTROID BOX.
//        A NEAREST-TRIANGLE QUERY DESCENDS THE TREE NEAREST-CHILD-FIRST AND
//        PRUNES ANY SUBTREE WHOSE BOX IS FURTHER AWAY THAN THE BEST DISTANCE
//        FOUND SO FAR.  EXPECTED COST PER QUERY IS O(log NWALL).
//
//     2. SQUARED-DISTANCE ARITHMETIC.
//        EVERY COMPARISON IS DONE ON SQUARED DISTANCES.  EXACTLY ONE SQUARE
//        ROOT IS TAKEN PER NODE INSTEAD OF ONE PER POINT-TRIANGLE TEST.
//
//     3. MORTON-ORDERED QUERIES WITH LIPSCHITZ BOUND SEEDING.
//        QUERY POINTS ARE VISITED ALONG A MORTON (Z-ORDER) CURVE SO THAT
//        CONSECUTIVE QUERIES ARE SPATIALLY ADJACENT AND REUSE THE SAME BVH
//        NODES AND CACHE LINES.  BECAUSE THE DISTANCE FUNCTION IS 1-Lipschitz,
//
//            d(p) <= d(q) + |p - q|
//
//        THE DISTANCE OF THE PREVIOUS POINT IN THE CURVE PROVIDES A VALID
//        STARTING UPPER BOUND FOR THE NEXT POINT, WHICH PRUNES THE DESCENT
//        IMMEDIATELY INSTEAD OF STARTING FROM INFINITY.
//
//-----------------------------------------------------------------------------
// PARALLELISM
//-----------------------------------------------------------------------------
//
// OpenMP: THE QUERY LOOP IS PARALLELISED OVER THE MORTON-ORDERED NODE LIST WITH
// A STATIC SCHEDULE.  EACH THREAD OWNS A CONTIGUOUS CHUNK OF THE CURVE, WRITES
// ONLY TO ITS OWN wall_distance(ip) ENTRIES, AND MAINTAINS ITS OWN PRIVATE
// LIPSCHITZ SEED TAKEN FROM ITS OWN PREVIOUS POINT.  THE BVH IS READ-ONLY.
//
// MPI: A NODE NEAR A PARTITION INTERFACE MAY HAVE ITS NEAREST WALL TRIANGLE ON
// A NEIGHBOURING RANK, AND A RANK IN THE FREESTREAM MAY HOLD NO WALL FACES AT
// ALL.  COMPUTING THE DISTANCE FROM LOCAL WALL FACES ONLY IS THEREFORE WRONG,
// NOT MERELY INEXACT.  THE WALL SURFACE IS A TWO-DIMENSIONAL SUBSET OF A
// THREE-DIMENSIONAL MESH, SO GATHERING IT IN FULL IS CHEAP: THIS MODULE
// ALL-GATHERS THE PHYSICAL WALL TRIANGLES, DEDUPLICATES THEM BY SORTED GLOBAL
// NODE id, AND THEN PRUNES THE GATHERED SET WITH A PROVABLY SAFE LOCAL-RADIUS
// TEST BEFORE BUILDING THE BVH.  SEE collectGlobalWallTriangles.
//
// THIS IS A PREPROCESSING OPERATION.  THE DISTANCE FIELD IS COMPUTED ONCE AFTER
// MESH AND BOUNDARY PREPROCESSING, STORED IN wall_distance(node), AND THEN
// REUSED BY EVERY SA TRANSPORT-EQUATION ASSEMBLY.
// ================================

#include "cbs/core/CBSStateSI.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace cbs
{
    namespace turbulence
    {
        struct WallTriangle
        {
            std::array<Real, 3> a;
            std::array<Real, 3> b;
            std::array<Real, 3> c;
        };

        // ================================
        // STATISTICS REPORTED BY THE WALL-DISTANCE PREPROCESSING STEP.
        //
        // THESE ARE PRINTED BY TurbulencePreprocess SO THAT THE COST OF THE
        // WALL-DISTANCE SEARCH IS VISIBLE IN THE SOLVER log, AND SO THAT THE
        // EFFECT OF THE BVH CAN BE CONFIRMED ON A PRODUCTION MESH INSTEAD OF
        // ASSUMED.
        // ================================
        struct WallDistanceStats
        {
            Size local_wall_triangles = 0;
            Size global_wall_triangles = 0;
            Size searched_wall_triangles = 0;
            Int bvh_nodes = 0;
            Int bvh_depth = 0;
            Int queried_nodes = 0;
            Real build_seconds = 0.0;
            Real gather_seconds = 0.0;
            Real query_seconds = 0.0;
            Real min_distance = 0.0;
            Real max_distance = 0.0;
        };

        // ================================
        // BOUNDING VOLUME HIERARCHY OVER A FIXED SET OF WALL TRIANGLES.
        //
        // THE TREE IS IMMUTABLE ONCE BUILT.  ALL QUERY METHODS ARE CONST AND
        // THEREFORE SAFE TO CALL CONCURRENTLY FROM MULTIPLE OpenMP THREADS.
        // ================================
        class WallTriangleBVH
        {
        public:
            // TAKES OWNERSHIP OF THE TRIANGLE LIST AND REORDERS IT SO THAT THE
            // TRIANGLES OF EACH LEAF ARE CONTIGUOUS IN MEMORY.
            void build(std::vector<WallTriangle>& triangles, Int leaf_size = 8);

            bool empty() const;
            Int nodeCount() const;
            Int depth() const;

            // RETURNS THE SQUARED DISTANCE FROM p TO THE NEAREST TRIANGLE.
            //
            // upper_bound_squared IS A PRUNING HINT.  IT MUST BE GREATER THAN OR
            // EQUAL TO THE TRUE SQUARED DISTANCE; PASS A LARGE VALUE WHEN NO
            // BOUND IS KNOWN.  THE RETURNED VALUE IS ALWAYS THE EXACT NEAREST
            // SQUARED DISTANCE REGARDLESS OF THE HINT.
            Real nearestDistanceSquared(
                const std::array<Real, 3>& p,
                Real upper_bound_squared) const;

        private:
            struct Node
            {
                Real bmin[3];
                Real bmax[3];

                // A LEAF HAS triangle_count > 0; first_triangle IS THEN THE
                // OFFSET OF ITS FIRST TRIANGLE IN THE REORDERED TRIANGLE ARRAY
                // AND BOTH CHILD INDICES ARE -1.
                //
                // AN INTERNAL NODE HAS triangle_count == 0 AND STORES BOTH
                // CHILD INDICES EXPLICITLY.  THE RIGHT CHILD IS NOT ADJACENT TO
                // THE LEFT CHILD IN THE DEPTH-FIRST BUILD ORDER, SO IT CANNOT BE
                // DERIVED AND MUST BE RECORDED.
                Int left_child = -1;
                Int right_child = -1;
                Int first_triangle = -1;
                Int triangle_count = 0;
            };

            Int buildRecursive(
                std::vector<Int>& index,
                Int begin,
                Int end,
                Int leaf_size,
                Int level);

            std::vector<Node> nodes_;
            std::vector<WallTriangle> triangles_;
            Int depth_ = 0;
        };

        class WallDistance
        {
        public:
            // PHYSICAL NO-SLIP WALL TRIANGLES OWNED BY THIS RANK.
            static std::vector<WallTriangle> collectPhysicalWallTriangles(
                const CBSStateSI& s);

            // COMPLETE PHYSICAL WALL SURFACE VISIBLE TO THIS RANK.
            //
            // IN A SERIAL RUN THIS IS IDENTICAL TO collectPhysicalWallTriangles.
            // UNDER MPI THE LOCAL LISTS ARE ALL-GATHERED AND DEDUPLICATED SO
            // THAT EVERY RANK CAN COMPUTE A TRUE GLOBAL NEAREST-WALL DISTANCE.
            static std::vector<WallTriangle> collectGlobalWallTriangles(
                const CBSStateSI& s,
                WallDistanceStats& stats);

            // EXACT SQUARED DISTANCE FROM A POINT TO ONE TRIANGLE.  DEGENERATE
            // TRIANGLES FALL BACK TO THE NEAREST-EDGE RESULT INSTEAD OF
            // DIVIDING BY A ZERO BARYCENTRIC DENOMINATOR.
            static Real pointTriangleDistanceSquared(
                const std::array<Real, 3>& p,
                const WallTriangle& tri);

            // COMPUTES wall_distance(node) FOR EVERY SA-ACTIVE NODE USING THE
            // BVH SEARCH, MORTON QUERY ORDERING AND OpenMP.
            static void compute(CBSStateSI& s);

            static void compute(CBSStateSI& s, WallDistanceStats& stats);

            // BRUTE-FORCE O(npoin * NWALL) REFERENCE VERSION.  RETAINED FOR
            // VERIFICATION OF THE BVH RESULT AND FOR REGRESSION TESTING ONLY.
            // IT IS NOT INTENDED FOR PRODUCTION MESHES.
            static void computeSerial(CBSStateSI& s);
        };
    }
}
