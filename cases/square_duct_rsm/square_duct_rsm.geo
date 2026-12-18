//==============================================================================
// FILE      : square_duct_rsm.geo
// PURPOSE   : STRAIGHT SQUARE DUCT FOR THE SSG/LRR-OMEGA REYNOLDS-STRESS MODEL
//             INTEGRATED TO THE WALL (y+ <= 1 AT THE FIRST NODE).
//               - CROSS-SECTION (y-z) TRANSFINITE, nC NODES PER SIDE, BUMP
//                 DISTRIBUTION CLUSTERED AT BOTH WALLS
//               - EXTRUDED ALONG x INTO TETRAHEDRA (3 PER PRISM), nX LAYERS
//             SIDE D, LENGTH L.  NON-DIMENSIONAL IN D AND U_b WITH rho = 1.
//
// PHYSICAL  :  10 fluid
//             511 inlet (x = 0, MASS FLOW)   520 outlet (x = L, p = 0)
//             530 the four walls (NO SLIP)
//
// USAGE     : gmsh square_duct_rsm.geo -3 -format msh22 -o duct.msh
//             gmsh square_duct_rsm.geo -3 -setnumber nC 49 -setnumber L 20 ...
//==============================================================================

DefineConstant[
    D     = {1.0,   Name "Geometry/1 side D"},
    L     = {2.0,   Name "Geometry/2 length L"},
    nC    = {33,    Name "Mesh/1 nodes per side of the section"},
    bump  = {0.012,  Name "Mesh/2 Gmsh Bump coefficient (smaller = finer at walls)"},
    nX    = {16,    Name "Mesh/3 layers along x"}
];

Point(1) = {0, 0, 0};
Point(2) = {0, D, 0};
Point(3) = {0, D, D};
Point(4) = {0, 0, D};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Transfinite Curve{1, 2, 3, 4} = nC Using Bump bump;
Transfinite Surface{1};

out[] = Extrude {L, 0, 0} { Surface{1}; Layers{nX}; };
// out[0] OUTLET FACE, out[1] VOLUME, out[2..5] SIDE WALLS

Physical Surface("inlet_511", 511)  = {1};
Physical Surface("outlet_520", 520) = {out[0]};
Physical Surface("walls_530", 530)  = {out[2], out[3], out[4], out[5]};
Physical Volume("fluid", 10)        = {out[1]};
