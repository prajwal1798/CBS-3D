// ================================
// FILE      : bfs_slab.geo
// PURPOSE   : LAMINAR FLOW OVER A BACKWARD-FACING STEP, THE TEST PROBLEM OF
//             GARTLING (1990): CHANNEL x = 0 ... 30, y = -0.5 ... 0.5; THE
//             STEP IS THE LOWER HALF OF THE PLANE x = 0 (EXPANSION RATIO 2).
//             THIN SLAB OF TETRAHEDRA WITH SYMMETRY ON BOTH z FACES.
//
// MESH SIZE : gmsh -3 -setnumber h 0.025 bfs_slab.geo -o bfs.msh
//               h   ELEMENT SIZE (DEFAULT 0.025 = H/40); 2 h IN THE LAST
//                   15 UNITS OF THE CHANNEL
//
// GROUPS    : 507 INLET (UPPER HALF OF x = 0, u(y) FROM A TABLE)
//             530 NO-SLIP (STEP FACE, LOWER AND UPPER WALLS)
//             520 OUTLET (x = 30, p = 0), 506 SYMMETRY (z FACES)
// ================================
SetFactory("Built-in");
If (!Exists(h))
    h = 0.025;
EndIf
L = 30.0;
nz = 2;
Lz = 2*h;

Point(1) = {0, -0.5, 0, h};
Point(2) = {L, -0.5, 0, 2*h};
Point(3) = {L, 0.5, 0, 2*h};
Point(4) = {0, 0.5, 0, h};
Point(5) = {0, 0.0, 0, h};

Line(1) = {1, 2};    // LOWER WALL
Line(2) = {2, 3};    // OUTLET
Line(3) = {3, 4};    // UPPER WALL
Line(4) = {4, 5};    // INLET (y = 0 ... 0.5)
Line(5) = {5, 1};    // STEP FACE (y = -0.5 ... 0)
Curve Loop(1) = {1, 2, 3, 4, 5};
Plane Surface(1) = {1};

// FINE SIZE h UP TO x = 15, GRADING TO 2 h AT THE OUTLET
Field[1] = Box;
Field[1].VIn = h;
Field[1].VOut = 2*h;
Field[1].XMin = -1;
Field[1].XMax = 15;
Field[1].YMin = -1;
Field[1].YMax = 1;
Field[1].ZMin = -1;
Field[1].ZMax = 1;
Field[1].Thickness = 5;
Background Field = 1;
Mesh.CharacteristicLengthExtendFromBoundary = 0;
Mesh.CharacteristicLengthFromPoints = 0;

// out[0] = TOP FACE, out[1] = VOLUME, out[2..6] = SIDES OF CURVES 1..5
out[] = Extrude {0, 0, Lz} { Surface{1}; Layers{nz}; };

Physical Surface("inlet_507", 507) = {out[5]};
Physical Surface("outlet_520", 520) = {out[3]};
Physical Surface("walls_530", 530) = {out[2], out[4], out[6]};
Physical Surface("sym_506", 506) = {1, out[0]};
Physical Volume("fluid", 1) = {out[1]};

Mesh.Algorithm = 6;
Mesh.Optimize = 1;
Mesh.MshFileVersion = 2.2;
