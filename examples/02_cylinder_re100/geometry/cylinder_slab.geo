// ================================
// FILE      : cylinder_slab.geo
// PURPOSE   : FLOW PAST A CIRCULAR CYLINDER IN A CHANNEL: THE DFG BENCHMARK
//             GEOMETRY OF SCHAEFER AND TUREK (1996), CASES 2D-1 (Re = 20) AND
//             2D-2 (Re = 100), AS A THIN SLAB OF TETRAHEDRA WITH SYMMETRY ON
//             BOTH z FACES (THE 3D SOLUTION IS THE 2D ONE).
//
//             CHANNEL  x = 0 ... 2.2, y = 0 ... 0.41
//             CYLINDER CENTRE (0.2, 0.2), DIAMETER D = 0.1
//             SLAB     z = 0 ... Lz, nz LAYERS (STRUCTURED IN z)
//
// MESH SIZE : gmsh -3 -setnumber hc 0.0025 cylinder_slab.geo -o cyl.msh
//               hc  SIZE ON THE CYLINDER (DEFAULT 0.0025 = D/40)
//               hf  SIZE FAR FROM THE CYLINDER (DEFAULT 8 hc, AT MOST 0.03)
//
// GROUPS    : 507 INLET (u(y) FROM A TABLE), 520 OUTLET (p = 0),
//             530 NO-SLIP (CHANNEL WALLS AND CYLINDER), 506 SYMMETRY (z FACES)
// ================================
SetFactory("Built-in");
If (!Exists(hc))
    hc = 0.0025;
EndIf
If (!Exists(hf))
    hf = 8*hc;
    If (hf > 0.03)
        hf = 0.03;
    EndIf
EndIf
nz = 2;
Lz = 2*hc;

// ================================
// CHANNEL AND CYLINDER IN THE PLANE z = 0
// ================================
Point(1) = {0.0, 0.0, 0, hf};
Point(2) = {2.2, 0.0, 0, hf};
Point(3) = {2.2, 0.41, 0, hf};
Point(4) = {0.0, 0.41, 0, hf};
Point(5) = {0.2, 0.2, 0, hc};
Point(6) = {0.25, 0.2, 0, hc};
Point(7) = {0.2, 0.25, 0, hc};
Point(8) = {0.15, 0.2, 0, hc};
Point(9) = {0.2, 0.15, 0, hc};

Line(1) = {1, 2};          // BOTTOM WALL
Line(2) = {2, 3};          // OUTLET
Line(3) = {3, 4};          // TOP WALL
Line(4) = {4, 1};          // INLET
Circle(5) = {6, 5, 7};
Circle(6) = {7, 5, 8};
Circle(7) = {8, 5, 9};
Circle(8) = {9, 5, 6};

Curve Loop(1) = {1, 2, 3, 4};
Curve Loop(2) = {5, 6, 7, 8};
Plane Surface(1) = {1, 2};

// ================================
// REFINEMENT AROUND THE CYLINDER AND IN THE WAKE
// ================================
Field[1] = Distance;
Field[1].CurvesList = {5, 6, 7, 8};
Field[1].Sampling = 200;
Field[2] = Threshold;
Field[2].InField = 1;
Field[2].SizeMin = hc;
Field[2].SizeMax = hf;
Field[2].DistMin = 0.01;
Field[2].DistMax = 0.25;
Field[3] = Box;
Field[3].VIn = 2*hc;
Field[3].VOut = hf;
Field[3].XMin = 0.15;
Field[3].XMax = 1.2;
Field[3].YMin = 0.08;
Field[3].YMax = 0.33;
Field[3].ZMin = -1;
Field[3].ZMax = 1;
Field[3].Thickness = 0.1;
Field[4] = Min;
Field[4].FieldsList = {2, 3};
Background Field = 4;
Mesh.CharacteristicLengthExtendFromBoundary = 0;
Mesh.CharacteristicLengthFromPoints = 0;
Mesh.CharacteristicLengthFromCurvature = 0;

// ================================
// EXTRUSION IN z: PRISMS SPLIT INTO TETRAHEDRA (NO Recombine)
// out[0] = TOP FACE, out[1] = VOLUME, out[2..] = SIDE FACES OF CURVES 1..8
// ================================
out[] = Extrude {0, 0, Lz} { Surface{1}; Layers{nz}; };

Physical Surface("inlet_507", 507) = {out[5]};
Physical Surface("outlet_520", 520) = {out[3]};
Physical Surface("walls_530", 530) = {out[2], out[4], out[6], out[7], out[8], out[9]};
Physical Surface("sym_506", 506) = {1, out[0]};
Physical Volume("fluid", 1) = {out[1]};

Mesh.Algorithm = 6;
Mesh.Optimize = 1;
Mesh.MshFileVersion = 2.2;
