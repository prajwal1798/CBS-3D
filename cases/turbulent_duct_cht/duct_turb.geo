// ================================
// TURBULENT SQUARE DUCT CHT BENCHMARK (SSG/LRR-OMEGA + CHT WALL FUNCTION):
// WATER IN A 10 x 10 mm DUCT, 40 D LONG, EUROFER WALL t,
// UNIFORM HEAT FLUX ON THE 4 OUTER FACES (BC 532) -> H1-LIKE CONDITION
// FLOW +x; INLET x = 0 (511), OUTLET x = L (520), STEEL END FACES 530
// MESH  : ALL TETRAHEDRA AS IN THE BLANKET SLICE. lcW (WALL SIZE) SETS THE
//         WALL-FUNCTION FIRST-NODE y+; duct_rsm.sh WRITES M1, M2, M3 (lcW =
//         0.6 / 0.3 / 0.15 mm, lcF = 0.6 mm), SEE README.md
// ================================
SetFactory("OpenCASCADE");
Geometry.OCCBooleanPreserveNumbering = 1;
DefineConstant[ L = {0.40, Name "L"}, D = {0.010, Name "D"}, t = {0.002, Name "t"},
                lcF = {0.0006, Name "lcF"}, lcS = {0.0016, Name "lcS"},
                lcW = {0.0006, Name "lcW"}, gW = {0.4, Name "gW"} ];
Box(1) = {0, -D/2, -D/2, L, D, D};
Box(2) = {0, -D/2 - t, -D/2 - t, L, D + 2*t, D + 2*t};
v() = BooleanFragments{ Volume{2}; Delete; }{ Volume{1}; Delete; };
fl[] = {}; so[] = {};
For i In {0:#v()-1}
  bb() = BoundingBox Volume{v(i)};
  If (bb(4) - bb(1) < D + 1e-6) fl[] += v(i); Else so[] += v(i); EndIf
EndFor
Physical Volume("fluid", 10) = {fl[]};
Physical Volume("solid", 20) = {so[]};
eps = 1e-7;
sin[]  = Surface In BoundingBox{-eps, -D/2-eps, -D/2-eps, eps, D/2+eps, D/2+eps};
sout[] = Surface In BoundingBox{L-eps, -D/2-eps, -D/2-eps, L+eps, D/2+eps, D/2+eps};
send0[] = Surface In BoundingBox{-eps, -D/2-t-eps, -D/2-t-eps, eps, D/2+t+eps, D/2+t+eps};
send1[] = Surface In BoundingBox{L-eps, -D/2-t-eps, -D/2-t-eps, L+eps, D/2+t+eps, D/2+t+eps};
send0[] -= sin[]; send1[] -= sout[];
Y = D/2 + t;
heat[] = Surface In BoundingBox{-eps, -Y-eps, -Y-eps, L+eps, -Y+eps, Y+eps};
heat[] += Surface In BoundingBox{-eps, Y-eps, -Y-eps, L+eps, Y+eps, Y+eps};
heat[] += Surface In BoundingBox{-eps, -Y-eps, -Y-eps, L+eps, Y+eps, -Y+eps};
heat[] += Surface In BoundingBox{-eps, -Y-eps, Y-eps, L+eps, Y+eps, Y+eps};
Physical Surface("inlet", 511) = {sin[]};
Physical Surface("outlet", 520) = {sout[]};
Physical Surface("adiabatic_wall", 530) = {send0[], send1[]};
Physical Surface("heat_flux", 532) = {heat[]};
MeshSize{ PointsOf{ Volume{fl[]}; } } = lcF;
MeshSize{ PointsOf{ Volume{so[]}; } } = lcF;
Field[1] = MathEval; Field[1].F = Sprintf("%g", lcF);
Field[2] = Restrict; Field[2].InField = 1; Field[2].VolumesList = {fl[]}; Field[2].IncludeBoundary = 1;
Field[3] = MathEval; Field[3].F = Sprintf("%g", lcS);
Field[4] = Restrict; Field[4].InField = 3; Field[4].VolumesList = {so[]}; Field[4].IncludeBoundary = 1;
Field[5] = Min; Field[5].FieldsList = {2, 4};
// WALL REFINEMENT: SIZE lcW ON THE WATER-STEEL INTERFACE, GROWING BY gW PER
// UNIT DISTANCE FROM IT ON BOTH SIDES (ANALYTIC DISTANCE TO THE PLANES
// |y| = D/2 AND |z| = D/2), CAPPED BY lcF (WATER) AND lcS (STEEL).
// THE WALL-FUNCTION SAMPLE HEIGHT IS THE ALTITUDE OF A WALL TETRAHEDRON,
// MEASURED (L = 5 D): MEDIAN 0.64 / 0.41 / 0.21 mm FOR lcW = 0.6 / 0.3 / 0.15 mm.
Field[6] = MathEval; Field[6].F = Sprintf("%g + %g*Fabs(Fabs(y) - %g)", lcW, gW, D/2);
Field[7] = MathEval; Field[7].F = Sprintf("%g + %g*Fabs(Fabs(z) - %g)", lcW, gW, D/2);
Field[8] = Min; Field[8].FieldsList = {5, 6, 7};
Background Field = 8;
Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;
Mesh.Algorithm = 6; Mesh.Algorithm3D = 10; Mesh.ElementOrder = 1; Mesh.Optimize = 1; Mesh.MshFileVersion = 2.2;
