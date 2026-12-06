//==============================================================================
// FILE      : fw_first_wall.geo
// PURPOSE   : FIRST-WALL CHT GEOMETRY OF THE FLUX-BALANCE (FB) VERIFICATION
//             PAPER (FBSolve AGAINST ANSYS FEM): 1 m EUROFER BLOCK, HELIUM IN
//             RECTANGULAR CHANNELS (b = 15 mm WIDE, a = 10 mm HIGH,
//             D_h = 12 mm), 3 mm LIGAMENT UNDER THE HEATED FACE.
//
//             bent = 0  STRAIGHT CHANNEL (PAPER SEC. 3.2.1, FIG. 7):
//                       SECTION 21 mm (y) x 21 mm (z), ONE CHANNEL
//                       y = 3..18 mm, z = 8..18 mm, x = 0..1 m;
//                       INLET x = 0, OUTLET x = 1 m.
//             bent = 1  BENT CHANNEL (PAPER SEC. 3.2.2, FIG. 14):
//                       SECTION 39 mm (y) x 21 mm (z), TWO LEGS
//                       OUTLET LEG y = 3..18 mm, INLET LEG y = 21..36 mm,
//                       z = 8..18 mm, x = 0..0.990 m (10 mm SOLID END WALL);
//                       THE 3 mm RIB ENDS AT x = 0.975 m, SO A SHARP-CORNERED
//                       CROSS-OVER x = 0.975..0.990, y = 3..36 mm JOINS THE
//                       LEGS. CENTRE-LINE PATH = 2 x 0.9825 + 0.018
//                       = 1.983 m (PAPER: 1.983 m). INLET AND OUTLET AT x = 0.
//             tArm > 0  TOP tArm OF THE SOLID IS A SEPARATE VOLUME (TUNGSTEN
//                       ARMOUR, PAPER: 2 mm), PHYSICAL 21.
//
//             COORDINATES (METRES): x ALONG THE CHANNEL, y ACROSS (y = 0 ON
//             THE OUTLET-LEG SIDE, AS PAPER FIG. 15), z UP; HEATED FACE z = 21 mm.
//
// PHYSICAL  :  10 fluid (helium)   20 solid (Eurofer)   21 armour (tArm > 0)
//             511 inlet (mass flow + T)   520 outlet (p = 0)
//             532 heated face z = 21 mm (q_w)
//             530 every other external face (adiabatic)
//             FLUID-SOLID INTERFACE: SHARED (CONFORMAL) FACES, NOT TAGGED.
//
// MESH      : hF IN THE CHANNELS AND THE SOLID AROUND THEM (WITHIN dS OF A
//             CHANNEL, SO THE 3 mm LIGAMENT AND THE END WALL), GROWING TO hS
//             IN THE BULK SOLID. -clscale (cbs_case.sh --clscale) SCALES ALL.
//
// USAGE     : SET bent / tArm BEFORE Include (fw_straight_1m.geo,
//             fw_bent_1m.geo), OR gmsh fw_first_wall.geo -setnumber bent 1
//==============================================================================

SetFactory("OpenCASCADE");
Geometry.OCCBooleanPreserveNumbering = 1;
Geometry.OCCBoundsUseStl = 1;           // TIGHT BOUNDING BOXES FOR THE SELECTIONS

DefineConstant[
    bent  = {0,       Name "Case/1 bent channel (1) or straight (0)"},
    tArm  = {0.0,     Name "Case/2 armour thickness under the heated face (m)"},
    L     = {1.000,   Name "Geometry/1 length (m)"},
    H     = {0.021,   Name "Geometry/2 height (m)"},
    b     = {0.015,   Name "Geometry/3 channel width b (m)"},
    a     = {0.010,   Name "Geometry/4 channel height a (m)"},
    t     = {0.003,   Name "Geometry/5 side walls, rib, top ligament (m)"},
    tEnd  = {0.010,   Name "Geometry/6 bent: solid end wall (m)"},
    hF    = {0.0008,  Name "Mesh/1 channel and near-channel size (m)"},
    hS    = {0.0020,  Name "Mesh/2 bulk solid size (m)"},
    dS    = {0.003,   Name "Mesh/3 distance from a channel with size hF (m)"}
];

eps = 1.0e-5;                       // ENTITY-SELECTION TOLERANCE (FEATURES >= 2 mm)
zc0 = H - t - a;                    // CHANNEL BOTTOM (8 mm)
zc1 = H - t;                        // CHANNEL TOP (18 mm)

//==============================================================================
// 1. SOLID BLOCK AND FLUID PASSAGES
//==============================================================================

If (bent == 0)
    W = 2.0 * t + b;                                    // 21 mm
    Box(1) = {0, 0, 0, L, W, H};
    Box(2) = {0, t, zc0, L, b, a};
    fluid[] = {2};
    yIn0 = t;          yIn1 = t + b;                    // INLET  AT x = 0
    yOut0 = t;         yOut1 = t + b;                   // OUTLET AT x = L
    xOut = L;
Else
    W = 3.0 * t + 2.0 * b;                              // 39 mm
    xEnd = L - tEnd;                                    // 0.990 m
    xRib = xEnd - b;                                    // 0.975 m
    Box(1) = {0, 0, 0, L, W, H};
    Box(2) = {0, t, zc0, xEnd, b, a};                   // OUTLET LEG
    Box(3) = {0, 2.0 * t + b, zc0, xEnd, b, a};         // INLET LEG
    Box(4) = {xRib, t, zc0, xEnd - xRib, W - 2.0 * t, a};   // CROSS-OVER
    fluid[] = BooleanUnion{ Volume{2}; Delete; }{ Volume{3, 4}; Delete; };
    yIn0 = 2.0 * t + b; yIn1 = 2.0 * t + 2.0 * b;      // INLET  AT x = 0
    yOut0 = t;          yOut1 = t + b;                  // OUTLET AT x = 0
    xOut = 0.0;
EndIf

allVol[] = BooleanFragments{ Volume{1}; Delete; }{ Volume{fluid[]}; Delete; };

//==============================================================================
// 2. VOLUME IDENTIFICATION
//==============================================================================

vFluid[] = Volume In BoundingBox { -eps, t - eps, zc0 - eps, L + eps, W - t + eps, zc1 + eps };
vArmour[] = {};
If (tArm > 0)
    // THE ARMOUR LAYER IS CUT FROM THE SOLID BY A PLANE z = H - tArm
    Box(100) = {-0.01, -0.01, H - tArm, L + 0.02, W + 0.02, tArm + 0.01};
    vSolidOld[] = allVol[];
    vSolidOld[] -= vFluid[];
    cut[] = BooleanFragments{ Volume{vSolidOld[]}; Delete; }{ Volume{100}; Delete; };
    Recursive Delete { Volume{ Volume In BoundingBox { -0.02, -0.02, H - eps, L + 0.03, W + 0.03, H + 0.02 } }; }
    allVol[] = Volume In BoundingBox { -eps, -eps, -eps, L + eps, W + eps, H + eps };
    vArmour[] = Volume In BoundingBox { -eps, -eps, H - tArm - eps, L + eps, W + eps, H + eps };
EndIf

vSolid[] = allVol[];
vSolid[] -= vFluid[];
vSolid[] -= vArmour[];

If (#vFluid[] != 1 || #vSolid[] < 1)
    Error("Volume identification failed: %g fluid (expected 1), %g solid", #vFluid[], #vSolid[]);
    Abort;
EndIf

Physical Volume("fluid", 10) = {vFluid[]};
Physical Volume("solid", 20) = {vSolid[]};
If (tArm > 0)
    Physical Volume("solid_armour", 21) = {vArmour[]};
EndIf

//==============================================================================
// 3. BOUNDARY SURFACES
//==============================================================================

sInlet[]  = Surface In BoundingBox { -eps, yIn0 - eps, zc0 - eps, eps, yIn1 + eps, zc1 + eps };
sOutlet[] = Surface In BoundingBox { xOut - eps, yOut0 - eps, zc0 - eps, xOut + eps, yOut1 + eps, zc1 + eps };
sHeated[] = Surface In BoundingBox { -eps, -eps, H - eps, L + eps, W + eps, H + eps };

sExternal[] = Abs(CombinedBoundary { Volume{allVol[]}; });
sAdiabatic[] = sExternal[];
sAdiabatic[] -= sInlet[];
sAdiabatic[] -= sOutlet[];
sAdiabatic[] -= sHeated[];

If (#sInlet[] != 1 || #sOutlet[] != 1 || #sHeated[] != 1)
    Error("Boundary identification failed: inlet %g, outlet %g, heated %g (expected 1 each)",
          #sInlet[], #sOutlet[], #sHeated[]);
    Abort;
EndIf

Physical Surface("inlet", 511)          = {sInlet[]};
Physical Surface("outlet", 520)         = {sOutlet[]};
Physical Surface("heat_flux", 532)      = {sHeated[]};
Physical Surface("adiabatic_wall", 530) = {sAdiabatic[]};

//==============================================================================
// 4. MESH SIZE: hF INSIDE THE CHANNEL BOUNDING BOX GROWN BY dS, GROWING
//    TO hS OVER A FURTHER 2 dS. HXT TETRAHEDRA.
//==============================================================================

Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 10;
Mesh.Optimize = 1;

Field[1] = Box;
Field[1].VIn = hF;
Field[1].VOut = hS;
Field[1].XMin = -1.0;      Field[1].XMax = L + 1.0;
Field[1].YMin = t - dS;    Field[1].YMax = W - t + dS;
Field[1].ZMin = zc0 - dS;  Field[1].ZMax = H + 1.0;
Field[1].Thickness = 2.0 * dS;
Background Field = 1;
