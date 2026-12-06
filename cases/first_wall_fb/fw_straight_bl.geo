//==============================================================================
// FILE      : fw_straight_bl.geo
// PURPOSE   : STRAIGHT FIRST-WALL CHANNEL (FB PAPER SEC. 3.2.1) WITH A
//             STRUCTURED NEAR-WALL LAYER IN THE HELIUM, FOR THE CHT WALL
//             MODEL AT A CONTROLLED FIRST-NODE HEIGHT:
//               - CROSS-SECTION (y-z) MESHED IN 2-D: nBL STRETCHED LAYERS ON
//                 ALL FOUR CHANNEL WALLS (FIRST LAYER dW1, RATIO rBL), A
//                 STRUCTURED CORE, UNSTRUCTURED EUROFER AROUND THEM
//               - EXTRUDED ALONG x INTO TETRAHEDRA (3 PER PRISM); THE SAMPLE
//                 NODE OF EVERY WALL FACE IS THEN EXACTLY dW1 FROM THE WALL
//                 (NO FACE-TO-FACE SCATTER OF THE WALL-LAW SAMPLE HEIGHT)
//               - OPTIONAL UNHEATED LEAD-IN x = -Lin..0 (HELIUM IN ITS
//                 EUROFER SHELL, NO q_w, NO Qv), SO THE FLOW IS DEVELOPED
//                 WHERE THE HEATING STARTS (x = 0), AS ASSUMED BY THE FB AND
//                 FEM MODELS
//
//             SAME SECTION AS fw_first_wall.geo (bent = 0): 21 x 21 mm,
//             CHANNEL y = 3..18 mm, z = 8..18 mm; HEATED FACE z = 21 mm,
//             x = 0..L. COORDINATES IN METRES.
//
//             FIRST-NODE y+ = dW1 u_tau / nu, u_tau = 2.33 m/s,
//             nu = 4.748e-6 m2/s (Re 1.28e5):  dW1 = 0.05 mm -> y+ 25,
//             0.10 mm -> y+ 49, 0.20 mm -> y+ 98 (MEAN OVER THE PERIMETER;
//             LOWER IN THE CORNERS).
//
// PHYSICAL  :  10 fluid   20 solid x = 0..L (Qv, MATERIAL 1)
//              22 lead-in solid x < 0 (MATERIAL 2, UNHEATED)
//             511 inlet (x = -Lin)   520 outlet (x = L)
//             532 heated face z = 21 mm, x = 0..L
//             530 every other external face (adiabatic)
//             FLUID-SOLID INTERFACE: SHARED (CONFORMAL) FACES, NOT TAGGED.
//
// USAGE     : SET PARAMETERS BEFORE Include (fw_straight_bl_*.geo), OR
//             gmsh fw_straight_bl.geo -3 -setnumber dW1 0.0002
//             --clscale IN cbs_case.sh SCALES ONLY THE EUROFER SIZES;
//             THE LAYER AND x COUNTS ARE FIXED HERE.
//==============================================================================

DefineConstant[
    L     = {1.000,   Name "Geometry/1 heated length (m)"},
    Lin   = {0.480,   Name "Geometry/2 unheated lead-in (m), 0 = none"},
    H     = {0.021,   Name "Geometry/3 height (m)"},
    b     = {0.015,   Name "Geometry/4 channel width b (m)"},
    a     = {0.010,   Name "Geometry/5 channel height a (m)"},
    t     = {0.003,   Name "Geometry/6 side walls and top ligament (m)"},
    dW1   = {0.0001,  Name "Mesh/1 first layer at the wall (m)"},
    rBL   = {1.25,    Name "Mesh/2 layer growth ratio"},
    nBL   = {6,       Name "Mesh/3 number of near-wall layers"},
    hT    = {0.0005,  Name "Mesh/4 size along the channel walls (m)"},
    hTop  = {0.0008,  Name "Mesh/5 Eurofer size at the heated face (m)"},
    hBot  = {0.0016,  Name "Mesh/6 Eurofer size at the bottom (m)"},
    xFine = {0.200,   Name "Mesh/7 heated length with fine x steps (m)"},
    dxF   = {0.001,   Name "Mesh/8 x step for x = 0..xFine (m)"},
    dxC   = {0.002,   Name "Mesh/9 x step for x = xFine..L (m)"},
    dxIn  = {0.003,   Name "Mesh/10 x step in the lead-in (m)"}
];

eps = 1.0e-7;
W   = 2.0 * t + b;                       // 21 mm
zc0 = H - t - a;                         // CHANNEL BOTTOM 8 mm
zc1 = H - t;                             // CHANNEL TOP 18 mm
y0  = t;
y1  = t + b;
T   = dW1 * (rBL^nBL - 1.0) / (rBL - 1.0);     // TOTAL LAYER THICKNESS
nY  = Ceil(b / hT);                      // DIVISIONS ACROSS / UP THE CHANNEL
nZ  = Ceil(a / hT);
x0  = -Lin;

If (2.0 * T > 0.8 * a)
    Error("Near-wall layers too thick: 2 T = %g m against a = %g m", 2.0 * T, a);
    Abort;
EndIf

//==============================================================================
// 1. CROSS-SECTION AT x = x0 (BUILT-IN KERNEL)
//==============================================================================

// EUROFER OUTLINE
p1 = newp; Point(p1) = {x0, 0, 0, hBot};
p2 = newp; Point(p2) = {x0, W, 0, hBot};
p3 = newp; Point(p3) = {x0, W, H, hTop};
p4 = newp; Point(p4) = {x0, 0, H, hTop};
// CHANNEL CORNERS (WALL) AND LAYER-EDGE CORNERS
c1 = newp; Point(c1) = {x0, y0, zc0, hT};
c2 = newp; Point(c2) = {x0, y1, zc0, hT};
c3 = newp; Point(c3) = {x0, y1, zc1, hT};
c4 = newp; Point(c4) = {x0, y0, zc1, hT};
i1 = newp; Point(i1) = {x0, y0 + T, zc0 + T, hT};
i2 = newp; Point(i2) = {x0, y1 - T, zc0 + T, hT};
i3 = newp; Point(i3) = {x0, y1 - T, zc1 - T, hT};
i4 = newp; Point(i4) = {x0, y0 + T, zc1 - T, hT};

o1 = newl; Line(o1) = {p1, p2};
o2 = newl; Line(o2) = {p2, p3};
o3 = newl; Line(o3) = {p3, p4};
o4 = newl; Line(o4) = {p4, p1};
w1 = newl; Line(w1) = {c1, c2};          // CHANNEL WALLS: BOTTOM, RIGHT, TOP, LEFT
w2 = newl; Line(w2) = {c2, c3};
w3 = newl; Line(w3) = {c3, c4};
w4 = newl; Line(w4) = {c4, c1};
e1 = newl; Line(e1) = {i1, i2};          // LAYER EDGES
e2 = newl; Line(e2) = {i2, i3};
e3 = newl; Line(e3) = {i3, i4};
e4 = newl; Line(e4) = {i4, i1};
d1 = newl; Line(d1) = {c1, i1};          // CORNER DIAGONALS, WALL -> CORE
d2 = newl; Line(d2) = {c2, i2};
d3 = newl; Line(d3) = {c3, i3};
d4 = newl; Line(d4) = {c4, i4};

Transfinite Curve{w1, e1, w3, e3} = nY + 1;
Transfinite Curve{w2, e2, w4, e4} = nZ + 1;
Transfinite Curve{d1, d2, d3, d4} = nBL + 1 Using Progression rBL;

cl = newll; Curve Loop(cl) = {w1, d2, -e1, -d1};   sB  = news; Plane Surface(sB)  = {cl};
cl = newll; Curve Loop(cl) = {w2, d3, -e2, -d2};   sR  = news; Plane Surface(sR)  = {cl};
cl = newll; Curve Loop(cl) = {w3, d4, -e3, -d3};   sT  = news; Plane Surface(sT)  = {cl};
cl = newll; Curve Loop(cl) = {w4, d1, -e4, -d4};   sL  = news; Plane Surface(sL)  = {cl};
cl = newll; Curve Loop(cl) = {e1, e2, e3, e4};     sC  = news; Plane Surface(sC)  = {cl};
clO = newll; Curve Loop(clO) = {o1, o2, o3, o4};
clW = newll; Curve Loop(clW) = {w1, w2, w3, w4};
sS = news; Plane Surface(sS) = {clO, clW};

Transfinite Surface{sB} = {c1, c2, i2, i1};
Transfinite Surface{sR} = {c2, c3, i3, i2};
Transfinite Surface{sT} = {c3, c4, i4, i3};
Transfinite Surface{sL} = {c4, c1, i1, i4};
Transfinite Surface{sC} = {i1, i2, i3, i4};

fluidS[] = {sB, sR, sT, sL, sC};

//==============================================================================
// 2. EXTRUSION ALONG x: LEAD-IN (OPTIONAL), THEN THE HEATED LENGTH
//==============================================================================

nIn = Ceil(Lin / dxIn);
nF  = Ceil(xFine / dxF);
nC  = Ceil((L - xFine) / dxC);

vFluid[] = {};
vLead[]  = {};
baseF[]  = fluidS[];
baseS    = sS;
If (Lin > 0)
    topF[] = {};
    For k In {0 : #fluidS[] - 1}
        ex[] = Extrude {Lin, 0, 0} { Surface{fluidS[k]}; Layers{nIn}; };
        topF[] += ex[0];
        vFluid[] += ex[1];
    EndFor
    ex[] = Extrude {Lin, 0, 0} { Surface{sS}; Layers{nIn}; };
    baseS = ex[0];
    vLead[] += ex[1];
    baseF[] = topF[];
EndIf

For k In {0 : #baseF[] - 1}
    ex[] = Extrude {L, 0, 0} { Surface{baseF[k]}; Layers{ {nF, nC}, {xFine / L, 1} }; };
    vFluid[] += ex[1];
EndFor
ex[] = Extrude {L, 0, 0} { Surface{baseS}; Layers{ {nF, nC}, {xFine / L, 1} }; };
vSolid[] = {ex[1]};

//==============================================================================
// 3. PHYSICAL GROUPS
//==============================================================================

Physical Volume("fluid", 10) = {vFluid[]};
Physical Volume("solid", 20) = {vSolid[]};
If (Lin > 0)
    Physical Volume("solid_leadin", 22) = {vLead[]};
EndIf

sInlet[]  = Surface In BoundingBox { x0 - eps, y0 - eps, zc0 - eps, x0 + eps, y1 + eps, zc1 + eps };
sOutlet[] = Surface In BoundingBox { L - eps, y0 - eps, zc0 - eps, L + eps, y1 + eps, zc1 + eps };
sHeated[] = Surface In BoundingBox { -eps, -eps, H - eps, L + eps, W + eps, H + eps };

sExternal[] = Abs(CombinedBoundary { Volume{vFluid[], vSolid[], vLead[]}; });
sAdiabatic[] = sExternal[];
sAdiabatic[] -= sInlet[];
sAdiabatic[] -= sOutlet[];
sAdiabatic[] -= sHeated[];

If (#sInlet[] != 5 || #sOutlet[] != 5 || #sHeated[] != 1)
    Error("Boundary identification failed: inlet %g, outlet %g (expected 5), heated %g (expected 1)",
          #sInlet[], #sOutlet[], #sHeated[]);
    Abort;
EndIf

Physical Surface("inlet", 511)          = {sInlet[]};
Physical Surface("outlet", 520)         = {sOutlet[]};
Physical Surface("heat_flux", 532)      = {sHeated[]};
Physical Surface("adiabatic_wall", 530) = {sAdiabatic[]};

//==============================================================================
// 4. MESH OPTIONS
//==============================================================================

Mesh.Algorithm = 6;                      // EUROFER SECTION: FRONTAL-DELAUNAY
Mesh.MeshSizeFromCurvature = 0;

Printf("near-wall layers: dW1 = %g m, ratio %g, %g layers, total %g m", dW1, rBL, nBL, T);
Printf("channel divisions %g x %g; x layers: lead-in %g, heated %g + %g", nY, nZ, nIn, nF, nC);
