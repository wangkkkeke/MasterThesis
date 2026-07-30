// Brazilian Disc BR1.5 -- ADR014 Contact Loading Framework (Phase 1 geometry)
// Five bodies: specimen (1-3) + rigid plates (4-5). Gmsh only; no solver params.
//
// Physical Volume IDs (ADR014):
//   1 = RightFEM
//   2 = DEMVoid
//   3 = LeftFEM
//   4 = LowerRigidPlate
//   5 = UpperRigidPlate
//
// Plates: Tet yes, Sphere no. Gap > 0 => disjoint volumes (no BooleanFragments).
// Mesh from CLI: gmsh disk_br15.geo -3 -o disk_br15.msh -format msh2
//
SetFactory("Built-in");

Rd = 0.050;
band = 0.0125;
t = 0.005;
lc = 0.005;
gap = 1.0e-4;
plate_h = 0.010;
pw = Rd;

y_int = Sqrt(Rd*Rd - band*band);

// ========== Specimen (same as disk_br1) ==========
Point(1) = {0, 0, 0, lc};
Point(2) = { band,  y_int, 0, lc};
Point(3) = { band, -y_int, 0, lc};
Point(4) = {-band,  y_int, 0, lc};
Point(5) = {-band, -y_int, 0, lc};
Point(6) = { Rd, 0, 0, lc};
Point(7) = {-Rd, 0, 0, lc};

Line(3) = {2, 3};
Line(6) = {4, 5};

Circle(1) = {2, 1, 6};
Circle(2) = {6, 1, 3};
Line Loop(1) = {1, 2, -3};
Plane Surface(1) = {1};

Circle(4) = {4, 1, 7};
Circle(5) = {7, 1, 5};
Line Loop(2) = {4, 5, -6};
Plane Surface(2) = {2};

Circle(7) = {2, 1, 4};
Circle(8) = {5, 1, 3};
Line Loop(3) = {7, 6, 8, -3};
Plane Surface(3) = {3};

outR[] = Extrude {0, 0, t} { Surface{1}; };
outL[] = Extrude {0, 0, t} { Surface{2}; };
outS[] = Extrude {0, 0, t} { Surface{3}; };

// ========== Upper Rigid Plate (Physical 5) — high tags avoid Extrude clash ==========
Point(1000) = {-pw, Rd + gap, 0, lc};
Point(1001) = { pw, Rd + gap, 0, lc};
Point(1002) = { pw, Rd + gap + plate_h, 0, lc};
Point(1003) = {-pw, Rd + gap + plate_h, 0, lc};
Line(1000) = {1000, 1001};
Line(1001) = {1001, 1002};
Line(1002) = {1002, 1003};
Line(1003) = {1003, 1000};
Line Loop(1000) = {1000, 1001, 1002, 1003};
Plane Surface(1000) = {1000};
outU[] = Extrude {0, 0, t} { Surface{1000}; };

// ========== Lower Rigid Plate (Physical 4) ==========
Point(1100) = {-pw, -(Rd + gap + plate_h), 0, lc};
Point(1101) = { pw, -(Rd + gap + plate_h), 0, lc};
Point(1102) = { pw, -(Rd + gap), 0, lc};
Point(1103) = {-pw, -(Rd + gap), 0, lc};
Line(1100) = {1100, 1101};
Line(1101) = {1101, 1102};
Line(1102) = {1102, 1103};
Line(1103) = {1103, 1100};
Line Loop(1100) = {1100, 1101, 1102, 1103};
Plane Surface(1100) = {1100};
outD[] = Extrude {0, 0, t} { Surface{1100}; };

Physical Volume("RightFEM", 1) = {outR[1]};
Physical Volume("DEMVoid", 2) = {outS[1]};
Physical Volume("LeftFEM", 3) = {outL[1]};
Physical Volume("LowerRigidPlate", 4) = {outD[1]};
Physical Volume("UpperRigidPlate", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
// Mesh from CLI only (avoid double Mesh when .geo also Meshes)
