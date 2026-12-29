// 3D Brazilian disc — Irazu §3 + Strategy A strip-cut FEM
// D=51 mm, t=26 mm. DEM strip half-width = 0.25*Rd (same as A6 BAND_FRAC).
// Vertical planar cuts at x=±band so FEM boundary is flat (no centroid jagged).
//
// Physical Volume IDs:
//   1 = RightFEM
//   2 = DEMVoid   (skipped on mesh_import when not in fem ids)
//   3 = LeftFEM
//   4 = LowerRigidPlate
//   5 = UpperRigidPlate
//
// Mesh: gmsh disk_irazu51_strip.geo -3 -o disk_irazu51_strip.msh -format msh2
//
SetFactory("Built-in");

Rd = 0.0255;
band = 0.25 * Rd;   /* = BAND_FRAC * Rd in A6–A8 */
t = 0.026;
lc = 0.0025;
gap = 1.0e-4;
plate_h = 0.010;
pw = Rd;

y_int = Sqrt(Rd*Rd - band*band);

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
