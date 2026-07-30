// Mode I SEN plate — ADR015 five-body pattern (Prototype)
// Physical Volume IDs:
//   1 = RightFEM, 2 = DEMVoid, 3 = LeftFEM
//   4 = LowerRigidPlate, 5 = UpperRigidPlate
// Geometric pre-crack notch is NOT cut in the mesh (avoids PLC issues).
// Phase-1 Driver introduces pre-crack by deactivating bonds along the ligament.
// Mesh: gmsh mode_i_sen.geo -3 -o mode_i_sen.msh -format msh2
//
SetFactory("Built-in");

W = 0.100;
H = 0.200;
band = 0.0125;
t = 0.005;
lc = 0.005;
gap = 1.0e-4;
plate_h = 0.010;

xw = 0.5 * W;
yh = 0.5 * H;
pw = xw;

// Right FEM
Point(1) = { band, -yh, 0, lc};
Point(2) = { xw,   -yh, 0, lc};
Point(3) = { xw,    yh, 0, lc};
Point(4) = { band,  yh, 0, lc};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Line Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// Left FEM
Point(5) = {-xw,  -yh, 0, lc};
Point(6) = {-band,-yh, 0, lc};
Point(7) = {-band, yh, 0, lc};
Point(8) = {-xw,   yh, 0, lc};
Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8}; Line(8) = {8, 5};
Line Loop(2) = {5, 6, 7, 8};
Plane Surface(2) = {2};

// DEM void (solid strip; pre-crack via bonds in Driver)
Point(10) = {-band, -yh, 0, lc};
Point(11) = { band, -yh, 0, lc};
Point(12) = { band,  yh, 0, lc};
Point(13) = {-band,  yh, 0, lc};
Line(10) = {10, 11}; Line(11) = {11, 12}; Line(12) = {12, 13}; Line(13) = {13, 10};
Line Loop(3) = {10, 11, 12, 13};
Plane Surface(3) = {3};

outR[] = Extrude {0, 0, t} { Surface{1}; };
outL[] = Extrude {0, 0, t} { Surface{2}; };
outS[] = Extrude {0, 0, t} { Surface{3}; };

// Upper plate
Point(1000) = {-pw, yh + gap, 0, lc};
Point(1001) = { pw, yh + gap, 0, lc};
Point(1002) = { pw, yh + gap + plate_h, 0, lc};
Point(1003) = {-pw, yh + gap + plate_h, 0, lc};
Line(1000) = {1000, 1001};
Line(1001) = {1001, 1002};
Line(1002) = {1002, 1003};
Line(1003) = {1003, 1000};
Line Loop(1000) = {1000, 1001, 1002, 1003};
Plane Surface(1000) = {1000};
outU[] = Extrude {0, 0, t} { Surface{1000}; };

// Lower plate
Point(1100) = {-pw, -(yh + gap + plate_h), 0, lc};
Point(1101) = { pw, -(yh + gap + plate_h), 0, lc};
Point(1102) = { pw, -(yh + gap), 0, lc};
Point(1103) = {-pw, -(yh + gap), 0, lc};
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
// Mesh from CLI: gmsh mode_i_sen.geo -3 -o mode_i_sen.msh -format msh2
