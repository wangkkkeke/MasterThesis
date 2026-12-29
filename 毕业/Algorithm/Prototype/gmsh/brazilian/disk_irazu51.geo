// 3D Brazilian disc — Irazu Verification Manual §3 geometry
// D=51 mm, t=26 mm. Full-disk rock (phys 1) + rigid plates (4/5).
// Strategy A packing track; does not replace disk_br15.
//
// Mesh: gmsh disk_irazu51.geo -3 -o disk_irazu51.msh -format msh2
//
SetFactory("Built-in");

Rd = 0.0255;
t = 0.026;
lc = 0.0025;   /* FEM display mesh; DEM radius chosen separately */
gap = 1.0e-4;
plate_h = 0.010;
pw = Rd;

Point(1) = {0, 0, 0, lc};
Point(2) = { Rd, 0, 0, lc};
Point(3) = {0, Rd, 0, lc};
Point(4) = {-Rd, 0, 0, lc};
Point(5) = {0, -Rd, 0, lc};

Circle(1) = {2, 1, 3};
Circle(2) = {3, 1, 4};
Circle(3) = {4, 1, 5};
Circle(4) = {5, 1, 2};
Line Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

outR[] = Extrude {0, 0, t} { Surface{1}; };

// Upper rigid plate (Physical 5)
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

// Lower rigid plate (Physical 4)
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

Physical Volume("Rock", 1) = {outR[1]};
Physical Volume("LowerRigidPlate", 4) = {outD[1]};
Physical Volume("UpperRigidPlate", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
