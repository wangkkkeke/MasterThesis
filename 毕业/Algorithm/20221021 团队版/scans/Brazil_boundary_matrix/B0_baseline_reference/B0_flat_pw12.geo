// B0_baseline_reference — flat platen, half-width pw=12 mm
// Mother skeleton: geo/brazil_vstrip.geo
// ONLY change vs original geo plate: contact face y = ±Rd (±25.5 mm), not ±ypl
// Specimen / DEM–FEM partition / thickness UNCHANGED
// pw := half-width
SetFactory("Built-in");

Rd = 0.0255;
t = 0.026;
lc = 0.0025;
xin = 0.00975;
ytop = Sqrt(Rd * Rd - xin * xin);
pw = 0.012;
plate_h = 0.010;
ypl = 0.02475;
xc = Sqrt(Rd * Rd - ypl * ypl);
y_contact = Rd;

Point(1) = {0, 0, 0, lc};
Point(2) = {Rd, 0, 0, lc};
Point(4) = {-Rd, 0, 0, lc};
Point(6) = {xin, ytop, 0, lc};
Point(7) = {xin, -ytop, 0, lc};
Point(8) = {-xin, ytop, 0, lc};
Point(9) = {-xin, -ytop, 0, lc};
Point(20) = {xc, ypl, 0, lc};
Point(21) = {-xc, ypl, 0, lc};
Point(22) = {xc, -ypl, 0, lc};
Point(23) = {-xc, -ypl, 0, lc};

Line(1) = {6, 7};
Circle(2) = {7, 1, 22};
Line(3) = {22, 23};
Circle(4) = {23, 1, 9};
Line(5) = {9, 8};
Circle(6) = {8, 1, 21};
Line(7) = {21, 20};
Circle(8) = {20, 1, 6};
Line Loop(1) = {1, 2, 3, 4, 5, 6, 7, 8};

Circle(13) = {6, 1, 2};
Circle(14) = {2, 1, 7};
Line Loop(2) = {13, 14, -1};

Circle(11) = {9, 1, 4};
Circle(12) = {4, 1, 8};
Line Loop(3) = {-5, 11, 12};

Plane Surface(1) = {1};
Plane Surface(2) = {2};
Plane Surface(3) = {3};

outD[] = Extrude {0, 0, t} { Surface{1}; };
outR[] = Extrude {0, 0, t} { Surface{2}; };
outL[] = Extrude {0, 0, t} { Surface{3}; };

// plate_top: contact y=+Rd, back y=+Rd+plate_h, x=±pw
Point(1000) = {-pw, y_contact, 0, lc};
Point(1001) = { pw, y_contact, 0, lc};
Point(1002) = { pw, y_contact + plate_h, 0, lc};
Point(1003) = {-pw, y_contact + plate_h, 0, lc};
Line(1000) = {1000, 1001};
Line(1001) = {1001, 1002};
Line(1002) = {1002, 1003};
Line(1003) = {1003, 1000};
Line Loop(1000) = {1000, 1001, 1002, 1003};
Plane Surface(1000) = {1000};
outU[] = Extrude {0, 0, t} { Surface{1000}; };

// plate_bot: contact y=-Rd, back y=-(Rd+plate_h)
Point(1100) = {-pw, -(y_contact + plate_h), 0, lc};
Point(1101) = { pw, -(y_contact + plate_h), 0, lc};
Point(1102) = { pw, -y_contact, 0, lc};
Point(1103) = {-pw, -y_contact, 0, lc};
Line(1100) = {1100, 1101};
Line(1101) = {1101, 1102};
Line(1102) = {1102, 1103};
Line(1103) = {1103, 1100};
Line Loop(1100) = {1100, 1101, 1102, 1103};
Plane Surface(1100) = {1100};
outB[] = Extrude {0, 0, t} { Surface{1100}; };

Physical Volume("dem_strip", 1) = {outD[1]};
Physical Volume("fem_right", 2) = {outR[1]};
Physical Volume("fem_left", 3) = {outL[1]};
Physical Volume("plate_bot", 4) = {outB[1]};
Physical Volume("plate_top", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
