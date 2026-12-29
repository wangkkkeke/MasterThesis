// B3: full disk + concave curved jaw arc-matched to specimen (center=origin)
// SHARED specimen: FULL disk Rd=0.0255 m, thickness t=0.026 m
// DEM = disk ∩ |x|<=xin (0.00975); FEM = left/right sectors
// NO flat crown (old ypl=24.75 mm removed)
// Based on geo/brazil_vstrip.geo partition principle
SetFactory("Built-in");

Rd = 0.0255;
t = 0.026;
lc = 0.0025;
xin = 0.00975;
ytop = Sqrt(Rd * Rd - xin * xin);
plate_h = 0.01;

Point(1) = {0, 0, 0, lc};
Point(2) = {Rd, 0, 0, lc};
Point(4) = {-Rd, 0, 0, lc};
Point(6) = {xin, ytop, 0, lc};
Point(7) = {xin, -ytop, 0, lc};
Point(8) = {-xin, ytop, 0, lc};
Point(9) = {-xin, -ytop, 0, lc};
Point(30) = {0, Rd, 0, lc};
Point(31) = {0, -Rd, 0, lc};

// DEM strip (full circular caps)
Line(1) = {6, 7};
Circle(2) = {7, 1, 31};
Circle(3) = {31, 1, 9};
Line(5) = {9, 8};
Circle(6) = {8, 1, 30};
Circle(7) = {30, 1, 6};
Line Loop(1) = {1, 2, 3, 5, 6, 7};

// FEM right / left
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

// B3: curved loading jaw — concave face MATCHES specimen circle
// Center of curvature = specimen center (0,0)
// Contact radius Rj = Rd (arc-matched); outer radius Ro = Rd + plate_h
// Contact projection half-width pw=0.012
// Orientation: concave toward specimen (NOT rotated 180 deg / convex punch)
pw = 0.012;
Rj = Rd;
Ro = Rd + plate_h;
y_c = Sqrt(Rd * Rd - pw * pw);

// top jaw
Point(20090) = {0, 0, 0, lc}; // same as Point(1); explicit for arcs
Point(20000) = {-pw, y_c, 0, lc};
Point(20001) = { pw, y_c, 0, lc};
Point(20004) = {0, Rd, 0, lc};
Point(20003) = {-pw * Ro / Rd, y_c * Ro / Rd, 0, lc};
Point(20002) = { pw * Ro / Rd, y_c * Ro / Rd, 0, lc};
Point(20005) = {0, Ro, 0, lc};
Circle(20000) = {20000, 1, 20004};
Circle(20001) = {20004, 1, 20001};
Line(20002) = {20001, 20002};
Circle(20003) = {20002, 1, 20005};
Circle(20004) = {20005, 1, 20003};
Line(20005) = {20003, 20000};
Line Loop(20000) = {20000, 20001, 20002, 20003, 20004, 20005};
Plane Surface(20000) = {20000};
outU[] = Extrude {0, 0, t} { Surface{20000}; };

// bottom jaw (mirror)
Point(21000) = {-pw * Ro / Rd, -y_c * Ro / Rd, 0, lc};
Point(21001) = { pw * Ro / Rd, -y_c * Ro / Rd, 0, lc};
Point(21005) = {0, -Ro, 0, lc};
Point(21003) = {-pw, -y_c, 0, lc};
Point(21002) = { pw, -y_c, 0, lc};
Point(21004) = {0, -Rd, 0, lc};
Circle(21000) = {21000, 1, 21005};
Circle(21001) = {21005, 1, 21001};
Line(21002) = {21001, 21002};
Circle(21003) = {21002, 1, 21004};
Circle(21004) = {21004, 1, 21003};
Line(21005) = {21003, 21000};
Line Loop(21000) = {21000, 21001, 21002, 21003, 21004, 21005};
Plane Surface(21000) = {21000};
outB[] = Extrude {0, 0, t} { Surface{21000}; };

Physical Volume("dem_strip", 1) = {outD[1]};
Physical Volume("fem_right", 2) = {outR[1]};
Physical Volume("fem_left", 3) = {outL[1]};
Physical Volume("plate_bot", 4) = {outB[1]};
Physical Volume("plate_top", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
