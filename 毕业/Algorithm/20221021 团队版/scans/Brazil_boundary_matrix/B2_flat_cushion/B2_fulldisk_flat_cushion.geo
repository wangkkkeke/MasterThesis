// B2: full disk + flat platen + cushion (independent boundary scheme)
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

// B2: flat platen + cushion layer (NOT curved jaw, NOT steel rod)
// cushion thickness hc=0.0005 m (GEO provisional; material later in inp stage)
// stack: specimen -> cushion -> plate
pw = 0.012;
hc = 0.0005;
y0 = 0.0255;
y1 = 0.026;
y2 = 0.036;

// cushion_top (high tags avoid Extrude collisions)
Point(22000) = {-pw, y0, 0, lc};
Point(22001) = { pw, y0, 0, lc};
Point(22002) = { pw, y1, 0, lc};
Point(22003) = {-pw, y1, 0, lc};
Line(22000) = {22000, 22001};
Line(22001) = {22001, 22002};
Line(22002) = {22002, 22003};
Line(22003) = {22003, 22000};
Line Loop(22000) = {22000, 22001, 22002, 22003};
Plane Surface(22000) = {22000};
outCT[] = Extrude {0, 0, t} { Surface{22000}; };

// plate_top above cushion
Point(20000) = {-pw, y1, 0, lc};
Point(20001) = { pw, y1, 0, lc};
Point(20002) = { pw, y2, 0, lc};
Point(20003) = {-pw, y2, 0, lc};
Line(20000) = {20000, 20001};
Line(20001) = {20001, 20002};
Line(20002) = {20002, 20003};
Line(20003) = {20003, 20000};
Line Loop(20000) = {20000, 20001, 20002, 20003};
Plane Surface(20000) = {20000};
outU[] = Extrude {0, 0, t} { Surface{20000}; };

// cushion_bot
Point(23000) = {-pw, -y1, 0, lc};
Point(23001) = { pw, -y1, 0, lc};
Point(23002) = { pw, -y0, 0, lc};
Point(23003) = {-pw, -y0, 0, lc};
Line(23000) = {23000, 23001};
Line(23001) = {23001, 23002};
Line(23002) = {23002, 23003};
Line(23003) = {23003, 23000};
Line Loop(23000) = {23000, 23001, 23002, 23003};
Plane Surface(23000) = {23000};
outCB[] = Extrude {0, 0, t} { Surface{23000}; };

// plate_bot below cushion
Point(21000) = {-pw, -y2, 0, lc};
Point(21001) = { pw, -y2, 0, lc};
Point(21002) = { pw, -y1, 0, lc};
Point(21003) = {-pw, -y1, 0, lc};
Line(21000) = {21000, 21001};
Line(21001) = {21001, 21002};
Line(21002) = {21002, 21003};
Line(21003) = {21003, 21000};
Line Loop(21000) = {21000, 21001, 21002, 21003};
Plane Surface(21000) = {21000};
outB[] = Extrude {0, 0, t} { Surface{21000}; };

Physical Volume("dem_strip", 1) = {outD[1]};
Physical Volume("fem_right", 2) = {outR[1]};
Physical Volume("fem_left", 3) = {outL[1]};
Physical Volume("plate_bot", 4) = {outB[1]};
Physical Volume("plate_top", 5) = {outU[1]};
Physical Volume("cushion_bot", 6) = {outCB[1]};
Physical Volume("cushion_top", 7) = {outCT[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
