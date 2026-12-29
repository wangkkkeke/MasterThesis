// B-line: D50 x T25 mm true symbiotic Brazil
// Specimen: Rd=0.025, t=0.025; DEM strip |x|<=xin; FEM left/right sectors
// Plates aligned to d50_fin_b255 audit: half-width 15 mm, thickness 3 mm, contact y=+/-Rd
// xin=0.00975 initial design; must re-validate after mesh+pack
SetFactory("Built-in");

Rd = 0.025;
t = 0.025;
lc = 0.0025;
xin = 0.00975;
ytop = Sqrt(Rd * Rd - xin * xin);

// d50-aligned flat plates
pw = 0.015;
plate_h = 0.003;
y_contact = Rd;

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

// flat plates: contact y=+/-Rd, half-width pw=0.015, thickness plate_h=0.003
Point(20000) = {-pw, y_contact, 0, lc};
Point(20001) = { pw, y_contact, 0, lc};
Point(20002) = { pw, y_contact + plate_h, 0, lc};
Point(20003) = {-pw, y_contact + plate_h, 0, lc};
Line(20000) = {20000, 20001};
Line(20001) = {20001, 20002};
Line(20002) = {20002, 20003};
Line(20003) = {20003, 20000};
Line Loop(20000) = {20000, 20001, 20002, 20003};
Plane Surface(20000) = {20000};
outU[] = Extrude {0, 0, t} { Surface{20000}; };

Point(21000) = {-pw, -(y_contact + plate_h), 0, lc};
Point(21001) = { pw, -(y_contact + plate_h), 0, lc};
Point(21002) = { pw, -y_contact, 0, lc};
Point(21003) = {-pw, -y_contact, 0, lc};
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

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
