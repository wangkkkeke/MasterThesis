// B2_curved_same_span — concave jaws, contact projection x=±pw, pw=12 mm
// Specimen identical to B0 / geo/brazil_vstrip.geo
//
// Radius definitions (from geo/brazil_vstrip.geo):
//   Rd  = 0.0255  disk outer radius (geo has no separate Rs symbol)
//   ypl = 0.02475 continuum flat crown height
//   g0  = Rd - ypl = 0.00075  B0 center gap to crown
//   Rj  = Rd + g0 = 0.02625  jaw radius
//
// Top contact face (center OUTSIDE specimen):
//   Cj+ = (0, cy), cy = Rd + Rj
//   x^2 + (y - cy)^2 = Rj^2 , specimen-facing branch:
//   y_c(x) = cy - Sqrt(Rj^2 - x^2) = Rd + Rj - Sqrt(Rj^2 - x^2)
// Outer face = normal offset plate_h toward center: radius Ro = Rj - plate_h
// Bottom: mirror Cj- = (0, -cy)
// High entity tags (>=20000) avoid Extrude collisions
// pw := half-width (contact projection)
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
g0 = Rd - ypl;
Rj = Rd + g0;
cy = Rd + Rj;
Ro = Rj - plate_h;
s_pw = Sqrt(Rj * Rj - pw * pw);
y_c_pw = cy - s_pw;
x_o = pw * Ro / Rj;
y_o_pw = cy - s_pw * Ro / Rj;
y_o0 = cy - Ro;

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

// ----- plate_top -----
Point(20090) = {0, cy, 0, lc};
Point(20000) = {-pw, y_c_pw, 0, lc};
Point(20001) = { pw, y_c_pw, 0, lc};
Point(20004) = {0, Rd, 0, lc};
Point(20003) = {-x_o, y_o_pw, 0, lc};
Point(20002) = { x_o, y_o_pw, 0, lc};
Point(20005) = {0, y_o0, 0, lc};
Circle(20000) = {20000, 20090, 20004};
Circle(20001) = {20004, 20090, 20001};
Line(20002) = {20001, 20002};
Circle(20003) = {20002, 20090, 20005};
Circle(20004) = {20005, 20090, 20003};
Line(20005) = {20003, 20000};
Line Loop(20000) = {20000, 20001, 20002, 20003, 20004, 20005};
Plane Surface(20000) = {20000};
outU[] = Extrude {0, 0, t} { Surface{20000}; };

// ----- plate_bot -----
Point(21090) = {0, -cy, 0, lc};
Point(21000) = {-x_o, -y_o_pw, 0, lc};
Point(21001) = { x_o, -y_o_pw, 0, lc};
Point(21005) = {0, -y_o0, 0, lc};
Point(21003) = {-pw, -y_c_pw, 0, lc};
Point(21002) = { pw, -y_c_pw, 0, lc};
Point(21004) = {0, -Rd, 0, lc};
Circle(21000) = {21000, 21090, 21005};
Circle(21001) = {21005, 21090, 21001};
Line(21002) = {21001, 21002};
Circle(21003) = {21002, 21090, 21004};
Circle(21004) = {21004, 21090, 21003};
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
