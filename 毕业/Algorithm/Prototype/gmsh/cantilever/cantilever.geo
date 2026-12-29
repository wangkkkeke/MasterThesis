// Cantilever pre-partition continuum (Baseline V2 / ADR026)
// LEFT_FEM | geometric GAP (no tets, no DEM Physical) | RIGHT_FEM
// DEM filled by Prototype Mask (BAND_HALF); NOT modeled in this .geo.
//
// Gap width = 2 * BAND_HALF = 0.025  (x in [0.5-bh, 0.5+bh])
//
// Build:
//   gmsh -0 gmsh/cantilever/cantilever.geo -o gmsh/cantilever/cantilever.msh -format msh2

SetFactory("Built-in");

L  = 1.0;
W  = 0.01;
H  = 0.01;
bh = 0.0125;           // BAND_HALF freeze; gap half-width
xl = 0.5 * L - bh;     // left FEM ends at gap start
xr = 0.5 * L + bh;     // right FEM starts at gap end
lc = 0.05;

// ---- LEFT FEM box: x in [0, xl] ----
Point(1)  = {0,  -W/2, -H/2, lc};
Point(2)  = {0,   W/2, -H/2, lc};
Point(3)  = {0,   W/2,  H/2, lc};
Point(4)  = {0,  -W/2,  H/2, lc};
Point(5)  = {xl, -W/2, -H/2, lc};
Point(6)  = {xl,  W/2, -H/2, lc};
Point(7)  = {xl,  W/2,  H/2, lc};
Point(8)  = {xl, -W/2,  H/2, lc};

Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Line Loop(1) = {1, 2, 3, 4}; Plane Surface(1) = {1}; // FIXED face

Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8}; Line(8) = {8, 5};
Line Loop(2) = {5, 6, 7, 8}; Plane Surface(2) = {2}; // left gap face

Line(9)  = {1, 5}; Line(10) = {2, 6}; Line(11) = {3, 7}; Line(12) = {4, 8};
Line Loop(3) = {1, 10, -5, -9};  Plane Surface(3) = {3};
Line Loop(4) = {2, 11, -6, -10}; Plane Surface(4) = {4};
Line Loop(5) = {3, 12, -7, -11}; Plane Surface(5) = {5};
Line Loop(6) = {4, 9, -8, -12};  Plane Surface(6) = {6};
Surface Loop(1) = {1, 2, 3, 4, 5, 6};
Volume(1) = {1};

// ---- RIGHT FEM box: x in [xr, L] ----
Point(11) = {xr, -W/2, -H/2, lc};
Point(12) = {xr,  W/2, -H/2, lc};
Point(13) = {xr,  W/2,  H/2, lc};
Point(14) = {xr, -W/2,  H/2, lc};
Point(15) = {L,  -W/2, -H/2, lc};
Point(16) = {L,   W/2, -H/2, lc};
Point(17) = {L,   W/2,  H/2, lc};
Point(18) = {L,  -W/2,  H/2, lc};

Line(21) = {11, 12}; Line(22) = {12, 13}; Line(23) = {13, 14}; Line(24) = {14, 11};
Line Loop(11) = {21, 22, 23, 24}; Plane Surface(11) = {11}; // right gap face

Line(25) = {15, 16}; Line(26) = {16, 17}; Line(27) = {17, 18}; Line(28) = {18, 15};
Line Loop(12) = {25, 26, 27, 28}; Plane Surface(12) = {12}; // TIP face

Line(29) = {11, 15}; Line(30) = {12, 16}; Line(31) = {13, 17}; Line(32) = {14, 18};
Line Loop(13) = {21, 30, -25, -29};  Plane Surface(13) = {13};
Line Loop(14) = {22, 31, -26, -30};  Plane Surface(14) = {14};
Line Loop(15) = {23, 32, -27, -31};  Plane Surface(15) = {15};
Line Loop(16) = {24, 29, -28, -32};  Plane Surface(16) = {16};
Surface Loop(2) = {11, 12, 13, 14, 15, 16};
Volume(2) = {2};

// Structured mesh; cell size ~ similar to previous ~L/20
nx_l = 10; nx_r = 10; ny = 2; nz = 2;
Transfinite Line{1, 3, 5, 7, 21, 23, 25, 27} = ny + 1;
Transfinite Line{2, 4, 6, 8, 22, 24, 26, 28} = nz + 1;
Transfinite Line{9, 10, 11, 12} = nx_l + 1;
Transfinite Line{29, 30, 31, 32} = nx_r + 1;
Transfinite Surface{1:6, 11:16};
Transfinite Volume{1, 2};

Physical Volume("SPECIMEN_LEFT", 1) = {1};
Physical Volume("SPECIMEN_RIGHT", 2) = {2};
Physical Surface("FIXED_END", 10) = {1};
Physical Surface("TIP_LOAD", 11) = {12};

Mesh.SaveAll = 0;
Mesh 2;
Mesh 3;
