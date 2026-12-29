// Minimal FEM column for Issue003 (2D plane stress)
// Run: gmsh minimal_coupling.geo -2 -format inp
// Then merge suffix from Scripts/build_minimal_inp.py output or hand-append *Material etc.

SetFactory("OpenCASCADE");

lf = 0.05;
h  = 0.10;
lc = 0.01;

Point(1) = {0, 0, 0, lc};
Point(2) = {lf, 0, 0, lc};
Point(3) = {lf, h, 0, lc};
Point(4) = {0, h, 0, lc};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Physical Curve("fix_left", 1) = {4};
Physical Curve("fix_bottom", 2) = {1};
Physical Curve("fem_interface", 3) = {2};
Physical Surface("fem_zone", 4) = {1};

Mesh.Algorithm = 6;
Mesh.RecombineAll = 0;
