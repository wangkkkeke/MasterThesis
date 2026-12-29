// Gmsh project created on Tue Nov 01 14:33:40 2022
SetFactory("OpenCASCADE");
//+
Point(1) = {-1, -1, 0, 1.0};
//+
Point(2) = {1, -1, 0, 1.0};
//+
Point(3) = {1, 1, 0, 1.0};
//+
Point(4) = {-1, 1, 0, 1.0};
//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 1};
//+
Curve Loop(1) = {1, 2, 3, 4};
//+
Plane Surface(1) = {1};
//+
Circle(5) = {0, -0, 0, 0.3, 0, 2*Pi};
//+
BooleanFragments{ Surface{1}; Delete; }{ Curve{5}; Delete; }
//+
Physical Curve("fix-x", 10) = {7, 8};
//+
Physical Curve("fix-y", 11) = {6};
//+
Physical Surface("zhengti", 12) = {2, 1};
//+
Physical Surface("kaiwa", 13) = {2};
//+
MeshSize {1, 2, 3, 4, 5} = 0.1;
//+
MeshSize {1, 2, 3, 4, 5} = 0.08;
//+
MeshSize {1, 2, 3, 4, 5} = 0.05;
