// Gmsh project created on Sun Oct 02 22:47:32 2022
SetFactory("OpenCASCADE");
//+
Point(1) = {0, 0, 0, 0.1};
//+
Point(2) = {0.5, 0, 0, 0.1};
//+
Point(3) = {0.5, 0.3, 0, 0.1};
//+
Point(4) = {0, 0.3, 0, 0.1};
//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 1};
//+
Curve Loop(1) = {4, 1, 2, 3};
//+
Plane Surface(1) = {1};
//+
Physical Surface("juxing", 5) = {1};
//+
Physical Curve("up", 6) = {3};
//+
Physical Curve("down", 7) = {1};
//+
MeshSize {1, 2, 3, 4} = 0.01;
