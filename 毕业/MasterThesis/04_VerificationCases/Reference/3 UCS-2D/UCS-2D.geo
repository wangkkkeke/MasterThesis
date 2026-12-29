// Gmsh project created on Thu Sep 15 21:20:09 2022
//+
Point(1) = {0, 0, 0, 1.0};
//+
Point(2) = {0.05, 0, 0, 1.0};
//+
Point(3) = {0.05, 0.1, 0, 1.0};
//+
Point(4) = {0, 0.1, 0, 1.0};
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
Point(5) = {-0.005, 0.1, 0, 1.0};
//+
Point(6) = {0.055, 0.1, 0, 1.0};
//+
Point(7) = {0.055, 0.105, 0, 1.0};
//+
Point(8) = {-0.005, 0.105, 0, 1.0};
//+
Line(5) = {5, 6};
//+
Line(6) = {6, 7};
//+
Line(7) = {7, 8};
//+
Line(8) = {8, 5};
//+
Curve Loop(2) = {7, 8, 5, 6};
//+
Plane Surface(2) = {2};
//+
Point(9) = {-0.005, -0, 0, 1.0};
//+
Point(10) = {-0.005, -0.005, 0, 1.0};
//+
Point(11) = {0.055, -0.005, 0, 1.0};
//+
Point(12) = {0.055, -0, 0, 1.0};
//+
Line(9) = {9, 10};
//+
Line(10) = {10, 11};
//+
Line(11) = {11, 12};
//+
Line(12) = {12, 9};
//+
Curve Loop(3) = {10, 11, 12, 9};
//+
Plane Surface(3) = {3};
//+
Physical Surface("shiyang", 13) = {1};
//+
Physical Surface("up-plate", 14) = {2};
//+
Physical Surface("down-plate", 15) = {3};
//+
Physical Curve("weiya-boundary", 16) = {4, 2};
//+
Field[1] = Constant;
//+
Delete Field [1];
//+
MeshSize {1, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2} = 0.005;
//+
MeshSize {1, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2} = 0.0025;
//+
MeshSize {4, 3, 1, 2} = 0.001;
//+
Field[1] = Constant;
//+
Delete Field [1];
//+
MeshSize {1, 2, 3, 4} = 0.002;
//+
MeshSize {4, 3, 1, 2} = 0.0015;
