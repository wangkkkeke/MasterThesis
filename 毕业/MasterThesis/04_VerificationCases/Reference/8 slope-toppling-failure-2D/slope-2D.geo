// Gmsh project created on Tue Nov 01 00:54:43 2022
SetFactory("OpenCASCADE");
//+
Point(1) = {-1, -1, 0, 1.0};
//+
Point(2) = {1, -1, 0, 1.0};
//+
Point(3) = {1, -0.6, 0, 1.0};
//+
Point(4) = {0.4, -0.6, 0, 1.0};
//+
Point(5) = {-0.2, 0.8, 0, 1.0};
//+
Point(6) = {-1, 0.8, 0, 1.0};
//+
Line(1) = {1, 2};
//+
Line(2) = {2, 3};
//+
Line(3) = {3, 4};
//+
Line(4) = {4, 5};
//+
Line(5) = {5, 6};
//+
Line(6) = {6, 1};
//+
Point(7) = {-0.8, -1, 0, 1.0};
//+
Point(8) = {0.1, 0.4, 0, 1.0};
//+
Point(9) = {0.3, 0, 0, 1.0};
//+
Point(10) = {-0.3, -1, 0, 1.0};
//+
Point(11) = {-0.3, 0.9, 0, 1.0};
//+
Point(12) = {-1, 0, 0, 1.0};
//+
Line(7) = {12, 11};
//+
Line(8) = {1, 8};
//+
Line(9) = {7, 9};
//+
Line(10) = {10, 4};
//+
Curve Loop(1) = {6, 1, 2, 3, 4, 5};
//+
Plane Surface(1) = {1};
//+
BooleanFragments{ Surface{1}; Delete; }{ Curve{8}; Curve{7}; Curve{9}; Curve{10}; Delete; }
//+
Recursive Delete {
  Curve{27}; Curve{26}; Curve{28}; 
}
//+
MeshSize {11, 2, 3, 4, 5, 6, 7, 8, 9, 10, 1, 12} = 0.01;
//+
MeshSize {1, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2} = 0.05;
//+
Physical Curve("fix-x", 26) = {13, 17, 24};
//+
Physical Curve("fix-y", 27) = {25, 22, 20};
//+
Physical Surface("mat1", 28) = {1};
//+
Physical Surface("mat1", 28) += {3, 5};
//+
Physical Surface("mat2", 29) = {2, 4};
//+
Physical Curve("crack", 30) = {12, 16, 19, 10};
