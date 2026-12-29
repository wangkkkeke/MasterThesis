// Gmsh project created on Wed Oct 05 21:32:24 2022
SetFactory("OpenCASCADE");
//+
Rectangle(1) = {0, 0, 0, 100, 60, 0};
//+
Point(5) = {-0, 30, 0, 1.0};
//+
Point(6) = {11, 30, 0, 1.0};
//+
Point(7) = {11, 37.5, 0, 1.0};
//+
Point(8) = {-0, 37.5, 0, 1.0};
//+
Point(9) = {22, 30, 0, 1.0};
//+
Point(10) = {22, 37.5, 0, 1.0};
//+
Point(11) = {93, 31, 0, 1.0};
//+
Recursive Delete {
  Point{11}; 
}
//+
Point(11) = {33, 30, 0, 1.0};
//+
Point(12) = {33, 37.5, 0, 1.0};
//+
Point(13) = {44.5, 30, 0, 1.0};
//+
Point(14) = {44.5, 37.5, 0, 1.0};
//+
Point(15) = {55.5, 30, 0, 1.0};
//+
Point(16) = {55.5, 37.5, 0, 1.0};
//+
Line(5) = {5, 6};
//+
Line(6) = {6, 7};
//+
Line(7) = {7, 8};
//+
Line(8) = {6, 9};
//+
Line(9) = {9, 10};
//+
Line(10) = {10, 7};
//+
Line(11) = {9, 11};
//+
Line(12) = {12, 12};
//+
Line(12) = {11, 12};
//+
Line(13) = {12, 10};
//+
Line(14) = {11, 13};
//+
Line(15) = {13, 14};
//+
Line(16) = {14, 12};
//+
Line(17) = {13, 15};
//+
Line(18) = {15, 16};
//+
Line(19) = {16, 14};
//+
BooleanFragments{ Surface{1}; Delete; }{ Curve{7}; Curve{10}; Curve{13}; Curve{16}; Curve{19}; Curve{18}; Curve{17}; Curve{15}; Curve{14}; Curve{12}; Curve{11}; Curve{9}; Curve{8}; Curve{5}; Curve{6}; Delete; }
//+
Physical Surface("juxing", 26) = {1};
//+
Physical Surface("ex1", 27) = {2};
//+
Physical Surface("ex2", 28) = {3};
//+
Physical Surface("ex3", 29) = {4};
//+
Physical Surface("ex4", 30) = {5};
//+
Physical Surface("ex5", 31) = {6};
//+
Physical Curve("fix-x", 32) = {23};
//+
Physical Curve("fix-y", 33) = {24};
//+
MeshSize {19, 21, 22, 18} = 5;
