// Gmsh project created on Thu Jun 09 18:43:45 2022
SetFactory("OpenCASCADE");
//+
Rectangle(1) = {0, 0, 0, 0.3, 0.12, 0};
//+
Point(5) = {0.1425, 0.121, 0, 1.0};
//+
Point(6) = {0.1575, 0.121, 0, 1.0};
//+
Point(7) = {0.141, 0.135, 0, 1.0};
//+
Point(8) = {0.159, 0.135, 0, 1.0};
//+
Point(9) = {0.135, 0.141, 0, 1.0};
//+
Point(10) = {0.165, 0.141, 0, 1.0};
//+
Point(11) = {0.135, 0.147, 0, 1.0};
//+
Point(12) = {0.165, 0.147, 0, 1.0};

//+
Line(5) = {5, 6};
//+
Line(6) = {6, 8};
//+
Line(7) = {8, 10};
//+
Line(8) = {10, 12};
//+
Line(9) = {12, 11};
//+
Line(10) = {11, 9};
//+
Line(11) = {9, 7};
//+
Line(12) = {7, 5};
//+
Curve Loop(2) = {6, 7, 8, 9, 10, 11, 12, 5};
//+
Plane Surface(2) = {2};

//+
Point(13) = {0.1, 0.12, 0, 1.0};
//+
Point(14) = {0.2, 0.12, 0, 1.0};
//+
BooleanFragments{ Point{13,14}; Delete; }{ Surface{1}; Delete; }
//+
Physical Surface("rock") = {1};
//+
Physical Surface("cutter") = {2};
//+
Physical Curve("bottom") = {13};
//+
Physical Curve("left") = {18};
//+
Physical Curve("right") = {14};
//+
Physical Curve("top left") = {17};
//+
Physical Curve("top mid") = {16};
//+
Physical Curve("top right") = {15};
//+
Physical Curve("cutter left1") = {12};
//+
Physical Curve("cutter left2") = {11};
//+
Physical Curve("cutter left3") = {10};
//+
Physical Curve("cutter right3") = {8};
//+
Physical Curve("cutter right2") = {7};
//+
Physical Curve("cutter right1") = {6};
//+
Physical Curve("cutter bottom") = {5};
//+
Physical Curve("cutter top") = {9};
//+
Characteristic Length {15, 18, 17, 16} = 0.006;
//+
Characteristic Length {13, 14} = 0.001;
//+
Characteristic Length {5, 6, 7, 8, 9, 10, 11, 12} = 0.002;
