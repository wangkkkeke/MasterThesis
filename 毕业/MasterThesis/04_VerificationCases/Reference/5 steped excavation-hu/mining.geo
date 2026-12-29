// Gmsh project created on Wed Feb 15 13:33:40 2023
SetFactory("OpenCASCADE");
//+
Point(5) = {0, 3, 0, 1.0};
//+
Point(6) = {0, 3.6, 0, 1.0};
//+
Point(7) = {50, 3.6, 0, 1.0};
//+
Point(8) = {50, 3, 0, 1.0};
//+
Point(13) = {50, 5.94, 0, 1.0};
//+
Point(14) = {0, 5.94, 0, 1.0};
//+
Point(15) = {0, 7.2, 0, 1.0};
//+
Point(16) = {50, 7.2, 0, 1.0};
//+
Point(21) = {50, 8.1, 0, 1.0};
//+
Point(22) = {0, 8.1, 0, 1.0};
//+
Point(23) = {0, 9.42, 0, 1.0};
//+
Point(24) = {50, 9.42, 0, 1.0};
//+
Point(25) = {50, 10.4, 0, 1.0};
//+
Point(26) = {0, 10.4, 0, 1.0};
//+
Point(27) = {0, 11.8, 0, 1.0};
//+
Point(28) = {50, 11.8, 0, 1.0};
//+
Point(29) = {50, 12.5, 0, 1.0};
//+
Point(30) = {0, 12.5, 0, 1.0};
//+
Point(31) = {0, 13.3, 0, 1.0};
//+
Point(32) = {50, 13.3, 0, 1.0};
//+
Point(33) = {50, 14.1, 0, 1.0};
//+
Point(34) = {0, 14.1, 0, 1.0};
//+
Point(35) = {0, 20.1, 0, 1.0};
//+
Point(36) = {50, 20.1, 0, 1.0};
//+
Line(5) = {5, 8};
//+
Line(6) = {6, 7};
//+
Line(9) = {14, 13};
//+
Line(10) = {15, 16};
//+
Line(13) = {22, 21};
//+
Line(14) = {23, 24};
//+
Line(15) = {26, 25};
//+
Line(16) = {27, 28};
//+
Line(17) = {30, 29};
//+
Line(18) = {31, 32};
//+
Line(19) = {34, 33};
//+
Point(37) = {0, 0, 0, 1.0};
//+
Point(38) = {50, 0, 0, 1.0};
//+
Line(20) = {37, 38};
//+
Line(21) = {35, 36};
//+
Line(22) = {37, 5};
//+
Line(23) = {5, 6};
//+
Line(24) = {6, 10};
//+
Line(25) = {10, 11};
//+
Line(26) = {11, 14};
//+
Line(27) = {14, 15};
//+
Line(28) = {15, 18};
//+
Line(29) = {18, 19};
//+
Line(30) = {19, 22};
//+
Line(31) = {22, 23};
//+
Line(32) = {23, 26};
//+
Line(33) = {26, 27};
//+
Line(34) = {27, 30};
//+
Line(35) = {30, 31};
//+
Line(36) = {31, 34};
//+
Line(37) = {34, 35};
//+
Line(38) = {38, 8};
//+
Line(39) = {8, 7};
//+
Line(40) = {7, 9};
//+
Line(41) = {9, 12};
//+
Line(42) = {12, 13};
//+
Line(43) = {13, 16};
//+
Line(44) = {16, 17};
//+
Line(45) = {17, 20};
//+
Line(46) = {20, 21};
//+
Line(47) = {21, 24};
//+
Line(48) = {24, 25};
//+
Line(49) = {25, 28};
//+
Line(50) = {28, 29};
//+
Line(51) = {29, 32};
//+
Line(52) = {32, 33};
//+
Line(53) = {33, 36};
//+
Curve Loop(1) = {22, 5, -38, -20};
//+
Plane Surface(1) = {1};
//+
Curve Loop(6) = {10, -43, -9, 27};
//+
Plane Surface(6) = {6};
//+
Curve Loop(10) = {14, -47, -13, 31};
//+
Plane Surface(10) = {10};
//+
Curve Loop(11) = {15, -48, -14, 32};
//+
Plane Surface(11) = {11};
//+
Curve Loop(12) = {16, -49, -15, 33};
//+
Plane Surface(12) = {12};
//+
Curve Loop(13) = {17, -50, -16, 34};
//+
Plane Surface(13) = {13};
//+
Curve Loop(14) = {18, -51, -17, 35};
//+
Plane Surface(14) = {14};
//+
Curve Loop(15) = {19, -52, -18, 36};
//+
Plane Surface(15) = {15};
//+
Curve Loop(16) = {21, -53, -19, 37};
//+
Plane Surface(16) = {16};
//+
Rectangle(17) = {10, 3, 0, 2, 0.6, 0};
//+
Rectangle(18) = {12, 3, 0, 2, 0.6, 0};
//+
Rectangle(19) = {14, 3, 0, 2, 0.6, 0};
//+
Rectangle(20) = {16, 3, 0, 2, 0.6, 0};
//+
Rectangle(21) = {18, 3, 0, 2, 0.6, 0};
//+
Rectangle(22) = {20, 3, 0, 2, 0.6, 0};
//+
Rectangle(23) = {22, 3, 0, 2, 0.6, 0};
//+
Rectangle(24) = {24, 3, 0, 2, 0.6, 0};
//+
Rectangle(25) = {26, 3, 0, 2, 0.6, 0};
//+
Rectangle(26) = {28, 3, 0, 2, 0.6, 0};
//+
Rectangle(27) = {30, 3, 0, 2, 0.6, 0};
//+
Rectangle(28) = {32, 3, 0, 2, 0.6, 0};
//+
Rectangle(29) = {34, 3, 0, 2, 0.6, 0};
//+
Rectangle(30) = {36, 3, 0, 2, 0.6, 0};
//+
Rectangle(31) = {38, 3, 0, 2, 0.6, 0};
//+
Physical Curve("left", 166) = {37, 36, 35, 34, 33, 32, 31, 111, 27, 78, 54, 108};
//+
Physical Curve("right", 167) = {53, 52, 51, 50, 49, 48, 47, 112, 43, 62, 60, 109};
//+
Physical Surface("mei2", 170) = {34, 33};
//+
Physical Surface("t1", 171) = {17};
//+
Physical Surface("t2", 172) = {18};
//+
Physical Surface("t3", 173) = {19};
//+
Physical Surface("t4", 174) = {20};
//+
Physical Surface("t5", 175) = {21};
//+
Physical Surface("t6", 176) = {22};
//+
Physical Surface("t7", 177) = {23};
//+
Physical Surface("t8", 178) = {24};
//+
Physical Surface("t9", 179) = {25};
//+
Physical Surface("t10", 180) = {26};
//+
Physical Surface("t11", 181) = {27};
//+
Physical Surface("t12", 182) = {28};
//+
Physical Surface("t13", 183) = {29};
//+
Physical Surface("t14", 184) = {30};
//+
Physical Surface("t15", 185) = {31};
//+
Physical Surface("fsy", 186) = {35};
//+
Physical Surface("ht", 187) = {16};
//+
Physical Surface("fhsy", 188) = {15};
//+
Physical Surface("xlsy", 189) = {14, 12, 6, 10};
//+
Physical Surface("szny", 190) = {13, 39};
//+
Physical Surface("zlsy", 191) = {11};
//+
MeshSize {39, 37, 38, 45} = 0.3;
//+
MeshSize {35, 34, 33, 36} = 0.4;
//+
MeshSize {22, 19, 20, 21} = 0.3;
//+
MeshSize {10, 40, 46, 9} = 0.3;
//+
MeshSize {15, 14, 13, 16} = 0.3;
//+
MeshSize {23, 22, 21, 24} = 0.4;
//+
MeshSize {26, 23, 24, 25} = 0.4;
//+
MeshSize {27, 26, 25, 28} = 0.4;
//+
MeshSize {30, 27, 28, 29} = 0.3;
//+
MeshSize {31, 30, 29, 32} = 0.3;
//+
MeshSize {34, 31, 32, 33} = 0.3;
//+
MeshSize {40, 39, 41, 42} = 0.4;
//+
MeshSize {42, 41, 43, 44} = 0.3;
//+
MeshSize {37, 45, 60, 43} = 0.4;
//+
MeshSize {38, 37, 39, 40} = 0.3;
//+
Physical Point(194) -= {19};
//+
Physical Point(194) -= {19};
//+
Line(111) = {22, 18};
//+
Line(112) = {21, 17};
//+
Line(114) = {18, 22};
//+
Line(115) = {17, 21};
//+
Line(116) = {6, 14};
//+
Line(117) = {7, 13};
//+
Curve Loop(32) = {9, -117, -6, 116};
//+
Plane Surface(32) = {32};
//+
Curve Loop(33) = {6, -39, -5, 23};
//+
Plane Surface(33) = {33};
//+
BooleanFragments{ Surface{32}; Surface{33}; Surface{1}; Delete; }{ Surface{17}; Surface{18}; Surface{19}; Surface{20}; Surface{21}; Surface{22}; Surface{23}; Surface{24}; Surface{25}; Surface{26}; Surface{27}; Surface{28}; Surface{29}; Surface{30}; Surface{31}; Delete; }
//+
Physical Surface("szny1", 194) = {32};
//+
MeshSize {38, 37, 39, 40} = 0.3;
//+
MeshSize {42, 41, 43, 44} = 0.3;
//+
MeshSize {40, 39, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 58, 57, 56, 55, 54, 53, 52, 51, 50, 49, 48, 47, 46, 45} = 0.3;
//+
Line(111) = {22, 15};
//+
Line(112) = {21, 16};
//+
Curve Loop(19) = {13, 112, -10, -111};
//+
Plane Surface(35) = {19};
//+
Physical Surface("dj", 195) = {1};
//+
MeshSize {22, 15, 16, 21} = 0.3;
//+
Physical Curve("down", 196) = {110};
