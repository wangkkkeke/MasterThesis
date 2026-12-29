SetFactory("OpenCASCADE");

r=0.050/2;
l_i=2;
l_t=1.5;
w=0.050;
//+
Circle(1) = {0, 0, 0, r, 0, 2*Pi};
//+
Curve Loop(1) = {1};
//+
Plane Surface(1) = {1};
//+
Rectangle(2) = {-l_i-r, -w/2, 0, l_i, w, 0};
//+
Rectangle(3) = {r, -w/2, 0, l_t, w, 0};
//+
Point(10) = {-r*3.5, r, 0};
//+
Point(11) = {-r*3.5, -r, 0};
//+
Line(10) = {10, 11};
//+
Point(12) = {r*3.5, r, 0};
//+
Point(13) = {r*3.5, -r, 0};
//+
Line(11) = {12, 13};
//+
BooleanFragments{ Line{10}; Delete; }{ Surface{2}; Delete; }
//+
BooleanFragments{ Line{11}; Delete; }{ Surface{3}; Delete; }
//+
BooleanFragments{ Surface{5, 6}; Delete; }{ Surface{1}; Delete; }
//+
MeshSize {26, 27, 28, 29, 30, 31} = 0.003;
//+
MeshSize {14, 15, 16, 17, 22, 23, 24, 25}= 0.017;
//+
Physical Surface("Rock") = {1};
//+
Physical Surface("InBar") = {4, 5};
//+
Physical Surface("TrBar") = {6, 7};
//+
Physical Curve("In-L") = {12};
//+
Physical Curve("In-R") = {26, 25};
//+
Physical Curve("In-UD") = {13, 14, 24, 27};
//+
Physical Curve("Tr-L") = {28, 29};
//+
Physical Curve("Tr-R") = {22};
//+
Physical Curve("Tr-UD") = {31, 30, 21, 23};
//+
Physical Curve("Rock-out") = {32, 33};

