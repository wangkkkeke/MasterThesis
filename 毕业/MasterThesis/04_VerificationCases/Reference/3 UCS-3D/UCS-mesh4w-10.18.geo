// Gmsh project created on Sat Oct 15 15:31:20 2022
SetFactory("OpenCASCADE");
//+
Cylinder(1) = {0, 0, 0, 0, 0.072, 0, 0.018, 2*Pi};
//+
Box(2) = {-0.02, 0.072, -0.02, 0.04, 0.003, 0.04};
//+
Box(3) = {-0.02, -0.003, -0.02, 0.04, 0.003, 0.04};
//+
Physical Volume("rock") = {1};
//+
Physical Volume("up") = {2};
//+
Physical Volume("down") = {3};
//+
Characteristic Length { 2, 1} = 0.0023;
