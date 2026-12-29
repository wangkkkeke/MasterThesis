// Gmsh project created on Wed Oct 18 20:20:28 2023
SetFactory("OpenCASCADE");

//+
Box(1) = {0, 0, 0, 1, 1, 0.2};
//+
Physical Surface("up", 13) = {6};
//+
Physical Surface("down", 14) = {5};
//+
Physical Volume("soil", 15) = {1};
