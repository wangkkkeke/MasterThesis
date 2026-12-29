
SetFactory("OpenCASCADE");
a = 0.05;
H = 0.1;
Box(1) = {0, 0, 0, a, H, a};
Physical Volume("specimen") = {1};
Mesh.CharacteristicLengthMin = 0.0125;
Mesh.CharacteristicLengthMax = 0.0125;
Mesh.Algorithm3D = 1;
