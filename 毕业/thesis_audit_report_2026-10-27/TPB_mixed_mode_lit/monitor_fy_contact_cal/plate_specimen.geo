
SetFactory("OpenCASCADE");
a = 0.05;
Hs = 0.1;
Hp = 0.02;
ov = 0.0002;
Box(1) = {0, 0, 0, a, Hs, a};
Box(2) = {0, Hs - ov, 0, a, Hp, a};
Physical Volume("specimen") = {1};
Physical Volume("plate") = {2};
Mesh.CharacteristicLengthMin = 0.0125;
Mesh.CharacteristicLengthMax = 0.0125;
Mesh.Algorithm3D = 1;
