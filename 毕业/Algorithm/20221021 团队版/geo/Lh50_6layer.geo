// L/h=50 6-layer section (single-variable vs Lh50_4layer)
// L=0.5, b=h=0.01, lc=0.0016666666666666668
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 0.5, 0.01, 0.01};
Mesh.CharacteristicLengthMin = 0.0016666666666666668;
Mesh.CharacteristicLengthMax = 0.0016666666666666668;
MeshSize { PointsOf{ Volume{1}; } } = 0.0016666666666666668;
Physical Volume("solid") = {1};
eps = 1e-9;
sfix() = Surface In BoundingBox{-eps, -eps, -eps, eps, 0.01+eps, 0.01+eps};
sload() = Surface In BoundingBox{0.5-eps, -eps, -eps, 0.5+eps, 0.01+eps, 0.01+eps};
Physical Surface("fix") = {sfix()};
Physical Surface("load") = {sload()};
Mesh 3;
