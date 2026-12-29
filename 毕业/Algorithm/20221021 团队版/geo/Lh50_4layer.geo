// 3D slender cantilever L/h=50, 4-layer section trial
// L=0.5 m, b=h=0.01 m, lc=0.00215 m
// Same size as tools/build_Lh50_4layer_benchmark.py
//
// Build mesh only (FemDem inp still from the Python builder, which
// tags fix/load by x=0 and x=L node coordinates):
//   gmsh Lh50_4layer.geo -3 -o Lh50_4layer.msh -format msh2

SetFactory("OpenCASCADE");

L = 0.5;
B = 0.01;
H = 0.01;
lc = 0.00215;

Box(1) = {0, 0, 0, L, B, H};

Mesh.CharacteristicLengthMin = lc;
Mesh.CharacteristicLengthMax = lc;
MeshSize { PointsOf{ Volume{1}; } } = lc;

Physical Volume("solid") = {1};

// Optional face tags via bounding-box filter (robust vs OCC face order)
eps = 1e-9;
sfix() = Surface In BoundingBox{-eps, -eps, -eps, eps, B+eps, H+eps};
sload() = Surface In BoundingBox{L-eps, -eps, -eps, L+eps, B+eps, H+eps};
Physical Surface("fix") = {sfix()};
Physical Surface("load") = {sload()};

Mesh 3;
