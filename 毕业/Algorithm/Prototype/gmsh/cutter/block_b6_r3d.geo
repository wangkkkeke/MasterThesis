// B6-E2-R3D — 3D rock block with DEM pocket cavity (FAR FEM only in mesh)
// Outer box minus open-top DEM void. Physical Volume 1 = FarFEM.
// Physical Surface 10 = bottom fixed.
//
// Build:
//   gmsh gmsh/cutter/block_b6_r3d.geo -3 -o gmsh/cutter/block_b6_r3d.msh -format msh2
//
SetFactory("OpenCASCADE");

L  = 0.064;   // outer length (x)
H  = 0.036;   // outer height (y downward from 0)
W  = 0.028;   // outer width (z)
Lp = 0.048;   // DEM pocket length
Hp = 0.028;   // DEM pocket depth
Wp = 0.024;   // DEM pocket width (true 3D)
lc = 0.007;

Box(1) = {-L/2, -H, -W/2, L, H, W};
Box(2) = {-Lp/2, -Hp, -Wp/2, Lp, Hp, Wp};

BooleanDifference(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };

Physical Volume("FarFEM", 1) = {3};

// Bottom face: collect surfaces with ymin ≈ -H
eps = 1e-9;
bottom() = {};
vols() = Volume{:};
For i In {0:#vols()-1}
  surfs() = Unique(Abs(Boundary{ Volume{vols(i)}; }));
  For j In {0:#surfs()-1}
    bb() = BoundingBox Surface{surfs(j)};
    // bb: xmin,ymin,zmin,xmax,ymax,zmax
    If (Abs(bb(1) + H) < 1e-6 && Abs(bb(4) + H) < 1e-6)
      bottom() += {surfs(j)};
    EndIf
  EndFor
EndFor
Physical Surface("BOTTOM_FIXED", 10) = {bottom()};

Mesh.Algorithm3D = 1; // Delaunay
Mesh.CharacteristicLengthMax = lc;
Mesh.CharacteristicLengthMin = lc * 0.5;
Mesh.SaveAll = 0;
