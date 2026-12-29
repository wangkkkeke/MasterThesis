// =============================================================================
// Cornejo §6.3 skew-notched beam — G2 v01 baseline (FEM–DEM team pre-partition)
// =============================================================================
// STATUS: exploratory G2 modeling — NOT formal validation PASS
// Baseline geometry: 05_Cornejo_I-III_G1关键设计问题.md
//
// 【原文/图读】L_model=0.240 m (Fig.21 caption ≠ confirmed physical total length)
//   H=0.060, B=0.010, a=0.020, opening w=0.002, gamma=45°, chirality H+
// 【工程假设】DEM half-width dem_half=0.030 m (baseline envelope WITH buffer;
//   NOT frozen; NOT the 12 mm projection band alone)
// 【工程假设】flat pad half-width / height (roller radius UNKNOWN in source)
// 【工程假设】pad contact gap=0 (touching); full thickness; NO Mode-III symmetry BC
//
// Notch H+: xc(z) = -z * tan(45°) = -z
//   Tip centerline ends: P-=(+0.005,0.020,-0.005), P+=(-0.005,0.020,+0.005)
//   Mouth centerline ends: Q-=(+0.005,0,-0.005), Q+=(-0.005,0,+0.005)
// Distinguish: 0.010 m centerline Δx | 0.002 m opening | 0.012 m plan envelope (fig-read)
//
// Build:
//   gmsh cornejo_skew_v01.geo -3 -o cornejo_skew_v01.msh -format msh2
//   OR: python build_cornejo_g2.py
// Units: metres. Origin = midspan, bottom, thickness midplane.
// =============================================================================
SetFactory("OpenCASCADE");

L = 0.240;
H = 0.060;
B = 0.010;
a = 0.020;
w = 0.002;
dem_half = 0.030;       // ENGINEERING HYPOTHESIS — buffered baseline envelope
pad_half_x = 0.003;     // ENGINEERING HYPOTHESIS — flat pad (roller R unknown)
pad_h = 0.006;          // ENGINEERING HYPOTHESIS
gap = 0.0;              // touching contact (SENDB-style gap0)

lc_bulk = 0.006;
lc_dem  = 0.003;
lc_notch = 0.002;
lc_pad  = 0.003;

// ---- Specimen wings + DEM core (notch cut from DEM only) ----
Box(1) = {-L/2, 0, -B/2, L/2 - dem_half, H, B};          // fem_left
Box(2) = {-dem_half, 0, -B/2, 2*dem_half, H, B};         // dem_mid (pre-cut)
Box(3) = { dem_half, 0, -B/2, L/2 - dem_half, H, B};     // fem_right

// Skew notch cutter: thin slot along centerline direction, then rotate about Y
// Centerline direction in x–z: (-1, 0, 1); angle from +x = 135°
Lcut = B*Sqrt(2) + 0.010;
Box(4) = {-Lcut/2, -0.003, -w/2, Lcut, a + 0.006, w};
Rotate {{0, 1, 0}, {0, 0, 0}, 135*Pi/180} { Volume{4}; };

BooleanDifference(20) = { Volume{2}; Delete; }{ Volume{4}; Delete; };

// Conform interfaces between FEM wings and DEM (no fuse with pads)
BooleanFragments{ Volume{1, 20, 3}; Delete; }{}

// ---- Independent contact pads (full thickness; NOT fused to specimen) ----
// Nominal support axes at x=±L/2; load head at midspan top
Box(40) = {-L/2 - pad_half_x, -(pad_h + gap), -B/2, 2*pad_half_x, pad_h, B};
Box(41) = { L/2 - pad_half_x, -(pad_h + gap), -B/2, 2*pad_half_x, pad_h, B};
Box(42) = {-pad_half_x, H + gap, -B/2, 2*pad_half_x, pad_h, B};

// ---- Assign Physical by bounding-box center (robust after Fragments) ----
vlist() = Volume{:};
For i In {0:#vlist()-1}
  v = vlist(i);
  b() = BoundingBox Volume{v};
  cx = 0.5*(b(0)+b(3));
  cy = 0.5*(b(1)+b(4));
  cz = 0.5*(b(2)+b(5));
  If (cy < -0.001)
    If (cx < 0)
      Physical Volume("support_L") += {v};
    Else
      Physical Volume("support_R") += {v};
    EndIf
  ElseIf (cy > H + 0.001)
    Physical Volume("load_head") += {v};
  ElseIf (cx < -dem_half + 1e-6)
    Physical Volume("fem_left") += {v};
  ElseIf (cx > dem_half - 1e-6)
    Physical Volume("fem_right") += {v};
  Else
    Physical Volume("dem_mid") += {v};
  EndIf
EndFor

Characteristic Length{ PointsOf{ Volume{:}; } } = lc_bulk;
// Refine DEM + notch corridor
Field[1] = Box;
Field[1].VIn = lc_dem;
Field[1].VOut = lc_bulk;
Field[1].XMin = -dem_half; Field[1].XMax = dem_half;
Field[1].YMin = 0;         Field[1].YMax = H;
Field[1].ZMin = -B/2;      Field[1].ZMax = B/2;
Field[2] = Box;
Field[2].VIn = lc_notch;
Field[2].VOut = lc_bulk;
Field[2].XMin = -0.010; Field[2].XMax = 0.010;
Field[2].YMin = 0;      Field[2].YMax = a + 0.008;
Field[2].ZMin = -B/2;   Field[2].ZMax = B/2;
Field[3] = Min;
Field[3].FieldsList = {1, 2};
Background Field = 3;

Mesh.Algorithm3D = 1;
Mesh.CharacteristicLengthMin = lc_notch;
Mesh.CharacteristicLengthMax = lc_bulk;
Mesh.MshFileVersion = 2.2;
