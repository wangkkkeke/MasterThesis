// SENDB beta=0 — Plan A seating geometry (independent copy)
// ---------------------------------------------------------------------------
// Literature-locked: L=180, W=90, B=72, a=36 mm, d=45 mm, beta=0
// Plan A controls (NOT channel-cal gap0):
//   gap_support = 0      — flush supports for gravity seating
//   gap_head    = 10 um  — S4 preferred positive head gap; head fixed in seating
// Does NOT overwrite sendb_beta0_gap0.geo / overlap geo.
// Units: metres; +Y up
// ---------------------------------------------------------------------------
SetFactory("OpenCASCADE");

L = 0.180;
W = 0.090;
B = 0.072;
a = 0.036;
d = 0.045;
tn = 0.0008;
pad_half_x = 0.006;
pad_h = 0.008;
gap_support = 0.0;
gap_head = 1.0e-5;    // 10 um — S4 design value

lc_bulk = 0.010;
lc_notch = 0.0035;
lc_pad = 0.004;

Box(1) = {-L/2, 0, 0, L, W, B};
Box(2) = {-tn/2, -0.002, -0.001, tn, a + 0.002, B + 0.002};
BooleanDifference(10) = { Volume{1}; Delete; }{ Volume{2}; Delete; };

Box(20) = {-d - pad_half_x, -(pad_h + gap_support), 0, 2*pad_half_x, pad_h, B};
Box(21) = { d - pad_half_x, -(pad_h + gap_support), 0, 2*pad_half_x, pad_h, B};
Box(22) = {-pad_half_x, W + gap_head, 0, 2*pad_half_x, pad_h, B};

Physical Volume("specimen_fem") = {10};
Physical Volume("support_L") = {20};
Physical Volume("support_R") = {21};
Physical Volume("load_head") = {22};

Characteristic Length{ PointsOf{ Volume{10}; } } = lc_bulk;
Characteristic Length{ PointsOf{ Volume{20,21,22}; } } = lc_pad;
Field[1] = Box;
Field[1].VIn = lc_notch;
Field[1].VOut = lc_bulk;
Field[1].XMin = -0.008; Field[1].XMax = 0.008;
Field[1].YMin = 0.0;    Field[1].YMax = a + 0.012;
Field[1].ZMin = 0.0;    Field[1].ZMax = B;
Background Field = 1;

Mesh.Algorithm3D = 1;
Mesh.CharacteristicLengthMin = lc_notch;
Mesh.CharacteristicLengthMax = lc_bulk;
