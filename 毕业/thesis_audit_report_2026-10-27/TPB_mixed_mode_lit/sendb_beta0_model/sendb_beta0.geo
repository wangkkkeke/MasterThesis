// SENDB beta=0 geometry (Sun 2017 experiment anchor) — channel-calibration mesh
// ---------------------------------------------------------------------------
// Literature-locked: L=180, W=90, B=72, a=36 mm, d=45 mm, beta=0 (pure Mode I)
// Engineering hypothesis (NOT literature exact):
//   - notch width tn = 0.8 mm (within blade 0.5 mm / mouth <1 mm)
//   - flat contact pads (roller radii UNKNOWN in paper)
// DEM strip width NOT frozen: entire specimen is continuum specimen_fem for now
//
// Units: metres
// Frame: origin = bottom mid-point (notch mouth center); +Y up; +X along L; +Z thickness
//
// Build:
//   gmsh sendb_beta0.geo -3 -o sendb_beta0.msh -format msh2
// ---------------------------------------------------------------------------
SetFactory("OpenCASCADE");

L = 0.180;
W = 0.090;
B = 0.072;
a = 0.036;
d = 0.045;
tn = 0.0008;          // ENGINEERING HYPOTHESIS
pad_half_x = 0.006;   // flat pad half-width in x — ENGINEERING HYPOTHESIS
pad_h = 0.008;        // pad height
gap = -2.0e-4;        // ENGINEERING: slight overlap so contact engages immediately (Brazil-like)

lc_bulk = 0.010;
lc_notch = 0.0035;
lc_pad = 0.004;

// Specimen box then cut notch from bottom mid upward (beta=0 vertical)
Box(1) = {-L/2, 0, 0, L, W, B};
// Cutter slightly oversized in y-/z to guarantee clean boolean
Box(2) = {-tn/2, -0.002, -0.001, tn, a + 0.002, B + 0.002};
BooleanDifference(10) = { Volume{1}; Delete; }{ Volume{2}; Delete; };

// Bottom supports centered at x=±d (flat pads)
Box(20) = {-d - pad_half_x, -(pad_h + gap), 0, 2*pad_half_x, pad_h, B};
Box(21) = { d - pad_half_x, -(pad_h + gap), 0, 2*pad_half_x, pad_h, B};
// Top load head at midspan x=0
Box(22) = {-pad_half_x, W + gap, 0, 2*pad_half_x, pad_h, B};

// Do NOT Coherence specimen with pads (would fuse contact bodies).

Physical Volume("specimen_fem") = {10};
Physical Volume("support_L") = {20};
Physical Volume("support_R") = {21};
Physical Volume("load_head") = {22};

Characteristic Length{ PointsOf{ Volume{10}; } } = lc_bulk;
Characteristic Length{ PointsOf{ Volume{20,21,22}; } } = lc_pad;
// Refine near notch box region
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
