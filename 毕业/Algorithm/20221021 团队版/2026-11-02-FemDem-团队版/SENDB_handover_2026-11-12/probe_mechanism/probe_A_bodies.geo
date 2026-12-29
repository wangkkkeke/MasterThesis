// Probe A minimal 3-body: support + specimen + load_head
// Units: m; Plan-A-like pad size; NOT formal SENDB
SetFactory("OpenCASCADE");

pad_hx = 0.006;
pad_h = 0.008;
B = 0.024;          // thinner than SENDB 72 mm for speed
spec_h = 0.020;
spec_half = 0.015;
gap_head = 1.0e-5;  // 10 um positive gap (S4 design value)

lc = 0.004;

// support bottom
Box(1) = {-pad_hx, -pad_h, 0, 2*pad_hx, pad_h, B};
// specimen resting on support (gap=0)
Box(2) = {-spec_half, 0, 0, 2*spec_half, spec_h, B};
// load head above specimen
Box(3) = {-pad_hx, spec_h + gap_head, 0, 2*pad_hx, pad_h, B};

Physical Volume("support_L") = {1};
Physical Volume("specimen_fem") = {2};
Physical Volume("load_head") = {3};

Characteristic Length{ PointsOf{ Volume{1,2,3}; } } = lc;
Mesh.Algorithm3D = 1;
Mesh.CharacteristicLengthMin = lc;
Mesh.CharacteristicLengthMax = lc;
