// 巴西劈裂工字型：左右 FEM 从腹板界面一直铺到圆盘外缘
// 腹板界面 |x|=9.75 mm（球心 ±9.0 mm 相切）
// 肩部 |y|=12.75 mm（球心 |y|=13.5 mm 相切），肩部向外直到圆弧
// 上下翼缘仍是颗粒，压板不接触 FEM
SetFactory("Built-in");

Rd = 0.0255;
t = 0.026;
lc = 0.0025;
xin = 0.00975;
yf = 0.01275;
xarc = Sqrt(Rd * Rd - yf * yf);
pw = 0.012;
plate_h = 0.010;
ypl = 0.02475;

Point(1) = {0, 0, 0, lc};
Point(2) = {Rd, 0, 0, lc};
Point(3) = {0, Rd, 0, lc};
Point(4) = {-Rd, 0, 0, lc};
Point(5) = {0, -Rd, 0, lc};
Point(6) = {xarc, yf, 0, lc};
Point(7) = {xarc, -yf, 0, lc};
Point(8) = {-xarc, yf, 0, lc};
Point(9) = {-xarc, -yf, 0, lc};
Point(10) = {xin, yf, 0, lc};
Point(11) = {xin, -yf, 0, lc};
Point(12) = {-xin, yf, 0, lc};
Point(13) = {-xin, -yf, 0, lc};

// DEM 外轮廓：上弧、左肩、左内边、下弧、右肩、右内边
Circle(1) = {6, 1, 3};
Circle(2) = {3, 1, 8};
Line(3) = {8, 12};
Line(4) = {12, 13};
Line(5) = {13, 9};
Circle(6) = {9, 1, 5};
Circle(7) = {5, 1, 7};
Line(8) = {7, 11};
Line(9) = {11, 10};
Line(10) = {10, 6};
Line Loop(1) = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10};

// 右 FEM：内边、肩、外弧直到 x=+Rd
Circle(12) = {6, 1, 2};
Circle(13) = {2, 1, 7};
Line Loop(2) = {-8, -13, -12, -10, -9};

// 左 FEM：对称，外弧直到 x=-Rd
Circle(14) = {8, 1, 4};
Circle(15) = {4, 1, 9};
Line Loop(3) = {-3, 14, 15, -5, -4};

Plane Surface(1) = {1};
Plane Surface(2) = {2};
Plane Surface(3) = {3};

outD[] = Extrude {0, 0, t} { Surface{1}; };
outR[] = Extrude {0, 0, t} { Surface{2}; };
outL[] = Extrude {0, 0, t} { Surface{3}; };

Point(1000) = {-pw, ypl, 0, lc};
Point(1001) = { pw, ypl, 0, lc};
Point(1002) = { pw, ypl + plate_h, 0, lc};
Point(1003) = {-pw, ypl + plate_h, 0, lc};
Line(1000) = {1000, 1001};
Line(1001) = {1001, 1002};
Line(1002) = {1002, 1003};
Line(1003) = {1003, 1000};
Line Loop(1000) = {1000, 1001, 1002, 1003};
Plane Surface(1000) = {1000};
outU[] = Extrude {0, 0, t} { Surface{1000}; };

Point(1100) = {-pw, -(ypl + plate_h), 0, lc};
Point(1101) = { pw, -(ypl + plate_h), 0, lc};
Point(1102) = { pw, -ypl, 0, lc};
Point(1103) = {-pw, -ypl, 0, lc};
Line(1100) = {1100, 1101};
Line(1101) = {1101, 1102};
Line(1102) = {1102, 1103};
Line(1103) = {1103, 1100};
Line Loop(1100) = {1100, 1101, 1102, 1103};
Plane Surface(1100) = {1100};
outB[] = Extrude {0, 0, t} { Surface{1100}; };

Physical Volume("dem_strip", 1) = {outD[1]};
Physical Volume("fem_right", 2) = {outR[1]};
Physical Volume("fem_left", 3) = {outL[1]};
Physical Volume("plate_bot", 4) = {outB[1]};
Physical Volume("plate_top", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
