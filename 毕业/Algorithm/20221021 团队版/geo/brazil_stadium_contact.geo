// 长圆接触验收：截去高 0.75 mm 的圆弧帽，上下平直面在 y=±24.75 mm
// 平直半宽 xc=sqrt(25.5^2-24.75^2)≈6.139 mm，全宽约 12.28 mm
// 上下平直面间距 49.5 mm。这是有限宽度加载几何，不再等同于未截平的圆盘
// 长圆 DEM 不变：界面 x=±3.75 mm，最上缘 y=±14.25 mm，不接触压板
SetFactory("Built-in");

Rd = 0.0255;
t = 0.026;
lc = 0.0025;
lc_s = 0.0015;
xin = 0.00375;
yc = 0.0105;
ytop = yc + xin;
pw = 0.012;
plate_h = 0.010;
ypl = 0.02475;
xc = Sqrt(Rd * Rd - ypl * ypl);

Point(1) = {0, 0, 0, lc};
Point(46) = {0, yc, 0, lc_s};
Point(47) = {0, -yc, 0, lc_s};
Point(40) = {0, ytop, 0, lc_s};
Point(41) = {xin, yc, 0, lc_s};
Point(42) = {-xin, yc, 0, lc_s};
Point(43) = {xin, -yc, 0, lc_s};
Point(44) = {-xin, -yc, 0, lc_s};
Point(45) = {0, -ytop, 0, lc_s};

Point(50) = {-xc, ypl, 0, lc_s};
Point(51) = { xc, ypl, 0, lc_s};
Point(52) = { xc, -ypl, 0, lc_s};
Point(53) = {-xc, -ypl, 0, lc_s};

// 外边界逆时针：右弧向上，顶边向左，左弧向下，底边向右
Circle(20) = {52, 1, 51};
Line(21) = {51, 50};
Circle(22) = {50, 1, 53};
Line(23) = {53, 52};
Line Loop(2) = {20, 21, 22, 23};

// 长圆孔，走向与 DEM 相反
Circle(4) = {40, 46, 41};
Line(5) = {41, 43};
Circle(6) = {43, 47, 45};
Circle(10) = {45, 47, 44};
Line(11) = {44, 42};
Circle(12) = {42, 46, 40};
Line Loop(3) = {5, 6, 10, 11, 12, 4};
Line Loop(1) = {-5, -4, -12, -11, -10, -6};

Plane Surface(1) = {1};
Plane Surface(2) = {2, 3};

outD[] = Extrude {0, 0, t} { Surface{1}; };
outF[] = Extrude {0, 0, t} { Surface{2}; };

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
Physical Volume("fem_disc", 2) = {outF[1]};
Physical Volume("plate_bot", 4) = {outB[1]};
Physical Volume("plate_top", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
