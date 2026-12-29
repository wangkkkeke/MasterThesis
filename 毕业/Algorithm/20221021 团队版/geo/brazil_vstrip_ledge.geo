// 巴西劈裂共生：颗粒带收窄，压板同时压到两侧 FEM
// 界面 |x|=3.75 mm（球心锁在 3.00 mm，表面贴住界面）
// 颗粒带是 |x|<=3.75 mm、|y|<=24.75 mm 的矩形，整段都在压板下方
// FEM 顶、底切平在压板面 y=±24.75 mm，从界面接到圆上 |x|=6.14 mm
// 再往外沿圆弧下降，不进入压板
SetFactory("Built-in");

Rd = 0.0255;
t = 0.026;
lc = 0.0025;
xin = 0.00375;
pw = 0.012;
plate_h = 0.010;
ypl = 0.02475;
xc = Sqrt(Rd * Rd - ypl * ypl);

Point(1) = {0, 0, 0, lc};
Point(2) = {Rd, 0, 0, lc};
Point(4) = {-Rd, 0, 0, lc};
Point(6) = {xin, ypl, 0, lc};
Point(7) = {xin, -ypl, 0, lc};
Point(8) = {-xin, ypl, 0, lc};
Point(9) = {-xin, -ypl, 0, lc};
Point(20) = {xc, ypl, 0, lc};
Point(21) = {-xc, ypl, 0, lc};
Point(22) = {xc, -ypl, 0, lc};
Point(23) = {-xc, -ypl, 0, lc};

// 颗粒带：顶边向左，左边向下，底边向右，右边向上
Line(1) = {6, 8};
Line(5) = {8, 9};
Line(3) = {9, 7};
Line(4) = {7, 6};
Line Loop(1) = {1, 5, 3, 4};

// 右 FEM：界面向下，底边接到圆，外弧，顶边回到界面
Line(10) = {7, 22};
Circle(14) = {22, 1, 20};
Line(11) = {20, 6};
Line Loop(2) = {-4, 10, 14, 11};

// 左 FEM：顶边向外，外弧，底边回到界面，界面向上
Line(12) = {8, 21};
Circle(13) = {21, 1, 23};
Line(15) = {23, 9};
Line Loop(3) = {12, 13, 15, -5};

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
