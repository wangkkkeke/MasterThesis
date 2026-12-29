// 巴西劈裂共生：椭圆颗粒区尖端与试样圆在极点相切
// 椭圆 x^2/a^2 + y^2/b^2 = 1，a=6.75 mm，b=25.5 mm
// 只在 (0, ±25.5 mm) 与外圆相遇。压板内侧面也在 y=±25.5 mm
SetFactory("Built-in");

Rd = 0.0255;
a = 0.00675;
b = Rd;
t = 0.026;
lc = 0.0025;
lc_e = 0.0010;
lc_tip = 0.0006;

Point(1) = {0, 0, 0, lc};
Point(2) = {a, 0, 0, lc_e};
Point(3) = {0, b, 0, lc_tip};
Point(4) = {-a, 0, 0, lc_e};
Point(5) = {0, -b, 0, lc_tip};
Point(6) = {Rd, 0, 0, lc};
Point(7) = {-Rd, 0, 0, lc};

// 椭圆：东→北→西→南→东。第三点取长轴端点
Ellipse(1) = {2, 1, 3, 3};
Ellipse(2) = {3, 1, 3, 4};
Ellipse(3) = {4, 1, 5, 5};
Ellipse(4) = {5, 1, 5, 2};
Line Loop(1) = {1, 2, 3, 4};

// 右连续体：外弧向上，椭圆边向下回到南极
Circle(10) = {5, 1, 6};
Circle(11) = {6, 1, 3};
Line Loop(2) = {10, 11, -1, -4};

// 左连续体：外弧向下，椭圆边向上回到北极
Circle(12) = {3, 1, 7};
Circle(13) = {7, 1, 5};
Line Loop(3) = {12, 13, -3, -2};

Plane Surface(1) = {1};
Plane Surface(2) = {2};
Plane Surface(3) = {3};

outD[] = Extrude {0, 0, t} { Surface{1}; };
outR[] = Extrude {0, 0, t} { Surface{2}; };
outL[] = Extrude {0, 0, t} { Surface{3}; };

pw = 0.012;
plate_h = 0.010;
Point(1000) = {-pw, Rd, 0, lc};
Point(1001) = { pw, Rd, 0, lc};
Point(1002) = { pw, Rd + plate_h, 0, lc};
Point(1003) = {-pw, Rd + plate_h, 0, lc};
Line(1000) = {1000, 1001};
Line(1001) = {1001, 1002};
Line(1002) = {1002, 1003};
Line(1003) = {1003, 1000};
Line Loop(1000) = {1000, 1001, 1002, 1003};
Plane Surface(1000) = {1000};
outU[] = Extrude {0, 0, t} { Surface{1000}; };

Point(1100) = {-pw, -(Rd + plate_h), 0, lc};
Point(1101) = { pw, -(Rd + plate_h), 0, lc};
Point(1102) = { pw, -Rd, 0, lc};
Point(1103) = {-pw, -Rd, 0, lc};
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
