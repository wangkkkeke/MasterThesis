// 巴西劈裂共生：中部圆头长圆为 DEM，冠部、左右和压板为 FEM
// 试件保持整圆 R=25.5 mm，不在接触处切平
// 压板内侧面与冠部相切，y=±25.5 mm，只压连续体
// 直段界面 x=±3.75 mm；半圆半径 3.75 mm；长圆最上缘 y=±14.25 mm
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

Point(1) = {0, 0, 0, lc};
Point(2) = {Rd, 0, 0, lc};
Point(4) = {-Rd, 0, 0, lc};
Point(30) = {0, Rd, 0, lc_s};
Point(31) = {0, -Rd, 0, lc_s};
Point(46) = {0, yc, 0, lc_s};
Point(47) = {0, -yc, 0, lc_s};

Point(40) = {0, ytop, 0, lc_s};
Point(41) = {xin, yc, 0, lc_s};
Point(42) = {-xin, yc, 0, lc_s};
Point(43) = {xin, -yc, 0, lc_s};
Point(44) = {-xin, -yc, 0, lc_s};
Point(45) = {0, -ytop, 0, lc_s};

// 外圆逆时针。长圆作为孔，走向与 DEM 相反，中间不再切竖缝
Circle(1) = {31, 1, 2};
Circle(2) = {2, 1, 30};
Circle(8) = {30, 1, 4};
Circle(9) = {4, 1, 31};
Circle(4) = {40, 46, 41};
Line(5) = {41, 43};
Circle(6) = {43, 47, 45};
Circle(10) = {45, 47, 44};
Line(11) = {44, 42};
Circle(12) = {42, 46, 40};
Line Loop(2) = {1, 2, 8, 9};
Line Loop(3) = {5, 6, 10, 11, 12, 4};

// 长圆：直壁向上，半圆向左收头。与两侧 FEM 的共边反向
Line Loop(1) = {-5, -4, -12, -11, -10, -6};

Plane Surface(1) = {1};
Plane Surface(2) = {2, 3};

outD[] = Extrude {0, 0, t} { Surface{1}; };
outF[] = Extrude {0, 0, t} { Surface{2}; };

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
Physical Volume("fem_disc", 2) = {outF[1]};
Physical Volume("plate_bot", 4) = {outB[1]};
Physical Volume("plate_top", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
