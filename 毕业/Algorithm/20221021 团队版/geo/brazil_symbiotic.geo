// FemDem 巴西劈裂 — 预分区共生几何（对齐悬臂三分区思路）
// ---------------------------------------------------------------------------
// 分区（Physical 名称 = 后续 inp 的 ELSET / *MaterialSph / *excavate 名）：
//   fem_right  : 右 FEM 连续体
//   dem_strip  : 中部 DEM 条带（先建四面体，计算时 *excavate dem_strip 填球）
//   fem_left   : 左 FEM 连续体
//   plate_bot  : 下压板
//   plate_top  : 上压板
//
// 几何取 Irazu51（与 Prototype 策略 B 一致，便于对照）：
//   Rd=0.0255 m (D=51 mm), t=0.026 m, 条带半宽 band=0.25*Rd
// 若改老师 D=50/T=25：Rd=0.025; t=0.025;
//
// 生成网格（Gmsh）：
//   gmsh brazil_symbiotic.geo -3 -o brazil_symbiotic.msh -format msh2
// ---------------------------------------------------------------------------
SetFactory("Built-in");

Rd = 0.0255;
band = 0.00976;   /* 新版整球入域且恰好碰边算出界：略大于 9.0+0.75 mm，13 列贴住 FEM */
t = 0.026;
lc = 0.0025;          /* 烟测可先用 0.004；正式再加密 */
/* 新版规则点阵外包络在 ±(Rd-r)，r=dx/2=0.00075；压板内移一个半径才能贴上球 */
gap = -0.00075;
plate_h = 0.010;
pw = 0.004428;   /* Case C: 有限宽平压板半宽 R*sin(10 deg)，2α=20°；内表面高度不变 */

y_int = Sqrt(Rd*Rd - band*band);

/* ---- 圆盘三分区（x=±band 平面切割）---- */
Point(1) = {0, 0, 0, lc};
Point(2) = { band,  y_int, 0, lc};
Point(3) = { band, -y_int, 0, lc};
Point(4) = {-band,  y_int, 0, lc};
Point(5) = {-band, -y_int, 0, lc};
Point(6) = { Rd, 0, 0, lc};
Point(7) = {-Rd, 0, 0, lc};

Line(3) = {2, 3};   /* 右条带界面 x=+band */
Line(6) = {4, 5};   /* 左条带界面 x=-band */

Circle(1) = {2, 1, 6};
Circle(2) = {6, 1, 3};
Line Loop(1) = {1, 2, -3};
Plane Surface(1) = {1};   /* 右扇 */

Circle(4) = {4, 1, 7};
Circle(5) = {7, 1, 5};
Line Loop(2) = {4, 5, -6};
Plane Surface(2) = {2};   /* 左扇 */

Circle(7) = {2, 1, 4};
Circle(8) = {5, 1, 3};
Line Loop(3) = {7, 6, 8, -3};
Plane Surface(3) = {3};   /* 中条带 */

outR[] = Extrude {0, 0, t} { Surface{1}; };
outL[] = Extrude {0, 0, t} { Surface{2}; };
outS[] = Extrude {0, 0, t} { Surface{3}; };

/* ---- 上压板 ---- */
Point(1000) = {-pw, Rd + gap, 0, lc};
Point(1001) = { pw, Rd + gap, 0, lc};
Point(1002) = { pw, Rd + gap + plate_h, 0, lc};
Point(1003) = {-pw, Rd + gap + plate_h, 0, lc};
Line(1000) = {1000, 1001};
Line(1001) = {1001, 1002};
Line(1002) = {1002, 1003};
Line(1003) = {1003, 1000};
Line Loop(1000) = {1000, 1001, 1002, 1003};
Plane Surface(1000) = {1000};
outU[] = Extrude {0, 0, t} { Surface{1000}; };

/* ---- 下压板 ---- */
Point(1100) = {-pw, -(Rd + gap + plate_h), 0, lc};
Point(1101) = { pw, -(Rd + gap + plate_h), 0, lc};
Point(1102) = { pw, -(Rd + gap), 0, lc};
Point(1103) = {-pw, -(Rd + gap), 0, lc};
Line(1100) = {1100, 1101};
Line(1101) = {1101, 1102};
Line(1102) = {1102, 1103};
Line(1103) = {1103, 1100};
Line Loop(1100) = {1100, 1101, 1102, 1103};
Plane Surface(1100) = {1100};
outD[] = Extrude {0, 0, t} { Surface{1100}; };

/* Physical 名：与 FemDem inp ELSET / excavate 对齐 */
Physical Volume("fem_right", 1) = {outR[1]};
Physical Volume("dem_strip", 2) = {outS[1]};
Physical Volume("fem_left", 3)  = {outL[1]};
Physical Volume("plate_bot", 4) = {outD[1]};
Physical Volume("plate_top", 5) = {outU[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
//+
Show "*";
