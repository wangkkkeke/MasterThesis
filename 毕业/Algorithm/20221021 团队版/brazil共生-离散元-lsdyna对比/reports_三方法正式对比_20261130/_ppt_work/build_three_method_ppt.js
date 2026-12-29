const pptxgen = require("pptxgenjs");
const path = require("path");
const fs = require("fs");

const ROOT = path.resolve(__dirname, "..");
const MEDIA = path.join(__dirname, "media");
const FIGS = path.join(ROOT, "figures");
const OUT = path.join(ROOT, "巴西劈裂-三方法正式对比_分区_共生D_LSDYNA.pptx");
const OUT_P1 = path.join(ROOT, "..", "reports_三方法正式对比_P1修订_20261130", "巴西劈裂-三方法正式对比_分区_共生D_LSDYNA_验收结论.pptx");

const img = {
  d50: path.join(MEDIA, "part_image7.jpeg"),
  ls: path.join(MEDIA, "ls_pv_lsdyna_contour.png"),
  dProxy: path.join(FIGS, "05_破坏形态对照_D键破断代理.png"),
  curve: path.join(FIGS, "03c_峰值附近局部放大.png"),
  peak: path.join(FIGS, "04_峰值对比图.png"),
};

for (const [k, p] of Object.entries(img)) {
  if (!fs.existsSync(p)) throw new Error("missing " + k + ": " + p);
}

const pres = new pptxgen();
pres.defineLayout({ name: "WIDE_16x9", width: 13.333, height: 7.5 });
pres.layout = "WIDE_16x9";
pres.author = "formal-compare";
pres.title = "巴西劈裂三方法正式对比";

const C = {
  bg: "FFFFFF",
  ink: "1A2332",
  mute: "5A6577",
  line: "D5DCE6",
  soft: "F4F7FB",
  navy: "1E3A5F",
  blue: "2F6FED",
  orange: "C45C26",
  green: "2F7D4A",
  accent: "0E7490",
  warn: "8B4513",
};

const slide = pres.addSlide();
slide.background = { color: C.bg };

// Title
slide.addText("巴西劈裂算例对比：分区耦合 / FEM–DEM共生 / LS-DYNA", {
  x: 0.35, y: 0.18, w: 12.6, h: 0.38,
  fontFace: "Microsoft YaHei", fontSize: 22, bold: true, color: C.navy, margin: 0,
});
slide.addText("正式冻结对象：d50（纯DEM） · out-D_d50pack_symbiotic_v2p2_ctype11 · LS-DYNA CDPM4　｜　未纳入 HCP 08 / C_sym　｜　曲线原始无平滑", {
  x: 0.35, y: 0.52, w: 12.6, h: 0.26,
  fontFace: "Microsoft YaHei", fontSize: 11, color: C.mute, margin: 0,
});

// ===== Left: morphology =====
slide.addShape(pres.shapes.ROUNDED_RECTANGLE, {
  x: 0.28, y: 0.82, w: 6.55, h: 3.55,
  fill: { color: C.soft }, rectRadius: 0.06, line: { color: C.line, width: 1 },
});
slide.addText("破坏形态对照（物理阶段优先；输出定义不同）", {
  x: 0.42, y: 0.88, w: 6.2, h: 0.24,
  fontFace: "Microsoft YaHei", fontSize: 12, bold: true, color: C.navy, margin: 0,
});

const morphY = 1.16;
const morphH = 2.15;
const morphW = 2.0;
const gap = 0.12;
const mx0 = 0.42;

slide.addImage({ path: img.d50, x: mx0, y: morphY, w: morphW, h: morphH, sizing: { type: "contain", w: morphW, h: morphH } });
slide.addText("① 分区耦合 d50", {
  x: mx0, y: morphY + morphH + 0.02, w: morphW, h: 0.18,
  fontFace: "Microsoft YaHei", fontSize: 10, bold: true, color: C.blue, align: "center", margin: 0,
});
slide.addText("既有 ppt 形态 · 全盘 DEM", {
  x: mx0, y: morphY + morphH + 0.2, w: morphW, h: 0.2,
  fontFace: "Microsoft YaHei", fontSize: 9, color: C.mute, align: "center", margin: 0,
});

slide.addImage({ path: img.dProxy, x: mx0 + morphW + gap, y: morphY, w: morphW, h: morphH, sizing: { type: "contain", w: morphW, h: morphH } });
slide.addText("② 共生 D（键破断代理）", {
  x: mx0 + morphW + gap, y: morphY + morphH + 0.02, w: morphW, h: 0.18,
  fontFace: "Microsoft YaHei", fontSize: 10, bold: true, color: C.orange, align: "center", margin: 0,
});
slide.addText("无本地 D VTK 云图 · 三阶段", {
  x: mx0 + morphW + gap, y: morphY + morphH + 0.2, w: morphW, h: 0.2,
  fontFace: "Microsoft YaHei", fontSize: 9, color: C.mute, align: "center", margin: 0,
});

slide.addImage({ path: img.ls, x: mx0 + 2 * (morphW + gap), y: morphY, w: morphW, h: morphH, sizing: { type: "contain", w: morphW, h: morphH } });
slide.addText("③ LS-DYNA CDPM4", {
  x: mx0 + 2 * (morphW + gap), y: morphY + morphH + 0.02, w: morphW, h: 0.18,
  fontFace: "Microsoft YaHei", fontSize: 10, bold: true, color: C.green, align: "center", margin: 0,
});
slide.addText("既有 ppt · 连续体≠键破", {
  x: mx0 + 2 * (morphW + gap), y: morphY + morphH + 0.2, w: morphW, h: 0.2,
  fontFace: "Microsoft YaHei", fontSize: 9, color: C.mute, align: "center", margin: 0,
});

slide.addText("说明：裂纹/损伤/颗粒破坏输出不可逐步一一对应；d50 与 LS 形态引自既有对照 ppt，D 以 VTK 键破断统计为代理。", {
  x: 0.42, y: 3.95, w: 6.2, h: 0.3,
  fontFace: "Microsoft YaHei", fontSize: 9, color: C.warn, margin: 0,
});

// ===== Right top: table =====
slide.addText("三方法正式指标对照", {
  x: 7.05, y: 0.82, w: 5.9, h: 0.24,
  fontFace: "Microsoft YaHei", fontSize: 12, bold: true, color: C.navy, margin: 0,
});

const tableRows = [
  [
    { text: "对比维度", options: { fill: { color: C.navy }, color: "FFFFFF", bold: true, align: "center" } },
    { text: "分区 d50", options: { fill: { color: C.navy }, color: "FFFFFF", bold: true, align: "center" } },
    { text: "共生 D", options: { fill: { color: C.navy }, color: "FFFFFF", bold: true, align: "center" } },
    { text: "LS-DYNA", options: { fill: { color: C.navy }, color: "FFFFFF", bold: true, align: "center" } },
  ],
  ["模型", "全盘 DEM\nN=14488", "fem_L/R+DEM条带\nN=6626", "连续体 CDPM4"],
  ["峰值σ / Fy", "1.012 MPa\n1986 N", "0.785 MPa\n1541 N", "0.949 MPa\n1863 N"],
  ["峰位 Uy", "0.252 mm", "0.252 mm", "0.092 mm"],
  ["加载 / dt", "vy=-0.01\ndt=2e-7；v=1.0", "vy=-0.01\ndt=2e-7；v=2.2", "位移控制\n(仅曲线)"],
  ["峰后特征", "跌落后残余\n~0.28 MPa级", "长尾近零\n(至 Uy~12 mm)", "脆断近零\n(短程曲线)"],
  ["动态说明", "既有准静态\n正式对象", "峰时avSphV\n≈0.084 未飞散", "无颗粒动能场\n宏观对照"],
];

const styled = tableRows.map((row, ri) => {
  if (ri === 0) return row;
  return row.map((cell, ci) => ({
    text: cell,
    options: {
      fill: { color: ri % 2 === 0 ? "FFFFFF" : "EEF3F8" },
      color: C.ink,
      bold: ci === 0,
      align: ci === 0 ? "left" : "center",
      valign: "middle",
      fontSize: 9,
    },
  }));
});

slide.addTable(styled, {
  x: 7.05, y: 1.08, w: 5.95, h: 2.35,
  colW: [1.25, 1.55, 1.6, 1.55],
  border: [
    { type: "solid", pt: 0.5, color: C.line },
    { type: "solid", pt: 0.5, color: C.line },
    { type: "solid", pt: 0.5, color: C.line },
    { type: "solid", pt: 0.5, color: C.line },
  ],
  fontFace: "Microsoft YaHei",
  fontSize: 9,
  valign: "middle",
});

// ===== Right mid: curve + peak bar =====
slide.addText("名义抗拉强度 σt – Uy（峰值邻域，原始）", {
  x: 7.05, y: 3.5, w: 3.7, h: 0.22,
  fontFace: "Microsoft YaHei", fontSize: 11, bold: true, color: C.navy, margin: 0,
});
slide.addImage({
  path: img.curve,
  x: 7.05, y: 3.72, w: 3.55, h: 1.7,
  sizing: { type: "contain", w: 3.55, h: 1.7 },
});

slide.addText("峰值对照", {
  x: 10.75, y: 3.5, w: 2.25, h: 0.22,
  fontFace: "Microsoft YaHei", fontSize: 11, bold: true, color: C.navy, margin: 0,
});
slide.addImage({
  path: img.peak,
  x: 10.7, y: 3.72, w: 2.35, h: 1.7,
  sizing: { type: "contain", w: 2.35, h: 1.7 },
});

// ===== Bottom conclusions =====
slide.addShape(pres.shapes.ROUNDED_RECTANGLE, {
  x: 0.28, y: 5.55, w: 6.35, h: 1.7,
  fill: { color: "EDF4FA" }, rectRadius: 0.06, line: { color: C.line, width: 1 },
});
slide.addText("相对差异与可比性（分母=基准）", {
  x: 0.42, y: 5.65, w: 6.0, h: 0.26,
  fontFace: "Microsoft YaHei", fontSize: 12, bold: true, color: C.navy, margin: 0,
});
slide.addText([
  { text: "σ峰：D 相对 d50 = −22.4%　｜　LS 相对 d50 = −6.2%　｜　D 相对 LS = −17.3%", options: { breakLine: true } },
  { text: "分区 vs LS：峰应力同量级（1.01 vs 0.95 MPa）。差异属整体建模方案差别，多因素不可分离。", options: { breakLine: true } },
  { text: "公式统一 σ=2F/(πDt)；D=50 mm、t=25 mm；证据曲线未平滑；峰值为离散采样峰。", options: { breakLine: false } },
], {
  x: 0.42, y: 5.95, w: 6.0, h: 1.15,
  fontFace: "Microsoft YaHei", fontSize: 10, color: C.ink, margin: 0, valign: "top",
});

slide.addShape(pres.shapes.ROUNDED_RECTANGLE, {
  x: 6.8, y: 5.55, w: 6.2, h: 1.7,
  fill: { color: "F3F8F4" }, rectRadius: 0.06, line: { color: C.line, width: 1 },
});
slide.addText("破裂压力验收（相对参考 ≤30%）", {
  x: 6.95, y: 5.65, w: 5.9, h: 0.26,
  fontFace: "Microsoft YaHei", fontSize: 12, bold: true, color: C.green, margin: 0,
});
slide.addText([
  { text: "相对偏差 22.4%　　✓ 通过", options: { bold: true, breakLine: true } },
  { text: "参考：分区 d50（1.012 MPa）　｜　考核：共生 D（0.785 MPa）", options: { breakLine: true } },
  { text: "共生功能具备；D 键破断可反映破碎效果；相对 LS 约 17.3% 亦 ≤30%。", options: { breakLine: true } },
  { text: "口径：验收条文 30% 门槛（≠旧 ppt 4.5% 一致性门槛）。硬件一致记录待补。", options: { breakLine: false } },
], {
  x: 6.95, y: 5.95, w: 5.9, h: 1.15,
  fontFace: "Microsoft YaHei", fontSize: 10, color: C.ink, margin: 0, valign: "top",
});

pres.writeFile({ fileName: OUT }).then(() => {
  fs.copyFileSync(OUT, OUT_P1);
  console.log("WROTE", OUT);
  console.log("WROTE", OUT_P1);
}).catch((e) => {
  console.error(e);
  process.exit(1);
});
