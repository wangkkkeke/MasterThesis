# -*- coding: utf-8 -*-
"""Build full-disk Brazil boundary-matrix GEO files (no inp)."""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "Brazil_boundary_matrix"
MOTHER_INP = (
    ROOT
    / "scans"
    / "sigt_scan_from12"
    / "sigt_05MPa"
    / "12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp"
)

Rd = 0.0255
t = 0.026
lc = 0.0025
xin = 0.00975
pw0 = 0.012
plate_h = 0.010
hcushion = 0.0005  # provisional geo thickness for B2; material later


def specimen_block() -> str:
    ytop = math.sqrt(Rd * Rd - xin * xin)
    return f"""// SHARED specimen: FULL disk Rd={Rd} m, thickness t={t} m
// DEM = disk ∩ |x|<=xin ({xin}); FEM = left/right sectors
// NO flat crown (old ypl=24.75 mm removed)
// Based on geo/brazil_vstrip.geo partition principle
SetFactory("Built-in");

Rd = {Rd};
t = {t};
lc = {lc};
xin = {xin};
ytop = Sqrt(Rd * Rd - xin * xin);
plate_h = {plate_h};

Point(1) = {{0, 0, 0, lc}};
Point(2) = {{Rd, 0, 0, lc}};
Point(4) = {{-Rd, 0, 0, lc}};
Point(6) = {{xin, ytop, 0, lc}};
Point(7) = {{xin, -ytop, 0, lc}};
Point(8) = {{-xin, ytop, 0, lc}};
Point(9) = {{-xin, -ytop, 0, lc}};
Point(30) = {{0, Rd, 0, lc}};
Point(31) = {{0, -Rd, 0, lc}};

// DEM strip (full circular caps)
Line(1) = {{6, 7}};
Circle(2) = {{7, 1, 31}};
Circle(3) = {{31, 1, 9}};
Line(5) = {{9, 8}};
Circle(6) = {{8, 1, 30}};
Circle(7) = {{30, 1, 6}};
Line Loop(1) = {{1, 2, 3, 5, 6, 7}};

// FEM right / left
Circle(13) = {{6, 1, 2}};
Circle(14) = {{2, 1, 7}};
Line Loop(2) = {{13, 14, -1}};

Circle(11) = {{9, 1, 4}};
Circle(12) = {{4, 1, 8}};
Line Loop(3) = {{-5, 11, 12}};

Plane Surface(1) = {{1}};
Plane Surface(2) = {{2}};
Plane Surface(3) = {{3}};

outD[] = Extrude {{0, 0, t}} {{ Surface{{1}}; }};
outR[] = Extrude {{0, 0, t}} {{ Surface{{2}}; }};
outL[] = Extrude {{0, 0, t}} {{ Surface{{3}}; }};
"""


def flat_plates(pw: float, y_contact: float) -> str:
    return f"""
// flat plates: contact y=±{y_contact}, half-width pw={pw}, thickness plate_h
pw = {pw};
y_contact = {y_contact};

Point(20000) = {{-pw, y_contact, 0, lc}};
Point(20001) = {{ pw, y_contact, 0, lc}};
Point(20002) = {{ pw, y_contact + plate_h, 0, lc}};
Point(20003) = {{-pw, y_contact + plate_h, 0, lc}};
Line(20000) = {{20000, 20001}};
Line(20001) = {{20001, 20002}};
Line(20002) = {{20002, 20003}};
Line(20003) = {{20003, 20000}};
Line Loop(20000) = {{20000, 20001, 20002, 20003}};
Plane Surface(20000) = {{20000}};
outU[] = Extrude {{0, 0, t}} {{ Surface{{20000}}; }};

Point(21000) = {{-pw, -(y_contact + plate_h), 0, lc}};
Point(21001) = {{ pw, -(y_contact + plate_h), 0, lc}};
Point(21002) = {{ pw, -y_contact, 0, lc}};
Point(21003) = {{-pw, -y_contact, 0, lc}};
Line(21000) = {{21000, 21001}};
Line(21001) = {{21001, 21002}};
Line(21002) = {{21002, 21003}};
Line(21003) = {{21003, 21000}};
Line Loop(21000) = {{21000, 21001, 21002, 21003}};
Plane Surface(21000) = {{21000}};
outB[] = Extrude {{0, 0, t}} {{ Surface{{21000}}; }};

Physical Volume("dem_strip", 1) = {{outD[1]}};
Physical Volume("fem_right", 2) = {{outR[1]}};
Physical Volume("fem_left", 3) = {{outL[1]}};
Physical Volume("plate_bot", 4) = {{outB[1]}};
Physical Volume("plate_top", 5) = {{outU[1]}};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
"""


def cushion_and_plates(pw: float, hc: float) -> str:
    # specimen pole at Rd; cushion [Rd, Rd+hc]; plate [Rd+hc, Rd+hc+plate_h]
    y0 = Rd
    y1 = Rd + hc
    y2 = Rd + hc + plate_h
    return f"""
// B2: flat platen + cushion layer (NOT curved jaw, NOT steel rod)
// cushion thickness hc={hc} m (GEO provisional; material later in inp stage)
// stack: specimen -> cushion -> plate
pw = {pw};
hc = {hc};
y0 = {y0};
y1 = {y1};
y2 = {y2};

// cushion_top (high tags avoid Extrude collisions)
Point(22000) = {{-pw, y0, 0, lc}};
Point(22001) = {{ pw, y0, 0, lc}};
Point(22002) = {{ pw, y1, 0, lc}};
Point(22003) = {{-pw, y1, 0, lc}};
Line(22000) = {{22000, 22001}};
Line(22001) = {{22001, 22002}};
Line(22002) = {{22002, 22003}};
Line(22003) = {{22003, 22000}};
Line Loop(22000) = {{22000, 22001, 22002, 22003}};
Plane Surface(22000) = {{22000}};
outCT[] = Extrude {{0, 0, t}} {{ Surface{{22000}}; }};

// plate_top above cushion
Point(20000) = {{-pw, y1, 0, lc}};
Point(20001) = {{ pw, y1, 0, lc}};
Point(20002) = {{ pw, y2, 0, lc}};
Point(20003) = {{-pw, y2, 0, lc}};
Line(20000) = {{20000, 20001}};
Line(20001) = {{20001, 20002}};
Line(20002) = {{20002, 20003}};
Line(20003) = {{20003, 20000}};
Line Loop(20000) = {{20000, 20001, 20002, 20003}};
Plane Surface(20000) = {{20000}};
outU[] = Extrude {{0, 0, t}} {{ Surface{{20000}}; }};

// cushion_bot
Point(23000) = {{-pw, -y1, 0, lc}};
Point(23001) = {{ pw, -y1, 0, lc}};
Point(23002) = {{ pw, -y0, 0, lc}};
Point(23003) = {{-pw, -y0, 0, lc}};
Line(23000) = {{23000, 23001}};
Line(23001) = {{23001, 23002}};
Line(23002) = {{23002, 23003}};
Line(23003) = {{23003, 23000}};
Line Loop(23000) = {{23000, 23001, 23002, 23003}};
Plane Surface(23000) = {{23000}};
outCB[] = Extrude {{0, 0, t}} {{ Surface{{23000}}; }};

// plate_bot below cushion
Point(21000) = {{-pw, -y2, 0, lc}};
Point(21001) = {{ pw, -y2, 0, lc}};
Point(21002) = {{ pw, -y1, 0, lc}};
Point(21003) = {{-pw, -y1, 0, lc}};
Line(21000) = {{21000, 21001}};
Line(21001) = {{21001, 21002}};
Line(21002) = {{21002, 21003}};
Line(21003) = {{21003, 21000}};
Line Loop(21000) = {{21000, 21001, 21002, 21003}};
Plane Surface(21000) = {{21000}};
outB[] = Extrude {{0, 0, t}} {{ Surface{{21000}}; }};

Physical Volume("dem_strip", 1) = {{outD[1]}};
Physical Volume("fem_right", 2) = {{outR[1]}};
Physical Volume("fem_left", 3) = {{outL[1]}};
Physical Volume("plate_bot", 4) = {{outB[1]}};
Physical Volume("plate_top", 5) = {{outU[1]}};
Physical Volume("cushion_bot", 6) = {{outCB[1]}};
Physical Volume("cushion_top", 7) = {{outCT[1]}};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
"""


def curved_jaw(pw: float) -> str:
    """Concave jaw matching specimen arc: center at origin, contact radius Rd.

    Contact face faces specimen (toward origin). Outer face = normal offset +plate_h
    (radius Rd+plate_h). This is curved jaw, NOT steel rod / cushion.
    """
    y_c = math.sqrt(Rd * Rd - pw * pw)
    Ro = Rd + plate_h
    scale = Ro / Rd
    return f"""
// B3: curved loading jaw — concave face MATCHES specimen circle
// Center of curvature = specimen center (0,0)
// Contact radius Rj = Rd (arc-matched); outer radius Ro = Rd + plate_h
// Contact projection half-width pw={pw}
// Orientation: concave toward specimen (NOT rotated 180 deg / convex punch)
pw = {pw};
Rj = Rd;
Ro = Rd + plate_h;
y_c = Sqrt(Rd * Rd - pw * pw);

// top jaw
Point(20090) = {{0, 0, 0, lc}}; // same as Point(1); explicit for arcs
Point(20000) = {{-pw, y_c, 0, lc}};
Point(20001) = {{ pw, y_c, 0, lc}};
Point(20004) = {{0, Rd, 0, lc}};
Point(20003) = {{-pw * Ro / Rd, y_c * Ro / Rd, 0, lc}};
Point(20002) = {{ pw * Ro / Rd, y_c * Ro / Rd, 0, lc}};
Point(20005) = {{0, Ro, 0, lc}};
Circle(20000) = {{20000, 1, 20004}};
Circle(20001) = {{20004, 1, 20001}};
Line(20002) = {{20001, 20002}};
Circle(20003) = {{20002, 1, 20005}};
Circle(20004) = {{20005, 1, 20003}};
Line(20005) = {{20003, 20000}};
Line Loop(20000) = {{20000, 20001, 20002, 20003, 20004, 20005}};
Plane Surface(20000) = {{20000}};
outU[] = Extrude {{0, 0, t}} {{ Surface{{20000}}; }};

// bottom jaw (mirror)
Point(21000) = {{-pw * Ro / Rd, -y_c * Ro / Rd, 0, lc}};
Point(21001) = {{ pw * Ro / Rd, -y_c * Ro / Rd, 0, lc}};
Point(21005) = {{0, -Ro, 0, lc}};
Point(21003) = {{-pw, -y_c, 0, lc}};
Point(21002) = {{ pw, -y_c, 0, lc}};
Point(21004) = {{0, -Rd, 0, lc}};
Circle(21000) = {{21000, 1, 21005}};
Circle(21001) = {{21005, 1, 21001}};
Line(21002) = {{21001, 21002}};
Circle(21003) = {{21002, 1, 21004}};
Circle(21004) = {{21004, 1, 21003}};
Line(21005) = {{21003, 21000}};
Line Loop(21000) = {{21000, 21001, 21002, 21003, 21004, 21005}};
Plane Surface(21000) = {{21000}};
outB[] = Extrude {{0, 0, t}} {{ Surface{{21000}}; }};

Physical Volume("dem_strip", 1) = {{outD[1]}};
Physical Volume("fem_right", 2) = {{outR[1]}};
Physical Volume("fem_left", 3) = {{outL[1]}};
Physical Volume("plate_bot", 4) = {{outB[1]}};
Physical Volume("plate_top", 5) = {{outU[1]}};

Mesh.CharacteristicLengthMax = lc;
Mesh.Algorithm = 6;
Mesh.Algorithm3D = 1;
"""


def mesh_footer_note() -> str:
    return ""


def analyze_particles():
    import numpy as np

    if not MOTHER_INP.is_file():
        return {"error": "mother inp missing"}
    lines = MOTHER_INP.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("*ParticleElement"))
    pts = []
    for l in lines[i + 1 :]:
        if l.startswith("*"):
            break
        parts = [x.strip() for x in l.split(",") if x.strip() != ""]
        if len(parts) >= 4:
            try:
                pts.append([float(parts[0]), float(parts[1]), float(parts[2]), float(parts[3])])
            except ValueError:
                pass
    P = np.array(pts)
    r = float(P[:, 3].mean())
    ypl_old = 0.02475
    in_strip = np.abs(P[:, 0]) <= xin + 1e-9
    rho = np.hypot(P[:, 0], P[:, 1])
    return dict(
        n=int(len(P)),
        x_min=float(P[:, 0].min()),
        x_max=float(P[:, 0].max()),
        y_min=float(P[:, 1].min()),
        y_max=float(P[:, 1].max()),
        z_min=float(P[:, 2].min()),
        z_max=float(P[:, 2].max()),
        r_mean=r,
        y_surface_max=float(P[:, 1].max() + r),
        y_surface_min=float(P[:, 1].min() - r),
        n_y_above_old_ypl=int(((P[:, 1] > ypl_old) & in_strip).sum()),
        n_y_below_old_ypl=int(((P[:, 1] < -ypl_old) & in_strip).sum()),
        n_outside_disk_center=int((rho > Rd).sum()),
        note="strip_05 packing already targets circular DEM strip; centers reach ~25.0 mm",
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = []

    # B0
    b0 = OUT / "B0_baseline_reference"
    b0.mkdir(parents=True, exist_ok=True)
    p0 = b0 / "B0_fulldisk_flat_pw12.geo"
    p0.write_text(
        "// B0 baseline: full disk + flat platen pw=12 mm, contact y=±Rd\n"
        + specimen_block()
        + flat_plates(pw0, Rd),
        encoding="utf-8",
    )
    cases.append(dict(id="B0", path=str(p0), kind="flat", pw=pw0))

    # B1
    b1 = OUT / "B1_flat_DEM_only"
    b1.mkdir(parents=True, exist_ok=True)
    p1 = b1 / "B1_fulldisk_flat_pw975.geo"
    p1.write_text(
        "// B1: full disk + flat platen pw=xin=9.75 mm (DEM-only projection)\n"
        + specimen_block()
        + flat_plates(xin, Rd),
        encoding="utf-8",
    )
    cases.append(dict(id="B1", path=str(p1), kind="flat", pw=xin))

    # B2 cushion
    b2 = OUT / "B2_flat_cushion"
    b2.mkdir(parents=True, exist_ok=True)
    p2 = b2 / "B2_fulldisk_flat_cushion.geo"
    p2.write_text(
        "// B2: full disk + flat platen + cushion (independent boundary scheme)\n"
        + specimen_block()
        + cushion_and_plates(pw0, hcushion),
        encoding="utf-8",
    )
    cases.append(
        dict(id="B2", path=str(p2), kind="cushion", pw=pw0, hcushion=hcushion)
    )

    # B3 curved
    b3 = OUT / "B3_curved_jaw"
    b3.mkdir(parents=True, exist_ok=True)
    p3 = b3 / "B3_fulldisk_curved_jaw_pw12.geo"
    p3.write_text(
        "// B3: full disk + concave curved jaw arc-matched to specimen (center=origin)\n"
        + specimen_block()
        + curved_jaw(pw0),
        encoding="utf-8",
    )
    cases.append(dict(id="B3", path=str(p3), kind="curved_jaw", pw=pw0, Rj=Rd))

    part = analyze_particles()
    ytop = math.sqrt(Rd * Rd - xin * xin)
    alpha = math.degrees(math.asin(pw0 / Rd))

    summary = dict(
        specimen=dict(
            Rd=Rd,
            diameter=2 * Rd,
            thickness=t,
            xin=xin,
            ytop_at_xin=ytop,
            old_ypl_removed=0.02475,
            dem="disk ∩ |x|<=xin (full circular caps)",
            fem="left/right circular sectors",
            partition_ok="DEM+FEM_left+FEM_right = full disk; no unilateral partition change",
        ),
        particles=part,
        cases=cases,
        only_allowed_diff="loading boundary entities (plates / cushion / jaw); specimen identical",
    )
    (OUT / "geo_check_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )

    md = []
    md.append("# Brazil 边界矩阵 — 完整圆盘 GEO 检查报告（未生成 inp）")
    md.append("")
    md.append("## 1. 完整圆盘外轮廓")
    md.append("")
    md.append(f"- 外半径 `Rd={Rd}` m（直径 51 mm），厚度 `t={t}` m")
    md.append("- 已取消 `ypl=24.75 mm` 冠部截平；南北极点 `(0,±Rd)` 进入 DEM 边界圆弧")
    md.append("- 外轮廓：整圆 `x^2+y^2=Rd^2`（再挤出 z∈[0,t]）")
    md.append("")
    md.append("## 2. DEM / FEM 分区")
    md.append("")
    md.append(f"- **DEM**：圆盘 ∩ `|x|≤xin={xin}`，顶/底为过极点的圆弧（不再接平直冠）")
    md.append(f"- 界面处 `|x|=xin` 的圆坐标 `ytop=±{ytop:.6g}` m")
    md.append("- **FEM right / left**：两侧扇区，外弧仍为试样圆")
    md.append("- **组成检查**：DEM ∪ FEM_left ∪ FEM_right = 完整圆盘；分区原则未改，仅补回原截平挖去的冠部给 DEM")
    md.append("- **未擅自改** `xin` 或左右 FEM 逻辑")
    md.append("")
    md.append("## 3. 顶底加载板几何")
    md.append("")
    md.append("| 算例 | 文件 | 边界类型 | 要点 |")
    md.append("|---|---|---|---|")
    md.append(
        f"| B0 | `{p0}` | 平压板 | pw=12 mm（半宽），接触 y=±Rd，板厚 10 mm |"
    )
    md.append(
        f"| B1 | `{p1}` | 平压板 | pw=9.75 mm，接触 y=±Rd，板厚 10 mm |"
    )
    md.append(
        f"| B2 | `{p2}` | 平压板+cushion | pw=12 mm；垫层厚 hc={hcushion} m（几何暂定）；"
        "垫层为独立实体 `cushion_top/bot` |"
    )
    md.append(
        f"| B3 | `{p3}` | curved jaw | 圆心=试样圆心；接触弧半径 Rj=Rd（与试样圆弧匹配）；"
        f"法向板厚→外弧 Ro=Rd+plate_h；投影半宽 pw=12 mm（α≈{alpha:.2f}°）；"
        "凹面朝向试样 |"
    )
    md.append("")
    md.append(
        "**关于旧 B2/B3 截图**：先前外侧圆心凹面曾出现实体填错/观感像旋转 180°。"
        "本轮 B3 改为与试样同心的匹配凹面，凹口朝向试样；B2 改为 cushion，不再用那套曲面。"
    )
    md.append("")
    md.append("## 4. 颗粒填充范围及缺失区域")
    md.append("")
    if "error" in part:
        md.append(f"- 无法读母版颗粒：{part['error']}")
    else:
        md.append(f"- 母版 strip_05 颗粒数 `{part['n']}`，半径≈`{part['r_mean']:.4g}` m")
        md.append(
            f"- 中心坐标范围 x∈[{part['x_min']:.6g},{part['x_max']:.6g}]，"
            f"y∈[{part['y_min']:.6g},{part['y_max']:.6g}]，"
            f"z∈[{part['z_min']:.6g},{part['z_max']:.6g}]"
        )
        md.append(
            f"- 计及半径后表面 y≈[{part['y_surface_min']:.6g},{part['y_surface_max']:.6g}] "
            f"（接近 ±Rd）"
        )
        md.append(
            f"- 相对旧截平冠 `ypl`：条带内 y>ypl 的颗粒 `{part['n_y_above_old_ypl']}`，"
            f"y<-ypl `{part['n_y_below_old_ypl']}`"
        )
        md.append(
            f"- 圆心投影落在圆盘外的中心数 `{part['n_outside_disk_center']}`"
        )
        md.append("")
        md.append("**结论**：")
        md.append(
            "- 原 strip_05 的 DEM 堆积目标已是「圆盘∩竖条」，不是截平试样的完整填充；"
            "冠部附近已有颗粒，**不能**把截平连续体当成颗粒域的上界。"
        )
        md.append(
            "- 恢复完整圆盘连续体后，DEM 几何与现有堆积目标一致；"
            "**原则上可继续共用同一套 ParticleElement 坐标与 bond 网络**（B0–B3 边界对照的前提）。"
        )
        md.append(
            "- 仍建议在网格阶段做一次冠部孔隙/越界检查（中心是否穿出新 DEM 面、极点附近是否空洞）；"
            "若需补颗粒，必须一次性生成「完整圆条带」母版颗粒，再复制到所有 Bi，禁止各算例分别布球。"
        )
        md.append(
            "- 本轮**不**重布球、不改 ParticleElement、不写 inp。"
        )
    md.append("")
    md.append("## 5. B0–B3 唯一允许变化的几何项")
    md.append("")
    md.append("| 项 | 是否可变 |")
    md.append("|---|---|")
    md.append("| 试样外圆 / 厚度 / xin 分区 | 否（四算例同一套） |")
    md.append("| DEM 颗粒坐标与 bond | 否（后续共用一套） |")
    md.append("| 加载板半宽 pw、接触轮廓 | 是（B0/B1/B3） |")
    md.append("| 是否插入 cushion 实体 | 是（仅 B2） |")
    md.append("| 材料 / 接触 / 步长 | 本轮不涉及 |")
    md.append("")
    md.append("## 6. 未做")
    md.append("")
    md.append("- 未生成 inp，未求解")
    md.append("- 未覆盖 `geo/brazil_vstrip.geo` 与正式结果")
    md.append("- B2 垫层材料参数未写入（仅几何厚度暂定 0.5 mm）")
    md.append("- 旧目录中截平试样 geo / 错误朝向曲面 geo 视为作废，以本报告文件名为准")
    md.append("")

    report = OUT / "REPORT_geo_check.md"
    report.write_text("\n".join(md), encoding="utf-8")
    print("wrote", report)
    for c in cases:
        print(c["id"], c["path"])


if __name__ == "__main__":
    main()
