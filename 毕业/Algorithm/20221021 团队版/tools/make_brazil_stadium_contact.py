# -*- coding: utf-8 -*-
"""长圆短程接触验收。不覆盖 brazil_stadium.inp，不改 kn、强度、速度、计算类型。

上下截去 0.75 mm 圆弧帽，平直面 y=±24.75 mm，半宽约 6.139 mm。
颗粒坐标沿用已有长圆。步数 400000，约 0.02 mm 压入。
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

import make_brazil_stadium as stad

ROOT = stad.ROOT
MESH = ROOT / "geo" / "brazil_stadium_contact_mesh.inp"
SRC = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_stadium.inp"
DST = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_stadium_contact.inp"
YPL = 0.02475
XC = float(np.sqrt(stad.RD**2 - YPL**2))
STEP = 400000


def particles_from_stadium():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    i = next(k for k, L in enumerate(lines) if L.startswith("*ParticleElement")) + 1
    body = []
    while i < len(lines) and not lines[i].startswith("*"):
        if lines[i].strip():
            body.append(lines[i])
        i += 1
    if len(body) != 1411:
        raise SystemExit(f"长圆颗粒数是 {len(body)}，不是 1411")
    return body


def mesh_ok():
    text = MESH.read_text(encoding="utf-8").splitlines()
    i = next(k for k, L in enumerate(text) if L.startswith("*NODE")) + 1
    xy = {}
    while i < len(text) and not text[i].startswith("*"):
        if text[i].strip():
            a = text[i].split(",")
            xy[int(a[0])] = (float(a[1]), float(a[2]))
        i += 1

    def nset(name):
        k = next(i for i, L in enumerate(text) if L.startswith(f"*NSET,NSET={name}")) + 1
        ids = []
        while k < len(text) and not text[k].startswith("*"):
            if text[k].strip():
                ids.extend(int(p) for p in text[k].split(",") if p.strip())
            k += 1
        return ids

    pts = [xy[i] for i in nset("fem_disc")]
    ymax = max(p[1] for p in pts)
    ymin = min(p[1] for p in pts)
    flat = [p for p in pts if abs(abs(p[1]) - YPL) <= 1e-8]
    xs = [abs(p[0]) for p in flat]
    top = [xy[i] for i in nset("plate_top")]
    bot = [xy[i] for i in nset("plate_bot")]
    shared = set(nset("fem_disc")) & (set(nset("plate_top")) | set(nset("plate_bot")))
    print(
        f"  fem y[{ymin*1e3:.4f},{ymax*1e3:.4f}] mm  平直节点 {len(flat)}"
        f"  |x|max {max(xs)*1e3:.4f} mm  目标半宽 {XC*1e3:.4f} mm"
    )
    print(f"  顶板 ymin {min(p[1] for p in top)*1e3:.4f} mm  底板 ymax {max(p[1] for p in bot)*1e3:.4f} mm")
    print(f"  与压板共用节点 {len(shared)}")
    if abs(ymax - YPL) > 1e-8 or abs(ymin + YPL) > 1e-8:
        raise SystemExit("试样没有切在 y=±24.75 mm")
    if abs(max(xs) - XC) > 2e-4 or len(flat) < 8 or shared:
        raise SystemExit("平直面宽度或节点共用不合格")
    if abs(min(p[1] for p in top) - YPL) > 1e-8 or abs(max(p[1] for p in bot) + YPL) > 1e-8:
        raise SystemExit("压板没有贴在平直面")


def write(body):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    stad.drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    stad.drop_block(lines, "*ELSET,ELSET=dem_strip")
    stad.drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()
    kw = stad.rename_disc_material(stad.keywords_from_arc())
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    kw[j + 2:j + 2] = ["*ParticleElement"] + body
    for k, L in enumerate(kw):
        if L.startswith("*step"):
            kw[k] = f"*step {STEP}"
        if L.startswith("*CalulationType") and k + 1 < len(kw):
            kw[k + 1] = "1"
        if L.startswith("*DectionContactForce") and k + 1 < len(kw):
            kw[k + 1] = "1"
    kdet = next(k for k, L in enumerate(kw) if L.startswith("*DectionContactForce"))
    kw[kdet + 2:kdet + 2] = [
        "*ContactDetectionAlgorithm",
        "24",
        "*MaxCellNum",
        "0,20000,-2,-3,-4,-5,-6,",
        "*MaxContactNumber1Elem",
        "0,300,-2,-3,-4,-5,-6,",
    ]
    kmon = next(k for k, L in enumerate(kw) if L.startswith("*MonitorNode=plate_top"))
    kw[kmon + 2:kmon + 2] = [
        "*MonitorNode=plate_bot",
        "1,-1,-2,-3,-4,-5,-6,-7,",
    ]
    joined = "\n".join(kw)
    if "*CalulationType\n1\n" not in joined or "\n2,-0.05," not in joined:
        raise SystemExit("速度或计算类型变了")
    if "5e+07" not in joined or "*step 400000" not in joined:
        raise SystemExit("刚度或步数没有按接触验收设置")
    if joined.count("*MonitorNode=plate_bot") != 1:
        raise SystemExit("没有底板监测")
    head = (
        f"// 长圆短程接触验收 n={len(body)} 步数 {STEP}\n"
        "// 截去 0.75 mm 圆弧帽。平直面 y=±24.75 mm，半宽 6.139 mm，全宽 12.28 mm，平直面间距 49.5 mm\n"
        "// 这是有限宽度加载几何，不等同于未截平圆盘。长圆、kn、强度、v=2.2、顶板 -0.05 m/s 不变。本机用计算类型 1\n"
        "// 接触检测用 DectionContactForce 1 与 ContactDetectionAlgorithm 24。值为 2 时平直面不建接触对\n"
        "// 验收接触：压入后顶板反力离开 1e-13 N，并与底板反力平衡。不断裂模式\n"
    )
    text = head + "\n".join(lines) + "\n\n" + joined
    if not text.endswith("\n"):
        text += "\n"
    DST.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {DST}")


def main():
    if not MESH.is_file():
        raise SystemExit(f"缺少网格 {MESH}")
    mesh_ok()
    body = particles_from_stadium()
    ys = [abs(float(L.split(",")[1])) for L in body]
    print(f"  颗粒最上球心 {max(ys)*1e3:.3f} mm  距平直面 {(YPL-max(ys)-stad.R)*1e3:.3f} mm")
    write(body)


if __name__ == "__main__":
    main()
