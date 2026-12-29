# -*- coding: utf-8 -*-
"""arc 外置 LS，按 brazil_vstrip.geo 恢复顶底圆弧肩。

dem_strip 轮廓：
  - 左右界面 x=±xin，高度只到 ±ytop（ytop=sqrt(Rd^2-xin^2)≈23.56 mm）
  - 中段 |x|<=xc 贴压板平直 y=±ypl
  - 肩部 xc→xin 沿圆盘圆弧 Rd 过渡

布球：generate_strip(..., arc_rim=True) 在圆弧肩预布球再 LS。
不覆盖 brazil_vstrip_arc.inp / brazil_vstrip_arc_ls_*.inp。
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PACK_DIR = ROOT / "布球"
sys.path.insert(0, str(PACK_DIR))
from gen_irregular_packing import (  # noqa: E402
    generate_strip,
    particle_lines,
    report_strip,
)

MESH = ROOT / "geo" / "brazil_vstrip_mesh.inp"
KW = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_i_edge.inp"
OUT_DIR = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
OUT_V100 = ROOT / "团队版-2026-10-13"

RD = 0.0255
T = 0.026
XIN = 0.00975
Y_PLATE = 0.02475
PHI = 0.62
SEED = 20261022

VERSIONS = {
    "r075": {"R": 0.00075, "tag": "lsgeo_r075", "note": "r=0.75 mm，geo 圆弧肩+LS"},
    "d50": {
        "R": 0.0007621092733,
        "tag": "lsgeo_d50",
        "note": "r=0.7621092733 mm，geo 圆弧肩+LS",
    },
    # 肩高约 1.19 mm，d=1.0 mm 可进肩；材料仍沿用 edge（仅布球半径变）
    "r050": {"R": 0.0005, "tag": "lsgeo_r050", "note": "r=0.5 mm（d=1.0），填圆弧肩"},
}


def strip_circle_volume(x_lock, y_lock, rad_lim, zlo, zhi, n=2_000_000, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.uniform(-x_lock, x_lock, n)
    y = rng.uniform(-y_lock, y_lock, n)
    frac = float(np.mean(x * x + y * y <= rad_lim * rad_lim))
    return frac * (2.0 * x_lock) * (2.0 * y_lock) * (zhi - zlo)


def drop_block(lines, prefix):
    idxs = [k for k, L in enumerate(lines) if L.startswith(prefix)]
    for i in reversed(idxs):
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        del lines[i:j]


def keywords_from_edge():
    lines = KW.read_text(encoding="utf-8").split("\n")
    i = next(k for k, L in enumerate(lines) if L.startswith("*Material="))
    lines = lines[i:]
    drop_block(lines, "*ParticleElement")
    return lines


def apply_contact_and_type(kw, calulation_type: int, step: int):
    for k, L in enumerate(kw):
        if L.startswith("*CalulationType"):
            kw[k + 1] = str(calulation_type)
        if L.startswith("*step"):
            kw[k] = f"*step {step}"
        if L.startswith("*OutResultFileFrequency") or L.startswith(
            "*OutContinuumStresFileFrequency"
        ):
            kw[k + 1] = "50000"
        if L.startswith("*FixBoundary=plate_top") and kw[k + 1].startswith("2,"):
            kw[k + 1] = "2,-0.05,-1,-2,-3,-4,-5,"
        if L.startswith("*DectionContactForce"):
            kw[k + 1] = "1"
    if any(L.startswith("*ContactDetectionAlgorithm") for L in kw):
        i = next(k for k, L in enumerate(kw) if L.startswith("*ContactDetectionAlgorithm"))
        kw[i + 1] = "24"
    else:
        i = next(k for k, L in enumerate(kw) if L.startswith("*DectionContactForce"))
        kw[i + 2 : i + 2] = ["*ContactDetectionAlgorithm", "24"]
    kmon = next(k for k, L in enumerate(kw) if L.startswith("*MonitorNode=plate_top"))
    if not any(L.startswith("*MonitorNode=plate_bot") for L in kw):
        kw[kmon + 2 : kmon + 2] = [
            "*MonitorNode=plate_bot",
            "1,-1,-2,-3,-4,-5,-6,-7,",
        ]
    return kw


def get_packing(tag: str, r: float, seed: int):
    x_lock = XIN - r
    y_lock = Y_PLATE - r
    rad_lim = RD - r
    zlo, zhi = r, T - r
    vdom = strip_circle_volume(x_lock, y_lock, rad_lim, zlo, zhi)
    vs = (4.0 / 3.0) * math.pi * r**3
    n = int(round(PHI * vdom / vs))
    xyz = PACK_DIR / f"pack_arc_lsgeo_{tag}.xyz"
    js = PACK_DIR / f"pack_arc_lsgeo_{tag}.json"
    if xyz.is_file() and js.is_file():
        pos = np.loadtxt(xyz)
        rep = json.loads(js.read_text(encoding="utf-8"))
        print(f"  [cache] {tag}: N={len(pos)} phi={rep['phi_domain']:.4f}")
        return pos, float(rep["r_m"]), rep

    print(
        f"  生成 {tag}: N={n}  X_LOCK={x_lock*1e3:.3f} Y_LOCK={y_lock*1e3:.3f} "
        f"rad_lim={rad_lim*1e3:.3f} mm  arc_rim=ON",
        flush=True,
    )
    pos, info = generate_strip(
        n,
        r,
        x_lock,
        y_lock,
        rad_lim,
        zlo,
        zhi,
        seed=seed,
        stages=150,
        r0frac=0.38,
        iters=30,
        verbose=True,
        arc_rim=True,
    )
    r_ach = info[0]
    rep = report_strip(pos, r_ach, x_lock, y_lock, rad_lim, zlo, zhi, npairs_tol=1.02)
    rep["phi_domain"] = float(len(pos) * (4.0 / 3.0) * math.pi * r_ach**3 / vdom)
    rep["Vdom_m3"] = float(vdom)
    rep["r_target_m"] = r
    rep["r_achieved_m"] = r_ach
    np.savetxt(xyz, pos, fmt="%.9e")
    js.write_text(json.dumps(rep, indent=1, ensure_ascii=False), encoding="utf-8")
    return pos, r_ach, rep


def write_inp(pos, r, tag, note, rep, path: Path, *, calulation_type: int, step: int, head_extra: str):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(lines, "*ELSET,ELSET=dem_strip")
    drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()
    kw = keywords_from_edge()
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = [ln if ln.endswith(",") else ln + "," for ln in particle_lines(pos, r)]
    kw[j + 2 : j + 2] = ["*ParticleElement"] + body
    kw = apply_contact_and_type(kw, calulation_type, step)
    joined = "\n".join(kw)
    if f"*CalulationType\n{calulation_type}\n" not in joined:
        raise SystemExit("计算类型写入失败")
    if "*DectionContactForce\n1\n" not in joined or "*ContactDetectionAlgorithm\n24\n" not in joined:
        raise SystemExit("接触卡未写成 1+24")
    ytop = math.sqrt(RD * RD - XIN * XIN)
    xc = math.sqrt(RD * RD - Y_PLATE * Y_PLATE)
    head = (
        f"// arc LS+geo圆弧肩 {tag} n={rep['N']} phi_domain={rep['phi_domain']:.4f} 步数 {step}\n"
        f"// xin=9.75 mm；中段贴板 |x|<=xc={xc*1e3:.2f} mm；肩部圆弧至界面 ytop={ytop*1e3:.2f} mm\n"
        f"// {note}；材料 kn=5e7 v=2.2；接触 1+24；计算类型 {calulation_type}\n"
        f"{head_extra}"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    path.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {path}")


def save_section(pos, tag):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(5.8, 6.2))
    ypl, rd, xin = Y_PLATE * 1e3, RD * 1e3, XIN * 1e3
    xc = float(np.sqrt(RD**2 - Y_PLATE**2)) * 1e3
    ytop = float(np.sqrt(RD**2 - XIN**2)) * 1e3
    # plate
    ax.plot([-xc, xc], [ypl, ypl], color="#1f4e79", lw=1.0)
    ax.plot([-xc, xc], [-ypl, -ypl], color="#1f4e79", lw=1.0)
    # dem_strip outline (geo)
    th_tr = np.linspace(np.arctan2(ypl, xc), np.arctan2(ytop, xin), 60)
    th_br = np.linspace(-np.arctan2(ytop, xin), -np.arctan2(ypl, xc), 60)
    th_bl = np.linspace(np.pi + np.arctan2(ypl, xc), np.pi + np.arctan2(ytop, xin), 60)
    th_tl = np.linspace(np.pi - np.arctan2(ytop, xin), np.pi - np.arctan2(ypl, xc), 60)
    ax.plot(xin * np.ones(2), [ytop, -ytop], color="#c45911", lw=1.2)
    ax.plot(-xin * np.ones(2), [ytop, -ytop], color="#c45911", lw=1.2)
    ax.plot([-xc, xc], [ypl, ypl], color="#c45911", lw=1.2)
    ax.plot([-xc, xc], [-ypl, -ypl], color="#c45911", lw=1.2)
    for th in (th_tr, th_br, th_bl, th_tl):
        ax.plot(rd * np.cos(th), rd * np.sin(th), color="#c45911", lw=1.2)
    ax.scatter(pos[:, 0] * 1e3, pos[:, 1] * 1e3, s=2, c="#833c0c", linewidths=0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(f"arc LS geo {tag} n={len(pos)}")
    fig.tight_layout()
    out = ROOT / "geo" / f"brazil_vstrip_arc_{tag}_section.png"
    fig.savefig(out, dpi=140)
    print(f"written {out}")


def build_one(key: str, seed: int):
    meta = VERSIONS[key]
    r, tag, note = meta["R"], meta["tag"], meta["note"]
    print(f"\n==== {key} ====", flush=True)
    pos, r_ach, rep = get_packing(tag, r, seed)
    print(
        f"  n={rep['N']} phi={rep['phi_domain']:.4f} "
        f"x_surf={rep['x_surface_max_mm']:.4f} y_surf={rep['y_surface_max_mm']:.4f}",
        flush=True,
    )
    write_inp(
        pos, r_ach, tag, note, rep,
        OUT_DIR / f"brazil_vstrip_arc_{tag}.inp",
        calulation_type=1, step=200000,
        head_extra="// 本机短程几何/接触验收\n",
    )
    write_inp(
        pos, r_ach, tag, note, rep,
        OUT_V100 / f"brazil_vstrip_arc_{tag}.inp",
        calulation_type=11, step=6000000,
        head_extra="// V100 完整算例\n",
    )
    save_section(pos, tag)


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else SEED
    keys = sys.argv[2:] if len(sys.argv) > 2 else list(VERSIONS.keys())
    for key in keys:
        if key not in VERSIONS:
            raise SystemExit(f"未知版本 {key}")
        build_one(key, seed)


if __name__ == "__main__":
    main()
