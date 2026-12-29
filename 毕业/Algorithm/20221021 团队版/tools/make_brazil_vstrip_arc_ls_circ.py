# -*- coding: utf-8 -*-
"""arc DEM 顶底贴圆形试样圆弧（圆盘 ∩ |x|<=xin）。

与 lsgeo（中段贴板平直+肩弧）不同：本版去掉 y=±ypl 平直约束，
球心域为 hypot<=Rd-r 且 |x|<=xin-r，顶底呈中高、侧低到界面的试样圆弧。

压头同步外移：原板面 y=±ypl，现移到 y=±Rd，与试样极点贴合，避免圆顶侵入。

默认粒径 r=0.5 mm。不覆盖 lsgeo / ls_r075 旧卡。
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
Y_PLATE = 0.02475  # 旧板面（mesh 原始）
# 圆顶 DEM 后压头接触面改到试样极点
Y_PLATE_NEW = RD
DY_PLATE = Y_PLATE_NEW - Y_PLATE  # +0.75 mm
PHI = 0.62
SEED = 20261022

VERSIONS = {
    "r050": {"R": 0.0005, "tag": "lscirc_r050", "note": "r=0.5 mm，DEM 顶底=试样圆；压头贴 Rd"},
    "r075": {"R": 0.00075, "tag": "lscirc_r075", "note": "r=0.75 mm，DEM 顶底=试样圆；压头贴 Rd"},
}


def disk_strip_volume(x_lock, rad_lim, zlo, zhi, n=3_000_000, seed=0):
    """球心域体积：|x|<=x_lock ∩ 圆 rad_lim × 厚度。"""
    rng = np.random.default_rng(seed)
    x = rng.uniform(-x_lock, x_lock, n)
    y = rng.uniform(-rad_lim, rad_lim, n)
    frac = float(np.mean((x * x + y * y) <= rad_lim * rad_lim))
    return frac * (2.0 * x_lock) * (2.0 * rad_lim) * (zhi - zlo)


def drop_block(lines, prefix):
    idxs = [k for k, L in enumerate(lines) if L.startswith(prefix)]
    for i in reversed(idxs):
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        del lines[i:j]


def _read_nset(lines, name: str) -> set[int]:
    ids: set[int] = set()
    key = f"NSET={name}"
    for k, L in enumerate(lines):
        if L.startswith("*NSET") and key in L.replace(" ", ""):
            j = k + 1
            while j < len(lines) and not lines[j].startswith("*"):
                for t in lines[j].replace(",", " ").split():
                    if t.strip():
                        ids.add(int(t))
                j += 1
            break
    return ids


def shift_plate_nodes(lines: list[str], dy: float) -> list[str]:
    """上下压头整体沿 y 外移 dy，使接触面从 ±ypl 到 ±(ypl+dy)=±Rd。"""
    top = _read_nset(lines, "plate_top")
    bot = _read_nset(lines, "plate_bot")
    if not top or not bot:
        raise SystemExit("mesh 缺少 plate_top/plate_bot NSET")
    out = list(lines)
    i = 0
    while i < len(out):
        if out[i].startswith("*NODE"):
            i += 1
            while i < len(out) and not out[i].startswith("*"):
                parts = [p.strip() for p in out[i].split(",")]
                if len(parts) >= 4 and parts[0]:
                    nid = int(parts[0])
                    y = float(parts[2])
                    if nid in top:
                        parts[2] = f"{y + dy:.12g}"
                        out[i] = ", ".join(parts)
                    elif nid in bot:
                        parts[2] = f"{y - dy:.12g}"
                        out[i] = ", ".join(parts)
                i += 1
            continue
        i += 1
    return out


def keywords_from_edge():
    lines = KW.read_text(encoding="utf-8").split("\n")
    i = next(k for k, L in enumerate(lines) if L.startswith("*Material="))
    lines = lines[i:]
    drop_block(lines, "*ParticleElement")
    return lines


def apply_contact_and_type(kw, calulation_type: int, step: int, dx: float):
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
        if L.startswith("*MaterialParticle"):
            # 3,2500,2.2,-3,dx,kn,...
            parts = kw[k + 1].split(",")
            parts[4] = f"{dx:g}"
            kw[k + 1] = ",".join(parts)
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
    rad_lim = RD - r
    # 不再用压板平直限制：y_lock = rad_lim，顶底由圆约束
    y_lock = rad_lim
    zlo, zhi = r, T - r
    vdom = disk_strip_volume(x_lock, rad_lim, zlo, zhi)
    vs = (4.0 / 3.0) * math.pi * r**3
    n = int(round(PHI * vdom / vs))
    xyz = PACK_DIR / f"pack_arc_lscirc_{tag}.xyz"
    js = PACK_DIR / f"pack_arc_lscirc_{tag}.json"
    if xyz.is_file() and js.is_file():
        pos = np.loadtxt(xyz)
        rep = json.loads(js.read_text(encoding="utf-8"))
        print(f"  [cache] {tag}: N={len(pos)} phi={rep['phi_domain']:.4f}")
        return pos, float(rep["r_m"]), rep

    print(
        f"  生成 {tag}: N={n}  X_LOCK={x_lock*1e3:.3f} rad_lim={rad_lim*1e3:.3f} mm  "
        f"(无贴板平直，顶底=试样圆)",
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
        disk_strip_rim=True,
    )
    r_ach = info[0]
    rep = report_strip(pos, r_ach, x_lock, y_lock, rad_lim, zlo, zhi, npairs_tol=1.02)
    rep["phi_domain"] = float(len(pos) * (4.0 / 3.0) * math.pi * r_ach**3 / vdom)
    rep["Vdom_m3"] = float(vdom)
    rep["r_target_m"] = r
    rep["r_achieved_m"] = r_ach
    rep["y_surface_max_mm"] = float((np.abs(pos[:, 1]) + r_ach).max() * 1e3)
    np.savetxt(xyz, pos, fmt="%.9e")
    js.write_text(json.dumps(rep, indent=1, ensure_ascii=False), encoding="utf-8")
    return pos, r_ach, rep


def write_inp(pos, r, tag, note, rep, path: Path, *, calulation_type: int, step: int, head_extra: str):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    lines = shift_plate_nodes(lines, DY_PLATE)
    drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(lines, "*ELSET,ELSET=dem_strip")
    drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()
    # 校验板面（仅扫 *NODE 段）
    top = _read_nset(lines, "plate_top")
    bot = _read_nset(lines, "plate_bot")
    ys_top, ys_bot = [], []
    i = 0
    while i < len(lines):
        if lines[i].startswith("*NODE"):
            i += 1
            while i < len(lines) and not lines[i].startswith("*"):
                parts = [p.strip() for p in lines[i].split(",")]
                if len(parts) >= 4 and parts[0]:
                    nid = int(parts[0])
                    if nid in top:
                        ys_top.append(float(parts[2]))
                    elif nid in bot:
                        ys_bot.append(float(parts[2]))
                i += 1
            continue
        i += 1
    if not ys_top or abs(min(ys_top) - Y_PLATE_NEW) > 1e-9:
        raise SystemExit(f"plate_top 底面应为 {Y_PLATE_NEW}, got {min(ys_top) if ys_top else None}")
    if not ys_bot or abs(max(ys_bot) + Y_PLATE_NEW) > 1e-9:
        raise SystemExit(f"plate_bot 顶面应为 {-Y_PLATE_NEW}, got {max(ys_bot) if ys_bot else None}")
    kw = keywords_from_edge()
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = [ln if ln.endswith(",") else ln + "," for ln in particle_lines(pos, r)]
    kw[j + 2 : j + 2] = ["*ParticleElement"] + body
    dx = max(0.001, 2.0 * r)
    kw = apply_contact_and_type(kw, calulation_type, step, dx=dx)
    joined = "\n".join(kw)
    if f"*CalulationType\n{calulation_type}\n" not in joined:
        raise SystemExit("计算类型写入失败")
    if "*DectionContactForce\n1\n" not in joined or "*ContactDetectionAlgorithm\n24\n" not in joined:
        raise SystemExit("接触卡未写成 1+24")
    ytop = math.sqrt(RD * RD - XIN * XIN)
    head = (
        f"// arc LS 圆盘条带 {tag} n={rep['N']} phi_domain={rep['phi_domain']:.4f} 步数 {step}\n"
        f"// DEM = 圆盘(Rd={RD*1e3:.2f}mm) ∩ |x|<=xin={XIN*1e3:.2f}mm；顶底试样圆弧（中高，侧至 ytop={ytop*1e3:.2f}mm）\n"
        f"// 压头外移 dy={DY_PLATE*1e3:.2f}mm：接触面 y=±{Y_PLATE_NEW*1e3:.2f}mm（原 ypl={Y_PLATE*1e3:.2f}mm）。{note}\n"
        f"// 材料 kn=5e7 v=2.2；接触 1+24；计算类型 {calulation_type}\n"
        f"{head_extra}"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    path.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {path}  plate_face=±{Y_PLATE_NEW*1e3:.2f} mm")


def save_section(pos, r, tag):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.8))
    rd, xin = RD * 1e3, XIN * 1e3
    y_old, y_new = Y_PLATE * 1e3, Y_PLATE_NEW * 1e3
    ytop = float(np.sqrt(RD**2 - XIN**2)) * 1e3
    phi = np.linspace(-np.arcsin(XIN / RD), np.arcsin(XIN / RD), 120)

    ax = axes[0]
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(rd * np.cos(th), rd * np.sin(th), color="#1f4e79", lw=1.0, ls=":")
    ax.axhline(y_old, color="#9dc3e6", lw=0.8, ls=":", label="old ypl")
    ax.axhline(-y_old, color="#9dc3e6", lw=0.8, ls=":")
    ax.axhline(y_new, color="#5b9bd5", lw=1.1, ls="--", label="plate @ Rd")
    ax.axhline(-y_new, color="#5b9bd5", lw=1.1, ls="--")
    ax.plot([xin, xin], [-ytop, ytop], color="#c45911", lw=1.3)
    ax.plot([-xin, -xin], [-ytop, ytop], color="#c45911", lw=1.3)
    ax.plot(rd * np.sin(phi), rd * np.cos(phi), color="#c45911", lw=1.3)
    ax.plot(rd * np.sin(phi), -rd * np.cos(phi), color="#c45911", lw=1.3)
    ax.scatter(pos[:, 0] * 1e3, pos[:, 1] * 1e3, s=2, c="#833c0c", linewidths=0)
    ax.set_aspect("equal")
    ax.legend(fontsize=8, loc="lower right")
    ax.set_title(f"lscirc {tag}: plate moved to Rd")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")

    ax = axes[1]
    ax.plot(rd * np.sin(phi), rd * np.cos(phi), color="#c45911", lw=1.5, label="specimen arc")
    ax.axhline(y_old, color="#9dc3e6", lw=0.9, ls=":", label="old ypl")
    ax.axhline(y_new, color="#5b9bd5", lw=1.2, ls="--", label="new plate")
    m = pos[:, 1] > 0.02
    ax.scatter(pos[m, 0] * 1e3, pos[m, 1] * 1e3, s=3, c="#833c0c", linewidths=0)
    xs = np.linspace(-XIN, XIN, 80)
    ys = []
    for x in xs:
        mm = np.abs(pos[:, 0] - x) < 0.0004
        ys.append((pos[mm, 1].max() + r) * 1e3 if mm.any() else np.nan)
    ax.plot(xs * 1e3, ys, "k-", lw=1.1, label="DEM envelope")
    ax.set_xlim(-11, 11)
    ax.set_ylim(22.5, 26.5)
    ax.set_aspect("equal")
    ax.legend(fontsize=8, loc="lower center")
    ax.set_title("zoom: no intrusion (plate @ Rd)")
    ax.set_xlabel("x (mm)")
    fig.tight_layout()
    out = ROOT / "geo" / f"brazil_vstrip_arc_{tag}_section.png"
    fig.savefig(out, dpi=140)
    print(f"written {out}")
    print(
        f"  y_surf max={(np.abs(pos[:,1])+r).max()*1e3:.3f} mm  "
        f"Rd={rd:.2f}  plate={y_new:.2f} (was {y_old:.2f})"
    )


def build_one(key: str, seed: int):
    meta = VERSIONS[key]
    r, tag, note = meta["R"], meta["tag"], meta["note"]
    print(f"\n==== {key} ====", flush=True)
    pos, r_ach, rep = get_packing(tag, r, seed)
    print(
        f"  n={rep['N']} phi={rep['phi_domain']:.4f} y_surf={rep.get('y_surface_max_mm', float('nan')):.4f}",
        flush=True,
    )
    write_inp(
        pos, r_ach, tag, note, rep,
        OUT_DIR / f"brazil_vstrip_arc_{tag}.inp",
        calulation_type=1, step=6000000,
        head_extra="// 本机：压头已贴 Rd；算到破裂（6e6）\n",
    )
    write_inp(
        pos, r_ach, tag, note, rep,
        OUT_V100 / f"brazil_vstrip_arc_{tag}.inp",
        calulation_type=11, step=6000000,
        head_extra="// V100：压头已贴 Rd；算到破裂（6e6）\n",
    )
    save_section(pos, r_ach, tag)


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else SEED
    keys = sys.argv[2:] if len(sys.argv) > 2 else ["r050"]
    for key in keys:
        if key not in VERSIONS:
            raise SystemExit(f"未知版本 {key}，可选 {list(VERSIONS)}")
        build_one(key, seed)


if __name__ == "__main__":
    main()
