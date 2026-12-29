# -*- coding: utf-8 -*-
"""ledge 外置 LS 不规则单分散密堆积（接布球/gen_irregular_packing）。

几何同 brazil_vstrip_ledge：xin=3.75 mm，压板 y=±24.75 mm。
材料同 brazil_i_edge：kn=kt=5e7、v=2.2、sig_t=5e6、zeta=0.8、顶板 -0.05 m/s。
接触：DectionContactForce 1 + 算法 24。
不覆盖 brazil_vstrip_ledge.inp / irr_* 旧卡。

粒径：
  r075 — r=0.75 mm
  d50  — r=0.7621092733 mm（对齐 d50_final_sigt4p5）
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
    strip_domain_volume,
)

MESH = ROOT / "geo" / "brazil_vstrip_ledge_mesh.inp"
KW = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_i_edge.inp"
OUT_DIR = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
OUT_V100 = ROOT / "团队版-2026-10-13"

RD = 0.0255
T = 0.026
XIN = 0.00375
Y_PLATE = 0.02475
PHI = 0.62
SEED = 20261022

VERSIONS = {
    "r075": {
        "R": 0.00075,
        "tag": "ls_r075",
        "note": "r=0.75 mm，LS 不规则单分散",
    },
    "d50": {
        "R": 0.0007621092733,
        "tag": "ls_d50",
        "note": "r=0.7621092733 mm，LS，对齐 d50 粒径",
    },
}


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
    vdom = strip_domain_volume(x_lock, y_lock, zlo, zhi)
    vs = (4.0 / 3.0) * math.pi * r**3
    n = int(round(PHI * vdom / vs))
    xyz = PACK_DIR / f"pack_ledge_ls_{tag}.xyz"
    js = PACK_DIR / f"pack_ledge_ls_{tag}.json"
    if xyz.is_file() and js.is_file():
        pos = np.loadtxt(xyz)
        rep = json.loads(js.read_text(encoding="utf-8"))
        r_ach = float(rep["r_m"])
        print(
            f"  [cache] {tag}: N={len(pos)} r={r_ach:.9f} phi={rep['phi_domain']:.4f} "
            f"z_bar={rep['coord_mean']:.2f}"
        )
        return pos, r_ach, rep, x_lock, y_lock, rad_lim, zlo, zhi

    print(
        f"  生成 {tag}: N={n} r={r*1e3:.6f} mm  "
        f"X_LOCK={x_lock*1e3:.4f} Y_LOCK={y_lock*1e3:.4f} mm",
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
    )
    r_ach = info[0]
    rep = report_strip(pos, r_ach, x_lock, y_lock, rad_lim, zlo, zhi, npairs_tol=1.02)
    rep["r_target_m"] = r
    rep["r_achieved_m"] = r_ach
    rep["phi_at_target_d"] = float(n * vs / vdom)
    np.savetxt(xyz, pos, fmt="%.9e")
    js.write_text(json.dumps(rep, indent=1, ensure_ascii=False), encoding="utf-8")
    return pos, r_ach, rep, x_lock, y_lock, rad_lim, zlo, zhi


def write_inp(pos, r, tag, note, rep, path: Path, *, calulation_type: int, step: int, head_extra: str):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(lines, "*ELSET,ELSET=dem_strip")
    drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()

    kw = keywords_from_edge()
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = particle_lines(pos, r)
    # particle_lines 无行尾逗号；edge 旧卡有逗号。求解器两者一般都能读，统一加逗号
    body = [ln if ln.endswith(",") else ln + "," for ln in body]
    kw[j + 2 : j + 2] = ["*ParticleElement"] + body
    kw = apply_contact_and_type(kw, calulation_type, step)

    joined = "\n".join(kw)
    if f"*CalulationType\n{calulation_type}\n" not in joined:
        raise SystemExit("计算类型写入失败")
    if "\n2,-0.05," not in joined or "5e+07" not in joined:
        raise SystemExit("速度或 kn 变了")
    if "*DectionContactForce\n1\n" not in joined or "*ContactDetectionAlgorithm\n24\n" not in joined:
        raise SystemExit("接触卡未写成 1+24")

    head = (
        f"// ledge LS 不规则单分散 {tag} n={rep['N']} phi_domain={rep['phi_domain']:.4f} 步数 {step}\n"
        f"// xin=3.75 mm，压板 y=±24.75 mm；{note}\n"
        f"// 布球：布球/gen_irregular_packing.generate_strip（Lubachevsky-Stillinger）\n"
        f"// 材料同 brazil_i_edge（kn=5e7 v=2.2 sig_t=5e6）；接触 1+24；计算类型 {calulation_type}\n"
        f"// coord_mean={rep['coord_mean']:.2f} rattler={rep['coord_rattler_frac']*100:.3f}% "
        f"maxov={rep['overlap_rel_max_pct']:.5f}%\n"
        f"{head_extra}"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    path.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {path}")


def build_one(key: str, seed: int):
    meta = VERSIONS[key]
    r = meta["R"]
    tag = meta["tag"]
    note = meta["note"]
    print(f"\n==== {key} ====", flush=True)
    pos, r_ach, rep, *_ = get_packing(tag, r, seed)
    print(
        f"  n={rep['N']} phi={rep['phi_domain']:.4f} "
        f"x_surf={rep['x_surface_max_mm']:.4f} y_surf={rep['y_surface_max_mm']:.4f} mm",
        flush=True,
    )
    write_inp(
        pos,
        r_ach,
        tag,
        note,
        rep,
        OUT_DIR / f"brazil_vstrip_ledge_{tag}.inp",
        calulation_type=1,
        step=200000,
        head_extra="// 本机短程接触验收\n",
    )
    write_inp(
        pos,
        r_ach,
        tag,
        note,
        rep,
        OUT_V100 / f"brazil_vstrip_ledge_{tag}.inp",
        calulation_type=11,
        step=6000000,
        head_extra="// V100 完整算例\n",
    )


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else SEED
    keys = sys.argv[2:] if len(sys.argv) > 2 else list(VERSIONS.keys())
    if not MESH.is_file():
        raise SystemExit(f"缺少网格 {MESH}")
    if not KW.is_file():
        raise SystemExit(f"缺少关键字源 {KW}")
    for key in keys:
        if key not in VERSIONS:
            raise SystemExit(f"未知版本 {key}，可选 {list(VERSIONS)}")
        build_one(key, seed)


if __name__ == "__main__":
    main()
