# -*- coding: utf-8 -*-
"""颗粒带界面 3.75 mm，FEM 在压板下留出台阶。不覆盖 brazil_vstrip.inp / brazil_vstrip_arc.inp。"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_brazil_vstrip as base

base.XIN = 0.00375
base.X_LOCK = base.XIN - base.R
base.MESH = base.ROOT / "geo" / "brazil_vstrip_ledge_mesh.inp"
base.DST = base.ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_vstrip_ledge.inp"

_write = base.write_inp


def write_inp(P):
    _write(P)
    text = base.DST.read_text(encoding="utf-8")
    old = (
        f"// 巴西劈裂竖直颗粒带 xin=9.75mm 冠部切在压板面 n={len(P)}\n"
        "// 材料同 brazil_i_edge：kn=kt=5e7 v=2.2 sig_t=5e6 zeta=0.8；顶板 -0.05 m/s\n"
    )
    new = (
        f"// 巴西劈裂收窄颗粒带 xin=3.75mm FEM台阶切在压板面 n={len(P)}\n"
        "// 材料同 brazil_i_edge：kn=kt=5e7 v=2.2 sig_t=5e6 zeta=0.8；顶板 -0.05 m/s\n"
    )
    if old not in text:
        raise SystemExit("header not found")
    base.DST.write_text(text.replace(old, new, 1), encoding="utf-8", newline="\n")


base.write_inp = write_inp


if __name__ == "__main__":
    base.main()
    import numpy as np

    # 界面间隙用生成时的同一判据再印一行：表面到 x=±3.75 mm
    # main 已经写完文件；从锁定列的几何再报一次捕捉距离需要坐标。
    # report() 已打印进入压板和越过界面。这里补界面间隙。
    text = base.DST.read_text(encoding="utf-8").splitlines()
    i = next(k for k, L in enumerate(text) if L.startswith("*ParticleElement"))
    xs = []
    k = i + 1
    while k < len(text) and not text[k].startswith("*"):
        if text[k].strip():
            xs.append(abs(float(text[k].split(",")[0])))
        k += 1
    xs = np.array(xs)
    gap = base.XIN - (xs + base.R)
    near = gap <= base.CAPTURE + 1e-12
    print(
        "界面 75um 内 {0}  最小间隙 {1:.3f} um".format(int(near.sum()), gap.min() * 1e6)
    )
