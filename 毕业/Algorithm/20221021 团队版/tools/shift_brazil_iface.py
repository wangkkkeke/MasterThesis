# 不改网格拓扑，只把 DEM/FEM 界面从 x=±b0 挪到 x=±b1（b0=9.56 mm）。
#
# 为什么要挪界面而不是挪球：新版(10-02) 规则点阵由求解器按「整球入域」自选排布，
# 人调不动球位（band 9.56/9.75/9.76 的外包络分别是 8.25/9.00/9.00，都够不着界面）。
# 反过来让界面去贴球的外包络即可：band 收到略大于 9.00，界面就落在 ±9.00 上（相切）。
#
# 做法：只对圆盘节点做分段线性的 x 压缩/拉伸；外形仍是圆盘，压板节点不动。
#   |x| <= b0 :  x' = x * b1/b0
#   |x| >  b0 :  x' = ±( b1 + (|x|-b0) * (R-b1)/(R-b0) )
# 两段在 |x|=b0 连续，在 |x|=R 仍为 R。映射单调，四面体不会退化。
#
# 用法: python tools/shift_brazil_iface.py <b1_mm> [b1_mm ...]
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXE_DIR = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
SRC = EXE_DIR / "brazil_symbiotic.inp"
B0 = 9.56e-3
RD = 25.5e-3
DISC_SETS = ("fem_left", "fem_right", "dem_strip")


def load():
    L = SRC.read_text(encoding="utf-8").split("\n")
    i0 = next(k for k, s in enumerate(L) if s.startswith("*NODE"))
    i1 = next(k for k in range(i0 + 1, len(L)) if L[k].startswith("*"))
    nodes = L[i0 + 1:i1]
    nid2k = {int(s.split(",")[0].strip()): k for k, s in enumerate(nodes)}

    def nset(name):
        a = next(k for k, s in enumerate(L) if s.startswith(f"*NSET,NSET={name}"))
        ids, k = [], a + 1
        while k < len(L) and not L[k].startswith("*"):
            ids += [int(t) for t in L[k].replace(",", " ").split()]
            k += 1
        return set(ids)

    disc = set().union(*(nset(n) for n in DISC_SETS))
    return L, i0, i1, nodes, nid2k, disc


def build(b1):
    L, i0, i1, nodes, nid2k, disc = load()
    out = list(nodes)
    for nid in disc:
        k = nid2k[nid]
        p = out[k].split(",")
        x = float(p[1])
        ax = abs(x)
        if ax <= B0:
            nx = x * (b1 / B0)
        else:
            nx = np.sign(x) * (b1 + (ax - B0) * (RD - b1) / (RD - B0))
        p[1] = f"{nx:.10g}"
        out[k] = ", ".join(p)
    tag = f"{b1*1e3:g}".replace(".", "p")
    stem = f"brazil_if{tag}"
    txt = "\n".join(L[:i0 + 1] + out + L[i1:]).replace("*step 1000000", "*step 1")
    dst = EXE_DIR / f"{stem}.inp"
    dst.write_text(txt, encoding="utf-8", newline="\n")
    return stem, dst


def read_vtk_pts(p):
    L = open(p, encoding="utf-8", errors="ignore").read().split("\n")
    i0 = next(k for k, s in enumerate(L) if s.startswith("POINTS"))
    n = int(L[i0].split()[1])
    return np.array([[float(v) for v in L[i0 + 1 + j].split()] for j in range(n)])


def run(stem):
    out = EXE_DIR / f"out-{stem}"
    if out.exists():
        import shutil
        shutil.rmtree(out)
    lp = EXE_DIR / f"run_{stem}.log"
    with lp.open("w", encoding="utf-8", errors="ignore") as fh:
        subprocess.run([str(EXE_DIR / "FemDem.exe")], cwd=str(EXE_DIR),
                       input=f"{stem}.inp\n", text=True,
                       stdout=fh, stderr=subprocess.DEVNULL, timeout=900)
    return lp.read_text(encoding="utf-8", errors="ignore")


def main():
    b1s = [float(a) * 1e-3 for a in sys.argv[1:]] or [9.02e-3, 9.05e-3, 9.10e-3, 9.20e-3]
    print(f"{'band':>6} {'N':>6} {'p-p键':>7} {'面粘结':>6} {'列':>3} {'行':>3} "
          f"{'x包络':>7} {'距FEM':>7} {'y包络':>7} {'距压板':>7}")
    for b1 in b1s:
        stem, dst = build(b1)
        log = run(stem)
        m = re.search(r"颗粒总数 (\d+), 颗粒粘结 (\d+), FEM面粘结 (\d+)", log)
        if not m:
            print(f"{b1*1e3:6.2f}  解析失败")
            continue
        n, nb, nf = (int(m.group(i)) for i in (1, 2, 3))
        P = read_vtk_pts(EXE_DIR / f"out-{stem}" / f"{stem}-dem-particles-1.vtk")
        r = 0.75
        ex = np.abs(P[:, 0]).max() * 1e3 + r
        ey = np.abs(P[:, 1]).max() * 1e3 + r
        ncol = len(np.unique(np.round(P[:, 0] * 1e3, 3)))
        nrow = len(np.unique(np.round(P[:, 1] * 1e3, 3)))
        print(f"{b1*1e3:6.2f} {n:6d} {nb:7d} {nf:6d} {ncol:3d} {nrow:3d} "
              f"{ex:7.3f} {b1*1e3-ex:7.3f} {ey:7.3f} {24.75-ey:7.3f}", flush=True)


if __name__ == "__main__":
    main()
