# 巴西劈裂「界面迁就排布」半宽扫描。
#
# 思路：新版(10-02) *MaterialSph + *excavate 的规则点阵由求解器按「整球入域」自选，
# 人调不动球位。但反过来可以让 FEM 界面去贴球的外包络：
#   实测 band=9.56 -> 11 列, 外包络 8.25 ；band=9.75/9.76 -> 12 列, 外包络 9.00
# 所以把 band 收到略大于 9.00，界面就落在 ±9.00 的球外包络上（相切，净重叠 0），
# 既保留无重叠的规则点阵，又能让侧向 FEM 面粘结成立。
#
# 用法: python tools/sweep_brazil_band.py 9.02 9.05 9.10 9.20
from __future__ import annotations

import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
GEO = ROOT / "geo" / "brazil_symbiotic.geo"
SKELETON = ROOT / "brazil_symbiotic_skeleton.inp"
EXE_DIR = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
PY = sys.executable


def read_vtk_pts(p):
    L = open(p, encoding="utf-8", errors="ignore").read().split("\n")
    i0 = next(k for k, s in enumerate(L) if s.startswith("POINTS"))
    n = int(L[i0].split()[1])
    return np.array([[float(v) for v in L[i0 + 1 + j].split()] for j in range(n)])


def run_one(band_mm):
    tag = f"{band_mm:g}".replace(".", "p")
    geo = GEO.read_text(encoding="utf-8")
    geo2 = re.sub(r"^band = [0-9.]+;", f"band = {band_mm/1000:.5f};", geo, count=1, flags=re.M)
    assert geo2 != geo, "band 行没替换掉"
    gdst = ROOT / "geo" / f"brazil_symbiotic_b{tag}.geo"
    gdst.write_text(geo2, encoding="utf-8", newline="\n")
    msh = ROOT / "geo" / f"brazil_symbiotic_b{tag}.msh"
    gmsh = Path(sys.prefix) / "Scripts" / "gmsh.bat"
    subprocess.run([str(gmsh), str(gdst), "-3", "-o", str(msh), "-format", "msh2"],
                   check=True, capture_output=True)
    inp = ROOT / f"brazil_symbiotic_b{tag}.inp"
    subprocess.run([PY, str(ROOT / "tools" / "msh2_to_femdem_inp.py"), str(msh),
                    "--skeleton", str(SKELETON), "-o", str(inp)],
                   check=True, capture_output=True)

    txt = inp.read_text(encoding="utf-8")
    txt = txt.replace("*step 100000", "*step 1")
    dst = EXE_DIR / f"brazil_b{tag}.inp"
    dst.write_text(txt, encoding="utf-8", newline="\n")

    out = EXE_DIR / f"out-brazil_b{tag}"
    if out.exists():
        shutil.rmtree(out)
    subprocess.run([str(EXE_DIR / "FemDem.exe")], cwd=str(EXE_DIR),
                   input=f"brazil_b{tag}.inp\n", text=True, capture_output=True, timeout=600)

    stem = f"brazil_b{tag}"
    log = EXE_DIR / f"run_brazil_b{tag}.log"
    vtkp = out / f"{stem}-dem-particles-1.vtk"
    if not vtkp.exists():
        return dict(band=band_mm, err="no particle vtk")
    P = read_vtk_pts(vtkp)
    r = 0.75
    ex = np.abs(P[:, 0]).max() * 1e3 + r
    ey = np.abs(P[:, 1]).max() * 1e3 + r
    ncol = len(np.unique(np.round(P[:, 0] * 1e3, 3)))
    nrow = len(np.unique(np.round(P[:, 1] * 1e3, 3)))
    txt2 = (EXE_DIR / f"run_brazil_b{tag}.log").read_text(encoding="utf-8", errors="ignore") \
        if log.exists() else ""
    m = re.search(r"颗粒总数 (\d+), 颗粒粘结 (\d+), FEM面粘结 (\d+)", txt2)
    n, nb, nf = (int(m.group(i)) for i in (1, 2, 3)) if m else (-1, -1, -1)
    return dict(band=band_mm, n=n, nbond=nb, nface=nf, ncol=ncol, nrow=nrow,
                ex=ex, ey=ey, gapx=band_mm - ex, gapy=24.75 - ey)


def main():
    bands = [float(a) for a in sys.argv[1:]] or [9.02, 9.05, 9.10, 9.20]
    print(f"{'band':>6} {'N':>6} {'p-p键':>7} {'面粘结':>6} {'列':>3} {'行':>3} "
          f"{'x包络':>7} {'距FEM':>7} {'y包络':>7} {'距压板':>7}")
    for b in bands:
        d = run_one(b)
        if "err" in d:
            print(f"{b:6.2f}  {d['err']}")
            continue
        print(f"{d['band']:6.2f} {d['n']:6d} {d['nbond']:7d} {d['nface']:6d} "
              f"{d['ncol']:3d} {d['nrow']:3d} {d['ex']:7.3f} {d['gapx']:7.3f} "
              f"{d['ey']:7.3f} {d['gapy']:7.3f}")


if __name__ == "__main__":
    main()
