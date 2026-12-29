# 显式简单立方点阵：间距 5.6 mm，顶面贴名义自由面 y=0.075。
# 刀具沿用 disc_cutter_roll_dem_cut_vp0025 的刀尖 (x=0.055, y=0.071)，不改刀尖高度。
# 短程检查 5000 步，kn=3.2e7。不改 *TimeStepSize。
from __future__ import annotations

from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "disc_cutter_roll_dem_cut_vp0025.inp"
DST = ROOT / "disc_cutter_roll_dem_geomA_s5k.inp"
CACHE = ROOT / "geo" / "cutter_sc_d56_top075.npy"
D = 0.0056
R = 0.0028
X0, X1 = 0.0, 0.24
Y0, Y1 = 0.0, 0.075
Z0, Z1 = -0.055, 0.055


def axis_centers(lo: float, hi: float, top_flush: bool) -> np.ndarray:
    a = lo + R
    b = hi - R
    n_gap = int(np.floor((b - a) / D + 1e-9))
    width = n_gap * D
    if top_flush:
        start = b - width
    else:
        start = a + 0.5 * (b - a - width)
    return start + np.arange(n_gap + 1) * D


def lattice() -> np.ndarray:
    xs = axis_centers(X0, X1, False)
    ys = axis_centers(Y0, Y1, True)
    zs = axis_centers(Z0, Z1, False)
    x, y, z = np.meshgrid(xs, ys, zs, indexing="ij")
    pts = np.column_stack([x.ravel(), y.ravel(), z.ravel()])
    if pts[:, 0].min() < X0 + R - 1e-9 or pts[:, 0].max() > X1 - R + 1e-9:
        raise SystemExit("x centers leave the specimen")
    if pts[:, 1].min() < Y0 + R - 1e-9 or abs(pts[:, 1].max() + R - Y1) > 1e-9:
        raise SystemExit("y surface is not on 0.075")
    if pts[:, 2].min() < Z0 + R - 1e-9 or pts[:, 2].max() > Z1 - R + 1e-9:
        raise SystemExit("z centers leave the specimen")
    return pts


def audit(pts: np.ndarray) -> None:
    y = pts[:, 1]
    print(f"N={len(pts)}")
    print(f"y center min/max {y.min():.6f} / {y.max():.6f}")
    print(f"y surface min/max {y.min()-R:.6f} / {y.max()+R:.6f}")
    print(f"gap to y=0 {y.min()-R:.6f} m, gap to y=0.075 {Y1-(y.max()+R):.3e} m")
    print(f"x surface {pts[:,0].min()-R:.6f} .. {pts[:,0].max()+R:.6f}")
    print(f"z surface {pts[:,2].min()-R:.6f} .. {pts[:,2].max()+R:.6f}")
    print(f"layers x/y/z {len(np.unique(np.round(pts[:,0],8)))} "
          f"{len(np.unique(np.round(y,8)))} {len(np.unique(np.round(pts[:,2],8)))}")
    print(f"bottom layer fixed {np.sum(np.isclose(y, y.min()))}")


def main() -> None:
    pts = lattice()
    CACHE.parent.mkdir(exist_ok=True)
    np.save(CACHE, pts)
    audit(pts)
    y_bot = pts[:, 1].min()
    skipping = False
    pending_vtk = False
    n_written = 0
    with SRC.open(encoding="utf-8", errors="ignore") as src, DST.open("w", encoding="utf-8", newline="\n") as dst:
        dst.write("// geom fix: SC d=5.6mm, top surface y=0.075, tip x=0.055 y=0.071, "
                  "kn=3.2e7, 5000-step contact check. TimeStepSize unchanged.\n")
        first = True
        for raw in src:
            line = raw.rstrip("\r\n")
            if first:
                first = False
                if line.startswith("//"):
                    continue
            if line.startswith("*ParticleElement"):
                dst.write(line + "\n")
                for p in pts:
                    ifix = 1 if abs(p[1] - y_bot) < 1e-9 else 0
                    dst.write(f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R},0,0,0,0,{ifix},-9,\n")
                    n_written += 1
                skipping = True
                continue
            if skipping:
                if line.startswith("*"):
                    skipping = False
                else:
                    continue
            if pending_vtk:
                pending_vtk = False
                dst.write("1000\n")
                continue
            if line.startswith("*OutResultFileFrequency"):
                dst.write(line + "\n")
                pending_vtk = True
                continue
            if line.startswith("*step"):
                dst.write("*step 5000\n")
                continue
            dst.write(line + "\n")
    if n_written != len(pts):
        raise SystemExit(f"wrote {n_written} particles, expected {len(pts)}")
    text = DST.read_text(encoding="utf-8")
    if "3.2e7" not in text or "1.28e9" in text:
        raise SystemExit("kn check failed")
    if "*TimeStepSize\n0,1e5,1e-2,-3,1e-2,1e-5,-6,4e-07," not in text:
        raise SystemExit("TimeStepSize changed")
    if "4,-13.888889,0.05655204828,0.28699442388,0,3,-1,3," not in text:
        raise SystemExit("cutter motion card missing")
    print(f"wrote {DST.name}, lattice {CACHE.name}")


if __name__ == "__main__":
    main()
