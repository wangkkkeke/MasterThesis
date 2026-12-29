# 生成随机排布 (B) 巴西劈裂圆盘：单分散 r=2.8 mm，半径扩大+重叠消除，压板/材料/控制卡沿用 make_dem_calib。
# 用法: python tools/make_dem_random_bts.py <v m/s> <nstep> [vtk_freq] [stem_suffix] [seed]
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_dem_calib as mc  # noqa: E402

ROOT = mc.ROOT
R = mc.R
RD = 0.0504
T = 0.056
XC = YC = 0.056
PHI = 0.58
OV_TOL = 1e-4 * R


def project(x, rs):
    dx, dy = x[:, 0] - XC, x[:, 1] - YC
    rho = np.hypot(dx, dy)
    lim = RD - rs
    k = rho > lim
    x[k, 0] = XC + dx[k] / rho[k] * lim
    x[k, 1] = YC + dy[k] / rho[k] * lim
    np.clip(x[:, 2], rs, T - rs, out=x[:, 2])


def relax(x, rs, tol, itmax):
    for it in range(itmax):
        pr = cKDTree(x).query_pairs(2 * rs, output_type="ndarray")
        if len(pr) == 0:
            return it, 0.0
        d = x[pr[:, 1]] - x[pr[:, 0]]
        dist = np.linalg.norm(d, axis=1)
        ov = 2 * rs - dist
        m = ov > 0
        if not m.any() or ov.max() < tol:
            return it, max(ov.max(), 0.0)
        pr, d, dist, ov = pr[m], d[m], dist[m], ov[m]
        disp = (0.5 * 1.02 * ov / dist)[:, None] * d
        np.add.at(x, pr[:, 0], -disp)
        np.add.at(x, pr[:, 1], disp)
        project(x, rs)
    return itmax, ov.max()


def pack(seed):
    vp = 4.0 / 3.0 * math.pi * R ** 3
    n = round(PHI * math.pi * RD ** 2 * T / vp)
    rng = np.random.default_rng(seed)
    rho = (RD - R) * np.sqrt(rng.random(n))
    th = 2 * math.pi * rng.random(n)
    x = np.c_[XC + rho * np.cos(th), YC + rho * np.sin(th), R + (T - 2 * R) * rng.random(n)]
    for s in np.r_[np.linspace(0.5, 0.98, 25), 0.99, 0.995, 1.0]:
        rs = s * R
        project(x, rs)
        it, ov = relax(x, rs, OV_TOL if s == 1.0 else 1e-3 * rs, 200000 if s == 1.0 else 2000)
        print(f"  s={s:.3f} it={it} max_overlap/r={ov / R:.2e}", flush=True)
    if ov >= OV_TOL:
        raise SystemExit(f"packing not converged: max overlap {ov / R:.2e} r")
    return x


def main():
    if len(sys.argv) not in (3, 4, 5, 6):
        raise SystemExit("usage: make_dem_random_bts.py <v m/s> <nstep> [vtk_freq] [stem_suffix] [seed]")
    v, nstep = float(sys.argv[1]), int(sys.argv[2])
    vtkfreq = int(sys.argv[3]) if len(sys.argv) >= 4 else 5000
    suffix = sys.argv[4] if len(sys.argv) >= 5 else ""
    seed = int(sys.argv[5]) if len(sys.argv) == 6 else 1
    cache = ROOT / "geo" / f"random_bts_D1008_t56_s{seed}.npy"
    if cache.is_file():
        pts = np.load(cache)
        print(f"packing loaded: {cache.name}")
    else:
        pts = pack(seed)
        np.save(cache, pts)
        print(f"packing saved: {cache.name}")

    xmin, xmax = pts[:, 0].min() - R, pts[:, 0].max() + R
    ymin, ymax = pts[:, 1].min() - R, pts[:, 1].max() + R
    zmin, zmax = pts[:, 2].min() - R, pts[:, 2].max() + R
    px0, px1 = xmin - mc.PLATE_MARGIN, xmax + mc.PLATE_MARGIN
    pz0, pz1 = zmin - mc.PLATE_MARGIN, zmax + mc.PLATE_MARGIN
    nb, eb = mc.box_mesh(px0, px1, ymin - mc.GAP - mc.PLATE_T, ymin - mc.GAP, pz0, pz1, 1, 1)
    nt, et = mc.box_mesh(px0, px1, ymax + mc.GAP, ymax + mc.GAP + mc.PLATE_T, pz0, pz1, len(nb) + 1, len(eb) + 1)

    tag = f"{v:g}".replace("0.", "").replace(".", "")
    stem = f"dem_rbts_v{tag}{suffix}"
    dst = ROOT / f"{stem}.inp"
    with dst.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"// pure DEM BTS random packing seed={seed}: r=2.8mm, D=100.8mm t=56mm, rigid FEM plates, "
                 f"top vy=-{v} m/s, {nstep} steps\n")
        fh.write("*NODE\n")
        for n in nb + nt:
            fh.write(f"{n[0]}, {n[1]:.10g}, {n[2]:.10g}, {n[3]:.10g}\n")
        fh.write("*ELEMENT, type=C3D4, ELSET=Volume1\n")
        for e in eb + et:
            fh.write(f"{e[0]}, {e[1]}, {e[2]}, {e[3]}, {e[4]}\n")
        for name, ee, nn in (("plate_bot", eb, nb), ("plate_top", et, nt)):
            fh.write(f"*ELSET,ELSET={name}\n"); mc.write_ids(fh, (e[0] for e in ee))
            fh.write(f"*NSET,NSET={name}\n"); mc.write_ids(fh, (n[0] for n in nn))
        for name in ("plate_bot", "plate_top"):
            fh.write(f"*Material={name}\n{mc.PLATE_MAT}")
        fh.write(f"*MaterialParticle\n{mc.PARTICLE_MAT}\n*ParticleElement\n")
        for p in pts:
            fh.write(f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R},0,0,0,0,0,-9,\n")
        fh.write(mc.CONTROL.format(vy=f"{-v:g}", nstep=nstep, vtkfreq=vtkfreq))

    print(f"{dst.name}: particles {len(pts)} plate nodes {len(nb)+len(nt)} tets {len(eb)+len(et)}")
    print(f"sample x {xmin:.4f}-{xmax:.4f} y {ymin:.4f}-{ymax:.4f} z {zmin:.4f}-{zmax:.4f}")
    print(f"plate gap {mc.GAP} m, top travel {v*nstep*4e-7*1000:.3f} mm")


if __name__ == "__main__":
    main()
