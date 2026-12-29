# -*- coding: utf-8 -*-
"""中部圆头长圆预分区。不覆盖 arc / 工字型 / ledge / pad。

DEM：直段界面 x=±3.75 mm，球心 |x|<=3 mm，表面贴住界面。
上下半圆半径 3.75 mm，长圆边界最上缘 y=±14.25 mm。
压板仍在 y=±24.75 mm，只压 FEM。材料、v、速度、计算类型沿用 brazil_vstrip_arc_8480.inp。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_brazil_vstrip import drop_block, push_apart

ROOT = Path(__file__).resolve().parents[1]
MESH = ROOT / "geo" / "brazil_stadium_mesh.inp"
KW = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_vstrip_arc_8480.inp"
DST = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_stadium.inp"
PNG = ROOT / "geo" / "brazil_stadium_section.png"

R = 0.00075
G = 2 * R
T = 0.026
XIN = 0.00375
X_LOCK = XIN - R
Y_CAP = 0.0105
R_IN = X_LOCK
Y_TOP = Y_CAP + XIN
RD = 0.0255
Y_PLATE = RD
CAPTURE = 0.1 * R


def in_stadium(x, y):
    ax = np.abs(x)
    ay = np.abs(y)
    straight = (ay <= Y_CAP + 1e-12) & (ax <= X_LOCK + 1e-12)
    cy = np.where(y >= 0.0, Y_CAP, -Y_CAP)
    cap = (ay > Y_CAP + 1e-12) & (np.hypot(x, y - cy) <= R_IN + 1e-12)
    return straight | cap


def lattice():
    n = int(np.floor(Y_TOP / G + 1e-9))
    ax = np.array([k * G for k in range(-n, n + 1)])
    zs = np.arange(R, T - R + 1e-12, G)
    A = np.array([[x, y, z] for x in ax for y in ax for z in zs], dtype=float)
    return A[in_stadium(A[:, 0], A[:, 1])]


def lock_masks(A):
    ax = np.abs(A[:, 0])
    ay = np.abs(A[:, 1])
    wall = (np.abs(ax - X_LOCK) < 1e-9) & (ay <= Y_CAP + 1e-9)
    pole = (ax < 1e-9) & (np.abs(ay - (Y_TOP - R)) < 1e-9)
    corner = (np.abs(ax - X_LOCK) < 1e-9) & (np.abs(ay - Y_CAP) < 1e-9)
    lock_x = wall | pole | corner
    lock_y = pole | corner
    return lock_x, lock_y


def clamp_xy(x, y):
    x = np.array(x, dtype=float, copy=True)
    y = np.array(y, dtype=float, copy=True)
    ay = np.abs(y)
    straight = ay <= Y_CAP + 1e-15
    over = straight & (np.abs(x) > X_LOCK)
    x[over] = np.sign(x[over]) * X_LOCK
    cap = ~straight
    if cap.any():
        cy = np.where(y[cap] >= 0.0, Y_CAP, -Y_CAP)
        dx = x[cap]
        dy = y[cap] - cy
        rho = np.hypot(dx, dy)
        bad = rho > R_IN
        if bad.any():
            s = R_IN / rho[bad]
            dx = dx.copy()
            dy = dy.copy()
            dx[bad] *= s
            dy[bad] *= s
            x[cap] = dx
            y[cap] = cy + dy
    return x, y


def project(P, lock_x, lock_y, x0, y0):
    x, y = clamp_xy(P[:, 0], P[:, 1])
    P[:, 0], P[:, 1] = x, y
    np.clip(P[:, 2], R, T - R, out=P[:, 2])
    P[lock_x, 0] = x0[lock_x]
    P[lock_y, 1] = y0[lock_y]
    return P


def rename_disc_material(kw):
    """整块连续体用 fem_disc。去掉没有单元的 fem_right。"""
    out = []
    i = 0
    while i < len(kw):
        line = kw[i]
        if line.startswith("*Material=fem_right"):
            i += 1
            while i < len(kw) and not kw[i].startswith("*"):
                i += 1
            continue
        if line.startswith("*Material=fem_left"):
            out.append("*Material=fem_disc")
        else:
            out.append(line)
        i += 1
    if not any(L.startswith("*Material=fem_disc") for L in out):
        raise SystemExit("没有写入 fem_disc 材料")
    if any(L.startswith("*Material=fem_right") for L in out):
        raise SystemExit("fem_right 材料还在")
    return out


def keywords_from_arc():
    lines = KW.read_text(encoding="utf-8").split("\n")
    i = next(k for k, L in enumerate(lines) if L.startswith("*Material="))
    lines = lines[i:]
    drop_block(lines, "*ParticleElement")
    return lines


def write_inp(P):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    if not any(L.startswith("*ELEMENT, type=C3D4, ELSET=dem_strip") for L in lines):
        raise SystemExit("mesh 里没有 dem_strip")
    drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(lines, "*ELSET,ELSET=dem_strip")
    drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()

    kw = keywords_from_arc()
    joined = "\n".join(kw)
    if "*CalulationType\n11" not in joined:
        raise SystemExit("arc 卡片不是 CalulationType 11")
    if "\n2,-0.05," not in joined:
        raise SystemExit("arc 顶板速度不是 -0.05")
    if "*step 6000000" not in joined:
        raise SystemExit("arc 步数不是 6000000")
    mat = next(L for L in kw if L.startswith("3,2500,2.2,"))
    if "5e+07" not in mat or "5e6" not in mat:
        raise SystemExit("颗粒材料不是 arc 的 kn 和强度")

    kw = rename_disc_material(kw)
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},0.00075,0,0,0,0,0,-9," for p in P]
    kw[j + 2:j + 2] = ["*ParticleElement"] + body

    head = (
        f"// 巴西劈裂圆头长圆预分区 n={len(P)}\n"
        "// 试件为整圆 R=25.5 mm。压板与冠部相切，y=±25.5 mm，只压 FEM\n"
        "// DEM 直段界面 x=±3.75 mm，球心 |x|<=3 mm；半圆半径 3.75 mm，最上缘 y=±14.25 mm\n"
        "// 材料、v=2.2、顶板 -0.05 m/s、CalulationType 11 同 brazil_vstrip_arc_8480\n"
        "// 验收：首次断键是否在中部颗粒带，断键前圆心附近有没有水平拉应力。不要求沿直径贯通\n"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    DST.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {DST}")


def report(P):
    print(f"n={len(P)}")
    print(f"  x [{P[:,0].min()*1e3:.3f}, {P[:,0].max()*1e3:.3f}] mm")
    print(f"  y [{P[:,1].min()*1e3:.3f}, {P[:,1].max()*1e3:.3f}] mm")
    print(f"  z [{P[:,2].min()*1e3:.3f}, {P[:,2].max()*1e3:.3f}] mm")
    surf = np.abs(P[:, 1]) + R
    print(f"  颗粒最上缘 {surf.max()*1e3:.3f} mm  距压板 {(Y_PLATE-surf.max())*1e3:.3f} mm")
    wall = np.abs(np.abs(P[:, 0]) - X_LOCK) < 1e-9
    gap = XIN - (np.abs(P[wall, 0]) + R)
    print(f"  直段贴界面 {int(wall.sum())}  间隙 [{gap.min()*1e6:.3f}, {gap.max()*1e6:.3f}] um")
    if not in_stadium(P[:, 0], P[:, 1]).all():
        raise SystemExit("有球离开长圆")
    if (surf > Y_TOP + 1e-9).any():
        raise SystemExit("有球越过长圆端部")
    if (surf + 1e-9 > Y_PLATE).any():
        raise SystemExit("有球进入压板")
    from scipy.spatial import cKDTree

    pr = cKDTree(P).query_pairs(2 * R * 1.01, output_type="ndarray")
    ov = 0.0
    if len(pr):
        ov = float((2 * R - np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)).max())
    print(f"  最大重叠 {ov*1e6:.4f} um")
    if ov > 1e-8:
        raise SystemExit(f"仍有重叠 {ov*1e6:.3f} um")


def check_mesh_contact():
    text = MESH.read_text(encoding="utf-8").splitlines()
    nodes = []
    i = next(k for k, L in enumerate(text) if L.startswith("*NODE")) + 1
    while i < len(text) and not text[i].startswith("*"):
        if text[i].strip():
            a = text[i].split(",")
            nodes.append((int(a[0]), float(a[1]), float(a[2]), float(a[3])))
        i += 1
    xy = {n[0]: (n[1], n[2]) for n in nodes}

    def nset(name):
        key = f"*NSET,NSET={name}"
        k = next(i for i, L in enumerate(text) if L.startswith(key)) + 1
        ids = []
        while k < len(text) and not text[k].startswith("*"):
            if text[k].strip():
                ids.extend(int(p) for p in text[k].split(",") if p.strip())
            k += 1
        return ids

    def inside(x, y, tol=1e-8):
        if abs(y) <= Y_CAP and abs(x) < XIN - tol:
            return True
        if abs(y) > Y_CAP:
            cy = Y_CAP if y > 0 else -Y_CAP
            if np.hypot(x, y - cy) < XIN - tol:
                return True
        return False

    for name in ("fem_disc",):
        pts = [xy[i] for i in nset(name)]
        bad = [p for p in pts if inside(p[0], p[1])]
        ymax = max(p[1] for p in pts)
        ymin = min(p[1] for p in pts)
        rho = [np.hypot(p[0], p[1]) for p in pts]
        crown = [p for p in pts if abs(np.hypot(p[0], p[1]) - RD) < 1e-6 and abs(p[0]) < 1e-6]
        flat = [p for p in pts if abs(abs(p[1]) - 0.02475) < 1e-8 and abs(p[0]) > 1e-4]
        print(
            f"  {name} n={len(pts)} y[{ymin*1e3:.3f},{ymax*1e3:.3f}] mm"
            f"  rho_max {max(rho)*1e3:.3f} 穿入长圆 {len(bad)}"
        )
        if bad or ymax > RD + 1e-8 or ymin < -RD - 1e-8 or max(rho) > RD + 1e-6 or flat:
            raise SystemExit(f"{name} 几何不合格")
        if len(crown) < 1:
            raise SystemExit(f"{name} 缺少圆弧冠点")
    top = [xy[i] for i in nset("plate_top")]
    print(f"  plate_top ymin {min(p[1] for p in top)*1e3:.3f} mm")
    if abs(min(p[1] for p in top) - RD) > 1e-8:
        raise SystemExit("顶板不在圆冠 y=25.5 mm")


def save_section(P):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(6.2, 6.4))
    ang = np.linspace(0.0, 2.0 * np.pi, 400)
    ax.plot(RD * np.cos(ang) * 1e3, RD * np.sin(ang) * 1e3, color="#1f4e79", lw=1.2)
    cap_u = np.linspace(0.0, np.pi, 80)
    cap_l = np.linspace(np.pi, 2.0 * np.pi, 80)
    ax.plot(XIN * np.cos(cap_u) * 1e3, (Y_CAP + XIN * np.sin(cap_u)) * 1e3, color="#c45911", lw=1.2)
    ax.plot(XIN * np.cos(cap_l) * 1e3, (-Y_CAP + XIN * np.sin(cap_l)) * 1e3, color="#c45911", lw=1.2)
    ax.plot([XIN * 1e3, XIN * 1e3], [-Y_CAP * 1e3, Y_CAP * 1e3], color="#c45911", lw=1.2)
    ax.plot([-XIN * 1e3, -XIN * 1e3], [-Y_CAP * 1e3, Y_CAP * 1e3], color="#c45911", lw=1.2)
    ax.plot([-12, 12, 12, -12, -12], [25.5, 25.5, 35.5, 35.5, 25.5], color="#548235", lw=1.0)
    ax.plot([-12, 12, 12, -12, -12], [-25.5, -25.5, -35.5, -35.5, -25.5], color="#548235", lw=1.0)
    ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, s=4, c="#833c0c", linewidths=0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("圆头长圆：中部 DEM，冠部 FEM")
    fig.tight_layout()
    fig.savefig(PNG, dpi=140)
    print(f"written {PNG}")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    if not MESH.is_file():
        raise SystemExit(f"缺少网格 {MESH}")
    check_mesh_contact()
    A = lattice()
    print(f"lattice {len(A)}", flush=True)
    lock_x, lock_y = lock_masks(A)
    print(f"锁定 x {int(lock_x.sum())}  y {int(lock_y.sum())}", flush=True)
    x0, y0 = A[:, 0].copy(), A[:, 1].copy()

    def proj(P):
        return project(P, lock_x, lock_y, x0, y0)

    rng = np.random.default_rng(seed)
    P = A.copy()
    amp = 0.02 * G
    P[~lock_x, 0] += rng.uniform(-amp, amp, size=int((~lock_x).sum()))
    P[~lock_y, 1] += rng.uniform(-amp, amp, size=int((~lock_y).sum()))
    P[:, 2] += rng.uniform(-amp, amp, size=len(P))
    proj(P)
    it, ov = push_apart(P, proj, 1e-9 * R, 6000)
    print(f"push it={it} ov={ov*1e6:.4f} um", flush=True)
    it, ov = push_apart(P, proj, 1e-9 * R, 2000, rb=2)
    print(f"push2 it={it} ov={ov*1e6:.4f} um", flush=True)
    report(P)
    write_inp(P)
    save_section(P)


if __name__ == "__main__":
    main()
