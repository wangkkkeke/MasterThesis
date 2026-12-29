# -*- coding: utf-8 -*-
"""薄冠部长圆 brazil_stadium_thin_cap。

平直加载面 y=±24.75 mm；DEM 边界最上缘 ±20.25 mm，球心最外 ±19.5 mm；
FEM 冠部最小厚度 4.5 mm。接触卡沿用检测 1 + 算法 24。
不改 kn、强度、v=2.2、顶板 -0.05 m/s。本机短程验收用类型 1。
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_brazil_stadium as stad
from make_brazil_vstrip import push_apart

ROOT = stad.ROOT
MESH = ROOT / "geo" / "brazil_stadium_thin_cap_mesh.inp"
DST = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_stadium_thin_cap.inp"
DST_V100 = ROOT / "团队版-2026-10-13" / "brazil_stadium_thin_cap.inp"
PNG = ROOT / "geo" / "brazil_stadium_thin_cap_section.png"

R = stad.R
G = stad.G
T = stad.T
XIN = stad.XIN
X_LOCK = stad.X_LOCK
Y_CAP = 0.0165
R_IN = X_LOCK
Y_TOP = Y_CAP + XIN  # 0.02025
YPL = 0.02475
XC = float(np.sqrt(stad.RD**2 - YPL**2))
CAP_THICK = YPL - Y_TOP  # 0.0045
STEP_LOCAL = 200000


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
    return wall | pole | corner, pole | corner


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

    def inside_dem_hole(x, y, tol=1e-8):
        if abs(y) <= Y_CAP and abs(x) < XIN - tol:
            return True
        if abs(y) > Y_CAP:
            cy = Y_CAP if y > 0 else -Y_CAP
            if np.hypot(x, y - cy) < XIN - tol:
                return True
        return False

    pts = [xy[i] for i in nset("fem_disc")]
    ymax = max(p[1] for p in pts)
    ymin = min(p[1] for p in pts)
    flat = [p for p in pts if abs(abs(p[1]) - YPL) <= 1e-8]
    xs = [abs(p[0]) for p in flat]
    bad = [p for p in pts if inside_dem_hole(p[0], p[1])]
    top = [xy[i] for i in nset("plate_top")]
    bot = [xy[i] for i in nset("plate_bot")]
    shared = set(nset("fem_disc")) & (set(nset("plate_top")) | set(nset("plate_bot")))
    # FEM nodes just above DEM top (crown thickness check via hole top)
    print(
        f"  fem y[{ymin*1e3:.4f},{ymax*1e3:.4f}] mm  平直节点 {len(flat)}"
        f"  |x|max {max(xs)*1e3:.4f} mm  目标半宽 {XC*1e3:.4f} mm"
    )
    print(f"  DEM 孔顶设计 {Y_TOP*1e3:.3f} mm  冠部设计厚度 {CAP_THICK*1e3:.3f} mm")
    print(f"  顶板 ymin {min(p[1] for p in top)*1e3:.4f}  底板 ymax {max(p[1] for p in bot)*1e3:.4f}")
    print(f"  穿入长圆孔的 FEM 节点 {len(bad)}  与压板共用 {len(shared)}")
    if abs(ymax - YPL) > 1e-8 or abs(ymin + YPL) > 1e-8:
        raise SystemExit("试样没有切在 y=±24.75 mm")
    if abs(max(xs) - XC) > 2e-4 or len(flat) < 8 or shared or bad:
        raise SystemExit("平直面或孔边界不合格")
    if abs(min(p[1] for p in top) - YPL) > 1e-8 or abs(max(p[1] for p in bot) + YPL) > 1e-8:
        raise SystemExit("压板没有贴在平直面")
    if abs(CAP_THICK - 0.0045) > 1e-9:
        raise SystemExit("冠部厚度不是 4.5 mm")


def report(P):
    print(f"n={len(P)}")
    print(f"  x [{P[:,0].min()*1e3:.3f}, {P[:,0].max()*1e3:.3f}] mm")
    print(f"  y [{P[:,1].min()*1e3:.3f}, {P[:,1].max()*1e3:.3f}] mm")
    print(f"  z [{P[:,2].min()*1e3:.3f}, {P[:,2].max()*1e3:.3f}] mm")
    surf = np.abs(P[:, 1]) + R
    gap = YPL - surf.max()
    print(f"  颗粒最上缘 {surf.max()*1e3:.3f} mm  距平直面 {gap*1e3:.3f} mm")
    print(f"  球心最外 |y| {np.abs(P[:,1]).max()*1e3:.3f} mm  目标 19.5 mm")
    if not in_stadium(P[:, 0], P[:, 1]).all():
        raise SystemExit("有球离开长圆")
    if (surf > Y_TOP + 1e-9).any():
        raise SystemExit("有球越过长圆端部")
    if gap < 0.0045 - 1e-6:
        raise SystemExit(f"冠部厚度不足 {gap*1e3:.3f} mm")
    if (surf + 1e-9 >= YPL).any():
        raise SystemExit("有球碰到或穿过压板面")
    from scipy.spatial import cKDTree

    pr = cKDTree(P).query_pairs(2 * R * 1.01, output_type="ndarray")
    ov = 0.0
    if len(pr):
        ov = float((2 * R - np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)).max())
    print(f"  最大重叠 {ov*1e6:.4f} um")
    if ov > 1e-8:
        raise SystemExit(f"仍有重叠 {ov*1e6:.3f} um")


def build_keywords(P, *, calulation_type: int, step: int):
    kw = stad.rename_disc_material(stad.keywords_from_arc())
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},0.00075,0,0,0,0,0,-9," for p in P]
    kw[j + 2 : j + 2] = ["*ParticleElement"] + body
    for k, L in enumerate(kw):
        if L.startswith("*step"):
            kw[k] = f"*step {step}"
        if L.startswith("*CalulationType") and k + 1 < len(kw):
            kw[k + 1] = str(calulation_type)
        if L.startswith("*DectionContactForce") and k + 1 < len(kw):
            kw[k + 1] = "1"
    kdet = next(k for k, L in enumerate(kw) if L.startswith("*DectionContactForce"))
    if not any(L.startswith("*ContactDetectionAlgorithm") for L in kw):
        kw[kdet + 2 : kdet + 2] = [
            "*ContactDetectionAlgorithm",
            "24",
            "*MaxCellNum",
            "0,20000,-2,-3,-4,-5,-6,",
            "*MaxContactNumber1Elem",
            "0,300,-2,-3,-4,-5,-6,",
        ]
    kmon = next(k for k, L in enumerate(kw) if L.startswith("*MonitorNode=plate_top"))
    if not any(L.startswith("*MonitorNode=plate_bot") for L in kw):
        kw[kmon + 2 : kmon + 2] = [
            "*MonitorNode=plate_bot",
            "1,-1,-2,-3,-4,-5,-6,-7,",
        ]
    joined = "\n".join(kw)
    if f"*CalulationType\n{calulation_type}\n" not in joined:
        raise SystemExit("计算类型写入失败")
    if "\n2,-0.05," not in joined or "5e+07" not in joined:
        raise SystemExit("速度或 kn 变了")
    if f"*step {step}" not in joined:
        raise SystemExit("步数写入失败")
    if joined.count("*MonitorNode=plate_bot") != 1:
        raise SystemExit("底板监测异常")
    if "*ContactDetectionAlgorithm\n24\n" not in joined:
        raise SystemExit("缺少算法 24")
    return kw, body


def write_inp(P, path: Path, *, calulation_type: int, step: int, head_extra: str):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    stad.drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    stad.drop_block(lines, "*ELSET,ELSET=dem_strip")
    stad.drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()
    kw, body = build_keywords(P, calulation_type=calulation_type, step=step)
    head = (
        f"// 薄冠部长圆 brazil_stadium_thin_cap n={len(body)} 步数 {step}\n"
        f"// 平直面 y=±24.75 mm，半宽 {XC*1e3:.3f} mm；DEM 边界 ±{Y_TOP*1e3:.2f} mm，球心最外 ±{(Y_TOP-R)*1e3:.1f} mm\n"
        f"// FEM 冠部最小厚度 {CAP_THICK*1e3:.1f} mm，DEM 不贴压板。半宽 3.75 mm、G=1.5 mm 不变\n"
        f"// kn/强度/v=2.2/顶板 -0.05 不变。接触：DectionContactForce 1，算法 24。计算类型 {calulation_type}\n"
        f"{head_extra}"
    )
    text = head + "\n".join(lines) + "\n\n" + "\n".join(kw)
    if not text.endswith("\n"):
        text += "\n"
    path.write_text(text, encoding="utf-8", newline="\n")
    print(f"written {path}")


def save_section(P):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(6.2, 6.4))
    ang = np.linspace(0.0, 2.0 * np.pi, 400)
    # flattened outer: arcs + flats schematic
    ax.plot([-XC * 1e3, XC * 1e3], [YPL * 1e3, YPL * 1e3], color="#1f4e79", lw=1.2)
    ax.plot([-XC * 1e3, XC * 1e3], [-YPL * 1e3, -YPL * 1e3], color="#1f4e79", lw=1.2)
    th = np.linspace(np.arcsin(YPL / stad.RD), np.pi - np.arcsin(YPL / stad.RD), 80)
    ax.plot(stad.RD * np.cos(th) * 1e3, stad.RD * np.sin(th) * 1e3, color="#1f4e79", lw=1.2)
    ax.plot(stad.RD * np.cos(-th) * 1e3, stad.RD * np.sin(-th) * 1e3, color="#1f4e79", lw=1.2)
    cap_u = np.linspace(0.0, np.pi, 80)
    cap_l = np.linspace(np.pi, 2.0 * np.pi, 80)
    ax.plot(XIN * np.cos(cap_u) * 1e3, (Y_CAP + XIN * np.sin(cap_u)) * 1e3, color="#c45911", lw=1.2)
    ax.plot(XIN * np.cos(cap_l) * 1e3, (-Y_CAP + XIN * np.sin(cap_l)) * 1e3, color="#c45911", lw=1.2)
    ax.plot([XIN * 1e3, XIN * 1e3], [-Y_CAP * 1e3, Y_CAP * 1e3], color="#c45911", lw=1.2)
    ax.plot([-XIN * 1e3, -XIN * 1e3], [-Y_CAP * 1e3, Y_CAP * 1e3], color="#c45911", lw=1.2)
    ax.axhline(Y_TOP * 1e3, color="#c45911", ls="--", lw=0.8)
    ax.axhline(-Y_TOP * 1e3, color="#c45911", ls="--", lw=0.8)
    ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, s=3, c="#833c0c", linewidths=0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("薄冠部：DEM±20.25 mm，FEM 冠 4.5 mm")
    fig.tight_layout()
    fig.savefig(PNG, dpi=140)
    print(f"written {PNG}")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    if not MESH.is_file():
        raise SystemExit(f"缺少网格 {MESH}，先 gmsh + msh2 转换")
    print("检查网格…")
    mesh_ok()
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
    write_inp(
        P,
        DST,
        calulation_type=1,
        step=STEP_LOCAL,
        head_extra="// 本机短程接触验收。通过后再用类型 11 跑完整算例\n",
    )
    write_inp(
        P,
        DST_V100,
        calulation_type=11,
        step=6000000,
        head_extra="// V100 完整算例。先确认本机短程接触通过\n",
    )
    save_section(P)


if __name__ == "__main__":
    main()
