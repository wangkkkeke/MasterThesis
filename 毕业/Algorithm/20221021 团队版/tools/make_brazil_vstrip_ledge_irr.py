# -*- coding: utf-8 -*-
"""ledge 外置不规则单分散密堆积（两粒径）。

不覆盖 brazil_vstrip_ledge.inp。几何同 ledge：xin=3.75 mm，压板 y=±24.75 mm。
材料仍 kn=kt=5e7、v=2.2、sig_t=5e6、zeta=0.8、顶板 -0.05 m/s。
接触：DectionContactForce 1 + 算法 24。

粒径版本：
  r075  — r=0.75 mm（原 ledge）
  d50   — r=0.7621092733 mm（d50_final_sigt4p5）
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
MESH = ROOT / "geo" / "brazil_vstrip_ledge_mesh.inp"
KW = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_i_edge.inp"
OUT_DIR = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
OUT_V100 = ROOT / "团队版-2026-10-13"

RD = 0.0255
T = 0.026
XIN = 0.00375
Y_PLATE = 0.02475
CAPTURE = None  # set per R as 0.1*R
SEED = 12

VERSIONS = {
    "r075": {
        "R": 0.00075,
        "tag": "irr_r075",
        "note": "r=0.75 mm，与原 ledge 同径",
    },
    "d50": {
        "R": 0.0007621092733,
        "tag": "irr_d50",
        "note": "r=0.7621092733 mm，对齐 d50_final_sigt4p5",
    },
}


def in_strip(x, y, x_lock, y_lock, rad_lim):
    return (
        (np.hypot(x, y) <= rad_lim + 1e-12)
        & (np.abs(x) <= x_lock + 1e-12)
        & (np.abs(y) <= y_lock + 1e-12)
    )


def dem_volume():
    return (2.0 * XIN) * (2.0 * Y_PLATE) * T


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


def project(P, lock_ix, lock_crown, x0, y0, x_lock, y_lock, rad_lim, r):
    x, y = P[:, 0].copy(), P[:, 1].copy()
    free = ~(lock_ix | lock_crown)

    rho = np.hypot(x, y)
    bad = (rho > rad_lim) & free
    if bad.any():
        s = rad_lim / rho[bad]
        x[bad] *= s
        y[bad] *= s

    over_x = (np.abs(x) > x_lock) & free
    x[over_x] = np.sign(x[over_x]) * x_lock
    over_y = (np.abs(y) > y_lock) & free
    y[over_y] = np.sign(y[over_y]) * y_lock

    rho = np.hypot(x, y)
    bad = (rho > rad_lim) & free
    if bad.any():
        s = rad_lim / rho[bad]
        x[bad] *= s
        y[bad] *= s
        over_y = np.abs(y) > y_lock
        y[over_y] = np.sign(y[over_y]) * y_lock

    P[:, 0], P[:, 1] = x, y
    np.clip(P[:, 2], r, T - r, out=P[:, 2])
    P[lock_ix, 0] = x0[lock_ix]
    P[lock_crown, 1] = y0[lock_crown]
    return P


def push_apart(P, proj, r, tol, itmax, rb=6):
    search = 2.0 * r * 1.10
    tree = None
    pr = None
    ovmax = 0.0
    it = 0
    for it in range(itmax):
        if tree is None or it % rb == 0:
            tree = cKDTree(P)
            pr = tree.query_pairs(search, output_type="ndarray")
        if len(pr) == 0:
            return it, 0.0
        d = P[pr[:, 1]] - P[pr[:, 0]]
        dist = np.linalg.norm(d, axis=1)
        ov = 2.0 * r - dist
        m = ov > 0
        if not m.any():
            return it, 0.0
        ovmax = float(ov.max())
        if ovmax < tol:
            return it, ovmax
        pr2, d, dist, ov = pr[m], d[m], dist[m], ov[m]
        disp = (0.5 * 1.02 * ov / np.maximum(dist, 1e-15))[:, None] * d
        np.add.at(P, pr2[:, 0], -disp)
        np.add.at(P, pr2[:, 1], disp)
        proj(P)
        if it % 500 == 0:
            print(f"    it={it} ov={ovmax*1e6:.3f} um", flush=True)
    pr = cKDTree(P).query_pairs(2.0 * r, output_type="ndarray")
    if len(pr) == 0:
        return itmax, 0.0
    return itmax, float((2.0 * r - np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)).max())


def locked_axis(lock: float, g: float) -> np.ndarray:
    """两端贴 ±lock，间距 ≥ g（不制造重叠）；lock 非整倍时外档略疏。"""
    if lock <= 0:
        return np.array([0.0], dtype=float)
    n_int = max(1, int(np.floor(2.0 * lock / g + 1e-12)))
    ax = np.linspace(-lock, lock, n_int + 1)
    ax[0] = -lock
    ax[-1] = lock
    return ax


def lattice(r, x_lock, y_lock, rad_lim):
    """等径密铺（外层贴锁边），再打乱成不规则。"""
    g = 2.0 * r
    xs = locked_axis(x_lock, g)
    ys = locked_axis(y_lock, g)
    zs = np.arange(r, T - r + 1e-12, g)
    A = np.array([[x, y, z] for x in xs for y in ys for z in zs], dtype=float)
    return A[in_strip(A[:, 0], A[:, 1], x_lock, y_lock, rad_lim)]


def skin_masks(A, x_lock, y_lock, rad_lim, r):
    g = 2.0 * r
    ax = np.abs(A[:, 0])
    ay = np.abs(A[:, 1])
    lock_ix = np.abs(ax - x_lock) < 1e-9
    lock_crown = np.abs(ay - y_lock) < 1e-9
    lock_arc = np.hypot(A[:, 0], A[:, 1]) >= rad_lim - 0.5 * g - 1e-9
    return lock_ix, lock_crown, lock_arc


def shake(P, lock_ix, lock_crown, lock_arc, r, rng, amp_frac):
    amp = amp_frac * 2.0 * r
    free_x = ~(lock_ix | lock_arc)
    free_y = ~(lock_crown | lock_arc)
    nx = int(free_x.sum())
    ny = int(free_y.sum())
    if nx:
        P[free_x, 0] += rng.uniform(-amp, amp, size=nx)
    if ny:
        P[free_y, 1] += rng.uniform(-amp, amp, size=ny)
    P[:, 2] += rng.uniform(-amp, amp, size=len(P))
    return P


def pack(r, seed):
    global CAPTURE
    CAPTURE = 0.1 * r
    x_lock = XIN - r
    y_lock = Y_PLATE - r
    rad_lim = RD - r
    v_sph = (4.0 / 3.0) * np.pi * r**3
    rng = np.random.default_rng(seed)

    P = lattice(r, x_lock, y_lock, rad_lim)
    lock_ix, lock_crown, lock_arc = skin_masks(P, x_lock, y_lock, rad_lim, r)
    x0, y0 = P[:, 0].copy(), P[:, 1].copy()
    print(
        f"R={r*1e3:.6f} mm  lattice n={len(P)}  "
        f"lock ix={int(lock_ix.sum())} crown={int(lock_crown.sum())} arc={int(lock_arc.sum())}",
        flush=True,
    )

    def proj(Q):
        # 圆弧锁也钉住 xy
        project(Q, lock_ix | lock_arc, lock_crown | lock_arc, x0, y0, x_lock, y_lock, rad_lim, r)
        Q[lock_arc, 0] = x0[lock_arc]
        Q[lock_arc, 1] = y0[lock_arc]
        return Q

    # 大扰动多轮打乱晶格，保持等径密堆积（接近原 ledge 密度）
    for round_i, amp in enumerate((0.35, 0.30, 0.25, 0.18, 0.10)):
        P = shake(P, lock_ix, lock_crown, lock_arc, r, rng, amp_frac=amp)
        proj(P)
        it, ov = push_apart(P, proj, r, 1e-9 * r, 5000)
        print(f"  disorder {round_i} amp={amp:.2f} it={it} ov={ov*1e6:.4f} um", flush=True)

    moved = 0
    for i in range(len(P)):
        if lock_ix[i] or lock_arc[i]:
            continue
        gap = XIN - (abs(P[i, 0]) + r)
        if 1e-12 < gap <= CAPTURE + 1e-12:
            P[i, 0] = np.sign(P[i, 0] if P[i, 0] != 0 else 1.0) * x_lock
            lock_ix[i] = True
            x0[i] = P[i, 0]
            moved += 1
    print(f"nudge interface {moved}", flush=True)

    it, ov = push_apart(P, proj, r, 1e-9 * r, 3000, rb=2)
    print(f"final push it={it} ov={ov*1e6:.4f} um", flush=True)
    if ov > 1e-6 * r:
        raise SystemExit(f"仍有重叠 {ov*1e6:.3f} um")
    if not in_strip(P[:, 0], P[:, 1], x_lock, y_lock, rad_lim).all():
        raise SystemExit("有球离开颗粒带")

    phi = len(P) * v_sph / dem_volume()
    print(
        f"n={len(P)}  phi={phi:.4f}  "
        f"x[{P[:,0].min()*1e3:.3f},{P[:,0].max()*1e3:.3f}]  "
        f"y[{P[:,1].min()*1e3:.3f},{P[:,1].max()*1e3:.3f}]",
        flush=True,
    )
    return P, r, x_lock, y_lock


def apply_contact_and_type(kw, calulation_type: int, step: int):
    for k, L in enumerate(kw):
        if L.startswith("*CalulationType"):
            kw[k + 1] = str(calulation_type)
        if L.startswith("*step"):
            kw[k] = f"*step {step}"
        if L.startswith("*OutResultFileFrequency") or L.startswith("*OutContinuumStresFileFrequency"):
            kw[k + 1] = "50000"
        if L.startswith("*FixBoundary=plate_top") and kw[k + 1].startswith("2,"):
            kw[k + 1] = "2,-0.05,-1,-2,-3,-4,-5,"
        if L.startswith("*DectionContactForce"):
            kw[k + 1] = "1"

    # 插入/替换 ContactDetectionAlgorithm 24
    if any(L.startswith("*ContactDetectionAlgorithm") for L in kw):
        i = next(k for k, L in enumerate(kw) if L.startswith("*ContactDetectionAlgorithm"))
        kw[i + 1] = "24"
    else:
        i = next(k for k, L in enumerate(kw) if L.startswith("*DectionContactForce"))
        kw[i + 2 : i + 2] = ["*ContactDetectionAlgorithm", "24"]

    # 双板监测
    kmon = next(k for k, L in enumerate(kw) if L.startswith("*MonitorNode=plate_top"))
    if not any(L.startswith("*MonitorNode=plate_bot") for L in kw):
        kw[kmon + 2 : kmon + 2] = [
            "*MonitorNode=plate_bot",
            "1,-1,-2,-3,-4,-5,-6,-7,",
        ]
    return kw


def write_inp(P, r, tag, note, path: Path, *, calulation_type: int, step: int, head_extra: str):
    lines = MESH.read_text(encoding="utf-8").split("\n")
    drop_block(lines, "*ELEMENT, type=C3D4, ELSET=dem_strip")
    drop_block(lines, "*ELSET,ELSET=dem_strip")
    drop_block(lines, "*NSET,NSET=dem_strip")
    while lines and lines[-1] == "":
        lines.pop()

    kw = keywords_from_edge()
    j = next(k for k, L in enumerate(kw) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{r:.13g},0,0,0,0,0,-9," for p in P]
    kw[j + 2 : j + 2] = ["*ParticleElement"] + body
    kw = apply_contact_and_type(kw, calulation_type, step)

    joined = "\n".join(kw)
    if f"*CalulationType\n{calulation_type}\n" not in joined:
        raise SystemExit("计算类型写入失败")
    if "\n2,-0.05," not in joined or "5e+07" not in joined:
        raise SystemExit("速度或 kn 变了")
    if "*DectionContactForce\n1\n" not in joined or "*ContactDetectionAlgorithm\n24\n" not in joined:
        raise SystemExit("接触卡未写成 1+24")
    if f"*step {step}" not in joined:
        raise SystemExit("步数写入失败")

    phi = len(P) * (4.0 / 3.0) * np.pi * r**3 / dem_volume()
    head = (
        f"// ledge 外置不规则单分散密堆积 {tag} n={len(P)} phi={phi:.4f} 步数 {step}\n"
        f"// xin=3.75 mm，压板 y=±24.75 mm；{note}\n"
        f"// 布球：外置等径密铺后大扰动打乱（不规则单分散）；材料同 brazil_i_edge（kn=5e7 v=2.2 sig_t=5e6）\n"
        f"// 接触：DectionContactForce 1，算法 24；计算类型 {calulation_type}；顶板 -0.05 m/s\n"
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
    P, r, _, _ = pack(r, seed)
    write_inp(
        P,
        r,
        tag,
        note,
        OUT_DIR / f"brazil_vstrip_ledge_{tag}.inp",
        calulation_type=1,
        step=200000,
        head_extra="// 本机短程接触验收。通过后再用类型 11 完整算\n",
    )
    write_inp(
        P,
        r,
        tag,
        note,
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
