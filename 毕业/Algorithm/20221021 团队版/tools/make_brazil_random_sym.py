# 巴西劈裂「预分区共生」随机排布版：DEM 条带改用显式随机颗粒（*ParticleElement），
# 去掉 dem_strip 四面体，左右 FEM 扇 + 上下压板保留。
#
# 为什么要显式颗粒：
#   新版(10-02) *MaterialSph + *excavate 的规则点阵按「整球入域」自选排布，最外列球心
#   停在 ±8.25 mm、外表面 ±9.0 mm，与 FEM 界面(±9.56)始终差 0.75 mm 以上，
#   FEM 面粘结建不起来（实测 9.56/9.75/9.76 三档分别为 533/537/0 根，且全部来自压板）。
#   显式颗粒可以自己定最外层球心，把界面接触做实。
#
# 关键安全约束：**不做嵌入**。
#   v=2.2 的面粘结是「位移弹簧」，初始重叠不产生力；但如果某颗球没建成键而又是罚接触，
#   初始重叠 δ 会立刻给出 kn*δ 的力（kn=5e7, δ=0.19mm → 9500 N，相对 4.4e-6 kg 的球
#   是灾难性的）。所以最外层球一律取**外表面正好相切**（净重叠 0），
#   建键则位移弹簧不受力，不建键则罚接触也不受力。
#
# 用法: python tools/make_brazil_random_sym.py [seed] [nstep] [phi]
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_symbiotic.inp"

RD = 0.0255          # 圆盘半径
T = 0.026            # 厚度
BAND = 0.00976       # FEM / DEM 界面 x —— 必须与源网格 2026-10-02/brazil_symbiotic.inp 一致（实测节点在 ±0.00976）
R = 0.00075          # 颗粒半径 (dx=1.5mm)
PW = 0.004428        # 压板半宽 (20 deg)
PLATE_IN = RD - R    # 压板内表面 y = 24.75 mm
RAD_LIM = RD - R     # 球心径向上限，保证不外露自由面
OV_TOL = 1e-4 * R

X_SKIN = BAND - R        # 侧向皮肤球心 x，外表面正好落在 FEM 界面上
Y_SKIN = PLATE_IN - R    # 压板皮肤球心 y，外表面正好落在压板内表面上


def region_ok(p):
    rs = R
    return (np.hypot(p[:, 0], p[:, 1]) <= RAD_LIM + 1e-15) & \
           (np.abs(p[:, 0]) <= X_SKIN + 1e-15) & \
           (np.abs(p[:, 1]) <= Y_SKIN + 1e-15) & \
           (p[:, 2] >= rs - 1e-15) & (p[:, 2] <= T - rs + 1e-15)


def project_free(p):
    """自由球：全部三个方向可动，投回区域。"""
    rho = np.hypot(p[:, 0], p[:, 1])
    k = rho > RAD_LIM
    if k.any():
        s = RAD_LIM / rho[k]
        p[k, 0] *= s
        p[k, 1] *= s
    np.clip(p[:, 0], -X_SKIN, X_SKIN, out=p[:, 0])
    np.clip(p[:, 1], -Y_SKIN, Y_SKIN, out=p[:, 1])
    np.clip(p[:, 2], R, T - R, out=p[:, 2])


def project_skin_x(p):
    """侧向皮肤：x 锁定在 ±X_SKIN，只放开 y,z。"""
    rho = np.hypot(p[:, 0], p[:, 1])
    lim = np.sqrt(np.maximum(RAD_LIM ** 2 - p[:, 0] ** 2, 0.0))
    k = rho > RAD_LIM
    if k.any():
        s = lim[k] / np.abs(p[k, 1])
        p[k, 1] *= s
    np.clip(p[:, 1], -lim, lim, out=p[:, 1])
    np.clip(p[:, 2], R, T - R, out=p[:, 2])


def project_skin_y(p):
    """压板皮肤：y 锁定在 ±Y_SKIN，只放开 x,z。"""
    lim = np.sqrt(np.maximum(RAD_LIM ** 2 - p[:, 1] ** 2, 0.0))
    np.clip(p[:, 0], -np.minimum(lim, PW), np.minimum(lim, PW), out=p[:, 0])
    np.clip(p[:, 2], R, T - R, out=p[:, 2])


def relax(mov, mov_proj, fix, tol, itmax, rs=R, rb=8, verbose=False):
    """mov 可动、fix 固定。KD 树每 rb 次迭代重建一次（配 15% 余量），否则太慢。"""
    nm = len(mov)
    search = 2 * rs * 1.15
    tree = None
    ov_max = 0.0
    for it in range(itmax):
        allp = np.vstack([mov, fix]) if (fix is not None and len(fix)) else mov
        if tree is None or it % rb == 0:
            tree = cKDTree(allp)
            pr = tree.query_pairs(search, output_type="ndarray")
            pr = pr[pr[:, 0] < nm]            # 至少一端可动
        if len(pr) == 0:
            return it, 0.0
        d = allp[pr[:, 1]] - allp[pr[:, 0]]
        dist = np.linalg.norm(d, axis=1)
        ov = 2 * rs - dist
        m = ov > 0
        if not m.any():
            ov_max = 0.0
            if rs >= R - 1e-15:
                return it, 0.0
            continue
        ov_max = ov.max()
        if ov_max < tol and rs >= R - 1e-15:
            return it, max(ov_max, 0.0)
        pr, d, dist, ov = pr[m], d[m], dist[m], ov[m]
        both = pr[:, 1] < nm
        f = np.where(both, 0.5, 1.0)
        disp = (f * 1.02 * ov / dist)[:, None] * d
        np.add.at(mov, pr[:, 0], -disp)
        sub = pr[:, 1][both]
        if len(sub):
            np.add.at(mov, sub, disp[both])
        mov_proj(mov)
        if verbose and it % 500 == 0:
            print(f"    it={it} ov/r={ov_max/rs:.2e}", flush=True)
    return itmax, ov_max


def build_skin(rng):
    """两层皮肤：侧向贴 FEM 界面，上下贴压板。全部相切、零重叠。"""
    s = 2 * R * 1.20
    jit = s * 0.10
    out = []

    ylim = math.sqrt(max(RAD_LIM ** 2 - X_SKIN ** 2, 0.0))
    ys = np.arange(-ylim, ylim + 1e-12, s)
    zs = np.arange(R, T - R + 1e-12, s)
    for sx in (-1.0, 1.0):
        for y in ys:
            for z in zs:
                out.append([sx * X_SKIN, y, z])
    side = np.array(out)
    side[:, 1:] += rng.uniform(-jit, jit, size=(len(side), 2))
    project_skin_x(side)

    xlim = min(PW, math.sqrt(max(RAD_LIM ** 2 - Y_SKIN ** 2, 0.0)))
    xs = np.arange(-xlim, xlim + 1e-12, s)
    zs = np.arange(R, T - R + 1e-12, s)
    out = []
    for sy in (-1.0, 1.0):
        for x in xs:
            for z in zs:
                out.append([x, sy * Y_SKIN, z])
    plate = np.array(out)
    plate[:, [0, 2]] += rng.uniform(-jit, jit, size=(len(plate), 2))
    project_skin_y(plate)

    return side, plate


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nstep = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    # 0.5236 = 简单立方点阵的固相率（规则点阵 dx=2r 即为此值），
    # 取同样值才能和已有标定（kn/kt/sig_t）保持可比。
    phi = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5236

    rng = np.random.default_rng(seed)
    side, plate = build_skin(rng)
    skin = np.vstack([side, plate])

    vp = 4.0 / 3.0 * math.pi * R ** 3
    # 区域体积（Monte Carlo）
    mc = rng.uniform(-1, 1, size=(400000, 3)) * np.array([X_SKIN, Y_SKIN, T / 2 - R])
    mc[:, 2] += T / 2
    vol = np.mean(region_ok(mc)) * (2 * X_SKIN) * (2 * Y_SKIN) * (T - 2 * R)
    n_int = max(int(round(phi * vol / vp)) - len(skin), 0)
    print(f"region vol = {vol*1e9:.1f} mm^3 -> interior target {n_int}")

    # 内部：抖动点阵起步（起点几乎无重叠，收敛快；纯随机起点在受限区里松弛不到无重叠）。
    # 点阵 dx=2r 的固相率正好是 0.5236，与规则点阵算例可比；抖动只为打散规则的劈裂面。
    g = 2 * R
    gx = np.arange(-X_SKIN, X_SKIN + 1e-12, g)
    gy = np.arange(-Y_SKIN, Y_SKIN + 1e-12, g)
    gz = np.arange(R, T - R + 1e-12, g)
    G = np.array([[a, b, c] for a in gx for b in gy for c in gz])
    G = G[region_ok(G)]
    # 皮肤层正好落在点阵格点上，必须先把与皮肤冲突的点剔掉，否则初始重叠巨大
    near = cKDTree(skin).query_ball_point(G, 2 * R * 1.02)
    keep = np.array([len(b) == 0 for b in near])
    print(f"lattice in region {len(G)} -> 去掉与皮肤冲突的 {int((~keep).sum())} 颗")
    G = G[keep]
    G = G + rng.uniform(-0.10 * g, 0.10 * g, size=G.shape)
    project_free(G)
    print(f"jittered lattice: {len(G)} (target interior {n_int})")
    it, ov = relax(G, project_free, skin, OV_TOL, 8000, rs=R, rb=6, verbose=True)
    print(f"  relax it={it} max_ov/r={ov/R:.2e}", flush=True)
    # 收尾：rb=1（每步重建 KD 树）把残余重叠压到真正可忽略
    it, ov = relax(G, project_free, skin, 1e-7 * R, 4000, rs=R, rb=1)
    print(f"  polish it={it} max_ov={ov*1e6:.4f} um", flush=True)
    if ov >= OV_TOL:
        raise SystemExit(f"packing not converged: max overlap {ov/R:.2e} r")
    pts = G

    allp = np.vstack([pts, skin])
    d = cKDTree(allp).query_pairs(2 * R, output_type="ndarray")
    phi_real = len(allp) * vp / vol
    print(f"total {len(allp)} (interior {len(pts)} + skin {len(skin)}) phi={phi_real:.4f}")
    print(f"min gap = {(np.linalg.norm(allp[d[:,1]]-allp[d[:,0]],axis=1).min()-2*R):.3e} m (negative=overlap)")

    cache = ROOT / "geo" / f"brazil_random_sym_s{seed}.npy"
    np.save(cache, allp)
    print(f"packing saved: {cache.name}")

    write_inp(allp, seed, nstep)


def project_all(P, ns, np_):
    """按组投影：前 ns 个是侧向皮肤(x 锁定)，接着 np_ 个是压板皮肤(y 锁定)，其余自由。
    组内 x/y 锁定值本身不动，所以与 FEM 界面、压板的相切关系保持不变。"""
    p = P[:ns]
    lim = np.sqrt(np.maximum(RAD_LIM ** 2 - p[:, 0] ** 2, 0.0))
    k = np.abs(p[:, 1]) > lim
    if k.any():
        p[k, 1] = np.clip(p[k, 1], -lim[k], lim[k])
    np.clip(p[:, 2], R, T - R, out=p[:, 2])

    q = P[ns:ns + np_]
    lim = np.sqrt(np.maximum(RAD_LIM ** 2 - q[:, 1] ** 2, 0.0))
    xl = np.minimum(lim, PW)
    np.clip(q[:, 0], -xl, xl, out=q[:, 0])
    np.clip(q[:, 2], R, T - R, out=q[:, 2])

    project_free(P[ns + np_:])


def polish_all(P, ns, np_, tol=1e-7 * R, itmax=6000):
    """统一松弛（含皮肤–皮肤对）——皮肤在其平面内可动，锁定方向不动。"""
    search = 2 * R * 1.15
    proj = lambda A: project_all(A, ns, np_)
    for it in range(itmax):
        pr = cKDTree(P).query_pairs(search, output_type="ndarray")
        if len(pr) == 0:
            return it, 0.0
        d = P[pr[:, 1]] - P[pr[:, 0]]
        dist = np.linalg.norm(d, axis=1)
        ov = 2 * R - dist
        m = ov > 0
        if not m.any():
            return it, 0.0
        ov_max = ov.max()
        if ov_max < tol:
            return it, ov_max
        pr, d, dist, ov = pr[m], d[m], dist[m], ov[m]
        disp = (0.5 * 1.02 * ov / dist)[:, None] * d
        np.add.at(P, pr[:, 0], -disp)
        np.add.at(P, pr[:, 1], disp)
        proj(P)
    return itmax, ov.max()


def write_inp(pts, seed, nstep):
    lines = SRC.read_text(encoding="utf-8").split("\n")

    def block(name):
        i = next(k for k, L in enumerate(lines) if L.startswith(name))
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        return i, j

    # 1) 删掉 dem_strip 的单元块
    i, j = next((k for k, L in enumerate(lines)
                 if L.startswith("*ELEMENT") and "dem_strip" in L), None), None
    j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
    del lines[i:j]

    # 2) 删掉 dem_strip 的 ELSET / NSET / Material 块
    for name in ("*ELSET,ELSET=dem_strip", "*NSET,NSET=dem_strip", "*Material=dem_strip"):
        i = next(k for k, L in enumerate(lines) if L.startswith(name))
        j = next(k for k in range(i + 1, len(lines)) if lines[k].startswith("*"))
        del lines[i:j]

    # 3) MaterialSph -> MaterialParticle（不再绑定 elset）
    i = next(k for k, L in enumerate(lines) if L.startswith("*MaterialSph"))
    lines[i] = "*MaterialParticle"

    # 4) 去掉 *excavate；*ParticleElement 必须放在 *Begin 之前（对照 dem_rbts_v025_init.inp），
    #    放在 *Begin 之后求解器读不到颗粒（实测颗粒总数 0）。
    i = next(k for k, L in enumerate(lines) if L.startswith("*excavate"))
    del lines[i]
    j = next(k for k, L in enumerate(lines) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R},0,0,0,0,0,-9," for p in pts]
    lines[j + 2:j + 2] = ["*ParticleElement"] + body

    # 5) 步数
    k = next(k for k, L in enumerate(lines) if L.startswith("*step"))
    lines[k] = f"*step {nstep}"

    # 6) 头部注释
    head = (f"// 巴西劈裂预分区共生 · 随机排布 seed={seed} r={R*1e3:.2f}mm "
            f"n={len(pts)} (内部 + 侧向/压板皮肤)；条带四面体已移除，DEM 全为显式颗粒\n"
            f"// 皮肤球外表面与 FEM 界面(|x|={BAND*1e3:.2f}mm)、压板内表面(|y|={PLATE_IN*1e3:.3f}mm) 相切，净重叠 0\n")
    lines[0] = head + lines[0]

    dst = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / f"brazil_rsym_s{seed}.inp"
    dst.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print(f"written {dst.name}: particles {len(pts)} step {nstep}")


if __name__ == "__main__":
    main()
