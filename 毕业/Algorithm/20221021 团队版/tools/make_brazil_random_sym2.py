# 巴西劈裂「预分区共生」随机排布 v2 —— 在 v1 基础上修两个致命缺陷。
#
# v1 (brazil_rsym_s1) 实测暴露的问题：
#   D1 皮肤层内部残存重叠 0.0347 mm -> step 5000 出现 26 m/s 热点（速度 TOP15 与重叠
#      TOP10 完全重合）。原因：v1 的 relax 只处理 (mov vs fix)，从没处理 skin vs skin。
#   D2 宏观刚度只有旧规则点阵基准的 ~1/13。原因：随机排布里 57% 的键是「隔着间隙的软键」
#      （真实接触配位数只有 2.72，13% 的球完全悬空），而
#      k_bond(1.41e5) 只有 kn(5e7) 的 0.3%。规则点阵 dx=2r 天生全部相切，所以硬。
#
# v2 的对策：
#   - 目标距离不再是「>= 2r」而是「== 2r + TGAP」（TGAP=0.1 um，既保证初始零接触力，
#     又保证加载一启动就立刻进入真实接触，走 kn 而不是走软键）。
#   - 用 KNN(k) 图的边作为「应当成为接触」的目标，迭代把 dist 调向 2r+TGAP -> jammed。
#   - 全体（含皮肤）统一松弛，皮肤只在自身平面内微动、锁定方向不动，天然消掉 skin-skin 重叠。
#   - 固相率提高到 0.60：r=0.75mm 的随机密堆积要撑起 k=6 的切接触网络需要这个量级。
#
# 用法: python tools/make_brazil_random_sym2.py [seed] [nstep] [phi] [k]
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "brazil_symbiotic.inp"

RD = 0.0255
T = 0.026
BAND = 0.00976      # 必须与源网格一致（实测节点在 ±0.00976）
R = 0.00075
PW = 0.004428
PLATE_IN = RD - R
RAD_LIM = RD - R
TGAP = 1e-7         # 目标间隙 0.1 um（0.000133 r）

X_SKIN = BAND - R
Y_SKIN = PLATE_IN - R


# ---------------------------------------------------------------- 区域与投影
def region_ok(p):
    return (np.hypot(p[:, 0], p[:, 1]) <= RAD_LIM + 1e-15) & \
           (np.abs(p[:, 0]) <= X_SKIN + 1e-15) & \
           (np.abs(p[:, 1]) <= Y_SKIN + 1e-15) & \
           (p[:, 2] >= R - 1e-15) & (p[:, 2] <= T - R + 1e-15)


def project_free(p):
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
    rho = np.hypot(p[:, 0], p[:, 1])
    lim = np.sqrt(np.maximum(RAD_LIM ** 2 - p[:, 0] ** 2, 0.0))
    k = rho > RAD_LIM
    if k.any():
        s = lim[k] / np.abs(p[k, 1])
        p[k, 1] *= s
    np.clip(p[:, 1], -lim, lim, out=p[:, 1])
    np.clip(p[:, 2], R, T - R, out=p[:, 2])


def project_skin_y(p):
    lim = np.sqrt(np.maximum(RAD_LIM ** 2 - p[:, 1] ** 2, 0.0))
    xl = np.minimum(lim, PW)
    np.clip(p[:, 0], -xl, xl, out=p[:, 0])
    np.clip(p[:, 2], R, T - R, out=p[:, 2])


def project_all(P, ns, np_):
    """前 ns 个=侧向皮肤(x 锁)，接着 np_ 个=压板皮肤(y 锁)，其余自由。"""
    project_skin_x(P[:ns])
    project_skin_y(P[ns:ns + np_])
    project_free(P[ns + np_:])


# ---------------------------------------------------------------- 松弛
def push_apart(P, proj, tol, itmax, rb=6, verbose=False):
    """消重叠：所有 dist<2r 的对推开到 2r。
    每步都重建 KD 树太慢（8000 颗时单次 ~0.15s），改为每 rb 步重建一次并配 10% 搜索余量；
    最后一段调用方会用 rb=1 复核，保证结论严格。"""
    search = 2 * R * 1.10
    tree = None
    pairs = None
    for it in range(itmax):
        if tree is None or it % rb == 0:
            tree = cKDTree(P)
            pairs = tree.query_pairs(search, output_type="ndarray")
        if len(pairs) == 0:
            return it, 0.0
        d = P[pairs[:, 1]] - P[pairs[:, 0]]
        dist = np.linalg.norm(d, axis=1)
        ov = 2 * R - dist
        m = ov > 0
        if not m.any():
            return it, 0.0
        if ov.max() < tol:
            return it, ov.max()
        pr, d, dist, ov = pairs[m], d[m], dist[m], ov[m]
        disp = (0.5 * 1.02 * ov / dist)[:, None] * d
        np.add.at(P, pr[:, 0], -disp)
        np.add.at(P, pr[:, 1], disp)
        proj(P)
        if verbose and it % 400 == 0:
            print(f"      push it={it} ov={ov.max()*1e6:.4f} um", flush=True)
    # 收尾：search 余量都省掉，直接用精确 2r 复核
    search = 2 * R
    tree = cKDTree(P)
    pr = tree.query_pairs(search, output_type="ndarray")
    if len(pr) == 0:
        return itmax, 0.0
    ov = 2 * R - np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)
    return itmax, float(ov.max())


def knn_edges(P, k):
    tree = cKDTree(P)
    _, idx = tree.query(P, k=k + 1)
    n = len(P)
    a = np.repeat(np.arange(n), k)
    b = idx[:, 1:].ravel()
    pairs = np.stack([np.minimum(a, b), np.maximum(a, b)], 1)
    return np.unique(pairs, axis=0)


def densify(P, proj, gmax=0.25 * R, itmax=4000, step=0.25, tol=1e-8, rb=6, verbose=False):
    """单次遍历同时做两件事（都在同一张邻接表上，避免反复重建 KD 树）：
         dist < 2r            -> 推到 2r（消重叠）
         2r <= dist <= 2r+gmax -> 拉到 2r+TGAP（把「已能建键但还没接触」的对变成真接触）
    不处理相距更远的对 —— 那些本来就不会建键，硬拉会人为制造团簇+空洞。"""
    tgt = 2 * R + TGAP
    pull_lim = 2 * R + gmax
    tree = None
    pr = None
    for it in range(itmax):
        if tree is None or it % rb == 0:
            tree = cKDTree(P)
            pr = tree.query_pairs(pull_lim, output_type="ndarray")
        if len(pr) == 0:
            return it, 0.0
        d = P[pr[:, 1]] - P[pr[:, 0]]
        dist = np.linalg.norm(d, axis=1)
        goal = np.where(dist < 2 * R, 2 * R, tgt)
        err = dist - goal
        emax = np.abs(err).max()
        if emax < tol:
            return it, emax
        mv = np.clip(step * err, -0.2 * R, 0.2 * R)
        disp = (0.5 * mv / dist)[:, None] * d
        np.add.at(P, pr[:, 0], disp)
        np.add.at(P, pr[:, 1], -disp)
        proj(P)
        if verbose and it % 200 == 0:
            print(f"      densify it={it} |err|max={emax*1e6:.3f} um", flush=True)
    # 精确复核
    pr = cKDTree(P).query_pairs(2 * R, output_type="ndarray")
    if len(pr) == 0:
        return itmax, 0.0
    return itmax, float((2 * R - np.linalg.norm(P[pr[:, 1]] - P[pr[:, 0]], axis=1)).max())


# ---------------------------------------------------------------- 皮肤 + 内部
def build_skin(rng):
    s = 2 * R * 1.20
    jit = s * 0.10
    ylim = math.sqrt(max(RAD_LIM ** 2 - X_SKIN ** 2, 0.0))
    ys = np.arange(-ylim, ylim + 1e-12, s)
    zs = np.arange(R, T - R + 1e-12, s)
    out = []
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


def net_report(tag, P):
    n = len(P)
    tree = cKDTree(P)
    pr = tree.query_pairs(2 * R * 1.1, output_type="ndarray")
    d = P[pr[:, 1]] - P[pr[:, 0]]
    dist = np.linalg.norm(d, axis=1)
    near = dist <= 2 * R + 0.1 * R          # 求解器会建键的范围(实测捕获间隙 = 0.1 r)
    touch = dist <= 2 * R + 1e-9            # 严格意义的真实接触（容差 1 nm）
    cn = np.zeros(n, int)
    np.add.at(cn, pr[:, 0], 1)
    np.add.at(cn, pr[:, 1], 1)
    cnc = np.zeros(n, int)
    np.add.at(cnc, pr[near, 0], 1)
    np.add.at(cnc, pr[near, 1], 1)
    ctc = np.zeros(n, int)
    np.add.at(ctc, pr[touch, 0], 1)
    np.add.at(ctc, pr[touch, 1], 1)
    ov = (2 * R - dist).max()
    print(f"  [{tag}] n={n}\n"
          f"      近键对(dist<=2.1r)={int(near.sum())}  网络配位数={cn.mean():.2f}\n"
          f"      准接触配位数(<=2.1r)={cnc.mean():.2f}  孤立={int((cnc==0).sum())}\n"
          f"      严格接触配位数(<=2r) ={ctc.mean():.2f}  <- 决定宏观刚度的关键指标\n"
          f"      最大重叠={ov*1e6:.4f} um")
    return float(ov)


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    nstep = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    phi = float(sys.argv[3]) if len(sys.argv) > 3 else 0.60
    k = int(sys.argv[4]) if len(sys.argv) > 4 else 6

    rng = np.random.default_rng(seed)
    side, plate = build_skin(rng)
    ns, npf = len(side), len(plate)
    skin = np.vstack([side, plate])
    print(f"skin: side={ns} plate={npf}", flush=True)

    vp = 4.0 / 3.0 * math.pi * R ** 3
    mc = rng.uniform(-1, 1, size=(400000, 3)) * np.array([X_SKIN, Y_SKIN, T / 2 - R])
    mc[:, 2] += T / 2
    vol = np.mean(region_ok(mc)) * (2 * X_SKIN) * (2 * Y_SKIN) * (T - 2 * R)
    n_int = max(int(round(phi * vol / vp)) - len(skin), 0)
    print(f"region vol = {vol*1e9:.1f} mm^3  phi={phi} -> interior target {n_int}", flush=True)

    # 起点：抖动点阵。注意 g 必须**小于** 2r（压缩起始），否则点阵等间距 2r 的候选点数
    # 刚好等于简单立方密度(0.5236)，永远到不了目标固相率；而松弛到「不重叠」之后
    # 这些被迫散开的球会大量停在 dist=2r 上，这正是我们要的 jammed 切接触网络。
    def sites_for(g):
        gx = np.arange(-X_SKIN, X_SKIN + 1e-12, g)
        gy = np.arange(-Y_SKIN, Y_SKIN + 1e-12, g)
        gz = np.arange(R, T - R + 1e-12, g)
        A = np.array([[a, b, c] for a in gx for b in gy for c in gz])
        A = A[region_ok(A)]
        near = cKDTree(skin).query_ball_point(A, 2 * R * 1.02)
        A = A[np.array([len(q) == 0 for q in near])]
        return A

    g = 2 * R
    A = sites_for(g)
    for _ in range(4):
        if abs(len(A) - n_int) <= max(8, 0.004 * n_int):
            break
        g *= (len(A) / max(n_int, 1)) ** (1.0 / 3.0)
        A = sites_for(g)
    print(f"lattice g={g*1e3:.4f} mm -> interior {len(A)} (target {n_int})", flush=True)
    G = A
    if len(G) > n_int:
        G = G[rng.permutation(len(G))[:n_int]]
    # 抖动幅度必须远小于求解器的键捕获间隙(0.1 r)。v1 取 ±0.10g(=0.2r) 太大，
    # 把大部分相邻对抖到 2r+0.2r 之外 -> 全部退化成无接触支撑的软键 -> 宏观刚度掉到 1/13。
    jit = float(sys.argv[6]) if len(sys.argv) > 6 else 0.02
    print(f"jitter = ±{jit:g}*g (捕获间隙 =0.1 r = {0.1*R*1e6:.1f} um, "
          f"抖动引入的最坏相对位移 = {2*jit*g*1e6:.1f} um)", flush=True)
    G = G + rng.uniform(-jit * g, jit * g, size=G.shape)
    project_free(G)
    print(f"start interior = {len(G)}", flush=True)

    P = np.vstack([G, side, plate])
    proj = lambda A: project_all(A, ns, npf)

    print("--- stage 1: 消重叠 ---", flush=True)
    it, ov = push_apart(P, proj, 1e-9 * R, 4000, rb=6, verbose=True)
    print(f"  push it={it} ov={ov*1e6:.4f} um", flush=True)
    net_report("消重叠后(未做 jammed 化)", P)
    np.save(ROOT / "geo" / f"brazil_random_sym_s{seed}_stage1.npy", P)

    ndens = int(sys.argv[5]) if len(sys.argv) > 5 else 3000
    if ndens > 0:
        print(f"--- stage 2: 近邻补切(itmax={ndens}) ---", flush=True)
        it, emax = densify(P, proj, itmax=ndens, verbose=True)
        print(f"  densify it={it} |err|max={emax*1e6:.3f} um", flush=True)
        net_report("jammed 化后", P)

    print("--- stage 3: 收尾消重叠 ---", flush=True)
    it, ov = push_apart(P, proj, 1e-9 * R, 3000, rb=1, verbose=True)
    print(f"  push it={it} ov={ov*1e6:.4f} um", flush=True)
    ov = net_report("最终", P)
    if ov > 1e-9:
        raise SystemExit(f"仍有重叠 {ov*1e6:.4f} um，放弃")

    if not region_ok(P).all():
        raise SystemExit("有球越界")

    vp_tot = len(P) * vp / vol
    print(f"最终 phi = {vp_tot:.4f}", flush=True)

    cache = ROOT / "geo" / f"brazil_random_sym_s{seed}.npy"
    np.save(cache, P)
    print(f"packing saved: {cache.name}", flush=True)
    write_inp(P, seed, nstep)


def write_inp(pts, seed, nstep):
    """由 2026-10-02 的 brazil_symbiotic.inp 派生：删条带单元 -> 显式 *ParticleElement。
    （write_inp 的坑：*ParticleElement 必须放在 *Begin 之前，否则求解器读不到颗粒。）"""
    lines = SRC.read_text(encoding="utf-8").split("\n")

    # 1) 删掉 dem_strip 的单元块
    i = next(k for k, L in enumerate(lines)
             if L.startswith("*ELEMENT") and "dem_strip" in L)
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
    # 第 11 列 = zeta，必须与对照基准 Case C 一致（0.8）；源网格里是 0.3
    v = lines[i + 1].rstrip(",").split(",")
    if len(v) >= 11:
        print(f"  zeta: {v[10]} -> 0.8", flush=True)
        v[10] = "0.8"
        lines[i + 1] = ",".join(v) + ","

    # 4) 去掉 *excavate，并在 *MaterialParticle 之后插入 *ParticleElement
    i = next(k for k, L in enumerate(lines) if L.startswith("*excavate"))
    del lines[i]
    j = next(k for k, L in enumerate(lines) if L.startswith("*MaterialParticle"))
    body = [f"{p[0]:.10f},{p[1]:.10f},{p[2]:.10f},{R},0,0,0,0,0,-9," for p in pts]
    lines[j + 2:j + 2] = ["*ParticleElement"] + body

    # 5) 步数
    k = next(k for k, L in enumerate(lines) if L.startswith("*step"))
    lines[k] = f"*step {nstep}"

    head = (f"// 巴西劈裂预分区共生 · 随机排布 v2 seed={seed} r={R*1e3:.2f}mm n={len(pts)}\n"
            f"// v2 修正：jammed 切接触网络(KNN 拉到 2r+{TGAP*1e6:.1f}um) + 皮肤层统一松弛(消 skin-skin 重叠)\n")
    lines[0] = head + lines[0]

    dst = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / f"brazil_rsym_s{seed}.inp"
    dst.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print(f"written {dst.name}: particles {len(pts)} step {nstep}", flush=True)


if __name__ == "__main__":
    main()
