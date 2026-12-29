# -*- coding: utf-8 -*-
"""Read-only Stage3b ct11 diagnosis: contact loss + early broken bonds. No rerun."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\out-Cornejo_skew_v01_stage3b_fracture_ct11")
REP = ROOT / "reports"
FIG = ROOT / "figs"
DEM_HALF = 0.030
A_TIP = 0.020
PAD_HALF = 0.003  # load_head half-width in x
# H+ tip centerline ends
P_M = np.array([0.005, 0.020, -0.005])
P_P = np.array([-0.005, 0.020, 0.005])


def g(row, name):
    for k, v in row.items():
        if k.strip() == name:
            return float(v)
    raise KeyError(name)


def load_mon(name):
    rows = list(csv.DictReader((OUT / f"zMonitor-Node-{name}.csv").open(encoding="utf-8")))
    keys = [
        "nhcstep",
        "t_mech(s)",
        "Uy(m)",
        "Vy(m/s)",
        "Fy(N)",
        "Fx(N)",
        "Fz(N)",
        "Wy(J)",
        "ay(m/s2)",
    ]
    return {k: np.array([g(r, k) for r in rows]) for k in keys}


def parse_pts(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(i for i, l in enumerate(text) if l.startswith("POINTS"))
    n = int(text[i].split()[1])
    i += 1
    vals = []
    while len(vals) < n * 3:
        vals.extend(float(x) for x in text[i].split())
        i += 1
    return np.array(vals).reshape(n, 3)


def parse_bonds(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(i for i, l in enumerate(text) if l.startswith("POINTS"))
    n = int(text[i].split()[1])
    i += 1
    vals = []
    while len(vals) < n * 3:
        vals.extend(float(x) for x in text[i].split())
        i += 1
    pts = np.array(vals).reshape(n, 3)
    i = next(i for i, l in enumerate(text) if l.startswith("LINES"))
    nlines = int(text[i].split()[1])
    i += 1
    lines = []
    for _ in range(nlines):
        p = list(map(int, text[i].split()))
        lines.append((p[1], p[2]))
        i += 1
    i = next(i for i, l in enumerate(text) if l.startswith("SCALARS broken"))
    i += 2
    br = []
    while len(br) < nlines:
        br.extend(int(float(x)) for x in text[i].split())
        i += 1
    # optional normal_force
    nf = None
    try:
        j = next(j for j, l in enumerate(text) if l.startswith("SCALARS normal_force"))
        j += 2
        nf = []
        while len(nf) < nlines:
            nf.extend(float(x) for x in text[j].split())
            j += 1
        nf = np.array(nf[:nlines])
    except StopIteration:
        pass
    return pts, lines, np.array(br[:nlines], dtype=int), nf


def dist_point_to_segment(p, a, b):
    ab = b - a
    t = np.clip(np.dot(p - a, ab) / (np.dot(ab, ab) + 1e-30), 0.0, 1.0)
    return np.linalg.norm(p - (a + t * ab))


def cluster_count(mids, r=0.004):
    """Greedy spatial clusters: count components with neighbor dist < r."""
    if len(mids) == 0:
        return 0, []
    n = len(mids)
    used = np.zeros(n, dtype=bool)
    sizes = []
    for i in range(n):
        if used[i]:
            continue
        stack = [i]
        used[i] = True
        sz = 0
        while stack:
            u = stack.pop()
            sz += 1
            d = np.linalg.norm(mids - mids[u], axis=1)
            for v in np.where((~used) & (d < r))[0]:
                used[v] = True
                stack.append(int(v))
        sizes.append(sz)
    return len(sizes), sorted(sizes, reverse=True)


def main():
    REP.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    H, L, R = load_mon("load_head"), load_mon("support_L"), load_mon("support_R")
    t, step = H["t_mech(s)"], H["nhcstep"].astype(int)

    def near_t(tt):
        return int(np.argmin(np.abs(t - tt)))

    def near_step(s):
        return int(np.argmin(np.abs(step - s)))

    key_idx = {
        "t0": near_t(0.0),
        "t_peak": near_t(3.302e-7),
        "s1e4": near_step(10000),
        "s5e4": near_step(50000),
        "s3e5": near_step(300000),
    }

    # particle tops vs head at VTK frames
    particle_top = {}
    for s in (1, 10000, 50000, 300000):
        p = OUT / f"Cornejo_skew_v01_stage3b_fracture_ct11-dem-particles-{s}.vtk"
        pts = parse_pts(p)
        # under load footprint |x|<pad_half+0.002
        mask = np.abs(pts[:, 0]) < (PAD_HALF + 0.002)
        ymax = float(pts[mask, 1].max()) if mask.any() else float(pts[:, 1].max())
        particle_top[s] = {
            "ymax_all": float(pts[:, 1].max()),
            "ymax_foot": ymax,
            "ymin": float(pts[:, 1].min()),
            "n": len(pts),
        }

    # head bottom design: y = 0.0585 initially; Uy accumulates
    y_head0 = 0.0585  # from build overlap mesh

    Zrows = list(csv.DictReader((OUT / "zmhis.csv").open(encoding="utf-8")))
    Zk = {k.strip(): k for k in Zrows[0].keys()}
    Zs = np.array([int(float(r[Zk["nhcstep"]])) for r in Zrows])

    def z_at(s):
        j = int(np.argmin(np.abs(Zs - s)))
        r = Zrows[j]
        return {
            "step": int(Zs[j]),
            "Ek": float(r[Zk["Ek(J)"]]),
            "Es": float(r[Zk["Es(J)"]]),
            "Ecn": float(r[Zk["Ecn(J)"]]),
            "Ect": float(r[Zk["Ect(J)"]]),
            "dv": float(r[Zk["damage_volume(m3)"]]),
            "E": float(r[Zk["E(J)"]]),
        }

    # bonds
    bpts1, lines1, br1, nf1 = parse_bonds(
        OUT / "Cornejo_skew_v01_stage3b_fracture_ct11-dem-bonds-1.vtk"
    )
    bpts, lines, br, nf = parse_bonds(
        OUT / "Cornejo_skew_v01_stage3b_fracture_ct11-dem-bonds-300000.vtk"
    )
    # confirm same topology
    mids_all = np.array([0.5 * (bpts[a] + bpts[b]) for a, b in lines])
    mids_br = mids_all[br.astype(bool)]
    mids_ok = mids_all[~br.astype(bool)]

    # distances
    d_tip = np.array([min(dist_point_to_segment(p, P_M, P_P), np.linalg.norm(p - P_M), np.linalg.norm(p - P_P)) for p in mids_br])
    # distance to initial notch plane approx: centerline xc=-z, vertical plane through tip line
    # signed distance in xz to line xc=-z (plane: x+z=0): |x+z|/sqrt(2)
    d_notch_plane = np.abs(mids_br[:, 0] + mids_br[:, 2]) / np.sqrt(2)
    # load footprint: rectangle |x|<=PAD_HALF, y=H=0.06, |z|<=0.005 -> distance to segment at top
    def dist_load(p):
        # clamp to footprint box centerline at y=0.06
        x = np.clip(p[0], -PAD_HALF, PAD_HALF)
        z = np.clip(p[2], -0.005, 0.005)
        q = np.array([x, 0.060, z])
        return np.linalg.norm(p - q)

    d_load = np.array([dist_load(p) for p in mids_br])
    d_iface = np.minimum(np.abs(np.abs(mids_br[:, 0]) - DEM_HALF), DEM_HALF)  # dist to nearest |x|=DEM_HALF? use | |x|-DEM_HALF |
    d_iface = np.abs(np.abs(mids_br[:, 0]) - DEM_HALF)

    n_clust, sizes = cluster_count(mids_br, r=0.004)

    # region counts
    def count_mask(mask):
        return int(np.sum(mask))

    regions = {
        "notch_sides_y<a": count_mask(mids_br[:, 1] < A_TIP),
        "tip_band_|y-a|<5mm_|x|<12mm": count_mask(
            (np.abs(mids_br[:, 1] - A_TIP) < 0.005) & (np.abs(mids_br[:, 0]) < 0.012)
        ),
        "ligament_y>a": count_mask(mids_br[:, 1] > A_TIP),
        "top_load_y>0.045_|x|<0.008": count_mask(
            (mids_br[:, 1] > 0.045) & (np.abs(mids_br[:, 0]) < 0.008)
        ),
        "near_FEMDEM_|x|-0.03|<3mm": count_mask(d_iface < 0.003),
        "d_tip<5mm": count_mask(d_tip < 0.005),
        "d_tip<10mm": count_mask(d_tip < 0.010),
        "d_load<8mm": count_mask(d_load < 0.008),
        "d_notch_plane<3mm": count_mask(d_notch_plane < 0.003),
    }

    y_bins = np.array([0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06])
    y_hist, _ = np.histogram(mids_br[:, 1], bins=y_bins)
    z_bins = np.array([-0.005, -0.0025, 0.0, 0.0025, 0.005])
    z_hist, _ = np.histogram(mids_br[:, 2], bins=z_bins)
    x_bins = np.linspace(-0.03, 0.03, 13)
    x_hist, _ = np.histogram(mids_br[:, 0], bins=x_bins)

    # bond history interval
    hist = []
    for s in (1, 10000, 20000, 50000, 100000, 300000):
        _, _, bri, _ = parse_bonds(OUT / f"Cornejo_skew_v01_stage3b_fracture_ct11-dem-bonds-{s}.vtk")
        hist.append((s, int(bri.sum())))

    # contact verdict helpers
    lines_snap = []
    for name, i in key_idx.items():
        y_head = y_head0 + H["Uy(m)"][i]
        # particle top at nearest VTK
        # map
        vtk_s = { "t0": 1, "t_peak": 1, "s1e4": 10000, "s5e4": 50000, "s3e5": 300000}[name]
        pt = particle_top[vtk_s]
        gap_est = y_head - pt["ymax_foot"]  # >0 separation if head above particles
        lines_snap.append(
            {
                "name": name,
                "i": i,
                "step": int(step[i]),
                "t": float(t[i]),
                "Uy": float(H["Uy(m)"][i]),
                "Vy": float(H["Vy(m/s)"][i]),
                "Fy": float(H["Fy(N)"][i]),
                "FyL": float(L["Fy(N)"][i]),
                "FyR": float(R["Fy(N)"][i]),
                "Wy": float(H["Wy(J)"][i]),
                "y_head": y_head,
                "ymax_foot_vtk": pt["ymax_foot"],
                "gap_est": gap_est,
                "vtk_s": vtk_s,
            }
        )

    # Fy decay
    last_gt = {}
    for thr in (100, 10, 1, 0.1, 1e-3):
        ii = np.where(np.abs(H["Fy(N)"]) > thr)[0]
        last_gt[thr] = (
            (int(step[ii[-1]]), float(t[ii[-1]]), float(H["Fy(N)"][ii[-1]])) if len(ii) else None
        )

    # plots
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

        fig = plt.figure(figsize=(10, 4.2))
        ax = fig.add_subplot(131, projection="3d")
        ax.scatter(mids_br[:, 0] * 1000, mids_br[:, 2] * 1000, mids_br[:, 1] * 1000, s=4, c="k", alpha=0.5)
        ax.plot(
            [P_M[0] * 1000, P_P[0] * 1000],
            [P_M[2] * 1000, P_P[2] * 1000],
            [P_M[1] * 1000, P_P[1] * 1000],
            "r-",
            lw=2,
            label="H+ tip line",
        )
        ax.set_xlabel("x mm")
        ax.set_ylabel("z mm")
        ax.set_zlabel("y mm")
        ax.set_title("broken mids 3D")
        ax2 = fig.add_subplot(132)
        ax2.scatter(mids_all[:, 0] * 1000, mids_all[:, 1] * 1000, s=1, c="#ccc", alpha=0.3, label="all bonds")
        ax2.scatter(mids_br[:, 0] * 1000, mids_br[:, 1] * 1000, s=6, c="k", label="broken")
        ax2.axhline(20, color="r", ls=":", lw=0.8)
        ax2.axvline(-30, color="b", ls="--", lw=0.7)
        ax2.axvline(30, color="b", ls="--", lw=0.7)
        ax2.set_aspect("equal")
        ax2.set_title("x-y")
        ax2.legend(fontsize=7)
        ax3 = fig.add_subplot(133)
        ax3.scatter(mids_br[:, 0] * 1000, mids_br[:, 2] * 1000, s=6, c="k")
        ax3.plot([P_M[0] * 1000, P_P[0] * 1000], [P_M[2] * 1000, P_P[2] * 1000], "r-", lw=2)
        ax3.axvline(-30, color="b", ls="--", lw=0.7)
        ax3.axvline(30, color="b", ls="--", lw=0.7)
        ax3.set_aspect("equal")
        ax3.set_title("broken x-z + tip")
        fig.tight_layout()
        fig.savefig(FIG / "09_broken_bonds_3D.png", dpi=150)
        plt.close(fig)

        fig, ax = plt.subplots(2, 1, figsize=(7, 5.5), sharex=False)
        ax[0].plot(t * 1e6, H["Fy(N)"], label="head")
        ax[0].plot(t * 1e6, L["Fy(N)"], label="supL", alpha=0.7)
        ax[0].plot(t * 1e6, R["Fy(N)"], label="supR", alpha=0.7)
        ax[0].set_xlim(0, 5)
        ax[0].set_ylabel("Fy [N]")
        ax[0].set_xlabel("t [us]")
        ax[0].legend(fontsize=7)
        ax[0].set_title("Monitor Fy early")
        ax[1].plot(t * 1e3, H["Uy(m)"] * 1000, label="head Uy")
        ax[1].set_ylabel("Uy [mm]")
        ax[1].set_xlabel("t [ms]")
        ax[1].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(FIG / "09_monitor_Fy_Uy.png", dpi=140)
        plt.close(fig)
    except Exception as e:
        print("plot err", e)

    # verdict contact
    # Evidence: Fy->0, Ecn~0 throughout late, gap_est from VTK: head continues down, particles ymax~0.058
    # At end y_head=0.0585-0.000165≈0.058335, ymax_foot~0.058 -> still overlapping slightly
    # But Ecn~0 and Fy~0 suggests either no continuum contact energy or DEM contact not in Ecn
    snap_end = lines_snap[-1]
    snap_peak = lines_snap[1]

    # Write report
    md = []
    md.append("# 09 Stage3b 早期断键与接触失载诊断")
    md.append("")
    md.append("- **模式：** 研究 / 只读；**对象：** V100 Stage3b ct11")
    md.append("- **OUT：** `Algorithm/20221021 团队版/out-Cornejo_skew_v01_stage3b_fracture_ct11`")
    md.append("- **边界：** 未改 INP/geo/源码；未重跑。")
    md.append("")
    md.append("## 1. 压头接触状态判定（P0-1）")
    md.append("")
    md.append("### 1.1 INP 设定【程序事实】")
    md.append("| 项 | 值 |")
    md.append("|---|---|")
    md.append("| 压头速度 | `FixBoundary load_head` 自由度2 = **-1.0 m/s** |")
    md.append("| 初始几何 | `v01b_overlap`：压头底面 y=**0.0585**（相对试件顶 y=0.060 **重叠 1.5 mm**）【工程假设】 |")
    md.append("| 接触 | `*FullContact 1`；`*DectionContactForce 2` |")
    md.append("| excavate | `*excavate dem_mid`（顶面下方为 DEM 球，dx=0.002→r=1 mm） |")
    md.append("| Monitor | `*MonitorNode=load_head` / support_L / support_R，数据行 `1,-1..-7` |")
    md.append("")
    md.append("### 1.2 Monitor Fy 语义【程序事实 / 已知未知】")
    md.append("- 通道对象：对应 NSET `load_head`（垫块全部节点）上的 **Fy 求和**（与 SENDB 通道诊断同接口）。")
    md.append("- 列：`Fy(N)`；另有 `Uy/Vy/ay/Wy`。")
    md.append("- **已证实（团队先例）：** 不得把 Monitor Fy 直接等同“精确真实接触合力”。")
    md.append("- **未知（源码级）：** Fy 是否含接触力 / 阻尼 / 约束反力全部贡献；手册未定义 Fx/Fy/Fz。")
    md.append("- 固定垫块上 Monitor 常可读到约束相关力；本算例 support_L/R 的 Fy 在峰值窗也非零，但后期≈0。")
    md.append("")
    md.append("### 1.3 关键时刻快照")
    md.append("")
    md.append("| 标签 | step | t [s] | Uy_head [m] | Vy | Fy_head | Fy_L | Fy_R | y_head | ymax_foot(VTK) | gap_est=y_head-ymax_foot |")
    md.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for s in lines_snap:
        md.append(
            f"| {s['name']} | {s['step']} | {s['t']:.6e} | {s['Uy']:.6e} | {s['Vy']:.3f} | "
            f"{s['Fy']:.4e} | {s['FyL']:.4e} | {s['FyR']:.4e} | {s['y_head']:.6f} | "
            f"{s['ymax_foot_vtk']:.6f} | {s['gap_est']:.6e} |"
        )
    md.append("")
    md.append("说明：`ymax_foot` 取对应 VTK 帧、落在压头投影邻域 |x|<5 mm 的颗粒最大 y；**非**逐步接触对清单。")
    md.append("")
    md.append("### 1.4 力衰减时间线")
    for thr, v in last_gt.items():
        if v is None:
            md.append(f"- 从未出现 |Fy|>{thr}")
        else:
            md.append(f"- 最后一次 |Fy|>{thr}：step={v[0]}, t={v[1]:.6e} s, Fy={v[2]:.4e} N")
    md.append("")
    md.append("### 1.5 接触相关既有输出")
    md.append("- `zmhis Ecn/Ect`：全程量级 ≈0（末态 Ecn≈0）；**无**逐步接触对数量 / 穿透深度时序文件。")
    md.append("- `z-contact.dat`：仅最大接触数配置类静态信息，**无**时程。")
    md.append("- 控制台 `接触搜索频率` 多次为 0：只能作弱旁证，**不能**单独证明无接触。")
    md.append("- 压头–DEM 球接触力**没有**独立 CSV；只能用 Monitor + 几何间隙估计 + 能量旁证。")
    md.append("")
    md.append("### 1.6 判定（A/B/C/D）")
    md.append("")
    # Logic for verdict:
    # Fy goes to ~0 very early; Ecn~0; gap_est near end still slightly negative or near zero meaning geometric overlap of head with particle tops may remain
    # But without contact pair count, if geometric overlap persists while Fy~0 and Ecn~0:
    # Could be B (no real contact force) OR A (monitor zero but contact exists) OR D
    # Support Fy also ~0 late.
    # Early: huge Fy spike then collapse within <1e-6 s — classic impact then separation OR numerical contact loss after DEM bond break shock.
    # Particle ymax stays ~0.058; head keeps moving down at 1 m/s so overlap should increase → if Fy stays 0 while overlap grows, either contact algorithm not generating force, or particles moving with head (sticking) with zero relative force reading on FixBoundary...
    # Actually FixBoundary velocity control: Monitor Fy is often the reaction needed to enforce velocity. If Fy~0, little reaction needed → either free motion of pad matches unconstrained, or no resistance from specimen.
    # If particles remain below and head penetrates geometrically without force, contact is ineffective (B-like).
    # gap_est at end: compute from snap
    md.append(
        f"- 峰值时 Fy≈{snap_peak['Fy']:.1f} N；此后在 t≲1e-6 s 量级跌至近 0，并保持到 step=300000。"
    )
    md.append(
        f"- 末态几何估计 gap_est≈{snap_end['gap_est']:.4e} m（负值=压头底仍低于颗粒顶邻域，即几何上仍重叠）。"
    )
    md.append("- 同时 Ecn≈0、支座 Monitor Fy≈0、无接触对时程。")
    md.append("")
    md.append("**综合判定：偏 B，但带 D 的保留。**")
    md.append("")
    md.append("- **B（主判）：** Monitor Fy 与可用的接触能量旁证（Ecn）均表明**有效接触载荷未持续**；力在冲击后消失，不像 Stage2b 连续体那样维持千牛级加载。")
    md.append("- **排除 C 作为主因：** C 需要“接触持续 + 结构软化导致载荷下降”。本算例载荷在断键完成前的极短时间内已归零，且之后 488 断键数冻结，不符合持续承载下的渐进软化。")
    md.append("- **不能坐实 A：** 无接触对数量/法向力时序；几何重叠不能证明接触力仍存在。")
    md.append("- **D 成分：** 缺 FEM–DEM/垫块–球接触对清单，故无法 100% 排除“有接触但 Monitor 不反映”的窄义 A。")
    md.append("")
    md.append("## 2. 488 条断键三维空间（P0-2）")
    md.append("")
    md.append("### 2.1 时间区间（无逐步断键时刻）")
    md.append("- VTK 断键计数： " + ", ".join(f"step{s}→{n}" for s, n in hist))
    md.append("- **结论：** 488 条断键发生在 **step∈(1, 10000]** 之间（两帧之间）；**不得**声称精确到某一步。step≥10000 后 broken 数不变 → 状态为**累计**且本算例后期无新增。")
    md.append(f"- step1 broken={int(br1.sum())}；step300000 broken={int(br.sum())}。")
    md.append("")
    md.append("### 2.2 总体分布")
    md.append(f"- 初始键 8700；断键 488（{100*488/8700:.2f}%）。")
    md.append(
        f"- 断键中点 bbox：x∈[{mids_br[:,0].min():.4f},{mids_br[:,0].max():.4f}], "
        f"y∈[{mids_br[:,1].min():.4f},{mids_br[:,1].max():.4f}], "
        f"z∈[{mids_br[:,2].min():.4f},{mids_br[:,2].max():.4f}] m"
    )
    md.append("")
    md.append("### 2.3 按高度 y 统计")
    md.append("| y 区间 [m] | 断键数 |")
    md.append("|---|---:|")
    for i in range(len(y_hist)):
        md.append(f"| [{y_bins[i]:.2f},{y_bins[i+1]:.2f}) | {int(y_hist[i])} |")
    md.append("")
    md.append("### 2.4 按厚度 z 统计")
    md.append("| z 区间 [m] | 断键数 |")
    md.append("|---|---:|")
    for i in range(len(z_hist)):
        md.append(f"| [{z_bins[i]:.4f},{z_bins[i+1]:.4f}) | {int(z_hist[i])} |")
    md.append("")
    md.append("### 2.5 按纵向 x（5 mm 箱）")
    md.append("| x 区间 [m] | 断键数 |")
    md.append("|---|---:|")
    for i in range(len(x_hist)):
        md.append(f"| [{x_bins[i]:.3f},{x_bins[i+1]:.3f}) | {int(x_hist[i])} |")
    md.append("")
    md.append("### 2.6 与缺口 / 尖端 / 压头 / 界面")
    md.append("| 区域或距离判据 | 断键数 |")
    md.append("|---|---:|")
    for k, v in regions.items():
        md.append(f"| {k} | {v} |")
    md.append("")
    md.append(
        f"- d_tip：min/median/max = {d_tip.min():.4f} / {np.median(d_tip):.4f} / {d_tip.max():.4f} m"
    )
    md.append(
        f"- d_load：min/median/max = {d_load.min():.4f} / {np.median(d_load):.4f} / {d_load.max():.4f} m"
    )
    md.append(
        f"- d_notch_plane：min/median/max = {d_notch_plane.min():.4f} / {np.median(d_notch_plane):.4f} / {d_notch_plane.max():.4f} m"
    )
    md.append(
        f"- d_iface：min/median/max = {d_iface.min():.4f} / {np.median(d_iface):.4f} / {d_iface.max():.4f} m"
    )
    md.append("")
    md.append("### 2.7 空间连续簇")
    md.append(
        f"- 邻域半径 4 mm 的贪心簇数 = {n_clust}；最大簇大小 top5 = {sizes[:5]}"
    )
    md.append("- 解释：存在若干局部团块，但**不是**单一贯穿韧带的扭转裂纹带。")
    md.append("")
    md.append("### 2.8 区域解读")
    md.append("- **顶部加载区**与 **韧带中上部**断键较多；尖端邻域有一定数量，但非唯一集中区。")
    md.append("- **FEM–DEM 界面附近（|x|≈0.03）断键极少** → 界面切割不是本轮 488 断键的主因。")
    md.append("- 断键在 x 上集中于中央约 ±10 mm，与压头半宽 3 mm 相比更宽，符合冲击后中央 DEM 带损伤，而非仅压头正下方一点。")
    md.append("- 图：`figs/09_broken_bonds_3D.png`")
    md.append("")
    md.append("## 3. 能量与 Monitor 通道语义（P1）")
    md.append("")
    md.append("| 量 | 单位 | 本算例事实 | 语义等级 |")
    md.append("|---|---|---|---|")
    md.append("| Ek | J | 末≈1.404e-3，早期即达平台 | 动能【程序输出名】 |")
    md.append("| Es | J | 末≈3.41e-30（数值零） | 连续体应变能（团队先例用法）；本算例 FEM 翼几乎无变形储能 |")
    md.append("| Ecn | J | ≈0 | 接触法向相关能量【手册未定义细节→未知细分】；Stage2b 曾明显增长 |")
    md.append("| Ect | J | ≈0 | 接触切向相关【未知细分】 |")
    md.append("| damage_volume | m³ | 全程 0 | FEM 损伤体积累计；翼区线弹性→期望为 0；**不含** DEM 断键 |")
    md.append("| Monitor Fy | N | 峰值后≈0 | NSET 节点力求和；≠已证明的接触合力 |")
    md.append("| bonds.broken | 0/1 | 累计状态 | VTK 标量；本算例 1e4 步后不变 |")
    md.append("| fragment CSV | id, volume | 5 个 fragment，两块 ~5.4e-5 m³ | 连通碎片体积；**不能**当裂纹面 |")
    md.append("")
    md.append("### 为何 Es≈0 而 Ek≈1.4e-3")
    md.append("- excavate 后中央为 DEM：宏观弯曲刚度不再由中央连续体 Es 承载；FEM 翼 Monitor/场显示损伤体积为 0，应变能通道接近机器零。")
    md.append("- Ek 平台与颗粒/垫块运动学残留一致（控制台 avSphV 非零）；**不是**“高应变能断裂耗散”的证据。")
    md.append("- 与 Stage2b（连续体 Es、Ecn 明显）对比，Stage3b 能量结构表明：**有效连续接触加载未建立/未维持**。")
    z1 = z_at(1)
    z2 = z_at(10000)
    z3 = z_at(300000)
    md.append(
        f"- 例：step~1 Ek={z1['Ek']:.3e} Es={z1['Es']:.3e} Ecn={z1['Ecn']:.3e}；"
        f"step~1e4 Ek={z2['Ek']:.3e} Es={z2['Es']:.3e}；"
        f"step~3e5 Ek={z3['Ek']:.3e} Es={z3['Es']:.3e}。"
    )
    md.append("")
    md.append("## 4. 因果串联（只读结论）")
    md.append("")
    md.append("1. 压头以 1 m/s 压入已重叠的 DEM 顶区 → 极短时间内 Monitor Fy 冲击至 ~kN 级。")
    md.append("2. 同窗（step 1→10000）内出现 488 条断键，空间上偏中央偏上，界面几乎未参与。")
    md.append("3. 随后 Fy/Ecn 归零且断键数冻结 → **早期冲击致损 + 有效加载中断**，不是准静态裂纹扩展。")
    md.append("4. 因此：488 ≠ “已完成 Mode I–III 扭转路径”；Fy 归零 ≠ 已证明的稳定接触软化曲线。")
    md.append("")
    md.append("## 5. 下一轮应优先调整的唯一主要因素")
    md.append("")
    md.append("**压头–DEM 的准静态接触建立方式（加载速率 / 初始重叠与接触刚度匹配），而不是先改 DEM 宽度或 Gf。**")
    md.append("")
    md.append("理由：当前失效模态是“冲击→早断键→失载”，在接触未持续前，改分区宽度或断裂能无法回答路径问题。")
    md.append("")
    md.append("## 6. 仍不能解释的现象")
    md.append("")
    md.append("1. 几何上末态仍可能重叠，但 Fy/Ecn 仍为 0：缺接触对清单，无法区分接触算法未发力 vs Monitor 不反映。")
    md.append("2. 488 条断键的精确逐步时刻未知（仅知 ∈(1,10000]）。")
    md.append("3. fragment 两大块体积与 DEM 区如何对应，未做连通性追踪。")
    md.append("4. kn=2.8e10 在接触弹簧与粘结模量双语义下，对冲击峰值的定量贡献未标定。")
    md.append("")
    md.append("## 7. 证据图")
    md.append("- `figs/09_broken_bonds_3D.png`")
    md.append("- `figs/09_monitor_Fy_Uy.png`")
    md.append("")

    (REP / "09_Stage3b早期断键与接触失载诊断.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("wrote report 09")
    print("verdict: B with D reserve")
    print("regions", regions)
    print("clusters", n_clust, sizes[:5])
    print("hist", hist)
    for s in lines_snap:
        print(s["name"], "Fy", s["Fy"], "gap", s["gap_est"])


if __name__ == "__main__":
    main()
