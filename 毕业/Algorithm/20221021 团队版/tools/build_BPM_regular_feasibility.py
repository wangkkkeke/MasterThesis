# -*- coding: utf-8 -*-
"""BPM regular (BCC/FCC) kernel feasibility — geometry only, no solve, no formal INP."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "BPM_regular_feasibility"
INP_RAND = ROOT / "scans" / "Brazil_boundary_matrix" / "B1_flat_DEM_only" / "B1_fulldisk_matrix.inp"

Rd = 0.0255
xin = 0.00975
t = 0.026
r = 0.0004964202676
TOL_PAIR = 1.005  # analysis convention for geometric DEM–DEM candidates
# FEM face-bond capture: empirical from prior audits, NOT confirmed in workspace source
FEM_CAPTURE_EMPIRICAL = 0.00030

ORIGIN = np.array([0.0, 0.0, 0.0])  # lattice translation
ORIENTATION = "identity (crystal axes // xyz)"


def center_ok(P):
    x, y, z = P[:, 0], P[:, 1], P[:, 2]
    return (
        (x * x + y * y <= (Rd - r) ** 2)
        & (np.abs(x) <= xin - r)
        & (z >= r)
        & (z <= t - r)
    )


def V_center_domain(n_mc=5_000_000, seed=0):
    """Monte-Carlo volume of allowed center set."""
    rng = np.random.default_rng(seed)
    # bounding box
    xlo, xhi = -(xin - r), xin - r
    ylo, yhi = -(Rd - r), Rd - r
    zlo, zhi = r, t - r
    box = (xhi - xlo) * (yhi - ylo) * (zhi - zlo)
    X = rng.uniform(xlo, xhi, n_mc)
    Y = rng.uniform(ylo, yhi, n_mc)
    Z = rng.uniform(zlo, zhi, n_mc)
    m = (X * X + Y * Y <= (Rd - r) ** 2)
    return float(box * m.mean()), float(box)


def V_dem_body():
    """Physical DEM strip volume: disk ∩ |x|<=xin, z∈[0,t]."""
    # analytic: 2 * integral_{x=0}^{xin} 2*sqrt(Rd^2-x^2) dx * t
    # = 4 t * int_0^xin sqrt(Rd^2-x^2) dx
    # int sqrt(R^2-x^2)= 0.5*(x*sqrt(R^2-x^2)+R^2*asin(x/R))
    R = Rd
    a = xin

    def F(x):
        return 0.5 * (x * np.sqrt(R * R - x * x) + R * R * np.arcsin(x / R))

    area = 4.0 * (F(a) - F(0.0))
    return float(area * t)


def gen_lattice(kind: str):
    """Nearest-neighbor touching BCC/FCC/SC in identity orientation."""
    if kind == "BCC":
        a = 4.0 * r / np.sqrt(3.0)
        basis = np.array([[0, 0, 0], [0.5, 0.5, 0.5]]) * a
        nn_ideal = 2.0 * r
        phi_ideal = np.pi * np.sqrt(3.0) / 8.0  # ~0.6802
    elif kind == "FCC":
        a = 2.0 * r * np.sqrt(2.0)
        basis = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]]) * a
        nn_ideal = 2.0 * r
        phi_ideal = np.pi / (3.0 * np.sqrt(2.0))  # ~0.7405
    elif kind == "SC":
        a = 2.0 * r
        basis = np.array([[0.0, 0.0, 0.0]]) * a
        nn_ideal = 2.0 * r
        phi_ideal = np.pi / 6.0  # ~0.5236
    else:
        raise ValueError(kind)

    # cover bounding box of centers with margin
    xlo, xhi = -(xin - r) - a, (xin - r) + a
    ylo, yhi = -(Rd - r) - a, (Rd - r) + a
    zlo, zhi = r - a, (t - r) + a
    nx = int(np.floor((xhi - xlo) / a)) + 3
    ny = int(np.floor((yhi - ylo) / a)) + 3
    nz = int(np.floor((zhi - zlo) / a)) + 3
    pts = []
    for i in range(-2, nx):
        for j in range(-2, ny):
            for k in range(-2, nz):
                corner = ORIGIN + np.array([xlo, ylo, zlo]) + a * np.array([i, j, k])
                for b in basis:
                    pts.append(corner + b)
    P = np.asarray(pts, float)
    P = P[center_ok(P)]
    # unique (numerical)
    P = np.unique(np.round(P, 12), axis=0)
    meta = dict(
        kind=kind,
        a_m=float(a),
        nn_ideal_m=float(nn_ideal),
        phi_ideal=float(phi_ideal),
        origin=ORIGIN.tolist(),
        orientation=ORIENTATION,
        n=int(len(P)),
    )
    return P, meta


def cell_lists(P, cell):
    inv = 1.0 / cell
    keys = np.floor(P * inv).astype(np.int64)
    buckets = {}
    for i, k in enumerate(keys):
        buckets.setdefault((int(k[0]), int(k[1]), int(k[2])), []).append(i)
    return buckets, keys


def geometric_pairs(P, tol=TOL_PAIR):
    """Return undirected edges (i<j) with d <= 2r*tol, and distances."""
    thr = 2.0 * r * tol
    cell = thr
    buckets, _ = cell_lists(P, cell)
    edges = []
    dists = []
    n = len(P)
    for (ix, iy, iz), ids in buckets.items():
        neigh = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    neigh.extend(buckets.get((ix + dx, iy + dy, iz + dz), []))
        for a in ids:
            for b in neigh:
                if b <= a:
                    continue
                d = float(np.linalg.norm(P[a] - P[b]))
                if d <= thr:
                    edges.append((a, b))
                    dists.append(d)
    return edges, np.asarray(dists, float)


def coordination(n, edges):
    cn = np.zeros(n, dtype=int)
    for a, b in edges:
        cn[a] += 1
        cn[b] += 1
    return cn


def connected_components(n, edges):
    parent = np.arange(n)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for a, b in edges:
        union(a, b)
    roots = [find(i) for i in range(n)]
    from collections import Counter

    c = Counter(roots)
    sizes = sorted(c.values(), reverse=True)
    return dict(
        n_components=len(sizes),
        largest_frac=float(sizes[0] / n) if sizes else 0.0,
        sizes_top5=sizes[:5],
    )


def fabric_tensor(P, edges):
    if not edges:
        return dict(F=np.eye(3).tolist(), eigvals=[1, 1, 1], anisotropy=0.0)
    ns = []
    for a, b in edges:
        v = P[b] - P[a]
        L = np.linalg.norm(v)
        if L < 1e-18:
            continue
        ns.append(v / L)
    ns = np.asarray(ns)
    F = (ns.T @ ns) / len(ns)
    w, _ = np.linalg.eigh(F)
    w = np.sort(w)[::-1]
    return dict(
        F=F.tolist(),
        eigvals=w.tolist(),
        anisotropy=float((w[0] - w[2]) / (w.sum() + 1e-30)),
    )


def boundary_mask(P):
    """Near center-domain boundary."""
    x, y, z = P[:, 0], P[:, 1], P[:, 2]
    # proximity to vertical interface planes / cylinder / z ends
    gap_iface = (xin - r) - np.abs(x)
    gap_cyl = (Rd - r) - np.sqrt(x * x + y * y)
    gap_z = np.minimum(z - r, (t - r) - z)
    near = (gap_iface < 2 * r) | (gap_cyl < 2 * r) | (gap_z < 2 * r)
    return near


def iface_candidates(P):
    """Geometric DEM–FEM interface candidates at x=±xin."""
    # surface-to-plane gap
    gap_r = xin - (P[:, 0] + r)  # to +xin plane from right surface of particle? 
    # better: for each particle, gap to nearest of ±xin planes
    gap_pos = xin - (np.abs(P[:, 0]) + r)  # >0 separated, <0 penetrating past plane
    # touching / within empirical capture
    touch = gap_pos <= 0.0
    emp = gap_pos <= FEM_CAPTURE_EMPIRICAL
    # left vs right side particles near their respective planes
    left = P[:, 0] < 0
    right = ~left
    return dict(
        n_touch=int(touch.sum()),
        n_emp_capture=int(emp.sum()),
        n_left_emp=int((emp & left).sum()),
        n_right_emp=int((emp & right).sum()),
        gap_pos_min=float(gap_pos.min()),
        gap_pos_mean_emp=float(gap_pos[emp].mean()) if emp.any() else None,
        note="emp_capture uses 0.30mm empirical FEM-face capture from prior audits; NOT source-confirmed",
    )


def load_end_coverage(P):
    """Particles near top/bottom of disk (loading poles), not platen."""
    # near y = ±sqrt((Rd-r)^2 - x^2) poles — use high |y|
    y_thr = 0.8 * (Rd - r)
    top = P[:, 1] > y_thr
    bot = P[:, 1] < -y_thr
    return dict(
        n_top_band=int(top.sum()),
        n_bot_band=int(bot.sum()),
        y_thr_m=float(y_thr),
    )


def overlaps_and_nn(P, edges, dists):
    thr = 2.0 * r
    if len(dists) == 0:
        return dict(max_overlap=0.0, n_overlap=0, nn_mean=None, nn_min=None, nn_std=None)
    ov = thr - dists
    n_ov = int((ov > 1e-12).sum())
    # true NN per particle
    n = len(P)
    nn = np.full(n, np.inf)
    for (a, b), d in zip(edges, dists):
        if d < nn[a]:
            nn[a] = d
        if d < nn[b]:
            nn[b] = d
    finite = nn[np.isfinite(nn)]
    return dict(
        max_overlap_m=float(ov.max()) if len(ov) else 0.0,
        n_overlap_pairs=n_ov,
        nn_mean=float(finite.mean()) if len(finite) else None,
        nn_min=float(finite.min()) if len(finite) else None,
        nn_std=float(finite.std()) if len(finite) else None,
        n_isolated_no_cand=int(np.isinf(nn).sum()),
    )


def analyze(P, meta, Vcent, Vbody):
    edges, dists = geometric_pairs(P)
    cn = coordination(len(P), edges)
    near = boundary_mask(P)
    interior = ~near
    fab = fabric_tensor(P, edges)
    cc = connected_components(len(P), edges)
    ov = overlaps_and_nn(P, edges, dists)
    iface = iface_candidates(P)
    ends = load_end_coverage(P)
    N = len(P)
    Vs = N * (4.0 / 3.0) * np.pi * r**3
    rattler = cn == 0
    return dict(
        meta=meta,
        N=N,
        phi_center_domain=float(Vs / Vcent),
        phi_dem_body=float(Vs / Vbody),
        porosity_center=float(1.0 - Vs / Vcent),
        n_edges_geom=len(edges),
        cn_mean_all=float(cn.mean()),
        cn_mean_interior=float(cn[interior].mean()) if interior.any() else None,
        cn_mean_boundary=float(cn[near].mean()) if near.any() else None,
        rattler_frac=float(rattler.mean()),
        n_boundary=int(near.sum()),
        n_interior=int(interior.sum()),
        connectivity=cc,
        fabric=fab,
        overlap_nn=ov,
        iface=iface,
        load_ends=ends,
        n_out_of_domain=0,  # by construction
        edges=edges,
        cn=cn,
        dists=dists,
    )


def write_pe(path: Path, P):
    with path.open("w", encoding="utf-8") as f:
        f.write("// *ParticleElement rows: x,y,z,r,matid,vx,vy,vz,ifix,-9\n")
        for x, y, z in P:
            f.write(f"{x:.12g},{y:.12g},{z:.12g},{r:.12g},0,0,0,0,0,-9\n")


def write_xyz(path: Path, P, kind):
    with path.open("w", encoding="utf-8") as f:
        f.write(f"{len(P)}\n")
        f.write(f"{kind} regular BPM feasibility r={r} Rd={Rd} xin={xin} t={t}\n")
        for x, y, z in P:
            f.write(f"C {x:.12g} {y:.12g} {z:.12g}\n")


def plot_fabric(fab, kind, path):
    F = np.array(fab["F"])
    fig, ax = plt.subplots(figsize=(4.2, 3.6))
    im = ax.imshow(F, vmin=0, vmax=0.5, cmap="viridis")
    for i in range(3):
        for j in range(3):
            ax.text(j, i, f"{F[i, j]:.3f}", ha="center", va="center", color="w", fontsize=9)
    ax.set_xticks([0, 1, 2])
    ax.set_yticks([0, 1, 2])
    ax.set_xticklabels(["x", "y", "z"])
    ax.set_yticklabels(["x", "y", "z"])
    ax.set_title(f"{kind} candidate fabric\neigs={np.round(fab['eigvals'], 3)}")
    fig.colorbar(im, ax=ax, fraction=0.046)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_connectivity(P, cn, kind, path):
    fig, ax = plt.subplots(figsize=(5.5, 5.2))
    sc = ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, c=cn, s=2, cmap="plasma", linewidths=0)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.axvline(-xin * 1e3, color="C0", ls="--", lw=0.8)
    ax.axvline(xin * 1e3, color="C0", ls="--", lw=0.8)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(f"{kind} geometric CN (d<=2r*{TOL_PAIR})")
    fig.colorbar(sc, ax=ax, fraction=0.046, label="CN")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_interface(P, kind, path):
    gap_pos = xin - (np.abs(P[:, 0]) + r)
    emp = gap_pos <= FEM_CAPTURE_EMPIRICAL
    fig, ax = plt.subplots(figsize=(5.5, 5.2))
    ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, s=1, c="0.8", linewidths=0)
    ax.scatter(P[emp, 0] * 1e3, P[emp, 1] * 1e3, s=6, c="C3", label="iface emp.cand.")
    ax.axvline(-xin * 1e3, color="C0", ls="--")
    ax.axvline(xin * 1e3, color="C0", ls="--")
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.set_aspect("equal")
    ax.legend(fontsize=8)
    ax.set_title(f"{kind} DEM–FEM iface geometric candidates")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def load_random_stats(Vcent, Vbody):
    text = INP_RAND.read_text(encoding="utf-8", errors="ignore").splitlines()
    mode = False
    P = []
    for line in text:
        if line.startswith("*ParticleElement"):
            mode = True
            continue
        if mode:
            if line.startswith("*"):
                break
            s = line.strip()
            if not s or s.startswith("//"):
                continue
            p = s.replace(",", " ").split()
            P.append([float(p[0]), float(p[1]), float(p[2]), float(p[3])])
    P = np.asarray(P)
    assert np.allclose(P[:, 3], r)
    Pc = P[:, :3]
    # verify domain (may sit on boundary numerically)
    edges, dists = geometric_pairs(Pc)
    cn = coordination(len(Pc), edges)
    fab = fabric_tensor(Pc, edges)
    cc = connected_components(len(Pc), edges)
    Vs = len(Pc) * (4.0 / 3.0) * np.pi * r**3
    near = boundary_mask(Pc)
    return dict(
        N=int(len(Pc)),
        r=float(r),
        phi_center_domain=float(Vs / Vcent),
        phi_dem_body=float(Vs / Vbody),
        cn_mean_all=float(cn.mean()),
        cn_mean_interior=float(cn[~near].mean()),
        cn_mean_boundary=float(cn[near].mean()),
        rattler_frac=float((cn == 0).mean()),
        n_edges_geom=len(edges),
        connectivity=cc,
        fabric=fab,
        iface=iface_candidates(Pc),
        overlap_nn=overlaps_and_nn(Pc, edges, dists),
        load_ends=load_end_coverage(Pc),
        source=str(INP_RAND),
    )


def density_match_theory():
    """Spacing needed to match random phi_dem_body without changing r — theory only."""
    # infinite lattice: phi = phi_ideal; to lower phi, expand a by factor s, phi' = phi_ideal/s^3
    # For BCC/FCC touching, phi is fixed; matching lower random phi requires larger a → gaps >0
    return dict(
        note=(
            "To match random phi_dem_body without changing r, expand lattice constant; "
            "NN gap opens and may fall outside geometric contact tolerance 2r*1.005."
        ),
        random_phi_target_note="see random.phi_dem_body",
        BCC_touching_phi_ideal=float(np.pi * np.sqrt(3.0) / 8.0),
        FCC_touching_phi_ideal=float(np.pi / (3.0 * np.sqrt(2.0))),
        SC_touching_phi_ideal=float(np.pi / 6.0),
    )


def verdict(stats):
    """Geometric network feasibility only."""
    cc = stats["connectivity"]
    ov = stats["overlap_nn"]
    # feasible if: single large component, mean CN reasonable, no hard overlaps beyond tol noise
    large = cc["largest_frac"] >= 0.98
    cn_ok = stats["cn_mean_interior"] is not None and stats["cn_mean_interior"] >= 4.0
    # overlaps: for exact touching expect ~0; numerical may have tiny
    ov_ok = ov["max_overlap_m"] < 1e-9 or ov["n_overlap_pairs"] == 0
    iface_ok = stats["iface"]["n_emp_capture"] > 0
    if large and cn_ok and ov_ok and iface_ok:
        return "几何网络可行"
    if large and cn_ok and (not iface_ok or not ov_ok):
        return "需要调整晶格取向或边界相位"
    return "当前条件下几何网络不可行"


def write_report(R):
    lines = []
    a = lines.append
    a("# 规则 BPM 核可行性（BCC/FCC，只生成候选核）")
    a("")
    a("范围：外部 Python 生成 `*ParticleElement`；不混用 `*MaterialSph` 正 dx 填充；不建 R0–R3；不改随机核；不求解。")
    a("")
    a("## 0. 建键判据（源码）")
    a("")
    a("- **[未知]** 工作区无 MultiFracS C/C++ 源码，`DEM–DEM` 初始化距离/邻域判据未能从源码确认。")
    a("- **[观测]** `inp`/`*MaterialParticle` 说明：v=2.2∈(1.5,2.5] → DEM–DEM 粘结 + DEM–FEM 面粘结（位移弹簧）；不给出数值距离阈值。")
    a(f"- **[约定]** 本报告 DEM–DEM **几何候选**边：d ≤ 2r×{TOL_PAIR}（分析惯例，≠真实 bond）。")
    a(f"- **[经验/未证实]** DEM–FEM 面粘结捕获距离先前审计约 {FEM_CAPTURE_EMPIRICAL*1e3:.2f} mm；**非**关键字，不得当作源码判据。")
    a("")
    a("## 1. 共同几何与晶格")
    a("")
    a(f"- Rd={Rd}, xin={xin}, t={t}, r={r} m")
    a("- 球心：x²+y²≤(Rd−r)²，|x|≤xin−r，z∈[r,t−r]")
    a(f"- 取向：{ORIENTATION}；原点平移：{ORIGIN.tolist()}")
    a("- BCC：a=4r/√3（NN 相切）；FCC：a=2√2 r（NN 相切）")
    a("")
    a("## 2. 密实度")
    a("")
    a(f"- V_center_domain ≈ {R['V_center_domain']:.6e} m³")
    a(f"- V_dem_body（条带实体）≈ {R['V_dem_body']:.6e} m³")
    a("")
    a("| 核 | N | phi_center | phi_dem_body | 理想无限晶格 phi |")
    a("|---|---:|---:|---:|---:|")
    for k in ("random", "BCC", "FCC"):
        s = R[k]
        ideal = s.get("meta", {}).get("phi_ideal", "—") if k != "random" else "—"
        a(
            f"| {k} | {s['N']} | {s['phi_center_domain']:.6f} | {s['phi_dem_body']:.6f} | {ideal} |"
        )
    a("")
    a("理想参考：SC≈0.5236，BCC≈0.6802，FCC≈0.7405（无限相切晶格）。")
    a("**为何与随机核不同**：相切 BCC/FCC 的无限密实度本身高于本随机核；裁剪到条带后仍接近其理想值量级，未强行压到随机核 phi。")
    a("")
    th = R["density_match_theory"]
    a("**密实度匹配（仅理论，未改粒径、未生成膨胀核）**：")
    a(f"- {th['note']}")
    if th.get("scale_for_BCC") is not None:
        a(
            f"- 目标随机 phi_dem_body={R['random']['phi_dem_body']:.6f}；"
            f"BCC 理想相切 phi={th['BCC_touching_phi_ideal']:.4f} → 线性放大 "
            f"s≈{th['scale_for_BCC']:.4f}，NN 间隙≈{th['nn_gap_BCC_m']*1e6:.1f} μm；"
            f"膨胀后仍落在 2r×{TOL_PAIR} 内？**{th['BCC_scaled_nn_within_tol']}**"
        )
        a(
            f"- FCC 理想相切 phi={th['FCC_touching_phi_ideal']:.4f} → s≈{th['scale_for_FCC']:.4f}，"
            f"NN 间隙≈{th['nn_gap_FCC_m']*1e6:.1f} μm；"
            f"膨胀后仍落在容差内？**{th['FCC_scaled_nn_within_tol']}**"
        )
        a("- 结论：若强行用放大晶格追齐随机密实度，几何候选近邻网络会**断开**；故本轮保持相切晶格并报告更高 phi。")
    a("")
    a("## 3. 连通 / 配位 / 界面（几何候选）")
    a("")
    a("| 核 | 边数 | CN̄ 全/内/边 | rattler | 最大连通占比 | 分量数 | iface emp | 顶/底带 |")
    a("|---|---:|---|---:|---:|---:|---:|---|")
    for k in ("random", "BCC", "FCC"):
        s = R[k]
        a(
            f"| {k} | {s['n_edges_geom']} | "
            f"{s['cn_mean_all']:.2f}/{s['cn_mean_interior']:.2f}/{s['cn_mean_boundary']:.2f} | "
            f"{s['rattler_frac']:.4f} | {s['connectivity']['largest_frac']:.4f} | "
            f"{s['connectivity']['n_components']} | {s['iface']['n_emp_capture']} | "
            f"{s['load_ends']['n_top_band']}/{s['load_ends']['n_bot_band']} |"
        )
    a("")
    a("### Fabric（候选边方向）")
    a("")
    for k in ("random", "BCC", "FCC"):
        fab = R[k]["fabric"]
        a(f"- {k}: eig={np.round(fab['eigvals'], 4).tolist()}, anisotropy={fab['anisotropy']:.4f}")
    a("")
    a("### 重叠 / NN")
    a("")
    for k in ("random", "BCC", "FCC"):
        o = R[k]["overlap_nn"]
        a(
            f"- {k}: max_overlap={o['max_overlap_m']}, n_overlap_pairs={o['n_overlap_pairs']}, "
            f"nn_mean={o['nn_mean']}, nn_min={o['nn_min']}"
        )
    a("")
    a("## 4. 结论（仅几何网络）")
    a("")
    a(f"- BCC：**{R['verdict_BCC']}**")
    a(f"- FCC：**{R['verdict_FCC']}**")
    a("")
    a("不得外推为：真实求解器 bond 网络已可行，或材料已校准。")
    a("")
    a("## 5. 文件")
    a("")
    for name in sorted(p.name for p in OUT.iterdir()):
        a(f"- `{name}`")
    a("")
    a("本轮未修改正式 INP，未启动求解，未建立 R0–R3。")
    a("")
    (OUT / "REPORT_BPM_regular_feasibility.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("V domain...")
    Vcent, _ = V_center_domain()
    Vbody = V_dem_body()
    print("Vcent", Vcent, "Vbody", Vbody)

    print("random...")
    random = load_random_stats(Vcent, Vbody)

    results = {"V_center_domain": Vcent, "V_dem_body": Vbody, "random": random}
    th = density_match_theory()

    for kind in ("BCC", "FCC"):
        print("gen", kind)
        P, meta = gen_lattice(kind)
        st = analyze(P, meta, Vcent, Vbody)
        # density match theory numbers
        phi_t = random["phi_dem_body"]
        phi_i = meta["phi_ideal"]
        # clipped phi differs; use ideal for spacing theory
        scale = (phi_i / phi_t) ** (1.0 / 3.0) if phi_t > 0 else None
        nn_gap = 2.0 * r * (scale - 1.0) if scale else None
        th[f"scale_for_{kind}"] = float(scale) if scale else None
        th[f"nn_gap_{kind}_m"] = float(nn_gap) if nn_gap is not None else None
        thr = 2.0 * r * TOL_PAIR
        # after expand, NN = 2r*scale; remains a geometric candidate iff NN <= 2r*TOL
        th[f"{kind}_scaled_nn_within_tol"] = bool(scale is not None and scale <= TOL_PAIR)

        write_pe(OUT / f"{kind}_ParticleElement.txt", P)
        write_xyz(OUT / f"pack_{kind}.xyz", P, kind)
        plot_fabric(st["fabric"], kind, OUT / f"{kind}_fabric.png")
        plot_connectivity(P, st["cn"], kind, OUT / f"{kind}_connectivity.png")
        plot_interface(P, kind, OUT / f"{kind}_interface.png")

        # drop heavy arrays for json
        slim = {k: v for k, v in st.items() if k not in ("edges", "cn", "dists")}
        slim["verdict"] = verdict(st)
        results[kind] = slim
        print(kind, "N", st["N"], "phi", st["phi_dem_body"], "verdict", slim["verdict"])

    results["density_match_theory"] = th
    results["verdict_BCC"] = results["BCC"]["verdict"]
    results["verdict_FCC"] = results["FCC"]["verdict"]
    results["bond_criterion"] = dict(
        dem_dem_source="UNKNOWN — no solver source in workspace",
        dem_dem_analysis_convention=f"d <= 2r*{TOL_PAIR}",
        dem_fem_source="UNKNOWN as code distance; docs only say nearby faces at init when v>1.5",
        dem_fem_empirical_m=FEM_CAPTURE_EMPIRICAL,
    )

    (OUT / "BPM_regular_feasibility.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    write_report(results)
    print("done ->", OUT)


if __name__ == "__main__":
    main()
