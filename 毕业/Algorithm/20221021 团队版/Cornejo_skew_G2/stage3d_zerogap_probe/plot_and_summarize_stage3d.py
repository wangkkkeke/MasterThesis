# -*- coding: utf-8 -*-
"""
Generate publication-quality diagnostic plots and quantitative summary JSON/Markdown
for Cornejo_skew_G2 Stage 3d Zero-Gap Symbiotic HCP Elastic Equilibrium Probes.
"""
from __future__ import annotations

import csv
import json
import math
import re
import struct
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

TEAM_ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
STAGE3D_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage3d_zerogap_probe"
FIGS_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "figs"


def load_monitor(out_dir: Path, name: str) -> dict[str, np.ndarray]:
    p = out_dir / f"zMonitor-Node-{name}.csv"
    with p.open("r", encoding="utf-8", errors="ignore") as f:
        r = csv.reader(f)
        hdr = [h.strip() for h in next(r)]
        it = next(i for i, h in enumerate(hdr) if h.startswith("t_mech"))
        iuy = next(i for i, h in enumerate(hdr) if h.startswith("Uy"))
        ify = next(i for i, h in enumerate(hdr) if h.startswith("Fy"))
        rows = [[float(row[0]), float(row[it]), float(row[iuy]), float(row[ify])] for row in r if len(row) > ify]
    arr = np.array(rows, dtype=float)
    return {"step": arr[:, 0], "t": arr[:, 1], "uy": arr[:, 2], "fy": arr[:, 3]}


def fit_stiffness(delta_mm: np.ndarray, fy_n: np.ndarray, d_lo: float = 0.020, d_hi: float = 0.080) -> tuple[float, float]:
    mask = (delta_mm >= d_lo) & (delta_mm <= min(d_hi, float(delta_mm.max()) * 0.95))
    if np.sum(mask) < 5:
        mask = delta_mm > 0.005
    coef = np.polyfit(delta_mm[mask], fy_n[mask], 1)
    pred = np.polyval(coef, delta_mm[mask])
    ss_res = float(np.sum((fy_n[mask] - pred) ** 2))
    ss_tot = float(np.sum((fy_n[mask] - np.mean(fy_n[mask])) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return float(coef[0]), r2  # kN/m (= N/mm)


def extract_beam_profile_fem(mvtk_path: Path) -> tuple[np.ndarray, np.ndarray]:
    raw = mvtk_path.read_bytes()
    mp = re.search(rb"POINTS\s+(\d+)\s+float\r?\n", raw)
    mu = re.search(rb"VECTORS\s+U\s+float\r?\n", raw)
    nm = int(mp.group(1))
    mc = np.array(struct.unpack(">" + "f" * (3 * nm), raw[mp.end() : mp.end() + 12 * nm])).reshape(nm, 3)
    u = np.array(struct.unpack(">" + "f" * (3 * nm), raw[mu.end() : mu.end() + 12 * nm])).reshape(nm, 3)
    # Specimen nodes only: y in [0, 0.06005], x in [-0.1201, +0.1201], mid-height band y in [0.025, 0.035]
    mask = (mc[:, 1] >= 0.025) & (mc[:, 1] <= 0.035) & (np.abs(mc[:, 0]) <= 0.1201)
    order = np.argsort(mc[mask, 0])
    return mc[mask, 0][order] * 1e3, u[mask, 1][order] * 1e6  # x in mm, Uy in um


def extract_beam_profile_dem(pvtk1: Path, pvtk_end: Path) -> tuple[np.ndarray, np.ndarray]:
    def read_pts(p: Path) -> np.ndarray:
        txt = p.read_text(encoding="utf-8", errors="ignore")
        m = re.search(r"POINTS\s+(\d+)\s+\S+\n(.*?)(?=\n(?:VERTICES|CELLS|POINT_DATA|CELL_DATA)|\Z)", txt, re.S)
        n = int(m.group(1))
        return np.array([float(x) for x in m.group(2).split()]).reshape(n, 3)

    p1 = read_pts(pvtk1)
    p2 = read_pts(pvtk_end)
    dy = (p2[:, 1] - p1[:, 1]) * 1e6  # um
    mask = (p1[:, 1] >= 0.025) & (p1[:, 1] <= 0.035)
    order = np.argsort(p1[mask, 0])
    return p1[mask, 0][order] * 1e3, dy[mask][order]


def main() -> None:
    FIGS_DIR.mkdir(parents=True, exist_ok=True)
    cases = []
    candidates = [
        ("D2 (-0.20 m/s, HCP)", STAGE3D_DIR / "D2_hcp_cal_b1116" / "out-Cornejo_stage3d_D2_hcp_cal", 0.150),
        ("D3a (-0.05 m/s, HCP)", STAGE3D_DIR / "D3_quasistatic_b1116" / "out-Cornejo_stage3d_D3a_vy0p05", None),
        ("D3b (-0.02 m/s, HCP)", STAGE3D_DIR / "D3_quasistatic_b1116" / "out-Cornejo_stage3d_D3b_vy0p02", None),
        ("Pure FEM (-0.05 m/s)", STAGE3D_DIR / "D3_quasistatic_b1116" / "out-Cornejo_stage3d_PureFEM_ref", 0.010),
    ]
    manifest_path = STAGE3D_DIR / "D3_quasistatic_b1116" / "D3_build_manifest.json"
    gap_d3 = 0.030
    if manifest_path.exists():
        gap_d3 = json.loads(manifest_path.read_text(encoding="utf-8")).get("head_gap_mm", 0.030)

    summary = {}
    for label, odir, g_mm in candidates:
        if not odir.exists():
            continue
        gap = g_mm if g_mm is not None else gap_d3
        lh = load_monitor(odir, "load_head")
        sL = load_monitor(odir, "support_L")
        sR = load_monitor(odir, "support_R")
        delta_mm = np.abs(lh["uy"]) * 1e3 - gap
        fy_h = np.abs(lh["fy"])
        fy_lr = np.abs(sL["fy"]) + np.abs(sR["fy"])
        slope, r2 = fit_stiffness(delta_mm, fy_h)
        k0 = int(0.85 * len(fy_h))
        eta_win = float(np.mean(np.abs(fy_h[k0:] - fy_lr[k0:])) / np.mean(fy_h[k0:])) * 100.0
        eta_end = float(abs(fy_h[-1] - fy_lr[-1]) / fy_h[-1]) * 100.0
        sym_end = float(abs(abs(sL["fy"][-1]) - abs(sR["fy"][-1])) / fy_lr[-1]) * 100.0
        cases.append((label, odir, gap, delta_mm, fy_h, fy_lr, sL, sR, slope, r2))
        summary[label] = {
            "gap_mm": gap,
            "net_defl_end_mm": float(delta_mm[-1]),
            "F_head_end_N": float(fy_h[-1]),
            "F_LR_end_N": float(fy_lr[-1]),
            "stiffness_N_per_mm": round(slope, 2),
            "r2": round(r2, 5),
            "eta_eq_end_pct": round(eta_end, 2),
            "eta_eq_last15pct": round(eta_win, 2),
            "eta_sym_end_pct": round(sym_end, 3),
        }

    # Plot 1: Force equilibrium & rate parity
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), dpi=160)
    ax0, ax1 = axes
    colors = ["#1f77b4", "#d62728", "#2ca02c", "#111111"]
    for idx, (label, _, _, delta_mm, fy_h, fy_lr, _, _, slope, r2) in enumerate(cases):
        m = delta_mm >= -0.01
        c = colors[idx % len(colors)]
        ls = "--" if "Pure FEM" in label else "-"
        ax0.plot(delta_mm[m], fy_h[m], linestyle=ls, lw=2.0, color=c, label=f"{label} |F_head| (K={slope/1e3:.2f} kN/mm)")
        if "D3" in label or "Pure FEM" in label:
            ax0.plot(delta_mm[m], fy_lr[m], linestyle=":", lw=1.6, color=c, alpha=0.85, label=f"{label} |F_L|+|F_R|")

        m_eq = (delta_mm >= 0.025) & (fy_h > 50.0)
        if np.any(m_eq):
            eta_curve = np.abs(fy_h[m_eq] - fy_lr[m_eq]) / fy_h[m_eq] * 100.0
            ax1.plot(delta_mm[m_eq], eta_curve, linestyle=ls, lw=1.8, color=c, label=label)

    ax0.set_xlabel("压头净压入挠度 δ_net = |Uy| - δ_gap (mm)")
    ax0.set_ylabel("竖向反力幅值 (N)")
    ax0.set_title("Stage 3d 三点弯载荷–净挠度与速率无关性对比")
    ax0.grid(True, alpha=0.3)
    ax0.legend(fontsize=8)

    ax1.axhspan(0, 5.0, color="#2ca02c", alpha=0.12, label="准静态平衡门禁 (< 5%)")
    ax1.axhline(5.0, color="#2ca02c", ls="--", lw=1.2)
    ax1.set_ylim(0, 40)
    ax1.set_xlabel("压头净压入挠度 δ_net (mm)")
    ax1.set_ylabel("全梁动静力不平衡度 ||F_head| - (|F_L|+|F_R|)| / |F_head| (%)")
    ax1.set_title("压头与双支座竖向反力闭合收敛过程")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(FIGS_DIR / "12a_stage3d_tpb_equilibrium_and_rate.png")
    plt.close(fig)

    # Plot 2: Spanwise displacement continuity (D1 broken *excavate vs D3 Symbiotic HCP)
    fig, ax = plt.subplots(figsize=(9.5, 4.8), dpi=160)
    d1_dir = STAGE3D_DIR / "D1_zerogap_raw_b1116" / "out-Cornejo_stage3d_D1_zerogap_raw"
    if d1_dir.exists():
        x_f1, u_f1 = extract_beam_profile_fem(d1_dir / "Cornejo_stage3d_D1_zerogap_raw-M-30000.vtk")
        x_d1, u_d1 = extract_beam_profile_dem(
            d1_dir / "Cornejo_stage3d_D1_zerogap_raw-dem-particles-1.vtk",
            d1_dir / "Cornejo_stage3d_D1_zerogap_raw-dem-particles-30000.vtk",
        )
        ax.scatter(x_f1, u_f1, s=10, color="#999999", alpha=0.6, label="D1 (*excavate) 左右 FEM 翼 (恒为 0 μm 脱开)")
        ax.scatter(x_d1, u_d1, s=8, color="#ff7f0e", alpha=0.6, label="D1 (*excavate) 中部 DEM 球 (孤立下移)")

    target_sym = next((c for c in cases if "D3b" in c[0]), next((c for c in cases if "D3a" in c[0]), cases[0]))
    _, sym_dir, _, _, _, _, _, _, _, _ = target_sym
    mv_list = sorted(sym_dir.glob("*-M-*.vtk"), key=lambda p: int(re.findall(r"(\d+)\.vtk$", p.name)[0]))
    pv_list = sorted(sym_dir.glob("*-dem-particles-*.vtk"), key=lambda p: int(re.findall(r"(\d+)\.vtk$", p.name)[0]))
    if mv_list and len(pv_list) >= 2:
        xf, uf = extract_beam_profile_fem(mv_list[-1])
        xd, ud = extract_beam_profile_dem(pv_list[0], pv_list[-1])
        ax.scatter(xf, uf, s=14, color="#1f77b4", label=f"{target_sym[0]} 左右 FEM 翼节点 Uy")
        ax.scatter(xd, ud, s=8, color="#d62728", alpha=0.75, label=f"{target_sym[0]} 中部 HCP 颗粒 dy")

    ax.axvline(-30.0, color="k", ls="--", lw=1.0, alpha=0.6, label="FEM–DEM 耦合界面 x = ±30 mm")
    ax.axvline(+30.0, color="k", ls="--", lw=1.0, alpha=0.6)
    ax.set_xlabel("梁轴向坐标 x (mm)")
    ax.set_ylabel("梁中面竖向挠度 Uy (μm)")
    ax.set_title("跨界面竖向变形协调性对比：内置 *excavate 脱开 vs 显式 HCP + bond_fem 共生连续")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)
    fig.tight_layout()
    fig.savefig(FIGS_DIR / "12b_stage3d_spanwise_continuity.png")
    plt.close(fig)

    (STAGE3D_DIR / "stage3d_quantitative_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
