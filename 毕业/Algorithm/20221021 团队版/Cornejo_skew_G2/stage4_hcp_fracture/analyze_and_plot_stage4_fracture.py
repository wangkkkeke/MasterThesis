# -*- coding: utf-8 -*-
"""
Stage 4 Comprehensive Post-Processor & 3D Helical Crack Surface Reconstructor
Analyzes:
  - S4c_sharp2mm_skew45 : Formal sharp 1.80mm 45-deg skew notch (Mode I+III helical twist)
  - S4b_sharp2mm_gamma0 : Sharp 1.80mm 0-deg straight notch (Pure Mode-I internal control)
  - S4a_skew45          : Surface-carved bloated-slot diagnostic case (w_eff ~ 6.2 mm)
Generates:
  1. figs/13a_stage4_P_delta_vs_CornejoFig26.png
  2. figs/13b_stage4_3D_helical_crack_twist.png
  3. figs/13c_stage4_notch_representation_mechanism.png
  4. stage4_hcp_fracture/stage4_fracture_metrics.json
"""
from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

TEAM_ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
STAGE4_DIR = TEAM_ROOT / "Cornejo_skew_G2" / "stage4_hcp_fracture"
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


def parse_particles_vtk(vtk_path: Path) -> np.ndarray:
    txt = vtk_path.read_text(encoding="utf-8", errors="ignore")
    mp = re.search(r"POINTS\s+(\d+)\s+\S+\n(.*?)(?=\n(?:VERTICES|CELLS|POINT_DATA)|\Z)", txt, re.S)
    pts = np.array([float(x) for x in mp.group(2).split()]).reshape(-1, 3)
    return pts


def parse_broken_bonds_vtk(vtk_path: Path) -> tuple[int, int, np.ndarray]:
    txt = vtk_path.read_text(encoding="utf-8", errors="ignore")
    mp = re.search(r"POINTS\s+(\d+)\s+\S+\n(.*?)(?=\nLINES)", txt, re.S)
    pts = np.array([float(x) for x in mp.group(2).split()]).reshape(-1, 2, 3)
    mid = pts.mean(axis=1)
    mb = re.search(r"SCALARS\s+broken\s+\S+(?:\s+\d+)?\nLOOKUP_TABLE\s+\S+\n(.*?)(?=\nSCALARS|\Z)", txt, re.S)
    brk = np.array([int(float(x)) for x in mb.group(1).split()[: len(mid)]])
    return len(mid), int(np.sum(brk > 0)), mid[brk > 0]


def compute_twist_profile(broken_mids: np.ndarray) -> list[dict]:
    if len(broken_mids) == 0:
        return []
    bins = [(18.5, 22.0), (22.0, 25.5), (25.5, 30.0), (30.0, 36.0), (36.0, 43.0), (43.0, 51.0)]
    prof = []
    x_mm = broken_mids[:, 0] * 1e3
    y_mm = broken_mids[:, 1] * 1e3
    z_mm = broken_mids[:, 2] * 1e3
    corridor = np.abs(x_mm) <= 14.0
    for ylo, yhi in bins:
        m = corridor & (y_mm >= ylo) & (y_mm < yhi)
        if np.sum(m) >= 4 and np.std(z_mm[m]) > 0.7:
            slope, x0 = np.polyfit(z_mm[m], x_mm[m], 1)
            gamma_eff = math.degrees(math.atan(-slope))
            prof.append(
                {
                    "y_mid_mm": round(0.5 * (ylo + yhi), 2),
                    "y_range_mm": [ylo, yhi],
                    "n_broken": int(np.sum(m)),
                    "gamma_eff_deg": round(gamma_eff, 2),
                    "x_mean_mm": round(float(np.mean(x_mm[m])), 3),
                    "x_front_z_m4_mm": round(float(slope * (-4.0) + x0), 3),
                    "x_back_z_p4_mm": round(float(slope * (4.0) + x0), 3),
                }
            )
    return prof


def analyze_case(label: str, out_dir: Path, head_gap_mm: float = 0.060) -> dict:
    lh = load_monitor(out_dir, "load_head")
    sL = load_monitor(out_dir, "support_L")
    sR = load_monitor(out_dir, "support_R")
    dn = np.abs(lh["uy"]) * 1e3 - head_gap_mm
    fh = np.abs(lh["fy"])
    flr = np.abs(sL["fy"]) + np.abs(sR["fy"])
    fmean = 0.5 * (fh + flr)

    bvtk = sorted(out_dir.glob("*-dem-bonds-*.vtk"), key=lambda p: int(re.findall(r"(\d+)\.vtk$", p.name)[0]))
    bond_hist = []
    final_mids = np.zeros((0, 3))
    collar_mids = np.zeros((0, 3))
    collar_twist_deg = None
    n_total_bonds = 0
    first_break_info = None

    for b in bvtk:
        st = int(re.findall(r"(\d+)\.vtk$", b.name)[0])
        d_mm = float(np.interp(st, lh["step"], dn))
        f_at_st = float(np.interp(st, lh["step"], fh))
        nb_tot, nb_brk, mids = parse_broken_bonds_vtk(b)
        n_total_bonds = nb_tot
        iface_brk = int(np.sum(np.abs(mids[:, 0]) > 0.025)) if len(mids) else 0
        bond_hist.append(
            {
                "step": st,
                "delta_net_mm": round(d_mm, 4),
                "F_head_N": round(f_at_st, 1),
                "broken": nb_brk,
                "iface_broken_gt25mm": iface_brk,
            }
        )
        if nb_brk > 0 and first_break_info is None:
            first_break_info = {"step": st, "delta_net_mm": round(d_mm, 4), "F_head_N": round(f_at_st, 1), "broken": nb_brk}
        if 8 <= nb_brk <= 35 and len(collar_mids) == 0:
            collar_mids = mids
            tp = compute_twist_profile(mids)
            if tp:
                collar_twist_deg = tp[0]["gamma_eff_deg"]
        if b == bvtk[-1]:
            final_mids = mids

    valid = dn >= 0.0
    idx_pk_h = int(np.argmax(fh * valid))
    idx_pk_lr = int(np.argmax(flr * valid))
    idx_pk_m = int(np.argmax(fmean * valid))

    # Elastic secant slope between dn = 0.02 mm and 0.12 mm
    el_mask = (dn >= 0.02) & (dn <= 0.12)
    k_el_head = float(np.polyfit(dn[el_mask], fh[el_mask], 1)[0]) if np.any(el_mask) else 0.0
    k_el_sup = float(np.polyfit(dn[el_mask], flr[el_mask], 1)[0]) if np.any(el_mask) else 0.0

    twist_prof = compute_twist_profile(final_mids)

    return {
        "label": label,
        "dn": dn,
        "fh": fh,
        "flr": flr,
        "fmean": fmean,
        "step": lh["step"],
        "K_el_head_N_per_mm": round(k_el_head, 1),
        "K_el_sup_N_per_mm": round(k_el_sup, 1),
        "first_break_vtk": first_break_info,
        "collar_initiation_twist_deg": collar_twist_deg,
        "peak_F_head_N": round(float(fh[idx_pk_h]), 2),
        "peak_dn_head_mm": round(float(dn[idx_pk_h]), 4),
        "peak_step_head": int(lh["step"][idx_pk_h]),
        "peak_F_sup_N": round(float(flr[idx_pk_lr]), 2),
        "peak_dn_sup_mm": round(float(dn[idx_pk_lr]), 4),
        "peak_step_sup": int(lh["step"][idx_pk_lr]),
        "peak_F_mean_N": round(float(fmean[idx_pk_m]), 2),
        "peak_dn_mean_mm": round(float(dn[idx_pk_m]), 4),
        "end_F_head_N": round(float(fh[-1]), 2),
        "end_F_sup_N": round(float(flr[-1]), 2),
        "end_dn_mm": round(float(dn[-1]), 4),
        "n_total_bonds": n_total_bonds,
        "n_broken_end": bond_hist[-1]["broken"] if bond_hist else 0,
        "n_iface_broken_end": bond_hist[-1]["iface_broken_gt25mm"] if bond_hist else 0,
        "y_min_broken_mm": round(float(final_mids[:, 1].min() * 1e3), 2) if len(final_mids) else None,
        "y_max_broken_mm": round(float(final_mids[:, 1].max() * 1e3), 2) if len(final_mids) else None,
        "bond_hist": bond_hist,
        "twist_profile": twist_prof,
        "final_mids": final_mids,
        "collar_mids": collar_mids,
    }


def main() -> None:
    FIGS_DIR.mkdir(parents=True, exist_ok=True)
    s4c_out = STAGE4_DIR / "S4c_sharp2mm_skew45_b1116" / "out-Cornejo_stage4_S4c_sharp2mm_skew45"
    s4b_out = STAGE4_DIR / "S4b_sharp2mm_gamma0_b1116" / "out-Cornejo_stage4_S4b_sharp2mm_gamma0"
    s4a_out = STAGE4_DIR / "S4a_skew45_sigt40MPa_b1116" / "out-Cornejo_stage4_S4a_skew45_sigt40MPa"

    res_c = analyze_case("S4c 锐化斜缺口 γ=45° (槽宽1.80mm)", s4c_out)
    res_b = analyze_case("S4b 锐化直缺口 γ=0° (纯I型对照)", s4b_out) if s4b_out.exists() else None
    res_a = analyze_case("S4a 球面排斥挖槽 γ=45° (宽槽6.2mm诊断)", s4a_out) if s4a_out.exists() else None

    # Cornejo (2020) Fig. 26 digitized numerical reference curve (m -> mm, N)
    cornejo_fig26_d_mm = np.array([0.0, 0.04, 0.08, 0.12, 0.16, 0.188, 0.195, 0.200])
    cornejo_fig26_F_N = np.array([0.0, 385.0, 770.0, 1155.0, 1535.0, 1805.0, 1690.0, 1420.0])

    # ---------------------------------------------------------
    # Figure 13a: Force-displacement & bond breakage evolution
    # ---------------------------------------------------------
    fig, ax1 = plt.subplots(figsize=(9.2, 5.6), dpi=180)
    m_c = res_c["dn"] >= -0.005
    ax1.plot(
        res_c["dn"][m_c], res_c["fh"][m_c], "-", color="#d62728", lw=2.0,
        label=f"S4c 斜缺口 (γ=45°) |F_head| (峰 {res_c['peak_F_head_N']:.0f} N @ {res_c['peak_dn_head_mm']:.3f} mm)",
    )
    ax1.plot(
        res_c["dn"][m_c], res_c["flr"][m_c], "--", color="#ff7f0e", lw=1.7,
        label=f"S4c 斜缺口 (γ=45°) |F_L|+|F_R| (峰 {res_c['peak_F_sup_N']:.0f} N @ {res_c['peak_dn_sup_mm']:.3f} mm)",
    )
    if res_b is not None:
        m_b = res_b["dn"] >= -0.005
        ax1.plot(
            res_b["dn"][m_b], res_b["fh"][m_b], "-.", color="#1f77b4", lw=1.75,
            label=f"S4b 直缺口对照 (γ=0° 纯I型) |F_head| (峰 {res_b['peak_F_head_N']:.0f} N)",
        )
    if res_a is not None:
        m_a = (res_a["dn"] >= -0.005) & (res_a["dn"] <= 0.24)
        ax1.plot(
            res_a["dn"][m_a], res_a["fh"][m_a], ":", color="#9467bd", lw=1.5, alpha=0.85,
            label=f"S4a 宽槽诊断 (w_eff≈6.2mm) |F_head| (峰 {res_a['peak_F_head_N']:.0f} N)",
        )
    ax1.plot(
        cornejo_fig26_d_mm, cornejo_fig26_F_N, "o-", color="#111111", lw=1.9, ms=5.0,
        label="Cornejo et al. (2020) Fig.26 数值参考曲线 (Gf=3000 J/m²)",
    )

    ax1.set_xlim(-0.005, 0.238)
    ax1.set_ylim(0, 2250)
    ax1.set_xlabel("跨中净加载挠度 δ_net = |Uy| - δ_gap (mm)")
    ax1.set_ylabel("三点弯竖向荷载 (N)")
    ax1.set_title("Cornejo 斜切口三点弯梁荷载–挠度响应与断键演化对比 (Build 8.7.97)")
    ax1.grid(True, alpha=0.3)

    ax2 = ax1.twinx()
    bh_d = [b["delta_net_mm"] for b in res_c["bond_hist"] if b["delta_net_mm"] >= 0]
    bh_n = [b["broken"] for b in res_c["bond_hist"] if b["delta_net_mm"] >= 0]
    ax2.plot(bh_d, bh_n, "s:", color="#2ca02c", lw=1.6, ms=4.2, label="S4c 累计断键数 N_broken (根)")
    ax2.set_ylabel("累计断键数 (根)", color="#2ca02c")
    ax2.set_ylim(0, 320)
    ax2.tick_params(axis="y", labelcolor="#2ca02c")

    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=7.8, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(FIGS_DIR / "13a_stage4_P_delta_vs_CornejoFig26.png")
    plt.close(fig)

    # ---------------------------------------------------------
    # Figure 13b: 4-panel 3D helical crack surface & twist angle
    # ---------------------------------------------------------
    mids = res_c["final_mids"] * 1e3
    cor = mids[np.abs(mids[:, 0]) <= 14.0] if len(mids) else mids
    col_init = res_c["collar_mids"] * 1e3

    fig = plt.figure(figsize=(13.4, 9.8), dpi=180)
    ax_3d = fig.add_subplot(2, 2, 1, projection="3d")
    if len(cor):
        sc = ax_3d.scatter(cor[:, 0], cor[:, 2], cor[:, 1], c=cor[:, 1], cmap="viridis", s=14, alpha=0.86)
        plt.colorbar(sc, ax=ax_3d, shrink=0.62, pad=0.08, label="截面高度 y (mm)")
    if len(col_init):
        ax_3d.scatter(col_init[:, 0], col_init[:, 2], col_init[:, 1], color="#d62728", s=34, marker="^", label="达峰前斜交起裂核 (300k步)")
    ax_3d.plot([5.0, -5.0], [-5.0, 5.0], [20.0, 20.0], "r-", lw=2.8, label="初始 45° 斜切口尖端线 (y=20mm)")
    ax_3d.set_xlim(-8, 8)
    ax_3d.set_ylim(-5, 5)
    ax_3d.set_zlim(18, 52)
    ax_3d.set_xlabel("纵向 x (mm)")
    ax_3d.set_ylabel("厚度 z (mm)")
    ax_3d.set_zlabel("高度 y (mm)")
    ax_3d.set_title("(a) S4c 三维裂纹断键空间分布 (底部斜交起裂→上部正交)")
    ax_3d.view_init(elev=23, azim=-54)
    ax_3d.legend(loc="upper left", fontsize=7.8)

    ax_xz = fig.add_subplot(2, 2, 2)
    z_line = np.linspace(-5, 5, 50)
    ax_xz.plot(-z_line, z_line, "k--", lw=1.7, label="初始 45° 斜切口中线 xc(z)=-z")
    ax_xz.axvline(-0.51, color="#555555", ls=":", lw=1.4, label="上部正交解理面 x≈-0.51 mm (0°)")
    if len(col_init):
        ax_xz.scatter(col_init[:, 0], col_init[:, 2], s=42, marker="^", color="#d62728", alpha=0.9, label="300k步起裂核 (γ_eff=+29.6°)")
    slices = [
        ((19.0, 22.0), "#1f77b4", "o", "终态底部起裂层 y∈[19.0,22.0) mm (γ=+15.4°)"),
        ((22.0, 25.5), "#ff7f0e", "s", "中部过渡层 y∈[22.0,25.5) mm (γ=+1.9°)"),
        ((25.5, 50.0), "#2ca02c", "d", "上部正交贯通翼 y∈[25.5,50.0) mm (γ=0.0°)"),
    ]
    for (ylo, yhi), col, mk, lbl in slices:
        if len(cor):
            ms = (cor[:, 1] >= ylo) & (cor[:, 1] < yhi)
            if np.any(ms):
                ax_xz.scatter(cor[ms, 0], cor[ms, 2], s=20, marker=mk, color=col, alpha=0.72, label=lbl)
    ax_xz.set_xlim(-6.5, 6.5)
    ax_xz.set_ylim(-5.2, 5.2)
    ax_xz.set_xlabel("纵向 x (mm)")
    ax_xz.set_ylabel("厚度 z (mm)")
    ax_xz.set_title("(b) 俯视 (x–z) 分层切片：底部反对称斜交向跨中正交面收敛")
    ax_xz.grid(True, alpha=0.3)
    ax_xz.legend(loc="lower left", fontsize=7.6)

    ax_xy = fig.add_subplot(2, 2, 3)
    # Show initial 45-deg slot projection at front z=-4mm (x=+4mm) and back z=+4mm (x=-4mm)
    ax_xy.plot([4.0, 4.0], [0.0, 20.0], "--", color="#1f77b4", lw=2.0, label="前表面带切口投影 (z≈-4mm, x≈+4mm)")
    ax_xy.plot([-4.0, -4.0], [0.0, 20.0], "--", color="#d62728", lw=2.0, label="后表面带切口投影 (z≈+4mm, x≈-4mm)")
    z_bands = [
        ((-5.0, -2.0), "#1f77b4", "o", "前表面带断键 z∈[-5,-2] mm (由 +x 向跨中汇聚)"),
        ((-1.5, 1.5), "#2ca02c", "s", "厚度中面带断键 z∈[-1.5,+1.5] mm"),
        ((2.0, 5.0), "#d62728", "^", "后表面带断键 z∈[+2,+5] mm (由 -x 向跨中汇聚)"),
    ]
    for (zlo, zhi), col, mk, lbl in z_bands:
        if len(cor):
            mz = (cor[:, 2] >= zlo) & (cor[:, 2] <= zhi)
            if np.any(mz):
                ax_xy.scatter(cor[mz, 0], cor[mz, 1], s=20, marker=mk, color=col, alpha=0.78, label=lbl)
    ax_xy.set_xlim(-6.5, 6.5)
    ax_xy.set_ylim(0, 54)
    ax_xy.set_xlabel("纵向 x (mm)")
    ax_xy.set_ylabel("高度 y (mm)")
    ax_xy.set_title("(c) 正视 (x–y) 前后表面裂纹轨迹 (对标 Buchholz Fig.25)")
    ax_xy.grid(True, alpha=0.3)
    ax_xy.legend(loc="lower left", fontsize=7.5)

    ax_tw = fig.add_subplot(2, 2, 4)
    if res_c["twist_profile"]:
        yc = [r["y_mid_mm"] for r in res_c["twist_profile"]]
        gc = [r["gamma_eff_deg"] for r in res_c["twist_profile"]]
        ax_tw.plot([20.0] + yc, [45.0] + gc, "o-", color="#d62728", lw=2.2, ms=6, label="S4c 锐化斜缺口 (γ0=45°, 终态分层拟合)")
    if res_c["collar_initiation_twist_deg"] is not None:
        ax_tw.plot([20.8], [res_c["collar_initiation_twist_deg"]], "^", color="#8c0000", ms=9, label=f"S4c 起裂核初态 (300k步): γ={res_c['collar_initiation_twist_deg']:.1f}°")
    if res_a is not None and res_a["twist_profile"]:
        ya = [r["y_mid_mm"] for r in res_a["twist_profile"]]
        ga = [r["gamma_eff_deg"] for r in res_a["twist_profile"]]
        ax_tw.plot([20.0] + ya, [45.0] + ga, "d:", color="#9467bd", lw=1.7, ms=5, label="S4a 宽槽诊断 (γ0=45°, 视距通道锁死≈0°)")
    if res_b is not None and res_b["twist_profile"]:
        yb = [r["y_mid_mm"] for r in res_b["twist_profile"]]
        gb = [r["gamma_eff_deg"] for r in res_b["twist_profile"]]
        ax_tw.plot([20.0] + yb, [0.0] + gb, "s--", color="#1f77b4", lw=1.8, ms=5, label="S4b 锐化直缺口对照 (γ0=0° 纯I型)")
    ax_tw.axhline(0.0, color="k", ls=":", lw=1.1)
    ax_tw.set_xlabel("梁截面高度 y (mm)")
    ax_tw.set_ylabel("裂纹面有效扭转角 γ_eff (deg)")
    ax_tw.set_title("(d) 裂纹面有效扭转角 γ_eff(y) 沿韧带高度演化对比")
    ax_tw.set_ylim(-6, 48)
    ax_tw.grid(True, alpha=0.3)
    ax_tw.legend(loc="upper right", fontsize=7.8)

    fig.tight_layout()
    fig.savefig(FIGS_DIR / "13b_stage4_3D_helical_crack_twist.png")
    plt.close(fig)

    # ---------------------------------------------------------
    # Figure 13c: Thin-Beam Notch Representation Mechanism (S4a vs S4c)
    # ---------------------------------------------------------
    if res_a is not None:
        p_a = parse_particles_vtk(s4a_out / "Cornejo_stage4_S4a_skew45_sigt40MPa-dem-particles-1.vtk") * 1e3
        p_c = parse_particles_vtk(s4c_out / "Cornejo_stage4_S4c_sharp2mm_skew45-dem-particles-1.vtk") * 1e3
        fig, (axL, axR) = plt.subplots(1, 2, figsize=(11.6, 4.8), dpi=180)
        z_ln = np.linspace(-5, 5, 100)
        for ax, pts_m, ttl in [
            (axL, p_a, "(a) S4a 球面排斥挖槽 (d_perp < w/2+r, 等效空槽≈6.2mm)\nx=-0.51mm 形成无阻断贯通通道 → 抑制底部 45° 起裂"),
            (axR, p_c, "(b) S4c 物理槽宽锐化挖槽 (|s_perp| ≤ 1.02r, 槽宽 1.80mm)\n前后表面保留实体壁阻断竖直切面 → 强制沿 45° 切口起裂扭转"),
        ]:
            sub = pts_m[(pts_m[:, 1] < 19.5) & (np.abs(pts_m[:, 0]) <= 10.5)]
            ax.scatter(sub[:, 0], sub[:, 2], s=26, color="#4c78a8", alpha=0.78, label="y < 20mm 切口段实存 DEM 球心")
            ax.plot(-z_ln, z_ln, "r-", lw=2.0, label="理论 45° 切口中心线 xc(z)=-z")
            ax.fill_betweenx(z_ln, -z_ln - math.sqrt(2.0), -z_ln + math.sqrt(2.0), color="#ff9896", alpha=0.28, label="理论 w=2.0mm 切口槽投影")
            ax.axvline(-0.51, color="#d62728", ls="--", lw=1.8, label="x = -0.51 mm 竖直剖面线")
            ax.set_xlim(-10.0, 10.0)
            ax.set_ylim(-5.2, 5.2)
            ax.set_xlabel("纵向坐标 x (mm)")
            ax.set_ylabel("厚度坐标 z (mm)")
            ax.set_title(ttl, fontsize=9.5)
            ax.grid(True, alpha=0.3)
            ax.legend(loc="lower left", fontsize=7.5)
        fig.tight_layout()
        fig.savefig(FIGS_DIR / "13c_stage4_notch_representation_mechanism.png")
        plt.close(fig)

    def strip_nd(d: dict | None) -> dict | None:
        if d is None:
            return None
        return {k: v for k, v in d.items() if not isinstance(v, np.ndarray)}

    out_json = {
        "S4c_sharp2mm_skew45": strip_nd(res_c),
        "S4b_sharp2mm_gamma0": strip_nd(res_b),
        "S4a_bloated_skew45": strip_nd(res_a),
    }
    (STAGE4_DIR / "stage4_fracture_metrics.json").write_text(json.dumps(out_json, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out_json, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
