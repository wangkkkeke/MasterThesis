# -*- coding: utf-8 -*-
"""
Publication-Grade 300-DPI Figure Generator for P1 Chapter 4 Uniaxial Tension/Compression
Deformation Coordination Benchmark:
  - P1_01_Model_Schematic_and_Quasistatic_Equilibrium.png
  - P1_02_Bilinear_Tension_Compression_and_Calibration.png
  - P1_03_Interface_Continuity_Poisson_and_v2_vs_v3.png
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P1_uniaxial_coordination_benchmark")
FDIR = BENCH_DIR / "formal_run"
FIG_DIR = BENCH_DIR / "figs"

C_HCP = 0.200 / 82.0
R_SPHERE = C_HCP / (2.0 * math.sqrt(8.0 / 3.0))
IFACE_GAP = 5.0e-6
L_WING = 0.020
L_DEM = 8 * C_HCP + 2.0 * (R_SPHERE + IFACE_GAP)
L_TOT = 2.0 * L_WING + L_DEM
S_IF1_MM = L_WING * 1e3
S_IF2_MM = (L_WING + L_DEM) * 1e3
L_TOT_MM = L_TOT * 1e3
E_FEM_GPA = 28.0
K_BAR_ANA_KN_MM = (28.0e9 * 1.44e-4 / L_TOT) / 1e6  # 66.6272 N/um


def shade_dem_zone(ax, alpha: float = 0.10) -> None:
    ax.axvspan(S_IF1_MM, S_IF2_MM, color="#ff7f0e", alpha=alpha, label="中部 HCP DEM 区")
    ax.axvline(S_IF1_MM, color="#d62728", ls="--", lw=0.9)
    ax.axvline(S_IF2_MM, color="#d62728", ls="--", lw=0.9)


def generate_all_figures() -> list[str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    summary = json.loads((FDIR / "analysis_all_formal.json").read_text(encoding="utf-8"))
    npz = np.load(FDIR / "profiles_all_formal.npz")

    saved = []

    # ==========================================================================
    # Figure 1: 3-Zone Schematic, Quasi-Static Equilibrium & Rate Independence
    # ==========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.0), dpi=300)

    # (a) Geometric & Boundary Condition Schematic
    ax = axes[0, 0]
    ax.set_xlim(-8, 74.5)
    ax.set_ylim(-14, 16)
    r_top = patches.Rectangle((0, -6), S_IF1_MM, 12, facecolor="#cfe2f3", edgecolor="#1f77b4", lw=1.4, label="连续体翼 (C3D4)")
    r_dem = patches.Rectangle((S_IF1_MM + 0.2, -6), S_IF2_MM - S_IF1_MM - 0.4, 12, facecolor="#fce5cd", edgecolor="#e69138", lw=1.4, label="中部 HCP 离散元 (1,092 球)")
    r_bot = patches.Rectangle((S_IF2_MM, -6), L_WING * 1e3, 12, facecolor="#cfe2f3", edgecolor="#1f77b4", lw=1.4)
    ax.add_patch(r_top)
    ax.add_patch(r_dem)
    ax.add_patch(r_bot)

    # Draw representative spheres inside DEM zone
    for sx in np.linspace(S_IF1_MM + 1.4, S_IF2_MM - 1.4, 9):
        for sy in [-4.0, -1.35, 1.35, 4.0]:
            circ = patches.Circle((sx, sy), radius=0.85, facecolor="#f6b26b", edgecolor="#b45f06", lw=0.5, alpha=0.85)
            ax.add_patch(circ)

    ax.axvline(S_IF1_MM, color="#d62728", ls="--", lw=1.3)
    ax.axvline(S_IF2_MM, color="#d62728", ls="--", lw=1.3)
    ax.text(10.0, 7.6, "上游 FEM 段\n20.00 mm (2,160 元)", ha="center", va="bottom", fontsize=8.2, color="#0b5394", fontweight="bold")
    ax.text(0.5 * (S_IF1_MM + S_IF2_MM), 7.6, "中部零间隙 HCP 段\n21.02 mm (17 层, 5,491 键)", ha="center", va="bottom", fontsize=8.2, color="#b45f06", fontweight="bold")
    ax.text(S_IF2_MM + 10.0, 7.6, "下游 FEM 段\n20.00 mm (2,160 元)", ha="center", va="bottom", fontsize=8.2, color="#0b5394", fontweight="bold")

    ax.annotate("Iface1 (5 μm)\n154 根面键", xy=(S_IF1_MM, -6), xytext=(S_IF1_MM - 4.5, -12.3),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0), fontsize=7.6, color="#d62728", ha="center")
    ax.annotate("Iface2 (5 μm)\n154 根面键", xy=(S_IF2_MM, -6), xytext=(S_IF2_MM + 4.5, -12.3),
                arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.0), fontsize=7.6, color="#d62728", ha="center")

    # Roller fixed end at s=0 and axial load arrow at s=L_tot
    ax.plot([0, 0], [-7.5, 7.5], color="#222222", lw=2.5)
    ax.text(-1.0, 0.0, "end_fix\n$v_s=0$\n横向自由", ha="right", va="center", fontsize=7.8, fontweight="bold")
    ax.annotate("", xy=(L_TOT_MM + 8.5, 0.0), xytext=(L_TOT_MM + 1.0, 0.0),
                arrowprops=dict(arrowstyle="<->", color="#2ca02c", lw=2.2))
    ax.text(L_TOT_MM + 6.8, -3.2, "准静态拉/压\n$\\Delta L = \\pm 30\\ \\mu$m", ha="center", va="top", fontsize=7.8, color="#1b7837", fontweight="bold")
    ax.set_xlabel("统一轴向坐标 $s = -y$ (mm)")
    ax.set_ylabel("截面横向坐标 $x$ (mm)")
    ax.set_title("(a) 三分区双共生界面 (FEM–DEM–FEM) 单轴拉压构型与静定边界")
    ax.grid(alpha=0.18)

    # (b) Force-Elongation & Half-Rate Independence (U0_FEM_T vs U3_TensMatch_T vs Slow)
    ax = axes[0, 1]
    dL_grid = np.linspace(0, 30.0, 100)
    ax.plot(dL_grid, K_BAR_ANA_KN_MM * dL_grid, "k:", lw=1.5, label=f"1D 解析解 $EA/L$ ({summary['U0_FEM_T']['F_ana_end_N']:.1f} N)")
    ax.plot(npz["U0_FEM_T__dL_um"], 0.5 * (npz["U0_FEM_T__F_load_N"] + npz["U0_FEM_T__F_fix_N"]),
            color="#444444", ls="--", lw=1.4, label=f"U0_FEM_T 纯连续体 ({summary['U0_FEM_T']['F_avg_end_N']:.1f} N)")
    ax.plot(npz["U3_TensMatch_T__dL_um"], 0.5 * (npz["U3_TensMatch_T__F_load_N"] + npz["U3_TensMatch_T__F_fix_N"]),
            color="#1f77b4", lw=1.7, label=f"U3_TensMatch_T 标准速率 ({summary['U3_TensMatch_T']['F_avg_end_N']:.1f} N)")
    ax.plot(npz["U3_TensMatch_T_slow__dL_um"], 0.5 * (npz["U3_TensMatch_T_slow__F_load_N"] + npz["U3_TensMatch_T_slow__F_fix_N"]),
            color="#2ca02c", ls="-.", lw=1.5, label=f"U3_TensMatch_T_slow 半速对照 ({summary['U3_TensMatch_T_slow']['F_avg_end_N']:.1f} N)")
    ax.set_xlabel("轴向总伸长量 $\\Delta L$ (μm)")
    ax.set_ylabel("平均轴向拉力 $F_{ax}$ (N)")
    rate_diff = abs(summary["U3_TensMatch_T"]["K_bar_secant_MN_m"] / summary["U3_TensMatch_T_slow"]["K_bar_secant_MN_m"] - 1.0) * 100.0
    ax.set_title(f"(b) 轴向拉力–伸长曲线与准静态速率无关性 (半速刚度差 {rate_diff:.3f}%)")
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(alpha=0.25)

    # (c) Dual-End Reaction Force Closure (F_load vs F_fix) for U3_TensMatch_T
    ax = axes[1, 0]
    t_ms = npz["U3_TensMatch_T__t_s"] * 1e3
    Fl = npz["U3_TensMatch_T__F_load_N"]
    Ff = npz["U3_TensMatch_T__F_fix_N"]
    ax.plot(t_ms, Fl, color="#1f77b4", lw=1.5, label="加载端反力 $F_{load}(t)$ ($s = L_{tot}$)")
    ax.plot(t_ms, Ff, color="#d62728", ls="--", lw=1.5, label="固定端反力 $F_{fix}(t)$ ($s = 0$)")
    ax.plot(t_ms, np.abs(Fl - Ff), color="#ff7f0e", lw=1.1, label="两端反力绝对差 $|F_{load} - F_{fix}|$")
    ax.set_xlabel("物理时间 $t$ (ms)")
    ax.set_ylabel("轴向反力 (N)")
    ax.set_title(f"(c) U3_TensMatch_T 两端反力实时静力闭合 (末态不平衡度 {summary['U3_TensMatch_T']['force_imbalance_end_pct']:.3f}%)")
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(alpha=0.25)

    # (d) Interface Displacement Time Histories (Iface1 & Iface2 vs Analytical 1/3 & 2/3 Ratios)
    ax = axes[1, 1]
    dL_t = npz["U3_TensMatch_T__dL_um"]
    ax.plot(t_ms, dL_t * (S_IF1_MM / L_TOT_MM), "k:", lw=1.2, label=f"Iface1 解析轨迹 ($s_{{I1}}/L = {S_IF1_MM/L_TOT_MM:.3f}$)")
    ax.plot(t_ms, npz["U3_TensMatch_T__us_if1_mon_um"], color="#1f77b4", lw=1.5, label="U3_TensMatch_T Iface1 实测位移")
    ax.plot(t_ms, dL_t * (S_IF2_MM / L_TOT_MM), "k--", lw=1.2, label=f"Iface2 解析轨迹 ($s_{{I2}}/L = {S_IF2_MM/L_TOT_MM:.3f}$)")
    ax.plot(t_ms, npz["U3_TensMatch_T__us_if2_mon_um"], color="#2ca02c", lw=1.5, label="U3_TensMatch_T Iface2 实测位移")
    ax.set_xlabel("物理时间 $t$ (ms)")
    ax.set_ylabel("界面截面轴向位移 $u_s$ (μm)")
    ax.set_title(f"(d) 上下双界面轴向位移时程演化 (末态动能比 $E_k/W_{{ext}}$={summary['U3_TensMatch_T']['Ek_tot_ratio_pct']:.4f}%)")
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    p1 = FIG_DIR / "P1_01_Model_Schematic_and_Quasistatic_Equilibrium.png"
    fig.savefig(p1)
    plt.close(fig)
    saved.append(str(p1))

    # ==========================================================================
    # Figure 2: 4x2 Tension-Compression Bilinear Asymmetry & Single-Round Calibration
    # ==========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), dpi=300)

    # (a) Full Bipolar (-30 um to +30 um) Force-Displacement Curves
    ax = axes[0, 0]
    dL_full = np.linspace(-30.0, 30.0, 200)
    ax.plot(dL_full, K_BAR_ANA_KN_MM * dL_full, "k:", lw=1.4, label=f"1D 线弹性理论解 ($K_{{ana}}={K_BAR_ANA_KN_MM:.2f}$ N/μm)")

    groups = [
        ("U0_FEM", "U0 纯 FEM 基准 (拉压对称)", "#333333", "--", 1.4),
        ("U1_Raw", "U1 未标定初值 ($k_n=\\pi rE/2$)", "#d62728", "-", 1.5),
        ("U2_P0Match", "U2 P0压缩波标定 ($k_n^{P0}$)", "#ff7f0e", "-.", 1.6),
        ("U3_TensMatch", "U3 单轮拉伸标定 ($k_n^{tens}$)", "#1f77b4", "-", 1.8),
    ]
    for prefix, lbl, col, ls, lw in groups:
        x_c = npz[f"{prefix}_C__dL_um"][::-1]
        y_c = (0.5 * (npz[f"{prefix}_C__F_load_N"] + npz[f"{prefix}_C__F_fix_N"]))[::-1]
        x_t = npz[f"{prefix}_T__dL_um"]
        y_t = 0.5 * (npz[f"{prefix}_T__F_load_N"] + npz[f"{prefix}_T__F_fix_N"])
        ax.plot(np.concatenate([x_c, x_t]), np.concatenate([y_c, y_t]), color=col, ls=ls, lw=lw, label=lbl)

    ax.axhline(0, color="gray", lw=0.7)
    ax.axvline(0, color="gray", lw=0.7)
    ax.set_xlabel("轴向总变形 $\\Delta L$ (μm，受压 $<0$ / 受拉 $>0$)")
    ax.set_ylabel("轴向荷载 $F_{ax}$ (N)")
    ax.set_title("(a) 零间隙 HCP 共生杆拉压双线性刚度响应 ($\\Delta L = \\pm 30\\ \\mu$m)")
    ax.legend(fontsize=7.8, loc="upper left")
    ax.grid(alpha=0.25)

    # (b) Full-Bar Axial Displacement Profile u_s(s) under Uniaxial TENSION (+30 um)
    ax = axes[0, 1]
    shade_dem_zone(ax)
    s_line = np.linspace(0, L_TOT_MM, 200)
    ax.plot(s_line, 30.0 * s_line / L_TOT_MM, "k:", lw=1.4, label="1D 解析线性位移 $u_s = \\varepsilon_0 s$")
    for code, lbl, col, mk in [
        ("U0_FEM_T", "U0_FEM_T (纯连续体)", "#333333", None),
        ("U1_Raw_T", "U1_Raw_T (未标定 DEM 偏刚)", "#d62728", "s"),
        ("U2_P0Match_T", "U2_P0Match_T (P0压缩标定偏柔)", "#ff7f0e", "^"),
        ("U3_TensMatch_T", "U3_TensMatch_T (拉伸标定对齐)", "#1f77b4", "o"),
    ]:
        fs = npz[f"{code}__fem_s_m"] * 1e3
        fu = npz[f"{code}__fem_us_um"]
        ds = npz[f"{code}__dem_s_m"] * 1e3
        du = npz[f"{code}__dem_us_um"]
        all_s = np.concatenate([fs, ds])
        all_u = np.concatenate([fu, du])
        idx = np.argsort(all_s)
        ax.plot(all_s[idx], all_u[idx], color=col, lw=1.5, marker=mk, markevery=6 if mk else None, ms=3.8, label=lbl)
    ax.set_xlabel("轴向坐标 $s$ (mm)")
    ax.set_ylabel("截面平均轴向位移 $u_s(s)$ (μm)")
    ax.set_title("(b) 单轴拉伸 (+30 μm) 全杆位移剖面与跨双界面斜率协调")
    ax.legend(fontsize=7.6, loc="upper left")
    ax.grid(alpha=0.25)

    # (c) Full-Bar Axial Displacement Profile u_s(s) under Uniaxial COMPRESSION (-30 um)
    ax = axes[1, 0]
    shade_dem_zone(ax)
    ax.plot(s_line, -30.0 * s_line / L_TOT_MM, "k:", lw=1.4, label="1D 解析线性位移 $u_s = -\\varepsilon_0 s$")
    for code, lbl, col, mk in [
        ("U0_FEM_C", "U0_FEM_C (纯连续体)", "#333333", None),
        ("U1_Raw_C", "U1_Raw_C (未标定 2.53× 过刚)", "#d62728", "s"),
        ("U2_P0Match_C", "U2_P0Match_C (P0压缩标定对齐)", "#2ca02c", "o"),
        ("U3_TensMatch_C", "U3_TensMatch_C (拉伸标定受压倍增)", "#1f77b4", "^"),
    ]:
        fs = npz[f"{code}__fem_s_m"] * 1e3
        fu = npz[f"{code}__fem_us_um"]
        ds = npz[f"{code}__dem_s_m"] * 1e3
        du = npz[f"{code}__dem_us_um"]
        all_s = np.concatenate([fs, ds])
        all_u = np.concatenate([fu, du])
        idx = np.argsort(all_s)
        ax.plot(all_s[idx], all_u[idx], color=col, lw=1.5, marker=mk, markevery=6 if mk else None, ms=3.8, label=lbl)
    ax.set_xlabel("轴向坐标 $s$ (mm)")
    ax.set_ylabel("截面平均轴向位移 $u_s(s)$ (μm)")
    ax.set_title("(c) 单轴压缩 (-30 μm) 全杆位移剖面与 P0 动态压缩标定闭环")
    ax.legend(fontsize=7.6, loc="lower left")
    ax.grid(alpha=0.25)

    # (d) Bar Chart of Measured DEM Interior Effective Modulus (Tension vs Compression)
    ax = axes[1, 1]
    labels_g = ["U1_Raw\n(第一性初值)", "U2_P0Match\n(P0压缩波标定)", "U3_TensMatch\n(单轮拉伸标定)"]
    e_tens = [
        summary["U1_Raw_T"]["dem_metrics"]["E_dem_bulk_GPa"],
        summary["U2_P0Match_T"]["dem_metrics"]["E_dem_bulk_GPa"],
        summary["U3_TensMatch_T"]["dem_metrics"]["E_dem_bulk_GPa"],
    ]
    e_comp = [
        summary["U1_Raw_C"]["dem_metrics"]["E_dem_bulk_GPa"],
        summary["U2_P0Match_C"]["dem_metrics"]["E_dem_bulk_GPa"],
        summary["U3_TensMatch_C"]["dem_metrics"]["E_dem_bulk_GPa"],
    ]
    xp = np.arange(len(labels_g))
    w = 0.34
    b1 = ax.bar(xp - w / 2, e_tens, width=w, color="#1f77b4", alpha=0.88, label="单轴受拉有效模量 $E_{DEM,tens}$ ($1\\,k_n$)")
    b2 = ax.bar(xp + w / 2, e_comp, width=w, color="#ff7f0e", alpha=0.88, label="单轴受压有效模量 $E_{DEM,comp}$ ($2\\,k_n$)")
    ax.axhline(E_FEM_GPA, color="#d62728", ls="--", lw=1.4, label="连续体目标模量 $E_{FEM} = 28.0$ GPa")
    for bars in (b1, b2):
        for rect in bars:
            h = rect.get_height()
            ax.text(rect.get_x() + rect.get_width() / 2.0, h + 0.8, f"{h:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.set_xticks(xp)
    ax.set_xticklabels(labels_g)
    ax.set_ylim(0, max(e_comp) * 1.16)
    ax.set_ylabel("DEM 内部周期区有效杨氏模量 $E_{eff}$ (GPa)")
    ratio_u1 = e_comp[0] / e_tens[0]
    ax.set_title(f"(d) DEM 体相拉压模量解耦实测对比 (实测受压/受拉比 = {ratio_u1:.3f})")
    ax.legend(fontsize=7.8, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    p2 = FIG_DIR / "P1_02_Bilinear_Tension_Compression_and_Calibration.png"
    fig.savefig(p2)
    plt.close(fig)
    saved.append(str(p2))

    # ==========================================================================
    # Figure 3: Micro-Level Interface Jump Residual, 3D Poisson Profile & v=2 vs v=3
    # ==========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.0), dpi=300)

    # (a) Axial Displacement Residual u_s(s) - u_ana(s) (in um) across both interfaces
    ax = axes[0, 0]
    shade_dem_zone(ax)
    ax.axhline(0.0, color="k", ls=":", lw=1.1)
    for code, lbl, col, ls, mk in [
        ("U0_FEM_T", "U0_FEM_T 纯连续体基准", "#333333", "--", None),
        ("U3_TensMatch_T", "U3_TensMatch_T (v = 2.0 全量面键)", "#1f77b4", "-", "o"),
        ("U4_TensMatch_T_v3", "U4_TensMatch_T_v3 (v = 3.0 增量面键)", "#2ca02c", "-.", "^"),
    ]:
        dL_c = summary[code]["dL_end_um"]
        fs = npz[f"{code}__fem_s_m"] * 1e3
        fu = npz[f"{code}__fem_us_um"]
        ds = npz[f"{code}__dem_s_m"] * 1e3
        du = npz[f"{code}__dem_us_um"]
        all_s = np.concatenate([fs, ds])
        all_u = np.concatenate([fu, du])
        idx = np.argsort(all_s)
        s_sorted = all_s[idx]
        res_um = all_u[idx] - dL_c * (s_sorted / L_TOT_MM)
        ax.plot(s_sorted, res_um, color=col, ls=ls, lw=1.5, marker=mk, markevery=4 if mk else None, ms=3.8, label=lbl)
    ax.set_xlabel("轴向坐标 $s$ (mm)")
    ax.set_ylabel("相对理论线性位移偏差 $u_s(s) - u_s^{ana}(s)$ (μm)")
    ax.set_title(f"(a) 全杆轴向位移残差剖面 (U3 全场 RMSE = {summary['U3_TensMatch_T']['profile_rmse_vs_linear_um']:.4f} μm)")
    ax.legend(fontsize=8.0, loc="best")
    ax.grid(alpha=0.25)

    # (b) 3D Transverse Poisson Strain Profile eps_lat(s) across FEM-DEM-FEM
    ax = axes[0, 1]
    shade_dem_zone(ax)
    eps_nom_ue = summary["U3_TensMatch_T"]["eps_nom_ue"]
    ax.axhline(-0.25 * eps_nom_ue, color="k", ls=":", lw=1.2, label=f"连续体理论横向泊松应变 $-\\nu\\varepsilon_0$ ({-0.25*eps_nom_ue:.2f} με)")
    for code, lbl, col, ls in [
        ("U0_FEM_T", "U0_FEM_T 纯连续体 ($\\nu = 0.250$)", "#333333", "--"),
        ("U3_TensMatch_T", f"U3_TensMatch_T (v=2.0, DEM $\\nu_{{eff}}={summary['U3_TensMatch_T']['dem_metrics']['nu_dem_eff']:.3f}$)", "#1f77b4", "-"),
        ("U4_TensMatch_T_v3", f"U4_TensMatch_T_v3 (v=3.0, DEM $\\nu_{{eff}}={summary['U4_TensMatch_T_v3']['dem_metrics']['nu_dem_eff']:.3f}$)", "#2ca02c", "-."),
    ]:
        fs = npz[f"{code}__fem_s_m"] * 1e3
        fe = npz[f"{code}__fem_elat_ue"]
        ds = npz[f"{code}__dem_s_m"] * 1e3
        de = npz[f"{code}__dem_elat_ue"]
        ax.plot(fs[fs <= S_IF1_MM + 0.1], fe[fs <= S_IF1_MM + 0.1], color=col, ls=ls, lw=1.6, label=lbl)
        if len(ds) > 0:
            ax.plot(ds, de, color=col, ls=ls, lw=1.6, marker="o", markevery=3, ms=3.3)
        ax.plot(fs[fs >= S_IF2_MM - 0.1], fe[fs >= S_IF2_MM - 0.1], color=col, ls=ls, lw=1.6)
    ax.set_xlabel("轴向坐标 $s$ (mm)")
    ax.set_ylabel("截面横向泊松线应变 $\\varepsilon_\\perp = (\\varepsilon_{xx}+\\varepsilon_{zz})/2$ (με)")
    ax.set_title("(b) 三维横向泊松收缩跨双界面协调过渡剖面")
    ax.legend(fontsize=7.8, loc="best")
    ax.grid(alpha=0.25)

    # (c) Direct Comparison of v = 2.0 vs v = 3.0 Force-Displacement & Difference
    ax = axes[1, 0]
    F_v2 = 0.5 * (npz["U3_TensMatch_T__F_load_N"] + npz["U3_TensMatch_T__F_fix_N"])
    F_v3 = 0.5 * (npz["U4_TensMatch_T_v3__F_load_N"] + npz["U4_TensMatch_T_v3__F_fix_N"])
    dL_v2 = npz["U3_TensMatch_T__dL_um"]
    ax.plot(dL_v2, F_v2, color="#1f77b4", lw=1.8, label=f"v = 2.0 全量位移面粘结 (末态 {summary['U3_TensMatch_T']['F_avg_end_N']:.2f} N)")
    ax.plot(npz["U4_TensMatch_T_v3__dL_um"], F_v3, color="#2ca02c", ls="--", lw=1.7, label=f"v = 3.0 增量位移面粘结 (末态 {summary['U4_TensMatch_T_v3']['F_avg_end_N']:.2f} N)")
    n_min = min(len(F_v2), len(F_v3))
    ax.plot(dL_v2[:n_min], (F_v3[:n_min] - F_v2[:n_min]) * 20.0, color="#d62728", lw=1.1, label="两者荷载差 $\\times 20$ ($F_{v=3} - F_{v=2}$)")
    ax.set_xlabel("轴向总伸长量 $\\Delta L$ (μm)")
    ax.set_ylabel("轴向拉力 (N)")
    v23_diff = abs(summary["U4_TensMatch_T_v3"]["K_bar_secant_MN_m"] / summary["U3_TensMatch_T"]["K_bar_secant_MN_m"] - 1.0) * 100.0
    ax.set_title(f"(c) 面粘结本构 v = 2.0 与 v = 3.0 传力等价性核验 (刚度差 {v23_diff:.4f}%)")
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(alpha=0.25)

    # (d) Summary Error Benchmark Bar Chart (Reaction Force Error, Profile Max Error, Interface Jump, Imbalance)
    ax = axes[1, 1]
    metric_names = ["反力相对解析解\n$|\\Delta F|/F_{ana}$", "全杆位移最大偏差\n$\\max|\\delta u_s|/\\Delta L$", "Iface1 外推跳变\n$|\\Delta u_{I1}|/\\Delta L$", "Iface2 外推跳变\n$|\\Delta u_{I2}|/\\Delta L$", "两端静力不平衡\n$\\eta_{eq}$"]
    u3_dm = summary["U3_TensMatch_T"]["dem_metrics"]
    u4_dm = summary["U4_TensMatch_T_v3"]["dem_metrics"]
    vals_v2 = [
        abs(summary["U3_TensMatch_T"]["F_err_vs_ana_pct"]),
        summary["U3_TensMatch_T"]["profile_max_err_pct_dL"],
        u3_dm["rel_extrap_jump_if1_pct_dL"],
        u3_dm["rel_extrap_jump_if2_pct_dL"],
        summary["U3_TensMatch_T"]["force_imbalance_end_pct"],
    ]
    vals_v3 = [
        abs(summary["U4_TensMatch_T_v3"]["F_err_vs_ana_pct"]),
        summary["U4_TensMatch_T_v3"]["profile_max_err_pct_dL"],
        u4_dm["rel_extrap_jump_if1_pct_dL"],
        u4_dm["rel_extrap_jump_if2_pct_dL"],
        summary["U4_TensMatch_T_v3"]["force_imbalance_end_pct"],
    ]
    xm = np.arange(len(metric_names))
    wm = 0.34
    r1 = ax.bar(xm - wm / 2, vals_v2, width=wm, color="#1f77b4", alpha=0.88, label="U3_TensMatch_T (v = 2.0)")
    r2 = ax.bar(xm + wm / 2, vals_v3, width=wm, color="#2ca02c", alpha=0.88, label="U4_TensMatch_T_v3 (v = 3.0)")
    ax.axhline(2.0, color="#d62728", ls="--", lw=1.2, label="2.0% 精度参考门禁")
    for bars in (r1, r2):
        for rect in bars:
            h = rect.get_height()
            ax.text(rect.get_x() + rect.get_width() / 2.0, h + 0.04, f"{h:.2f}%", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(xm)
    ax.set_xticklabels(metric_names, fontsize=8.0)
    ax.set_ylim(0, max(max(vals_v2), max(vals_v3), 2.2) * 1.22)
    ax.set_ylabel("相对误差百分比 (%)")
    ax.set_title("(d) 单轴拉伸标定模型各项协调误差汇总")
    ax.legend(fontsize=8.0, loc="upper right")
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    p3 = FIG_DIR / "P1_03_Interface_Continuity_Poisson_and_v2_vs_v3.png"
    fig.savefig(p3)
    plt.close(fig)
    saved.append(str(p3))

    return saved


if __name__ == "__main__":
    out_figs = generate_all_figures()
    for p in out_figs:
        print(f"[SAVED] {p}")
