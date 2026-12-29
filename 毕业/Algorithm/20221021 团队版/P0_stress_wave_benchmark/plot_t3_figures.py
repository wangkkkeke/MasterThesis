# -*- coding: utf-8 -*-
"""
Publication-Grade Diagnostic & Verification Figure Generator for P0 Task T3:
  Fig 1: Model A pure-FEM multi-station waveforms, energy closure & 60mm overshoot mechanism
  Fig 2: Model B-raw vs Model B-match multi-station DEM waveforms, cap-echo isolation & calibration match
  Fig 3: Three-model wave-speed linear regression & s-t space-time propagation comparison
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")
FDIR = BENCH_DIR / "formal_46000"
FIG_DIR = BENCH_DIR / "figs"


def plot_all_t3() -> list[str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    da = np.load(FDIR / "waveforms_A_50step.npz")
    db_raw = np.load(FDIR / "waveforms_B_raw_50step.npz")
    db_mat = np.load(FDIR / "waveforms_B_match_50step.npz")
    ja = json.loads((FDIR / "analysis_T3A_model_A.json").read_text(encoding="utf-8"))
    jbr = json.loads((FDIR / "analysis_T3B_B_raw.json").read_text(encoding="utf-8"))
    jbm = json.loads((FDIR / "analysis_T3C_B_match.json").read_text(encoding="utf-8"))

    saved = []

    # ------------------------------------------------------------------
    # Figure 1: Model A Pure FEM Benchmark & 60 mm Overshoot Forensic
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.8), dpi=220)
    t_mon_us = da["mon_M1_t_s"] * 1e6
    t_vtk_us = da["t_s"] * 1e6

    ax = axes[0, 0]
    for st, lbl, col in [
        ("load", "Load (s=0.000 m)", "#222222"),
        ("M1a", "M1a (s=0.060 m)", "#1f77b4"),
        ("M1", "M1 (s=0.100 m)", "#2ca02c"),
        ("M1b", "M1b (s=0.140 m)", "#17becf"),
        ("M3a", "M3a (s=0.260 m)", "#ff7f0e"),
        ("M3", "M3 (s=0.300 m)", "#d62728"),
        ("M3b", "M3b (s=0.340 m)", "#9467bd"),
    ]:
        ax.plot(t_mon_us, -da[f"mon_{st}_vy"] * 1e3, label=lbl, lw=1.15, color=col)
    ax.axhline(10.0, ls="--", lw=0.8, color="gray")
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("截面平均轴向速度 $v_s$ (mm/s)")
    ax.set_title("(a) Model A 纯 FEM 全测站速度时程 (5步采样)")
    ax.legend(fontsize=7.5, ncol=2, loc="upper right")
    ax.grid(alpha=0.25)

    ax = axes[0, 1]
    m_zoom = (t_vtk_us >= 14.0) & (t_vtk_us <= 56.0)
    m_mon_z = (t_mon_us >= 14.0) & (t_mon_us <= 56.0)
    ax.plot(t_mon_us[m_mon_z], -da["mon_M1a_vy"][m_mon_z] * 1e3, label="zMonitor 等权均值 (49节点)", color="#1f77b4", lw=1.3)
    ax.plot(t_vtk_us[m_zoom], da["fem_M1a_vs_area"][m_zoom] * 1e3, "--", label="面积加权截面均值 (VTK)", color="#d62728", lw=1.3)
    ax.plot(t_vtk_us[m_zoom], da["fem_M1a_vs_center"][m_zoom] * 1e3, ":", label="截面中心节点 (0,0)", color="#2ca02c", lw=1.0)
    ax.plot(t_vtk_us[m_zoom], da["fem_M1a_vs_corner"][m_zoom] * 1e3, "-.", label="四角点均值 (±6,±6 mm)", color="#9467bd", lw=1.0)
    ax.axvline(30.015, ls="--", color="black", lw=0.9, label="t=30.015 μs (v=10.643 mm/s)")
    ax.axhline(10.0, ls="--", color="gray", lw=0.8)
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("M1a 轴向速度 $v_s$ (mm/s)")
    ax.set_title("(b) 60 mm 测站 (M1a) 10.643 mm/s 超调机理分解")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.25)

    ax = axes[1, 0]
    t_load_us = da["mon_load_t_s"] * 1e6
    dt_m = float(da["mon_load_t_s"][1] - da["mon_load_t_s"][0])
    w_cum = np.cumsum(da["mon_load_fy"] * (-da["mon_load_vy"]) * dt_m) * 1e6
    ax.plot(t_load_us, w_cum, label="外力累计输入功 $W_{in}$", color="black", lw=1.5)
    ax.plot(t_vtk_us, (da["ek_fem_t"] + da["es_fem_t"]) * 1e6, "--", label="FEM 总机械能 $E_k+E_s$", color="#d62728", lw=1.3)
    ax.plot(t_vtk_us, da["ek_fem_t"] * 1e6, label="动能 $E_k$", color="#1f77b4", lw=1.0)
    ax.plot(t_vtk_us, da["es_fem_t"] * 1e6, label="应变能 $E_s$", color="#2ca02c", lw=1.0)
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("能量 (μJ)")
    ax.set_title(f"(c) Model A 无阻尼能量闭合 (误差 {ja['energy_and_flux']['energy_error_vs_Win_pct']:+.4f}%)")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    ax = axes[1, 1]
    im = ax.pcolormesh(t_vtk_us, da["s_grid_fem"] * 1e3, da["vs_fem_grid"].T * 1e3, shading="auto", cmap="RdBu_r", vmin=-3, vmax=20)
    plt.colorbar(im, ax=ax, label="$v_s$ (mm/s)")
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("传播轴坐标 s = -y (mm)")
    ax.set_title("(d) Model A 轴向波场 s–t 云图与远端自由面反射")
    ax.invert_yaxis()

    fig.tight_layout()
    f1 = FIG_DIR / "T3_01_ModelA_waveforms_and_overshoot.png"
    fig.savefig(f1)
    plt.close(fig)
    saved.append(str(f1))

    # ------------------------------------------------------------------
    # Figure 2: Model B-raw vs Model B-match Pure DEM Propagation
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(13, 8.8), dpi=220)
    tb_r = db_raw["t_s"] * 1e6
    tb_m = db_mat["t_s"] * 1e6

    for idx_col, (db, jb, title_tag) in enumerate([
        (db_raw, jbr, f"(a) B-raw 纯 DEM 波形 (实测 c2={jbr['wave_speeds']['c2_primary_M1a_M1b_std_lp80k_m_s']:.1f} m/s)"),
        (db_mat, jbm, f"(b) B-match 标定后波形 (实测 c2={jbm['wave_speeds']['c2_primary_M1a_M1b_std_lp80k_m_s']:.1f} m/s)"),
    ]):
        ax = axes[0, idx_col]
        tt = db["t_s"] * 1e6
        for st, lbl, col in [
            ("M1a", "M1a (0.060 m)", "#1f77b4"),
            ("M1", "M1 (0.100 m)", "#2ca02c"),
            ("M1b", "M1b (0.140 m)", "#ff7f0e"),
            ("M2p", "M2+ (0.206 m)", "#d62728"),
            ("M3", "M3 (0.300 m)", "#9467bd"),
        ]:
            ax.plot(tt, db[f"dem_{st}_vs"] * 1e3, label=lbl, lw=1.2, color=col)
        ax.axvline(105.40, ls=":", color="black", lw=0.9, label="s=0 缓冲帽二次回波重入 (105.4 μs)")
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("DEM 单胞薄片速度 $v_s$ (mm/s)")
        ax.set_title(title_tag)
        ax.legend(fontsize=7.5)
        ax.grid(alpha=0.25)

    ax = axes[1, 0]
    im2 = ax.pcolormesh(tb_r, db_raw["s_layers_dem"] * 1e3, db_raw["vs_dem_layers"].T * 1e3, shading="auto", cmap="RdBu_r", vmin=-3, vmax=20)
    plt.colorbar(im2, ax=ax, label="$v_s$ (mm/s)")
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("DEM 层坐标 s (mm)")
    ax.set_title("(c) B-raw 离散晶格 s–t 时空传播图")
    ax.invert_yaxis()

    ax = axes[1, 1]
    im3 = ax.pcolormesh(tb_m, db_mat["s_layers_dem"] * 1e3, db_mat["vs_dem_layers"].T * 1e3, shading="auto", cmap="RdBu_r", vmin=-3, vmax=20)
    plt.colorbar(im3, ax=ax, label="$v_s$ (mm/s)")
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("DEM 层坐标 s (mm)")
    ax.set_title("(d) B-match 标定后离散晶格 s–t 时空传播图")
    ax.invert_yaxis()

    fig.tight_layout()
    f2 = FIG_DIR / "T3_02_B_raw_vs_B_match_waveforms.png"
    fig.savefig(f2)
    plt.close(fig)
    saved.append(str(f2))
    return saved


if __name__ == "__main__":
    print(plot_all_t3())
