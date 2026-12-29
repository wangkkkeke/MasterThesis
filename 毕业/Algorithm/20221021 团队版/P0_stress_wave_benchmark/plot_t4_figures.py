# -*- coding: utf-8 -*-
"""
Publication-Grade Diagnostic & Verification Figure Generator for P0 Task T4:
  Fig 1: C-raw vs C-match exact Model-A-subtracted reflection, downstream transmission,
         interface kinematic continuity & frequency-domain |R(f)|
  Fig 2: Full-bar stitched FEM+DEM s-t wavefields (C-raw vs C-match), energy partition & 1D closure bar chart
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


def plot_all_t4() -> list[str]:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    da = np.load(FDIR / "waveforms_A_50step.npz")
    dcr = np.load(FDIR / "waveforms_C_raw_50step.npz")
    dcm = np.load(FDIR / "waveforms_C_match_50step.npz")
    jcr = json.loads((FDIR / "analysis_T4_C_raw.json").read_text(encoding="utf-8"))
    jcm = json.loads((FDIR / "analysis_T4_C_match.json").read_text(encoding="utf-8"))

    saved = []

    # ------------------------------------------------------------------
    # Fig 1: Reflection, Transmission, Interface Continuity & |R(f)|
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.0), dpi=220)

    n_m = min(len(da["mon_M1_vy"]), len(dcr["mon_M1_vy"]), len(dcm["mon_M1_vy"]))
    t_mon_us = dcm["mon_M1_t_s"][:n_m] * 1e6
    dt_mon = float(dcm["mon_M1_t_s"][1] - dcm["mon_M1_t_s"][0])
    v_inc = -da["mon_M1_vy"][:n_m]
    v_ref_raw = (-dcr["mon_M1_vy"][:n_m]) - v_inc
    v_ref_mat = (-dcm["mon_M1_vy"][:n_m]) - v_inc

    # (a) Exact reflected waveforms at M1 (s=0.100 m)
    ax = axes[0, 0]
    m_r = (t_mon_us >= 75.0) & (t_mon_us <= 138.0)
    ax.plot(t_mon_us[m_r], v_ref_raw[m_r] * 1e3, color="#d62728", lw=1.3,
            label=f"C-raw 实测反射 (平台 $R_v$={jcr['upstream_FEM_reflection']['M1']['Rv_plateau_pct']:+.2f}%)")
    ax.plot(t_mon_us[m_r], v_ref_mat[m_r] * 1e3, color="#1f77b4", lw=1.4,
            label=f"C-match 实测反射 (平台 $R_v$={jcm['upstream_FEM_reflection']['M1']['Rv_plateau_pct']:+.2f}%)")
    ax.axhline(jcr["theory_1D_longwave"]["Rv_theory_pct"] * 0.1, ls="--", color="#d62728", alpha=0.6, lw=0.9,
               label=f"C-raw 1D理论 ({jcr['theory_1D_longwave']['Rv_theory_pct']:+.2f}%)")
    ax.axhline(jcm["theory_1D_longwave"]["Rv_theory_pct"] * 0.1, ls=":", color="#1f77b4", alpha=0.7, lw=0.9,
               label=f"C-match 1D理论 ({jcm['theory_1D_longwave']['Rv_theory_pct']:+.2f}%)")
    ax.axhline(0.0, color="gray", lw=0.7)
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("M1 界面反射速度 $v_{ref} = v_C - v_A$ (mm/s)")
    ax.set_title("(a) 上游 FEM 测站 M1 (0.100 m) 精确差减界面反射波")
    ax.legend(fontsize=7.5, loc="lower right")
    ax.grid(alpha=0.25)

    # (b) Downstream transmitted waveforms at M3a (s=0.260 m)
    ax = axes[0, 1]
    t_vtk_us = dcm["t_s"] * 1e6
    ax.plot(da["mon_M3a_t_s"] * 1e6, -da["mon_M3a_vy"] * 1e3, color="#444444", ls="--", lw=1.1, label="Model A 纯 FEM 基准 (s=0.260 m)")
    ax.plot(t_vtk_us, dcr["dem_M3a_vs"] * 1e3, color="#d62728", lw=1.3,
            label=f"C-raw 透射波 (平台 $T_v$={jcr['downstream_DEM_transmission']['M3a']['Tv_plateau_pct']:.2f}%)")
    ax.plot(t_vtk_us, dcm["dem_M3a_vs"] * 1e3, color="#1f77b4", lw=1.4,
            label=f"C-match 透射波 (平台 $T_v$={jcm['downstream_DEM_transmission']['M3a']['Tv_plateau_pct']:.2f}%)")
    ax.set_xlim(55.0, 138.0)
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("M3a 下游轴向速度 $v_s$ (mm/s)")
    ax.set_title("(b) 下游 DEM 测站 M3a (0.260 m) 透射波形与纯 FEM 基准对照")
    ax.legend(fontsize=7.5, loc="upper left")
    ax.grid(alpha=0.25)

    # (c) Interface kinematic continuity (IfaceFEM vs IfaceDEM for C-match)
    ax = axes[1, 0]
    m_if = (t_vtk_us >= 52.0) & (t_vtk_us <= 105.0)
    ax.plot(t_vtk_us[m_if], dcm["fem_IfaceFEM_vs_area"][m_if] * 1e3, color="#2ca02c", lw=1.5, label="C-match FEM 界面面 (s=0.200 m)")
    ax.plot(t_vtk_us[m_if], dcm["dem_IfaceDEM_vs"][m_if] * 1e3, "--", color="#1f77b4", lw=1.4, label="C-match DEM 首层 A 面 (68 球)")
    ax.plot(t_vtk_us[m_if], (dcm["fem_IfaceFEM_vs_area"][m_if] - dcm["dem_IfaceDEM_vs"][m_if]) * 1e3 * 5.0,
            color="#ff7f0e", lw=1.0, label="界面速度差 ×5 ($v_{FEM} - v_{DEM}$)")
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("速度 (mm/s)")
    ax.set_title(f"(c) C-match 耦合界面运动学连续性 (RMS差 {jcm['interface_diagnostics']['IfaceFEM_vs_IfaceDEM_v_rms_diff_m_s']*1e3:.3f} mm/s)")
    ax.legend(fontsize=7.5)
    ax.grid(alpha=0.25)

    # (d) Frequency-domain |R(f)| at M1 (5-step monitor)
    ax = axes[1, 1]
    m_i1 = (t_mon_us >= 22.0) & (t_mon_us <= 75.0)
    m_r1 = (t_mon_us >= 80.0) & (t_mon_us <= 136.0)
    nfft = 16384
    freqs_khz = np.fft.rfftfreq(nfft, d=dt_mon) * 1e-3
    wi = np.zeros_like(v_inc); wi[m_i1] = v_inc[m_i1]
    wr_r = np.zeros_like(v_ref_raw); wr_r[m_r1] = v_ref_raw[m_r1]
    wr_m = np.zeros_like(v_ref_mat); wr_m[m_r1] = v_ref_mat[m_r1]
    Fi = np.fft.rfft(wi, n=nfft)
    Fr_r = np.fft.rfft(wr_r, n=nfft)
    Fr_m = np.fft.rfft(wr_m, n=nfft)
    mask_f = (freqs_khz >= 2.0) & (freqs_khz <= 90.0) & (np.abs(Fi) > 0.03 * np.max(np.abs(Fi)))
    ax.plot(freqs_khz[mask_f], 100.0 * np.abs(Fr_r[mask_f]) / np.abs(Fi[mask_f]), color="#d62728", lw=1.2, label="C-raw 频域反射率 $|R(f)|$")
    ax.plot(freqs_khz[mask_f], 100.0 * np.abs(Fr_m[mask_f]) / np.abs(Fi[mask_f]), color="#1f77b4", lw=1.3, label="C-match 频域反射率 $|R(f)|$")
    ax.axhline(abs(jcr["theory_1D_longwave"]["Rv_theory_pct"]), ls="--", color="#d62728", alpha=0.5, lw=0.9)
    ax.axhline(abs(jcm["theory_1D_longwave"]["Rv_theory_pct"]), ls=":", color="#1f77b4", alpha=0.6, lw=0.9)
    ax.set_xlabel("频率 f (kHz)")
    ax.set_ylabel("幅值反射率 $|R(f)|$ (%)")
    ax.set_title("(d) FEM–DEM 界面频域幅值反射传递函数 $|R(f)|$")
    ax.set_ylim(0, 28)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    f1 = FIG_DIR / "T4_01_Coupled_Reflection_Transmission_Comparison.png"
    fig.savefig(f1)
    plt.close(fig)
    saved.append(str(f1))

    # ------------------------------------------------------------------
    # Fig 2: Stitched Full-Bar s-t Wavefields & Energy Closure
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.0), dpi=220)

    for idx_c, (dc, title_s) in enumerate([
        (dcr, "(a) Model C-raw 全杆 FEM+DEM 拼接 s–t 波场 (明显界面反射 + 快透射波)"),
        (dcm, "(b) Model C-match 全杆 FEM+DEM 拼接 s–t 波场 (近零界面反射 + 等速平滑透射)"),
    ]):
        ax = axes[0, idx_c]
        s_all = np.concatenate([dc["s_grid_fem"], dc["s_layers_dem"]]) * 1e3
        vs_all = np.concatenate([dc["vs_fem_grid"], dc["vs_dem_layers"]], axis=1) * 1e3
        im = ax.pcolormesh(t_vtk_us, s_all, vs_all.T, shading="auto", cmap="RdBu_r", vmin=-3, vmax=15)
        ax.axhline(200.0, color="yellow", ls="--", lw=1.1, label="FEM–DEM 耦合界面 (s=200 mm)")
        plt.colorbar(im, ax=ax, label="$v_s$ (mm/s)")
        ax.set_xlabel("时间 t (μs)")
        ax.set_ylabel("传播轴坐标 s = -y (mm)")
        ax.set_title(title_s)
        ax.invert_yaxis()
        ax.legend(fontsize=7.5, loc="lower left")

    # (c) 3D Mechanical Energy transfer across interface (C-match)
    ax = axes[1, 0]
    w_in_uj = jcm["integrity"]["W_in_J"] * 1e6
    ax.axhline(w_in_uj, ls="--", color="black", lw=1.1, label=f"总输入功 $W_{{in}}$ = {w_in_uj:.4f} μJ")
    ax.plot(t_vtk_us, (dcm["ek_fem_t"] + dcm["es_fem_t"]) * 1e6, color="#2ca02c", lw=1.4, label="C-match 上游 FEM 总机械能 $E_{FEM}$")
    ax.plot(t_vtk_us, 2.0 * dcm["ek_dem_t"] * 1e6, color="#1f77b4", lw=1.4, label="C-match 下游 DEM 能量估计 $2 E_{k,DEM}$")
    ax.plot(t_vtk_us, (dcm["ek_fem_t"] + dcm["es_fem_t"] + 2.0 * dcm["ek_dem_t"]) * 1e6, ls="-.", color="#d62728", lw=1.2, label="合成总能量 $E_{FEM} + 2 E_{k,DEM}$")
    ax.set_xlabel("时间 t (μs)")
    ax.set_ylabel("能量 (μJ)")
    ax.set_title("(c) C-match 应力波跨界面机械能转移过程 (零断键无耗散)")
    ax.legend(fontsize=7.5, loc="right")
    ax.grid(alpha=0.25)

    # (d) Summary bar chart: 1D Energy Reflection/Transmission & Closure
    ax = axes[1, 1]
    labels = ["C-raw 理论", "C-raw 实测", "C-match 理论", "C-match 实测"]
    re_vals = [
        jcr["theory_1D_longwave"]["RE_theory_pct"],
        jcr["energy_closure"]["RE_M1_pct"],
        jcm["theory_1D_longwave"]["RE_theory_pct"],
        jcm["energy_closure"]["RE_M1_pct"],
    ]
    te_vals = [
        jcr["theory_1D_longwave"]["TE_theory_pct"],
        jcr["energy_closure"]["TE_M3a_vs_M1_pct"],
        jcm["theory_1D_longwave"]["TE_theory_pct"],
        jcm["energy_closure"]["TE_M3a_vs_M1_pct"],
    ]
    x = np.arange(len(labels))
    b1 = ax.bar(x, te_vals, width=0.52, color="#1f77b4", label="透射能量比 $T_E$ (%)")
    b2 = ax.bar(x, re_vals, width=0.52, bottom=te_vals, color="#d62728", label="反射能量比 $R_E$ (%)")
    ax.axhline(100.0, ls="--", color="black", lw=0.9)
    for i, (te, re_) in enumerate(zip(te_vals, re_vals)):
        ax.text(i, te * 0.5, f"$T_E$={te:.2f}%", ha="center", va="center", color="white", fontsize=8.5, fontweight="bold")
        ax.text(i, te + re_ + 1.2, f"$R_E$={re_:.3f}%\n和={te+re_:.2f}%", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylim(0, 114)
    ax.set_ylabel("相对入射能流占比 (%)")
    ax.set_title("(d) FEM–DEM 界面 1D 反射/透射能量分配与闭合对照")
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    f2 = FIG_DIR / "T4_02_Coupled_SpaceTime_and_EnergyClosure.png"
    fig.savefig(f2)
    plt.close(fig)
    saved.append(str(f2))
    return saved


if __name__ == "__main__":
    print(plot_all_t4())
