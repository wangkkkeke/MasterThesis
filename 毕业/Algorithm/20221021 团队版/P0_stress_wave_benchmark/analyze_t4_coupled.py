# -*- coding: utf-8 -*-
"""
Comprehensive Quantitative Interface Wave Transmission/Reflection & Energy Closure Analysis
for P0 Task T4 Coupled Benchmarks (Model C-raw & Model C-match vs. Model A Reference).

Key Physics & Signal Processing:
  1. Exact Incident/Reflected Separation in Upstream FEM via Model A Subtraction:
       v_ref(s, t) = v_C(s, t) - v_A(s, t)
       sig_ref(s, t) = sig_C(s, t) - sig_A(s, t)
     Because C-raw/C-match share the exact upstream FEM mesh, material, dt, and loading with Model A,
     this eliminates ALL Pochhammer-Chree incident-wave dispersion tails from the reflected wave!
  2. Strict Echo-Free Windows calibrated from T3 measured wave speeds (c1=3396.70, c2_raw=6811.36, c2_match=3421.81 m/s).
  3. Multi-metric R_v, T_v, R_E, T_E, R_E + T_E, interface phase delay, interface kinematic continuity,
     frequency-domain |R(f)| / |T(f)| transfer functions, and 3D momentum/energy diagnostics.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.signal import butter, filtfilt

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")
FDIR = BENCH_DIR / "formal_46000"
A_AREA = 0.012 * 0.012


def lowpass_zero_phase(y: np.ndarray, dt: float, fc_hz: float = 80e3, order: int = 4) -> np.ndarray:
    fs = 1.0 / dt
    b, a = butter(order, fc_hz / (0.5 * fs), btype="low")
    return filtfilt(b, a, y)


def xcorr_delay_substep(y1: np.ndarray, y2: np.ndarray, dt: float, t_arr: np.ndarray, t0: float, t1: float, max_lag_s: float) -> float:
    """Sub-sample parabolic cross-correlation delay (t_y2 - t_y1) within window [t0, t1] for y1."""
    m = (t_arr >= t0) & (t_arr <= t1)
    s1 = y1[m] - np.mean(y1[m])
    # Cross-correlate s1 against full y2 over lags around expected
    idx_start = int(np.where(m)[0][0])
    L = len(s1)
    max_lag_n = int(round(max_lag_s / dt))
    lags = np.arange(-max_lag_n, max_lag_n + 1)
    cc = np.zeros(len(lags), dtype=np.float64)
    for k, lag in enumerate(lags):
        j0 = idx_start + lag
        j1 = j0 + L
        if j0 < 0 or j1 > len(y2):
            cc[k] = -1e30
            continue
        s2 = y2[j0:j1] - np.mean(y2[j0:j1])
        denom = math.sqrt(float(np.sum(s1 * s1) * np.sum(s2 * s2)))
        cc[k] = float(np.sum(s1 * s2) / denom) if denom > 0 else -1e30
    best = int(np.argmax(cc))
    if 0 < best < len(cc) - 1:
        y_m, y_0, y_p = cc[best - 1], cc[best], cc[best + 1]
        denom_p = (y_m - 2.0 * y_0 + y_p)
        delta = 0.5 * (y_m - y_p) / denom_p if abs(denom_p) > 1e-15 else 0.0
    else:
        delta = 0.0
    return float((lags[best] + delta) * dt)


def analyze_coupled_case(
    case_name: str,
    da: np.lib.npyio.NpzFile,
    dc: np.lib.npyio.NpzFile,
    c1: float,
    Z1: float,
    c2: float,
    Z2: float,
    rho2_eff: float,
) -> dict:
    # 1. High-res 5-step monitor time base (dt = 15 ns)
    t_mon = dc["mon_M1_t_s"]
    dt_mon = float(t_mon[1] - t_mon[0])
    t_mon_us = t_mon * 1e6

    # 50-step VTK time base (dt = 150 ns)
    t_vtk = dc["t_s"]
    dt_vtk = float(t_vtk[1] - t_vtk[0])
    t_vtk_us = t_vtk * 1e6

    # Input work W_in
    w_in_c = float(np.trapezoid(dc["mon_load_fy"] * (-dc["mon_load_vy"]), dc["mon_load_t_s"]))
    w_in_a = float(np.trapezoid(da["mon_load_fy"] * (-da["mon_load_vy"]), da["mon_load_t_s"]))
    imp_ext_c = float(np.trapezoid(dc["mon_load_fy"], dc["mon_load_t_s"]))

    # 1D long-wave theory predictions
    Rv_th = (Z1 - Z2) / (Z1 + Z2)
    Tv_th = (2.0 * Z1) / (Z1 + Z2)
    RE_th = Rv_th ** 2
    TE_th = 1.0 - RE_th

    # 2. Upstream FEM exact incident vs reflected decomposition (5-step monitor, Model A subtraction)
    fem_stations = {"M1a": 0.060, "M1": 0.100, "M1b": 0.140, "M2m": 0.194}
    ref_results = {}
    for st, s_val in fem_stations.items():
        vs_a = -da[f"mon_{st}_vy"]
        vs_c = -dc[f"mon_{st}_vy"]
        # Align lengths if needed
        n_m = min(len(vs_a), len(vs_c))
        t_u = t_mon_us[:n_m]
        v_inc = vs_a[:n_m]
        v_tot = vs_c[:n_m]
        v_ref = v_tot - v_inc

        # Incident arrival & plateau window
        t_inc_on = (s_val / c1) * 1e6
        # Reflected arrival at s_val from s = 0.200: path = 0.200 + (0.200 - s_val) = 0.400 - s_val
        t_ref_on = ((0.400 - s_val) / c1) * 1e6
        # Load-end re-reflection arrives back at s_val: path = 0.400 + s_val
        t_reref_on = ((0.400 + s_val) / c1) * 1e6

        # Incident plateau [t_inc_on + 6, t_inc_on + 24] us
        m_inc_plat = (t_u >= t_inc_on + 6.0) & (t_u <= t_inc_on + 24.0)
        # Incident full pulse energy window [t_inc_on - 4, t_inc_on + 38] us (before reflection reaches M1b at 76.5us)
        t_inc_end = min(t_inc_on + 38.0, t_ref_on - 2.0)
        m_inc_e = (t_u >= t_inc_on - 4.0) & (t_u <= t_inc_end)

        # Reflected plateau [t_ref_on + 6, min(t_ref_on + 24, 136.0, t_reref_on - 2.0)]
        t_ref_plat_end = min(t_ref_on + 24.0, 136.0, t_reref_on - 2.0)
        m_ref_plat = (t_u >= t_ref_on + 6.0) & (t_u <= t_ref_plat_end)
        # Reflected full pulse energy window [t_ref_on - 4, min(t_ref_on + 38, 137.5, t_reref_on - 2.0)]
        t_ref_e_end = min(t_ref_on + 38.0, 137.5, t_reref_on - 2.0)
        m_ref_e = (t_u >= t_ref_on - 4.0) & (t_u <= t_ref_e_end)

        v_inc_plat = float(np.mean(v_inc[m_inc_plat]))
        v_ref_plat = float(np.mean(v_ref[m_ref_plat])) if np.any(m_ref_plat) else float("nan")
        v_ref_std = float(np.std(v_ref[m_ref_plat])) if np.any(m_ref_plat) else float("nan")
        v_ref_peak_abs = float(np.max(np.abs(v_ref[m_ref_e]))) if np.any(m_ref_e) else float("nan")
        v_ref_signed_peak = float(v_ref[m_ref_e][np.argmax(np.abs(v_ref[m_ref_e]))]) if np.any(m_ref_e) else float("nan")

        e_inc_zv2 = float(Z1 * A_AREA * np.trapezoid(v_inc[m_inc_e] ** 2, t_mon[:n_m][m_inc_e]))
        e_ref_zv2 = float(Z1 * A_AREA * np.trapezoid(v_ref[m_ref_e] ** 2, t_mon[:n_m][m_ref_e])) if np.any(m_ref_e) else 0.0
        RE_meas = e_ref_zv2 / e_inc_zv2 if e_inc_zv2 > 0 else float("nan")
        Rv_plat = v_ref_plat / v_inc_plat if abs(v_inc_plat) > 0 else float("nan")
        Rv_rms_mag = math.sqrt(max(RE_meas, 0.0))

        # Low-pass 80 kHz reflected plateau & energy
        v_inc_lp = lowpass_zero_phase(v_inc, dt_mon, 80e3)
        v_ref_lp = lowpass_zero_phase(v_ref, dt_mon, 80e3)
        RE_lp80k = float(np.trapezoid(v_ref_lp[m_ref_e] ** 2, t_mon[:n_m][m_ref_e]) / np.trapezoid(v_inc_lp[m_inc_e] ** 2, t_mon[:n_m][m_inc_e]))

        ref_results[st] = {
            "s_m": s_val,
            "t_inc_on_us": round(t_inc_on, 3),
            "t_ref_on_us": round(t_ref_on, 3),
            "t_ref_e_end_us": round(t_ref_e_end, 3),
            "v_inc_plat_m_s": round(v_inc_plat, 7),
            "v_ref_plat_m_s": round(v_ref_plat, 7),
            "v_ref_plat_std_m_s": round(v_ref_std, 7),
            "v_ref_signed_peak_m_s": round(v_ref_signed_peak, 7),
            "v_ref_peak_abs_over_v0_pct": round(100.0 * v_ref_peak_abs / 0.01, 3),
            "Rv_plateau": round(Rv_plat, 6),
            "Rv_plateau_pct": round(100.0 * Rv_plat, 3),
            "RE_meas": round(RE_meas, 7),
            "RE_meas_pct": round(100.0 * RE_meas, 4),
            "RE_lp80k_pct": round(100.0 * RE_lp80k, 4),
            "Rv_rms_mag_pct": round(100.0 * Rv_rms_mag, 3),
            "E_inc_zv2_J": e_inc_zv2,
            "E_ref_zv2_J": e_ref_zv2,
        }

    # 3. Downstream DEM Transmitted Wave Analysis (50-step VTK)
    t_iface_us = (0.200 / c1) * 1e6
    t_tip_pred_us = t_iface_us + (0.200 / c2) * 1e6

    # TipDEM observed arrival (50% of peak)
    v_tip = dc["dem_TipDEM_vs"]
    v_tip_max = float(np.max(v_tip))
    idx_tip = np.where(v_tip >= 0.5 * v_tip_max)[0]
    t_tip_obs_us = float(t_vtk_us[idx_tip[0]]) if (len(idx_tip) > 0 and v_tip_max > 0.005) else None

    dem_stations = {"M2p": 0.206, "M3a": 0.260, "M3": 0.300, "M3b": 0.340}
    tr_results = {}
    v_inc_ref_plat = ref_results["M1"]["v_inc_plat_m_s"]
    e_inc_ref = ref_results["M1"]["E_inc_zv2_J"]

    for st, s_val in dem_stations.items():
        v_tr = dc[f"dem_{st}_vs"]
        v_tr_lp = lowpass_zero_phase(v_tr, dt_vtk, 80e3)
        t_on = t_iface_us + ((s_val - 0.200) / c2) * 1e6
        t_echo_on = t_tip_pred_us + ((0.400 - s_val) / c2) * 1e6
        clean_full_pulse = (t_echo_on >= t_on + 32.0) and (t_on + 32.0 <= 137.5)

        t_plat_end = min(t_on + 24.0, t_echo_on - 2.0, 136.5)
        m_plat = (t_vtk_us >= t_on + 6.0) & (t_vtk_us <= t_plat_end)
        t_e_end = min(t_on + 38.0, t_echo_on - 2.0, 137.5)
        m_e = (t_vtk_us >= t_on - 4.0) & (t_vtk_us <= t_e_end)

        v_plat = float(np.mean(v_tr[m_plat])) if np.any(m_plat) else float("nan")
        v_plat_std = float(np.std(v_tr[m_plat])) if np.any(m_plat) else float("nan")
        v_peak = float(np.max(v_tr[m_e])) if np.any(m_e) else float("nan")
        overshoot_pct = 100.0 * (v_peak / v_plat - 1.0) if (not math.isnan(v_plat) and v_plat > 0) else float("nan")

        e_tr_zv2 = float(Z2 * A_AREA * np.trapezoid(v_tr[m_e] ** 2, t_vtk[m_e])) if np.any(m_e) else 0.0
        e_tr_lp80k = float(Z2 * A_AREA * np.trapezoid(v_tr_lp[m_e] ** 2, t_vtk[m_e])) if np.any(m_e) else 0.0
        Tv_plat = v_plat / v_inc_ref_plat
        TE_vs_M1 = e_tr_zv2 / e_inc_ref if e_inc_ref > 0 else float("nan")
        TE_vs_Win = e_tr_zv2 / w_in_c if w_in_c > 0 else float("nan")

        tr_results[st] = {
            "s_m": s_val,
            "t_on_pred_us": round(t_on, 3),
            "t_free_end_echo_pred_us": round(t_echo_on, 3),
            "clean_full_pulse_window": bool(clean_full_pulse),
            "t_e_end_us": round(t_e_end, 3),
            "v_tr_plat_m_s": round(v_plat, 7),
            "v_tr_plat_std_m_s": round(v_plat_std, 7),
            "v_tr_peak_m_s": round(v_peak, 7),
            "overshoot_over_plat_pct": round(overshoot_pct, 3),
            "Tv_plateau": round(Tv_plat, 6),
            "Tv_plateau_pct": round(100.0 * Tv_plat, 3),
            "E_tr_zv2_J": e_tr_zv2,
            "E_tr_lp80k_J": e_tr_lp80k,
            "TE_vs_M1_inc_pct": round(100.0 * TE_vs_M1, 3),
            "TE_vs_Win_pct": round(100.0 * TE_vs_Win, 3),
        }

    # 4. Interface Kinematic Continuity (IfaceFEM s=0.200 vs IfaceDEM layer 0) & Phase Delay (M2m -> M2p)
    v_if_fem = dc["fem_IfaceFEM_vs_area"]
    v_if_dem = dc["dem_IfaceDEM_vs"]
    u_if_fem = dc["fem_IfaceFEM_us_area"]
    u_if_dem = dc["dem_IfaceDEM_us"]
    m_if_pulse = (t_vtk_us >= 55.0) & (t_vtk_us <= 95.0)
    if_v_rms_diff = float(np.sqrt(np.mean((v_if_fem[m_if_pulse] - v_if_dem[m_if_pulse]) ** 2)))
    if_v_max_diff = float(np.max(np.abs(v_if_fem[m_if_pulse] - v_if_dem[m_if_pulse])))
    if_u_max_diff = float(np.max(np.abs(u_if_fem[m_if_pulse] - u_if_dem[m_if_pulse])))
    # Mean jump (u_FEM - u_DEM) during compression plateau [65, 85] us -> interface spring compression!
    m_if_plat = (t_vtk_us >= 65.0) & (t_vtk_us <= 85.0)
    if_gap_comp_um = float(np.mean(u_if_fem[m_if_plat] - u_if_dem[m_if_plat]) * 1e6)

    # Cross-interface phase delay M2m (0.194) -> M2p (0.206)
    v_m2m_lp = lowpass_zero_phase(dc["fem_M2m_vs_area"], dt_vtk, 80e3)
    v_m2p_lp = lowpass_zero_phase(dc["dem_M2p_vs"], dt_vtk, 80e3)
    dt_m2_meas_us = xcorr_delay_substep(v_m2m_lp, v_m2p_lp, dt_vtk, t_vtk_us, 52.0, 92.0, 12e-6) * 1e6
    dt_m2_theory_us = (0.006 / c1 + 0.006 / c2) * 1e6
    dt_iface_excess_us = dt_m2_meas_us - dt_m2_theory_us

    # 5. Frequency-domain transfer function |R(f)| at M1 & |T(f)| (M3a / M1_inc)
    # Use M1 5-step monitor for R(f), and 50-step VTK for T(f)
    n_m = min(len(da["mon_M1_vy"]), len(dc["mon_M1_vy"]))
    v_inc_m1 = -da["mon_M1_vy"][:n_m]
    v_ref_m1 = (-dc["mon_M1_vy"][:n_m]) - v_inc_m1
    m_i1 = (t_mon_us[:n_m] >= 22.0) & (t_mon_us[:n_m] <= 75.0)
    m_r1 = (t_mon_us[:n_m] >= 80.0) & (t_mon_us[:n_m] <= 136.0)
    w_i = np.zeros_like(v_inc_m1); w_i[m_i1] = v_inc_m1[m_i1]
    w_r = np.zeros_like(v_ref_m1); w_r[m_r1] = v_ref_m1[m_r1]
    nfft = 16384
    freqs_khz = np.fft.rfftfreq(nfft, d=dt_mon) * 1e-3
    Fi = np.fft.rfft(w_i, n=nfft)
    Fr = np.fft.rfft(w_r, n=nfft)
    band_R = {}
    for f_lo, f_hi, lbl in [(5.0, 20.0, "5-20kHz_low"), (20.0, 40.0, "20-40kHz_mid"), (40.0, 80.0, "40-80kHz_high")]:
        bm = (freqs_khz >= f_lo) & (freqs_khz <= f_hi) & (np.abs(Fi) > 0.05 * np.max(np.abs(Fi)))
        if np.any(bm):
            # Energy-weighted |R(f)| in band
            band_R[lbl] = round(100.0 * float(np.sqrt(np.sum(np.abs(Fr[bm]) ** 2) / np.sum(np.abs(Fi[bm]) ** 2))), 3)

    # 6. Energy Closure & Momentum Conservation
    RE_primary = ref_results["M1"]["RE_meas_pct"]
    TE_primary = tr_results["M3a"]["TE_vs_M1_inc_pct"]
    energy_sum_1d_pct = RE_primary + TE_primary

    # 3D Momentum balance at t = 90 us (after full pulse entered, before distal reflection for C-match; check t=75 us for both!)
    idx_75 = int(np.argmin(np.abs(t_vtk_us - 75.0)))
    idx_100 = int(np.argmin(np.abs(t_vtk_us - 100.0)))
    # Total FEM momentum from vs_fem_grid (approximate uniform rho1*A*ds)
    s_g = dc["s_grid_fem"]
    Ps_fem_t = 2400.0 * A_AREA * np.trapezoid(dc["vs_fem_grid"], s_g, axis=1)
    Ps_dem_t = dc["Ps_dem_all_t"]
    Ps_tot_t = Ps_fem_t + Ps_dem_t
    # Compare against external impulse at t in [40, 85] us (before free end reflection)
    m_mom = (t_vtk_us >= 40.0) & (t_vtk_us <= 85.0)
    mom_mean = float(np.mean(Ps_tot_t[m_mom]))
    mom_err_pct = 100.0 * (mom_mean / imp_ext_c - 1.0)

    # 3D Mechanical Energy partition at t = 100 us (pulse fully transmitted into DEM for both? For C-raw tip echo already started at 88.24 us; use t = 85 us and t = 105 us)
    # At t = 105 us for C-match, wave is 100% inside DEM and before tip echo (117.33 us) -> 2*Ek_dem approximates total DEM energy
    ek_fem_end = float(dc["ek_fem_t"][-1])
    es_fem_end = float(dc["es_fem_t"][-1])
    ek_dem_max = float(np.max(dc["ek_dem_t"]))
    # At t = 105 us (clean transmission window for C-match; post-interface for both)
    idx_105 = int(np.argmin(np.abs(t_vtk_us - 105.0)))
    ek_dem_105 = float(dc["ek_dem_t"][idx_105])
    es_pp_n_105 = float(dc["es_pp_n_t"][idx_105])
    e_fem_105 = float(dc["ek_fem_t"][idx_105] + dc["es_fem_t"][idx_105])

    return {
        "case": case_name,
        "integrity": {
            "W_in_J": w_in_c,
            "W_in_diff_vs_ModelA_pct": round(100.0 * (w_in_c / w_in_a - 1.0), 6),
            "external_impulse_N_s": imp_ext_c,
            "pp_broken_max": int(np.max(dc["broken_t"])),
            "fem_damage_max": float(np.max(dc["dmg_max_t"])),
            "momentum_balance_40_85us_mean_N_s": mom_mean,
            "momentum_error_vs_Iext_pct": round(mom_err_pct, 3),
        },
        "theory_1D_longwave": {
            "c1_m_s": c1,
            "Z1_Pa_s_m": Z1,
            "c2_m_s": c2,
            "Z2_Pa_s_m": Z2,
            "Rv_theory_pct": round(100.0 * Rv_th, 3),
            "Tv_theory_pct": round(100.0 * Tv_th, 3),
            "RE_theory_pct": round(100.0 * RE_th, 4),
            "TE_theory_pct": round(100.0 * TE_th, 4),
        },
        "upstream_FEM_reflection": ref_results,
        "downstream_DEM_transmission": tr_results,
        "interface_diagnostics": {
            "IfaceFEM_vs_IfaceDEM_v_rms_diff_m_s": round(if_v_rms_diff, 7),
            "IfaceFEM_vs_IfaceDEM_v_max_diff_m_s": round(if_v_max_diff, 7),
            "IfaceFEM_vs_IfaceDEM_u_max_diff_um": round(if_u_max_diff * 1e6, 5),
            "interface_plateau_compression_uFEM_minus_uDEM_um": round(if_gap_comp_um, 5),
            "M2m_to_M2p_delay_measured_us": round(dt_m2_meas_us, 4),
            "M2m_to_M2p_delay_theory_us": round(dt_m2_theory_us, 4),
            "interface_excess_phase_delay_us": round(dt_iface_excess_us, 4),
            "distal_tip_arrival_pred_us": round(t_tip_pred_us, 3),
            "distal_tip_arrival_obs_50pct_us": round(t_tip_obs_us, 3) if t_tip_obs_us is not None else None,
        },
        "frequency_band_reflection_pct": band_R,
        "energy_closure": {
            "RE_M1_pct": round(RE_primary, 4),
            "TE_M3a_vs_M1_pct": round(TE_primary, 3),
            "RE_plus_TE_1D_pct": round(energy_sum_1d_pct, 3),
            "unclosed_1D_pct": round(100.0 - energy_sum_1d_pct, 3),
            "t105us_E_fem_J": e_fem_105,
            "t105us_Ek_dem_J": ek_dem_105,
            "t105us_2xEk_dem_over_Win_pct": round(100.0 * (2.0 * ek_dem_105) / w_in_c, 3),
            "t105us_Es_pp_normal_only_J": es_pp_n_105,
            "note_DEM_potential_energy": "【未知】dem-bonds缺失切向键力Ft与接触罚弹簧势能，不伪造完整DEM总势能，以2*Ek_dem与1D能流交叉验证",
        },
    }


def main():
    da = np.load(FDIR / "waveforms_A_50step.npz")
    dcr = np.load(FDIR / "waveforms_C_raw_50step.npz")
    dcm = np.load(FDIR / "waveforms_C_match_50step.npz")

    ja = json.loads((FDIR / "analysis_T3A_model_A.json").read_text(encoding="utf-8"))
    jbr = json.loads((FDIR / "analysis_T3B_B_raw.json").read_text(encoding="utf-8"))
    jbm = json.loads((FDIR / "analysis_T3C_B_match.json").read_text(encoding="utf-8"))

    c1 = ja["measured_speeds"]["c1_primary_M1_M3_lp80k_m_s"]
    Z1 = ja["measured_impedance_and_modulus"]["Z1_lw_Pa_s_m"]
    c2_raw = jbr["wave_speeds"]["c2_primary_M1a_M1b_std_lp80k_m_s"]
    Z2_raw = jbr["impedance_and_modulus"]["Z2_lw_Pa_s_m"]
    rho2_raw = jbr["mass_and_density"]["rho_eff_int_measured_kg_m3"]
    c2_mat = jbm["wave_speeds"]["c2_primary_M1a_M1b_std_lp80k_m_s"]
    Z2_mat = jbm["impedance_and_modulus"]["Z2_lw_Pa_s_m"]
    rho2_mat = jbm["mass_and_density"]["rho_eff_int_measured_kg_m3"]

    res_raw = analyze_coupled_case("C-raw", da, dcr, c1, Z1, c2_raw, Z2_raw, rho2_raw)
    res_mat = analyze_coupled_case("C-match", da, dcm, c1, Z1, c2_mat, Z2_mat, rho2_mat)

    (FDIR / "analysis_T4_C_raw.json").write_text(json.dumps(res_raw, indent=2, ensure_ascii=False), encoding="utf-8")
    (FDIR / "analysis_T4_C_match.json").write_text(json.dumps(res_mat, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=== T4 SUMMARY: C-raw vs C-match ===")
    for r in (res_raw, res_mat):
        m1 = r["upstream_FEM_reflection"]["M1"]
        m3a = r["downstream_DEM_transmission"]["M3a"]
        m2p = r["downstream_DEM_transmission"]["M2p"]
        th = r["theory_1D_longwave"]
        ec = r["energy_closure"]
        idi = r["interface_diagnostics"]
        print(f"\n[{r['case']}]")
        print(f"  Theory 1D: Rv={th['Rv_theory_pct']:+.3f}%, Tv={th['Tv_theory_pct']:.3f}%, RE={th['RE_theory_pct']:.4f}%, TE={th['TE_theory_pct']:.4f}%")
        print(f"  M1 Refl  : Rv_plat={m1['Rv_plateau_pct']:+.3f}%, Rv_rms={m1['Rv_rms_mag_pct']:.3f}%, Peak={m1['v_ref_peak_abs_over_v0_pct']:.3f}%, RE={m1['RE_meas_pct']:.4f}% (lp80k={m1['RE_lp80k_pct']:.4f}%)")
        print(f"  M2+ Tr   : Tv_plat={m2p['Tv_plateau_pct']:.3f}%, TE_vs_M1={m2p['TE_vs_M1_inc_pct']:.3f}%")
        print(f"  M3a Tr   : Tv_plat={m3a['Tv_plateau_pct']:.3f}%, TE_vs_M1={m3a['TE_vs_M1_inc_pct']:.3f}%, clean={m3a['clean_full_pulse_window']}")
        print(f"  Energy   : RE+TE={ec['RE_plus_TE_1D_pct']:.3f}% (unclosed={ec['unclosed_1D_pct']:+.3f}%), 2*Ek_dem@105us/Win={ec['t105us_2xEk_dem_over_Win_pct']:.3f}%")
        print(f"  Iface    : v_rms_diff={idi['IfaceFEM_vs_IfaceDEM_v_rms_diff_m_s']*1e3:.4f} mm/s, gap_comp={idi['interface_plateau_compression_uFEM_minus_uDEM_um']:+.4f} um, excess_delay={idi['interface_excess_phase_delay_us']:+.4f} us")
        print(f"  Freq |R| : {r['frequency_band_reflection_pct']}")


if __name__ == "__main__":
    main()
