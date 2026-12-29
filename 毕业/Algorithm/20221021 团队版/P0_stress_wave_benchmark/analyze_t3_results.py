# -*- coding: utf-8 -*-
"""
Comprehensive Quantitative Wave-Speed, Dispersion, Overshoot & Impedance Calibration Analyzer
for P0 Task T3 (Models A, B-raw, B-match).
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.signal import butter, fftconvolve, filtfilt

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")
FDIR = BENCH_DIR / "formal_46000"
DT = 3.0e-9
A_AREA = 0.012 * 0.012
RHO_FEM = 2400.0
E_FEM = 28.0e9
C0_THEORY = math.sqrt(E_FEM / RHO_FEM)
Z0_THEORY = RHO_FEM * C0_THEORY
CP_THEORY = math.sqrt(E_FEM * (1.0 - 0.25) / (RHO_FEM * (1.0 + 0.25) * (1.0 - 0.50)))


def lowpass_zero_phase(sig: np.ndarray, dt_s: float, fc_hz: float = 80.0e3) -> np.ndarray:
    fs = 1.0 / dt_s
    nyq = 0.5 * fs
    b, a = butter(4, fc_hz / nyq, btype="low")
    return filtfilt(b, a, sig)


def xcorr_delay_subsample(t: np.ndarray, s1: np.ndarray, s2: np.ndarray, w1: tuple[float, float], w2: tuple[float, float]) -> float:
    """Sub-sample parabolic peak cross-correlation group delay between windowed s1 and s2.
    Slices [1:] because FemDem writes step=1 first and then uniform multiples [freq, 2*freq, ...]."""
    tu = t[1:]
    dt_s = float(tu[1] - tu[0])
    x = np.where((tu >= w1[0]) & (tu <= w1[1]), s1[1:], 0.0)
    y = np.where((tu >= w2[0]) & (tu <= w2[1]), s2[1:], 0.0)
    n = len(tu)
    corr = fftconvolve(y, x[::-1], mode="full")
    lags = np.arange(-n + 1, n)
    pos_mask = lags > 0
    corr_pos = corr[pos_mask]
    lags_pos = lags[pos_mask]
    k_max = int(np.argmax(corr_pos))
    if 0 < k_max < len(corr_pos) - 1:
        y0, y1, y2 = corr_pos[k_max - 1], corr_pos[k_max], corr_pos[k_max + 1]
        denom = (y0 - 2.0 * y1 + y2)
        delta = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-30 else 0.0
    else:
        delta = 0.0
    return float((lags_pos[k_max] + delta) * dt_s)


def threshold_arrival(t: np.ndarray, sig: np.ndarray, level: float, t_search: tuple[float, float]) -> float | None:
    mask = (t >= t_search[0]) & (t <= t_search[1])
    tt = t[mask]
    ss = sig[mask]
    idx = np.where(ss >= level)[0]
    if len(idx) == 0:
        return None
    i0 = int(idx[0])
    if i0 == 0:
        return float(tt[0])
    s_prev, s_cur = float(ss[i0 - 1]), float(ss[i0])
    frac = (level - s_prev) / (s_cur - s_prev) if abs(s_cur - s_prev) > 1e-30 else 0.0
    return float(tt[i0 - 1] + frac * (tt[i0] - tt[i0 - 1]))


def analyze_model_A() -> dict:
    d = np.load(FDIR / "waveforms_A_50step.npz")
    t_mon = d["mon_M1_t_s"]
    dt_mon = float(t_mon[2] - t_mon[1])  # exact uniform 1.5e-8 s (5 steps) on [1:]
    t_vtk = d["t_s"]
    dt_vtk = float(t_vtk[2] - t_vtk[1])  # exact uniform 1.5e-7 s (50 steps) on [1:]

    stations = [("M1a", 0.060), ("M1", 0.100), ("M1b", 0.140), ("M2m", 0.194), ("M3a", 0.260), ("M3", 0.300), ("M3b", 0.340)]

    # 1. Station waveform statistics & arrival times (from 5-step high-res monitor AND 50-step area-weighted VTK)
    st_stats = {}
    t20_list, t50_list, t01_list, s_list = [], [], [], []
    for name, sv in stations:
        vs_m = -d[f"mon_{name}_vy"]
        vs_lp = lowpass_zero_phase(vs_m, dt_mon, 80.0e3)
        t_est = sv / C0_THEORY
        w_main = (max(0.0, t_est - 6e-6), min(130e-6, t_est + 36e-6))
        w_plat = (t_est + 5e-6, t_est + 25e-6)

        t01 = threshold_arrival(t_mon, vs_m, 0.0001, (0.0, t_est + 10e-6))   # 1% precursor
        t20 = threshold_arrival(t_mon, vs_m, 0.0020, (0.0, t_est + 15e-6))   # 20% front
        t50 = threshold_arrival(t_mon, vs_m, 0.0050, (0.0, t_est + 15e-6))   # 50% front
        s_list.append(sv)
        t01_list.append(t01)
        t20_list.append(t20)
        t50_list.append(t50)

        m_main = (t_mon >= w_main[0]) & (t_mon <= w_main[1])
        m_plat = (t_mon >= w_plat[0]) & (t_mon <= w_plat[1])
        m_tail = (t_mon >= t_est + 32e-6) & (t_mon <= min(132e-6, t_est + 45e-6))

        # VTK 50-step stress & area-weighted velocity
        mv_plat = (t_vtk >= w_plat[0]) & (t_vtk <= w_plat[1])
        mv_main = (t_vtk >= w_main[0]) & (t_vtk <= w_main[1])
        vs_area = d[f"fem_{name}_vs_area"]
        vs_unwt_v = d[f"fem_{name}_vs_unwt"]
        sig_ss = d[f"fem_{name}_sig_ss"]
        sig_xx = d[f"fem_{name}_sig_xx"]

        st_stats[name] = {
            "s_m": sv,
            "t_precursor_1pct_us": round(t01 * 1e6, 3) if t01 else None,
            "t_front_20pct_us": round(t20 * 1e6, 3) if t20 else None,
            "t_front_50pct_us": round(t50 * 1e6, 3) if t50 else None,
            "peak_vs_mon_m_s": float(np.max(vs_m[m_main])),
            "overshoot_pct": round((float(np.max(vs_m[m_main])) / 0.01 - 1.0) * 100.0, 2),
            "plateau_mean_vs_mon_m_s": float(np.mean(vs_m[m_plat])),
            "plateau_std_vs_mon_m_s": float(np.std(vs_m[m_plat])),
            "plateau_mean_vs_area_vtk_m_s": float(np.mean(vs_area[mv_plat])),
            "plateau_mean_sig_ss_Pa": float(np.mean(sig_ss[mv_plat])),
            "max_abs_sig_xx_Pa": float(np.max(np.abs(sig_xx[mv_main]))),
            "tail_min_vs_m_s": float(np.min(vs_m[m_tail])) if np.any(m_tail) else None,
            "tail_max_abs_ringing_m_s": float(np.max(np.abs(vs_m[m_tail]))) if np.any(m_tail) else None,
            "lp80k_peak_vs_m_s": float(np.max(vs_lp[m_main])),
        }

    # 2. Pairwise cross-correlation speeds (5-step monitor, broadband & 80 kHz LP)
    pairs = [
        ("M1a", "M1", 0.060, 0.100),
        ("M1", "M1b", 0.100, 0.140),
        ("M1a", "M1b", 0.060, 0.140),
        ("M1", "M3", 0.100, 0.300),
        ("M1a", "M3a", 0.060, 0.260),
    ]
    pair_speeds = {}
    for n1, n2, s1_v, s2_v in pairs:
        v1 = -d[f"mon_{n1}_vy"]
        v2 = -d[f"mon_{n2}_vy"]
        v1_lp = lowpass_zero_phase(v1, dt_mon, 80.0e3)
        v2_lp = lowpass_zero_phase(v2, dt_mon, 80.0e3)
        w1 = (s1_v / C0_THEORY - 6e-6, s1_v / C0_THEORY + 38e-6)
        w2 = (s2_v / C0_THEORY - 6e-6, min(129e-6, s2_v / C0_THEORY + 38e-6))
        tau_raw = xcorr_delay_subsample(t_mon, v1, v2, w1, w2)
        tau_lp = xcorr_delay_subsample(t_mon, v1_lp, v2_lp, w1, w2)
        ds = s2_v - s1_v
        pair_speeds[f"{n1}->{n2}"] = {
            "delta_s_m": round(ds, 4),
            "delay_raw_us": round(tau_raw * 1e6, 4),
            "c_xcorr_raw_m_s": round(ds / tau_raw, 2),
            "delay_lp80k_us": round(tau_lp * 1e6, 4),
            "c_xcorr_lp80k_m_s": round(ds / tau_lp, 2),
        }

    # Linear regression speed across all 7 stations on t50 and t01
    slope_50, _ = np.polyfit(np.array(t50_list), np.array(s_list), 1)
    slope_20, _ = np.polyfit(np.array(t20_list), np.array(s_list), 1)
    slope_01, _ = np.polyfit(np.array(t01_list), np.array(s_list), 1)

    # Primary measured FEM speed c1 (M1->M3 200 mm baseline, LP80k & raw)
    c1_meas = pair_speeds["M1->M3"]["c_xcorr_lp80k_m_s"]
    Z1_lw_meas = RHO_FEM * c1_meas
    E1_eff_meas = RHO_FEM * (c1_meas ** 2)

    # Dynamic plateau & work-flux impedance at M1
    w_m1_inc = (24.0e-6, 68.0e-6)
    mv_m1 = (t_vtk >= w_m1_inc[0]) & (t_vtk <= w_m1_inc[1])
    vs_m1_a = d["fem_M1_vs_area"]
    sig_m1 = d["fem_M1_sig_ss"]
    E_inc_flux_zv2 = float(A_AREA * Z1_lw_meas * np.trapezoid(vs_m1_a[mv_m1] ** 2, t_vtk[mv_m1]))
    E_inc_flux_sigv = float(np.trapezoid(-A_AREA * sig_m1[mv_m1] * vs_m1_a[mv_m1], t_vtk[mv_m1]))
    Z1_plat_meas = float(-np.mean(sig_m1[(t_vtk >= 34e-6) & (t_vtk <= 54e-6)]) / np.mean(vs_m1_a[(t_vtk >= 34e-6) & (t_vtk <= 54e-6)]))

    w_m3_inc = (82.0e-6, 126.0e-6)
    mv_m3 = (t_vtk >= w_m3_inc[0]) & (t_vtk <= w_m3_inc[1])
    vs_m3_a = d["fem_M3_vs_area"]
    E_m3_flux_zv2 = float(A_AREA * Z1_lw_meas * np.trapezoid(vs_m3_a[mv_m3] ** 2, t_vtk[mv_m3]))

    # 3. Energy conservation across 46,000 steps
    t_load = d["mon_load_t_s"]
    vy_load = d["mon_load_vy"]
    fy_load = d["mon_load_fy"]
    W_in_total = float(np.trapezoid(fy_load * (-vy_load), t_load))
    # Also exact discrete sum on active pulse steps (since dt_mon = 5*dt):
    W_in_trapz = W_in_total
    zm_ek = d["zmhis_Ek_J_"]
    zm_es = d["zmhis_Es_J_"]
    zm_etot = zm_ek + zm_es
    E_vtk_tot = d["ek_fem_t"] + d["es_fem_t"]
    # Post-pulse (t >= 31 us) energy conservation drift
    post_mask_vtk = t_vtk >= 31.0e-6
    E_post_mean = float(np.mean(E_vtk_tot[post_mask_vtk]))
    E_post_min = float(np.min(E_vtk_tot[post_mask_vtk]))
    E_post_max = float(np.max(E_vtk_tot[post_mask_vtk]))

    # 4. Special 60 mm (M1a) 0.010643 m/s Forensic Decomposition
    idx_30_mon = int(np.argmin(np.abs(t_mon - 30.0e-6)))
    idx_30_vtk = int(np.argmin(np.abs(t_vtk - 30.0e-6)))
    vs_m1a_mon = -d["mon_M1a_vy"]
    m1a_plat_mask = (t_mon >= 22.0e-6) & (t_mon <= 46.0e-6)
    # Estimate dominant plateau ringing frequency at M1a via FFT of (vs - 0.01) on [20, 46] us
    osc_seg = vs_m1a_mon[m1a_plat_mask] - np.mean(vs_m1a_mon[m1a_plat_mask])
    freqs = np.fft.rfftfreq(len(osc_seg), d=dt_mon)
    spec = np.abs(np.fft.rfft(osc_seg * np.hanning(len(osc_seg))))
    f_dom_khz = float(freqs[int(np.argmax(spec[1:])) + 1] / 1e3)

    m1a_forensic = {
        "t_check_us": round(float(t_vtk[idx_30_vtk]) * 1e6, 3),
        "vs_unwt_at_30us_m_s": round(float(d["fem_M1a_vs_unwt"][idx_30_vtk]), 6),
        "vs_area_wt_at_30us_m_s": round(float(d["fem_M1a_vs_area"][idx_30_vtk]), 6),
        "vs_center_node_at_30us_m_s": round(float(d["fem_M1a_vs_center"][idx_30_vtk]), 6),
        "vs_corner_nodes_at_30us_m_s": round(float(d["fem_M1a_vs_corner"][idx_30_vtk]), 6),
        "vr_lateral_max_at_30us_m_s": round(float(d["fem_M1a_vr_max"][idx_30_vtk]), 6),
        "nodal_unweighted_vs_area_diff_pct": round(
            (float(d["fem_M1a_vs_unwt"][idx_30_vtk] - d["fem_M1a_vs_area"][idx_30_vtk]) / 0.01) * 100.0, 3
        ),
        "area_weighted_dispersive_osc_pct_at_30us": round(
            (float(d["fem_M1a_vs_area"][idx_30_vtk]) / 0.01 - 1.0) * 100.0, 3
        ),
        "leading_airy_peak_vs_m_s": round(float(np.max(vs_m1a_mon[(t_mon >= 18e-6) & (t_mon <= 25e-6)])), 6),
        "leading_airy_peak_t_us": round(float(t_mon[(t_mon >= 18e-6) & (t_mon <= 25e-6)][np.argmax(vs_m1a_mon[(t_mon >= 18e-6) & (t_mon <= 25e-6)])]) * 1e6, 3),
        "first_trough_vs_m_s": round(float(np.min(vs_m1a_mon[(t_mon >= 22e-6) & (t_mon <= 27e-6)])), 6),
        "plateau_mean_22_46us_m_s": round(float(np.mean(vs_m1a_mon[m1a_plat_mask])), 6),
        "plateau_mean_error_vs_0p01_pct": round((float(np.mean(vs_m1a_mon[m1a_plat_mask])) / 0.01 - 1.0) * 100.0, 3),
        "dominant_radial_ringing_freq_kHz": round(f_dom_khz, 2),
        "theoretical_lateral_halfwave_freq_cp_over_2B_kHz": round(CP_THEORY / (2.0 * 0.012) / 1e3, 2),
    }

    # 5. Free-end (s = 0.400 m) reflection actual arrival times at M3b (0.340 m) & M3 (0.300 m)
    vs_m3b = -d["mon_M3b_vy"]
    vs_m3 = -d["mon_M3_vy"]
    t_echo_m3b_20pct = threshold_arrival(t_mon, vs_m3b, 0.0035, (132.5e-6, 138.0e-6))
    t_echo_m3b_50pct = threshold_arrival(t_mon, vs_m3b, 0.0050, (132.5e-6, 138.0e-6))
    vs_tip = d["vs_fem_grid"][:, -1]
    t_tip_20pct = threshold_arrival(t_vtk, vs_tip, 0.0040, (105e-6, 130e-6))
    t_tip_50pct = threshold_arrival(t_vtk, vs_tip, 0.0100, (105e-6, 130e-6))

    free_end_echo = {
        "tip_s0p400_peak_vs_m_s": round(float(np.max(vs_tip)), 6),
        "tip_s0p400_t20pct_us": round(t_tip_20pct * 1e6, 3) if t_tip_20pct else None,
        "tip_s0p400_t50pct_us": round(t_tip_50pct * 1e6, 3) if t_tip_50pct else None,
        "M3b_echo_t20pct_us": round(t_echo_m3b_20pct * 1e6, 3) if t_echo_m3b_20pct else None,
        "M3b_echo_t50pct_us": round(t_echo_m3b_50pct * 1e6, 3) if t_echo_m3b_50pct else None,
        "M3b_theoretical_echo_on_us": round(0.460 / c1_meas * 1e6, 2),
        "M3_max_abs_vs_in_132_138us_m_s": round(float(np.max(np.abs(vs_m3[t_mon >= 132.0e-6]))), 6),
        "M3_theoretical_echo_on_us": round(0.500 / c1_meas * 1e6, 2),
        "M3_contaminated_before_138us": bool(np.max(vs_m3[t_mon >= 133.0e-6]) > 0.0020),
    }

    out = {
        "theory_1D": {
            "c0_bar_m_s": round(C0_THEORY, 2),
            "cp_bulk_m_s": round(CP_THEORY, 2),
            "Z0_bar_Pa_s_m": round(Z0_THEORY, 2),
        },
        "measured_speeds": {
            "c1_primary_M1_M3_lp80k_m_s": c1_meas,
            "c1_M1_M3_raw_m_s": pair_speeds["M1->M3"]["c_xcorr_raw_m_s"],
            "c_reg_50pct_7stations_m_s": round(float(slope_50), 2),
            "c_reg_20pct_7stations_m_s": round(float(slope_20), 2),
            "c_precursor_1pct_7stations_m_s": round(float(slope_01), 2),
            "pairwise_details": pair_speeds,
        },
        "measured_impedance_and_modulus": {
            "rho_1_kg_m3": RHO_FEM,
            "Z1_lw_Pa_s_m": round(Z1_lw_meas, 2),
            "Z1_plateau_M1_Pa_s_m": round(Z1_plat_meas, 2),
            "E1_eff_GPa": round(E1_eff_meas / 1e9, 4),
            "c1_vs_theory_diff_pct": round((c1_meas / C0_THEORY - 1.0) * 100.0, 3),
        },
        "energy_and_flux": {
            "W_in_trapz_J": W_in_trapz,
            "E_tot_post_pulse_mean_J": E_post_mean,
            "E_tot_post_pulse_min_J": E_post_min,
            "E_tot_post_pulse_max_J": E_post_max,
            "energy_error_vs_Win_pct": round((E_post_mean / W_in_trapz - 1.0) * 100.0, 4),
            "zmhis_end_Etot_J": float(zm_etot[-1]),
            "E_flux_M1_zv2_J": E_inc_flux_zv2,
            "E_flux_M1_sigv_J": E_inc_flux_sigv,
            "E_flux_M3_zv2_J": E_m3_flux_zv2,
            "single_medium_1D_flux_ratio_M3_over_M1": round(E_m3_flux_zv2 / E_inc_flux_zv2, 5),
            "single_medium_1D_flux_unclosed_pct": round((1.0 - E_m3_flux_zv2 / E_inc_flux_zv2) * 100.0, 3),
        },
        "m1a_60mm_overshoot_forensic": m1a_forensic,
        "free_end_reflection": free_end_echo,
        "station_details": st_stats,
    }
    (FDIR / "analysis_T3A_model_A.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return out


def analyze_model_B(case_tag: str, npz_name: str, out_json_name: str, rho0_input: float, kn_input: float) -> dict:
    d = np.load(FDIR / npz_name)
    t_vtk = d["t_s"]
    dt_vtk = float(t_vtk[2] - t_vtk[1])  # exact uniform 0.150 us on [1:]
    t_mon = d["mon_load_t_s"]

    # 1. Exact measured mass, linear density, and interior effective macroscopic density
    mp_meas = float(d["dem_mp_single_kg"][0])
    m_tot_meas = float(d["dem_mass_total_kg"][0])
    m_meas_reg = float(d["dem_meas_mass_kg"][0])
    L_meas_reg = float(d["dem_meas_length_m"][0])
    V_meas_reg = float(d["dem_meas_volume_m3"][0])
    rho_eff_meas = float(d["dem_meas_rho_eff_kg_m3"][0])
    lam_int_meas = m_meas_reg / L_meas_reg
    phi_int_meas = rho_eff_meas / rho0_input
    lam_box_meas = m_tot_meas / 0.400
    rho_eff_box_meas = lam_box_meas / A_AREA
    phi_box_meas = rho_eff_box_meas / rho0_input

    # 2. First estimate approximate c2 from M1a & M1b 50% threshold to center windows objectively
    vs_m1a = d["dem_M1a_vs"]
    vs_m1 = d["dem_M1_vs"]
    vs_m1b = d["dem_M1b_vs"]
    vs_m2p = d["dem_M2p_vs"]
    vs_m3a = d["dem_M3a_vs"]
    vs_m3 = d["dem_M3_vs"]
    vs_m3b = d["dem_M3b_vs"]

    peak_ref = float(np.max(vs_m1[(t_vtk >= 40e-6) & (t_vtk <= 110e-6)]))
    half_lvl = 0.5 * float(np.mean(vs_m1[(t_vtk >= 55e-6) & (t_vtk <= 80e-6)]) if case_tag == "B-raw" else np.mean(vs_m1[(t_vtk >= 68e-6) & (t_vtk <= 90e-6)]))
    if half_lvl <= 0.002:
        half_lvl = 0.0045

    t50_m1a = threshold_arrival(t_vtk, vs_m1a, half_lvl, (38e-6, 75e-6))
    t50_m1b = threshold_arrival(t_vtk, vs_m1b, half_lvl, (50e-6, 95e-6))
    c2_init = (0.140 - 0.060) / (t50_m1b - t50_m1a)

    tau_cap = 0.120 / C0_THEORY  # 35.132 us

    # 3. Multi-pair independent delays & multi-window sensitivity analysis
    dem_pairs = [
        ("M1a", "M1", 0.060, 0.100),
        ("M1", "M1b", 0.100, 0.140),
        ("M1a", "M1b", 0.060, 0.140),
        ("M1", "M2p", 0.100, 0.206),
        ("M1a", "M2p", 0.060, 0.206),
    ]

    window_defs = {
        "W_narrow_[-3,+3]us": (-3.0e-6, +3.0e-6),
        "W_standard_[-5,+8]us": (-5.0e-6, +8.0e-6),
        "W_wide_[-6,+15]us": (-6.0e-6, +15.0e-6),
    }

    pair_results = {}
    for n1, n2, s1_v, s2_v in dem_pairs:
        sig1 = d[f"dem_{n1}_vs"]
        sig2 = d[f"dem_{n2}_vs"]
        sig1_lp = lowpass_zero_phase(sig1, dt_vtk, 80.0e3)
        sig2_lp = lowpass_zero_phase(sig2, dt_vtk, 80.0e3)
        ds = s2_v - s1_v

        t1_on = tau_cap + s1_v / c2_init
        t2_on = tau_cap + s2_v / c2_init
        win_speeds = {}
        for wname, (pre, post) in window_defs.items():
            w1 = (t1_on + pre, min(136e-6, t1_on + 30.0e-6 + post))
            w2 = (t2_on + pre, min(137.5e-6, t2_on + 30.0e-6 + post))
            tau_raw = xcorr_delay_subsample(t_vtk, sig1, sig2, w1, w2)
            tau_lp = xcorr_delay_subsample(t_vtk, sig1_lp, sig2_lp, w1, w2)
            win_speeds[wname] = {
                "delay_raw_us": round(tau_raw * 1e6, 4),
                "c_raw_m_s": round(ds / tau_raw, 2),
                "delay_lp80k_us": round(tau_lp * 1e6, 4),
                "c_lp80k_m_s": round(ds / tau_lp, 2),
            }
        pair_results[f"{n1}->{n2}"] = {
            "delta_s_m": round(ds, 4),
            "windows": win_speeds,
        }

    # Rising-edge 20% and 50% arrivals across M1a, M1, M1b, M2p
    st_arrivals = {}
    s_core = [0.060, 0.100, 0.140, 0.206]
    st_core_names = ["M1a", "M1", "M1b", "M2p"]
    # Determine steady transmitted plateau amplitude in DEM at M1
    t_m1_on = tau_cap + 0.100 / c2_init
    v_plat_m1 = float(np.mean(vs_m1[(t_vtk >= t_m1_on + 5e-6) & (t_vtk <= t_m1_on + 25e-6)]))

    t20_core, t50_core = [], []
    for nm, sv in zip(st_core_names, s_core):
        arr = d[f"dem_{nm}_vs"]
        t_exp = tau_cap + sv / c2_init
        t20 = threshold_arrival(t_vtk, arr, 0.20 * v_plat_m1, (35e-6, t_exp + 15e-6))
        t50 = threshold_arrival(t_vtk, arr, 0.50 * v_plat_m1, (35e-6, t_exp + 15e-6))
        t20_core.append(t20)
        t50_core.append(t50)
        mp_mask = (t_vtk >= t_exp - 4e-6) & (t_vtk <= min(137e-6, t_exp + 34e-6))
        pl_mask = (t_vtk >= t_exp + 5e-6) & (t_vtk <= min(135e-6, t_exp + 25e-6))
        st_arrivals[nm] = {
            "s_m": sv,
            "t20_us": round(t20 * 1e6, 3) if t20 else None,
            "t50_us": round(t50 * 1e6, 3) if t50 else None,
            "peak_vs_m_s": round(float(np.max(arr[mp_mask])), 6),
            "plateau_mean_vs_m_s": round(float(np.mean(arr[pl_mask])), 6),
            "overshoot_over_plateau_pct": round((float(np.max(arr[mp_mask])) / float(np.mean(arr[pl_mask])) - 1.0) * 100.0, 2),
            "vr_rms_max_m_s": round(float(np.max(d[f"dem_{nm}_vr_rms"][mp_mask])), 6),
        }

    c_reg50, _ = np.polyfit(np.array(t50_core), np.array(s_core), 1)
    c_reg20, _ = np.polyfit(np.array(t20_core), np.array(s_core), 1)

    # Primary frozen long-wave speed: M1a -> M1b (80 mm core span) standard window LP80k
    c2_primary = pair_results["M1a->M1b"]["windows"]["W_standard_[-5,+8]us"]["c_lp80k_m_s"]
    c2_m1a_m2p = pair_results["M1a->M2p"]["windows"]["W_standard_[-5,+8]us"]["c_lp80k_m_s"]
    all_win_vals = [
        pair_results[pk]["windows"][wk]["c_lp80k_m_s"]
        for pk in ("M1a->M1", "M1->M1b", "M1a->M1b", "M1a->M2p")
        for wk in window_defs
    ]

    Z2_lw = rho_eff_meas * c2_primary
    E2_eff = rho_eff_meas * (c2_primary ** 2)

    # Control-volume cumulative impulse check at M1 (before distal arrival t_distal = tau_cap + 0.400/c2)
    t_distal = tau_cap + 0.400 / c2_primary
    t1_cv = t_m1_on + 6.0e-6
    t2_cv = min(t_m1_on + 24.0e-6, t_distal - 4.0e-6)
    i1_cv = int(np.argmin(np.abs(t_vtk - t1_cv)))
    i2_cv = int(np.argmin(np.abs(t_vtk - t2_cv)))
    dPs_m1 = float(d["dem_M1_Ps_cv"][i2_cv] - d["dem_M1_Ps_cv"][i1_cv])
    dus_m1 = float(d["dem_M1_us"][i2_cv] - d["dem_M1_us"][i1_cv])
    Z2_cv_imp = dPs_m1 / (A_AREA * dus_m1) if abs(dus_m1) > 1e-15 else None

    # 4. Cap interface continuity & cap echo / distal free-end echo actual arrivals
    vs_cap_iface = -d["mon_CapIface_vy"]
    vs_layer0 = d["vs_dem_layers"][:, 0]
    vs_cap_iface_vtk = d["fem_CapIface_vs_area"]
    iface_diff_rms = float(np.sqrt(np.mean((vs_layer0 - vs_cap_iface_vtk) ** 2)))

    # First cap echo re-entering DEM at s=0 occurs around 3*tau_cap = 105.40 us!
    # Check CapMid (-0.060 m): primary [17.57, 47.57] us, s=0 reflection [52.70, 82.70] us, load-end re-reflection [87.83, 117.83] us
    vs_cap_mid = -d["mon_CapMid_vy"]
    # Check M1a (0.060 m) after primary pulse ends (~90..138 us) for cap echo E1 around 105.40 + 0.060/c2
    t_cap_echo_m1a_pred = 3.0 * tau_cap + 0.060 / c2_primary
    m_echo_m1a = (t_vtk >= t_cap_echo_m1a_pred - 8e-6) & (t_vtk <= min(138e-6, t_cap_echo_m1a_pred + 20e-6))
    cap_echo_m1a_peak = float(np.max(np.abs(vs_m1a[m_echo_m1a]))) if np.any(m_echo_m1a) else None
    t_cap_echo_m1a_obs = None
    if np.any(m_echo_m1a):
        # Threshold at 25% of expected cap echo amplitude |R_cap| * v_plat
        idx_pk = int(np.argmax(np.abs(vs_m1a[m_echo_m1a])))
        t_cap_echo_m1a_obs = float(t_vtk[m_echo_m1a][idx_pk]) * 1e6

    # Check DEM distal free-end (s = 0.400 m) reflection at tip layer (-1) & M3b (0.340 m) & M3 (0.300 m)
    vs_dem_tip = d["vs_dem_layers"][:, -1]
    t_dem_tip_50 = threshold_arrival(t_vtk, vs_dem_tip, v_plat_m1, (tau_cap + 0.35 / c2_primary, 138.0e-6))
    t_e2_m3b_pred = tau_cap + (0.800 - 0.340) / c2_primary
    t_e2_m3_pred = tau_cap + (0.800 - 0.300) / c2_primary
    # At M3b & M3, free-end echo DOUBLES positive velocity above v_plat_m1 (threshold 1.35 * v_plat_m1)
    t_e2_m3b_obs = threshold_arrival(t_vtk, vs_m3b, 1.35 * v_plat_m1, (tau_cap + 0.36 / c2_primary, 138.0e-6))
    t_e2_m3_obs = threshold_arrival(t_vtk, vs_m3, 1.35 * v_plat_m1, (tau_cap + 0.40 / c2_primary, 138.0e-6))

    # Single-medium 1D acoustic energy flux ratio M2p / M1a
    w_m1a_f = (tau_cap + 0.060 / c2_primary - 4e-6, tau_cap + 0.060 / c2_primary + 35e-6)
    w_m2p_f = (tau_cap + 0.206 / c2_primary - 4e-6, min(137.5e-6, tau_cap + 0.206 / c2_primary + 35e-6))
    e_f_m1a = float(A_AREA * Z2_lw * np.trapezoid(vs_m1a[(t_vtk >= w_m1a_f[0]) & (t_vtk <= w_m1a_f[1])] ** 2, t_vtk[(t_vtk >= w_m1a_f[0]) & (t_vtk <= w_m1a_f[1])]))
    e_f_m2p = float(A_AREA * Z2_lw * np.trapezoid(vs_m2p[(t_vtk >= w_m2p_f[0]) & (t_vtk <= w_m2p_f[1])] ** 2, t_vtk[(t_vtk >= w_m2p_f[0]) & (t_vtk <= w_m2p_f[1])]))

    out = {
        "case": case_tag,
        "mass_and_density": {
            "rho0_input_kg_m3": rho0_input,
            "mp_single_measured_kg": mp_meas,
            "mp_single_measured_mg": round(mp_meas * 1e6, 6),
            "interior_region_layers": "m = 20..259 (120 exact HCP unit cells = 240 layers, 15,360 spheres)",
            "interior_region_length_m": round(L_meas_reg, 9),
            "interior_region_mass_g": round(m_meas_reg * 1e3, 6),
            "lambda_m_int_measured_kg_m": round(lam_int_meas, 6),
            "rho_eff_int_measured_kg_m3": round(rho_eff_meas, 3),
            "phi_int_measured": round(phi_int_meas, 6),
            "phi_int_theory": 0.635807,
            "lambda_m_box_measured_kg_m": round(lam_box_meas, 6),
            "rho_eff_box_measured_kg_m3": round(rho_eff_box_meas, 3),
            "phi_box_measured": round(phi_box_meas, 6),
        },
        "wave_speeds": {
            "c2_primary_M1a_M1b_std_lp80k_m_s": c2_primary,
            "c2_M1a_M2p_146mm_lp80k_m_s": c2_m1a_m2p,
            "c2_reg_50pct_4stations_m_s": round(float(c_reg50), 2),
            "c2_reg_20pct_4stations_m_s": round(float(c_reg20), 2),
            "multi_window_min_m_s": round(min(all_win_vals), 2),
            "multi_window_max_m_s": round(max(all_win_vals), 2),
            "multi_window_spread_pct": round((max(all_win_vals) - min(all_win_vals)) / c2_primary * 100.0, 3),
            "pairwise_multi_window": pair_results,
        },
        "impedance_and_modulus": {
            "kn_input_N_m": kn_input,
            "kt_input_N_m": 0.4 * kn_input,
            "Z2_lw_Pa_s_m": round(Z2_lw, 2),
            "E2_eff_lw_GPa": round(E2_eff / 1e9, 4),
            "Z2_CV_impulse_plateau_M1_Pa_s_m": round(Z2_cv_imp, 2) if Z2_cv_imp else None,
            "Z2_complex_dynamic_spectrum": "【未知】（dem-bonds 缺失切向键力 Ft，不伪造完整 Virial 应力）",
        },
        "integrity_and_distortion": {
            "pp_broken_max": int(np.max(d["broken_t"])),
            "fem_damage_max": float(np.max(d["dmg_max_t"])),
            "cap_iface_vs_layer0_rms_diff_m_s": round(iface_diff_rms, 6),
            "transmitted_plateau_vs_M1_m_s": round(v_plat_m1, 6),
            "theory_cap_to_DEM_Tv_times_0p01_m_s": round(0.01 * 2.0 * Z0_THEORY / (Z0_THEORY + Z2_lw), 6),
            "flux_ratio_M2p_over_M1a": round(e_f_m2p / e_f_m1a, 5),
            "station_waveforms": st_arrivals,
        },
        "boundary_echo_arrivals": {
            "t_distal_s0p400_predicted_us": round(t_distal * 1e6, 2),
            "t_distal_tip_50pct_observed_us": round(t_dem_tip_50 * 1e6, 2) if t_dem_tip_50 else None,
            "cap_first_echo_E1_at_M1a_predicted_us": round(t_cap_echo_m1a_pred * 1e6, 2),
            "cap_first_echo_E1_at_M1a_peak_time_us": round(t_cap_echo_m1a_obs, 2) if t_cap_echo_m1a_obs else None,
            "cap_first_echo_E1_at_M1a_peak_amp_m_s": round(cap_echo_m1a_peak, 6) if cap_echo_m1a_peak is not None else None,
            "dem_free_end_echo_E2_at_M3b_predicted_us": round(t_e2_m3b_pred * 1e6, 2),
            "dem_free_end_echo_E2_at_M3b_observed_us": round(t_e2_m3b_obs * 1e6, 2) if t_e2_m3b_obs else None,
            "dem_free_end_echo_E2_at_M3_predicted_us": round(t_e2_m3_pred * 1e6, 2),
            "dem_free_end_echo_E2_at_M3_observed_us": round(t_e2_m3_obs * 1e6, 2) if t_e2_m3_obs else None,
        },
    }
    (FDIR / out_json_name).write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return out


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "A":
        analyze_model_A()
    elif mode == "B_raw":
        r_s = (0.200 / 82) / (2.0 * math.sqrt(8.0 / 3.0))
        analyze_model_B("B-raw", "waveforms_B_raw_50step.npz", "analysis_T3B_B_raw.json", 2400.0, 0.5 * math.pi * r_s * 28.0e9)
    elif mode == "B_match":
        rho_m = float(sys.argv[2])
        kn_m = float(sys.argv[3])
        analyze_model_B("B-match", "waveforms_B_match_50step.npz", "analysis_T3C_B_match.json", rho_m, kn_m)
