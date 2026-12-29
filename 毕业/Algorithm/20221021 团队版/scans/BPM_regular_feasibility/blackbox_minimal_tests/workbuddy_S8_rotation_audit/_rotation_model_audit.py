#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Case 4A-S8 第二阶段：转动模型独立复核（只读后处理）

本脚本独立于 workbuddy_S8_analysis/_s8_shear_reconstruction.py 重新实现：
  - 从原始 VTK 自行解析（不读取上一轮脚本的派生变量）
  - 独立做中心差分、能量、谐波拟合
  - 逐项核算 P3 的 7 个关系

只读：原始 INP / VTK / DLL / 求解器全部不做任何写入。
输出：仅写入本脚本所在目录 workbuddy_S8_rotation_audit/。

用法：
  python _rotation_model_audit.py
"""
from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
S8_DIR = ROOT / "out-case04A_two_particle_bond_shear_tau1e4_vsep4x_orf1"
S8_INP = ROOT / "case04A_two_particle_bond_shear_tau1e4_vsep4x_orf1.inp"
S3_INP = ROOT / "case04A_two_particle_bond_break_sigT1e4_vsep4x_orf1.inp"
PREV_DIR = ROOT / "workbuddy_S8_analysis"
PREV_CSV = PREV_DIR / "s8_stepwise_reconstruction.csv"
PREV_HARM = PREV_DIR / "s8_harmonic_diagnostics.json"
PREV_SUMMARY = PREV_DIR / "s8_summary.json"

# --------------------------------------------------------------------------- #
# 1. 独立 INP 解析（严格按 FemDem_关键词输入格式.md / inp格式.txt 的列定义）
# --------------------------------------------------------------------------- #

def parse_inp(path: Path) -> dict:
    """只读解析 *ParticleElement 与 *MaterialParticle 的语义列。"""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    out: dict = {"path": str(path.relative_to(ROOT))}
    section = None
    particles = []
    matparticle = None
    for ln in lines:
        s = ln.strip()
        if s.startswith("//") or not s:
            continue
        if s.startswith("*"):
            key = s.split(",")[0].split("=")[0].strip()
            if key in ("*ParticleElement", "*MaterialParticle"):
                section = key
            else:
                section = None
            continue
        if section == "*ParticleElement":
            vals = [x.strip() for x in s.split(",") if x.strip() != ""]
            # x,y,z,r,matid,vx,vy,vz,ifix,-9  (末列 -9 是占位)
            if len(vals) >= 10:
                particles.append({
                    "raw": s,
                    "x": float(vals[0]), "y": float(vals[1]), "z": float(vals[2]),
                    "r": float(vals[3]), "matid": int(float(vals[4])),
                    "vx": float(vals[5]), "vy": float(vals[6]), "vz": float(vals[7]),
                    "ifix": int(float(vals[8])), "tail": vals[9],
                })
        elif section == "*MaterialParticle" and matparticle is None:
            vals = [x.strip() for x in s.split(",") if x.strip() != ""]
            # 符号行: itype,rho0,v,-3,dx,kn,-6,kt,mu,-9,zeta,sig_t,cfl,tau_s, ...
            # 占位列 -3/-6/-9 保留在数组里，按 0-based 索引取
            out["materialparticle_raw"] = s
            out["mp_ncols"] = len(vals)
            # 文档: m[13] 即第 14 列 (1-based) 为 tau_s；按占位列对齐后索引如下
            idx = {"itype": 0, "rho0": 1, "v_mode": 2, "dx": 4, "kn": 5,
                   "kt": 7, "mu": 8, "zeta": 10, "sig_t": 11, "cfl": 12, "tau_s": 13}
            for k, i in idx.items():
                try:
                    out[k] = float(vals[i])
                except (IndexError, ValueError):
                    out[k] = None
            matparticle = vals
    out["particles"] = particles
    return out


# --------------------------------------------------------------------------- #
# 2. 独立 VTK 解析（不依赖上一轮脚本）
# --------------------------------------------------------------------------- #

class VTK:
    __slots__ = ("step", "t", "points", "scalars", "vectors", "cells", "broken", "normal_force")

    def __init__(self):
        self.step = None
        self.t = None
        self.points = []
        self.scalars = {}
        self.vectors = {}
        self.cells = []
        self.broken = []
        self.normal_force = []


def parse_vtk(path: Path) -> VTK:
    """独立逐 token 解析 ASCII VTK（POLYDATA）。

    数据块条目数由最近的 POINT_DATA / CELL_DATA 声明决定，不按字段名猜数量。
    """
    tok = path.read_text(encoding="utf-8", errors="replace").split()
    v = VTK()
    i = 0
    n = len(tok)
    n_items = None
    while i < n:
        w = tok[i]
        if w == "TimeValue":                 # TimeValue 1 1 double <value>
            v.t = float(tok[i + 4]); i += 5; continue
        if w == "STEP":                      # STEP 1 1 int <value>
            v.step = int(float(tok[i + 4])); i += 5; continue
        if w == "POINTS":
            cnt = int(tok[i + 1]); i += 3    # POINTS n double
            for _ in range(cnt):
                v.points.append((float(tok[i]), float(tok[i + 1]), float(tok[i + 2])))
                i += 3
            continue
        if w == "VERTICES":
            size = int(tok[i + 2]); i += 3 + size; continue
        if w == "LINES":
            cnt = int(tok[i + 1]); i += 3
            for _ in range(cnt):
                k = int(tok[i]); v.cells.append([int(x) for x in tok[i + 1:i + 1 + k]])
                i += 1 + k
            continue
        if w in ("POINT_DATA", "CELL_DATA"):
            n_items = int(tok[i + 1]); i += 2; continue
        if w == "FIELD":                     # FIELD FieldData <n>
            i += 3; continue
        if w == "SCALARS":                  # SCALARS name type ncomp
            name = tok[i + 1]; ncomp = int(tok[i + 3]); i += 4
            if tok[i] == "LOOKUP_TABLE":
                i += 2
            cnt = (n_items if n_items is not None else 1) * ncomp
            vals = [float(tok[i + j]) for j in range(cnt)]
            i += cnt
            v.scalars[name] = vals
            if name == "broken":
                v.broken = [int(x) for x in vals]
            if name == "normal_force":
                v.normal_force = vals
            continue
        if w == "VECTORS":                  # VECTORS name type
            name = tok[i + 1]; i += 3
            cnt = n_items if n_items is not None else 1
            vals = [(float(tok[i + 3 * j]), float(tok[i + 3 * j + 1]),
                     float(tok[i + 3 * j + 2])) for j in range(cnt)]
            i += 3 * cnt
            v.vectors[name] = vals
            continue
        i += 1
    return v


def load_frames(subdir: str, stem: str, n: int) -> list:
    out = []
    for s in range(1, n + 1):
        p = S8_DIR / subdir / f"{stem}-{subdir}-{s}.vtk"
        out.append(parse_vtk(p))
    return out


# --------------------------------------------------------------------------- #
# 3. 谐波拟合（独立于上一轮实现：网格粗搜 + 局部细化，线性最小二乘解 c0,c1,c2）
# --------------------------------------------------------------------------- #

def harmonic_fit(t: np.ndarray, y: np.ndarray) -> dict:
    """y(t) = c0 + c1*cos(w t) + c2*sin(w t)；对 w 做一维搜索。"""
    ones = np.ones_like(t)

    def solve(w):
        C = np.cos(w * t); S = np.sin(w * t)
        A = np.column_stack((ones, C, S))
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        res = y - A @ coef
        return float(res @ res), coef

    best = (float("inf"), None, None)
    for w in np.arange(28000.0, 37000.0, 5.0):
        e, c = solve(w)
        if e < best[0]:
            best = (e, w, c)
    w0 = best[1]
    for w in np.arange(w0 - 6.0, w0 + 6.0, 0.01):
        e, c = solve(w)
        if e < best[0]:
            best = (e, w, c)
    e, w, c = best
    A = np.column_stack((ones, np.cos(w * t), np.sin(w * t)))
    res = y - A @ c
    ss_tot = float(((y - y.mean()) ** 2).sum())
    ss_res = float((res ** 2).sum())
    return {
        "omega_rad_s": w,
        "c0": float(c[0]), "c1": float(c[1]), "c2": float(c[2]),
        "amplitude_m_s": float(math.hypot(c[1], c[2])),
        "period_s": 2 * math.pi / w,
        "r2": 1 - ss_res / ss_tot if ss_tot > 0 else None,
        "rms_resid_m_s": float(math.sqrt(ss_res / len(y))),
        "ss_res": ss_res,
    }


# --------------------------------------------------------------------------- #
# 4. 主流程
# --------------------------------------------------------------------------- #

def main():
    inp8 = parse_inp(S8_INP)
    inp3 = parse_inp(S3_INP)

    stem = "case04A_two_particle_bond_shear_tau1e4_vsep4x_orf1"
    parts = load_frames("dem-particles", stem, 1000)
    bonds = load_frames("dem-bonds", stem, 1000)

    steps = np.array([p.step for p in parts], dtype=int)
    times = np.array([p.t for p in parts], dtype=float)
    dts = np.diff(times)

    P1 = np.array([p.points[0] for p in parts])   # 索引 0：-x 颗粒
    P2 = np.array([p.points[1] for p in parts])   # 索引 1：+x 颗粒
    V1 = np.array([p.vectors["velocity"][0] for p in parts])
    V2 = np.array([p.vectors["velocity"][1] for p in parts])
    m_arr = np.array([p.scalars["mass"][0] for p in parts])
    m = float(m_arr.mean())
    r = float(np.mean([p.scalars["radius"][0] for p in parts]))
    mu_red = m / 2.0                              # 约化质量 (等质量)

    Fn = np.array([b.normal_force[0] for b in bonds], dtype=float)
    broken = np.array([b.broken[0] for b in bonds], dtype=int)

    # 相对量
    rel_pos = P2 - P1
    d = np.linalg.norm(rel_pos, axis=1)
    nvec = rel_pos / d[:, None]
    tvec = np.stack((-nvec[:, 1], nvec[:, 0], np.zeros(len(nvec))), axis=1)
    vrel = V2 - V1

    # 中心差分（分母用实际时间戳），边界帧留 NaN
    a1 = np.full_like(V1, np.nan)
    a2 = np.full_like(V2, np.nan)
    for k in range(1, len(steps) - 1):
        denom = times[k + 1] - times[k - 1]
        a1[k] = (V1[k + 1] - V1[k - 1]) / denom
        a2[k] = (V2[k + 1] - V2[k - 1]) / denom
    F1 = m * a1
    F2 = m * a2
    Fy_pair = mu_red * (a2[:, 1] - a1[:, 1])
    # 切向分量：F2 在 t̂ 上的投影（法向力沿 n，不影响 t̂ 分量）
    F_t = np.einsum("ij,ij->i", F2, tvec)

    # 平动动能：仅由平动速度算，两颗粒各 1/2 m |v|^2
    KE = 0.5 * m * (np.einsum("ij,ij->i", V1, V1) + np.einsum("ij,ij->i", V2, V2))

    # 相对横向位移 dy（相对 STEP 1 的 Δy）
    dy = rel_pos[:, 1] - rel_pos[0, 1]

    interior = np.arange(1, len(steps) - 1)      # STEP 2..999 (0-based 1..998)

    # ---- 观测极值 ----
    ipeak = int(interior[np.nanargmax(np.abs(F_t[interior]))])
    ipeak_fy = int(interior[np.nanargmax(np.abs(Fy_pair[interior]))])
    ivmin = int(np.nanargmin(vrel[:, 1]))        # 全窗（v_rel 边界也有值）
    sgn = np.sign(np.nan_to_num(F_t))
    crossings = [int(steps[k]) for k in interior
                 if sgn[k] * sgn[k + 1] < 0]

    # ---- 独立谐波拟合（用全部 1000 帧的 v_rel_y）----
    fit = harmonic_fit(times, vrel[:, 1])
    w = fit["omega_rad_s"]
    T = fit["period_s"]
    dt_mean = float(dts.mean())
    q_step = (T / 4.0) / dt_mean
    h_step = (T / 2.0) / dt_mean

    # ---- 逐项核算 ----
    v0_obs = float(vrel[0, 1])                    # STEP 1 观测
    v_at_484 = float(vrel[483, 1])                # STEP 484
    v_at_969 = float(vrel[968, 1])                # STEP 969
    ratio_484 = v_at_484 / v0_obs
    ratio_969 = v_at_969 / v0_obs

    KE0 = float(KE[0]); KE_end = float(KE[-1])
    KE_ratio = KE_end / KE0

    # (4) m_eff = m/7 假设下的有效刚度：w^2 = 7k/m  => k = m w^2 / 7
    m_eff = m / 7.0
    k_eff = m_eff * w ** 2
    k_eff_alt = m * w ** 2 / 7.0

    # (5) k_eff 与 kt*pi*r/2
    kt_inp = inp8["kt"]
    k_ref = kt_inp * math.pi * r / 2.0
    k_dev_abs = k_eff - k_ref
    k_dev_rel = k_dev_abs / k_ref

    # (6) Fmax = k_eff*v0/omega
    F_pred = k_eff * v0_obs / w
    F_meas = float(np.abs(F_t[ipeak]))

    # (7) dy 与推断切向弹簧变形 s = v0/w * sin(wt)
    s_max = v0_obs / w
    s_amp_model = fit["amplitude_m_s"] / w        # 由拟合振幅给出的滑移幅值
    dy_at_peak = float(dy[ipeak])
    dy_max = float(dy[interior].max())
    # 朴素（错误）估计 F = k*dy_max
    F_naive = k_eff * dy_max
    # F_t 与 dy 的线性拟合 R^2
    A = np.column_stack((np.ones(len(interior)), dy[interior]))
    coef_dy, *_ = np.linalg.lstsq(A, F_t[interior], rcond=None)
    res_dy = F_t[interior] - A @ coef_dy
    r2_dy = 1 - float(res_dy @ res_dy) / float(((F_t[interior] - F_t[interior].mean()) ** 2).sum())
    # 过原点拟合 R^2：两种分母口径都给出，避免与既有报告口径混淆
    k0 = float((dy[interior] @ F_t[interior]) / (dy[interior] @ dy[interior]))
    sse0 = float(((F_t[interior] - k0 * dy[interior]) ** 2).sum())
    sst0 = float((F_t[interior] ** 2).sum())                       # 分母 = Σy²（相对零模型）
    sst_mean = float(((F_t[interior] - F_t[interior].mean()) ** 2).sum())  # 分母 = Σ(y-ȳ)²
    r2_dy_origin = 1 - sse0 / sst0
    r2_dy_origin_mean = 1 - sse0 / sst_mean                        # 上一轮报告采用此口径

    # 交叉核对上一轮产物（只读）
    prev = {}
    if PREV_CSV.exists():
        with PREV_CSV.open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        prev["csv_rows"] = len(rows)
        for s in (484, 969, 1000):
            row = rows[s - 1]
            prev[f"step_{s}"] = {
                "v_rel_y": float(row["v_rel_y"]),
                "F_t_direct_N": float(row["F_t_direct_N"]) if row["F_t_direct_N"] else None,
                "KE_J": float(row["KE_J"]),
                "dy_m": float(row["dy_m"]),
            }
    if PREV_HARM.exists():
        prev["harmonic"] = json.loads(PREV_HARM.read_text(encoding="utf-8"))
    if PREV_SUMMARY.exists():
        prev["summary_keys"] = list(json.loads(PREV_SUMMARY.read_text(encoding="utf-8")).keys())

    result = {
        "meta": {
            "scope": "P3 independent re-check; READ-ONLY on all originals",
            "source_vtk_frames": len(parts),
            "independent_of": "workbuddy_S8_analysis/_s8_shear_reconstruction.py",
        },
        "P0_inp_fields": {
            "S8": {k: inp8[k] for k in ("itype", "rho0", "v_mode", "dx", "kn", "kt",
                                        "mu", "zeta", "sig_t", "cfl", "tau_s", "mp_ncols")},
            "S8_particleelements": inp8["particles"],
            "S3": {k: inp3[k] for k in ("itype", "rho0", "v_mode", "dx", "kn", "kt",
                                        "mu", "zeta", "sig_t", "cfl", "tau_s")},
            "S3_particleelements": inp3["particles"],
        },
        "time_axis": {
            "dt_mean_s": dt_mean,
            "dt_min_s": float(dts.min()), "dt_max_s": float(dts.max()),
            "dt_rel_spread": float((dts.max() - dts.min()) / dt_mean),
            "t_first_s": float(times[0]), "t_last_s": float(times[-1]),
        },
        "identity": {
            "mass_kg": m, "radius_m": r, "mu_reduced_kg": mu_red,
            "rho_check_kg": m / (4.0 / 3.0 * math.pi * r ** 3),
            "broken_values": sorted(set(broken.tolist())),
            "n_bonds_all_frames": sorted(set(len(b.cells) for b in bonds)),
        },
        "independent_harmonic_fit": fit,
        "P3_checks": {
            "1_period_steps": {
                "omega_rad_s": w, "period_s": T, "period_steps": T / dt_mean,
                "quarter_period_steps": q_step, "half_period_steps": h_step,
                "observed_F_t_peak_step": int(steps[ipeak]),
                "observed_Fy_pair_peak_step": int(steps[ipeak_fy]),
                "observed_v_rel_y_min_step": int(steps[ivmin]),
                "observed_v_rel_y_min_m_s": float(vrel[ivmin, 1]),
                "F_t_zero_crossing_steps": crossings,
                "peak_step_minus_quarter": int(steps[ipeak]) - q_step,
                "min_step_minus_half": int(steps[ivmin]) - h_step,
            },
            "2_velocity_ratios": {
                "v0_obs_step1_m_s": v0_obs,
                "v_at_step484_m_s": v_at_484, "ratio_484": ratio_484,
                "v_at_step969_m_s": v_at_969, "ratio_969": ratio_969,
                "target_5_over_7": 5.0 / 7.0, "target_3_over_7": 3.0 / 7.0,
                "rel_err_484_vs_5_7": (ratio_484 - 5.0 / 7.0) / (5.0 / 7.0),
                "rel_err_969_vs_3_7": (ratio_969 - 3.0 / 7.0) / (3.0 / 7.0),
                "note": "STEP 484 是力峰值步，此时 v_rel 应等于漂移 c0；STEP 969 对应半周期谷值",
            },
            "3_KE": {
                "definition": "KE = 0.5*m*(|v1|^2+|v2|^2)，仅用 VTK 平动速度，无转动项",
                "KE0_J": KE0, "KE_end_step1000_J": KE_end, "KE_ratio": KE_ratio,
                "KE_ratio_percent": KE_ratio * 100,
                "target_9_over_49": 9.0 / 49.0,
                "rel_err_vs_9_49": (KE_ratio - 9.0 / 49.0) / (9.0 / 49.0),
                "KE_loss_J": KE0 - KE_end,
                "KE_recomputed_from_vrel_check": {
                    "formula": "KE = 0.25*m*|v_rel|^2 (等质量、质心静止时)",
                    "KE0_from_vrel_J": 0.25 * m * float(vrel[0] @ vrel[0]),
                    "KE_end_from_vrel_J": 0.25 * m * float(vrel[-1] @ vrel[-1]),
                },
            },
            "4_effective_stiffness": {
                "assumption": "w^2 = 7k/m, i.e. m_eff = m/7 (from I=(2/5)m r^2 rolling model)",
                "m_eff_kg": m_eff, "omega2": w ** 2,
                "k_eff_N_per_m": k_eff, "k_eff_alt_N_per_m": k_eff_alt,
                "Fn_delta_slope_N_per_m": None,
            },
            "5_k_vs_kt_pi_r_2": {
                "kt_inp_N_per_m": kt_inp, "r_m": r,
                "kt_pi_r_over_2_N_per_m": k_ref,
                "k_eff_N_per_m": k_eff,
                "abs_dev_N_per_m": k_dev_abs, "rel_dev": k_dev_rel,
                "ratio_k_eff_over_ref": k_eff / k_ref,
                "DIMENSIONAL_WARNING": "kt[N/m]*pi*r/2[m] has units N, NOT N/m. "
                                       "The 1570.796 number is only numerically equal; "
                                       "keyword doc gives kn=pn*pi*r/2 with pn in Pa.",
            },
            "6_Fmax": {
                "formula": "F_max = k_eff * v0 / omega (= m_eff*omega*v0)",
                "k_eff_N_per_m": k_eff, "v0_m_s": v0_obs, "omega_rad_s": w,
                "F_pred_N": F_pred, "F_measured_abs_N": F_meas,
                "rel_err": (F_pred - F_meas) / F_meas,
                "independent_identity_check": "m_eff*omega*v0 = m*omega*v0/7",
                "F_naive_k_times_dymax_N": F_naive,
                "F_naive_over_threshold": F_naive / (inp8["tau_s"] * math.pi * r ** 2),
            },
            "7_dy_vs_spring_slip": {
                "dy_at_peak_m": dy_at_peak, "dy_max_interior_m": dy_max,
                "s_max_v0_over_omega_m": s_max,
                "s_amp_from_fit_amp_over_omega_m": s_amp_model,
                "dy_max_over_s_max": dy_max / s_max,
                "F_t_vs_dy_linear_r2": r2_dy,
                "F_t_vs_dy_origin_r2_vs_zero": r2_dy_origin,
                "F_t_vs_dy_origin_r2_vs_mean": r2_dy_origin_mean,
                "R2_NOTE": "两种分母口径：-0.682 用 Σ(y-ȳ)²；+0.636 用 Σy²。二者不矛盾，"
                           "上一轮报告采用前者。结论一致：F_t 不与 dy 成线性弹簧关系。",
                "note": "dy 是两颗粒中心相对横向位移（含零频滚动/漂移）；"
                        "s 是推断的接触点切向滑移（弹簧变形），二者不等价",
            },
        },
        "observed_extrema": {
            "F_t_peak_step": int(steps[ipeak]), "F_t_peak_N": F_meas,
            "Fy_pair_peak_step": int(steps[ipeak_fy]),
            "Fy_pair_peak_N": float(abs(Fy_pair[ipeak_fy])),
            "Fn_max_N": float(Fn.max()), "Fn_max_step": int(steps[int(Fn.argmax())]),
            "broken_any": bool(broken.any()),
            "Fsum_max_abs_N": float(np.nanmax(np.abs(F1 + F2))),
        },
        "cross_check_previous": prev,
    }

    # Fn–δ 独立斜率（用于对照经验刚度）
    delta = d - 2 * r
    ii = interior
    kd = float((delta[ii] @ Fn[ii]) / (delta[ii] @ delta[ii]))
    result["P3_checks"]["4_effective_stiffness"]["Fn_delta_slope_N_per_m"] = kd
    result["P3_checks"]["4_effective_stiffness"]["Fn_delta_slope_vs_keff_rel"] = (kd - k_eff) / k_eff

    out_json = HERE / "rotation_model_audit_results.json"
    out_json.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")

    # 逐步 CSV（本轮独立重建，不覆盖上一轮）
    out_csv = HERE / "rotation_model_audit_stepwise.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(["step", "t_s", "v_rel_y_m_s", "dy_m", "KE_trans_J",
                     "Fy_pair_N", "F_t_N", "Fn_N", "broken",
                     "v_fit_m_s", "s_model_m", "k_times_dy_N", "k_times_s_N"])
        ones = np.ones_like(times)
        Afit = np.column_stack((ones, np.cos(w * times), np.sin(w * times)))
        vfit = Afit @ np.array([fit["c0"], fit["c1"], fit["c2"]])
        s_model = (v0_obs / w) * np.sin(w * times)
        for k in range(len(steps)):
            wr.writerow([steps[k], f"{times[k]:.17g}",
                         f"{vrel[k,1]:.12g}", f"{dy[k]:.12g}", f"{KE[k]:.12g}",
                         "" if math.isnan(Fy_pair[k]) else f"{Fy_pair[k]:.12g}",
                         "" if math.isnan(F_t[k]) else f"{F_t[k]:.12g}",
                         f"{Fn[k]:.12g}", broken[k],
                         f"{vfit[k]:.12g}", f"{s_model[k]:.12g}",
                         f"{k_eff*dy[k]:.12g}", f"{k_eff*s_model[k]:.12g}"])

    # 打印摘要
    print("=== P3 INDEPENDENT AUDIT SUMMARY ===")
    print(f"frames={len(parts)}  dt={dt_mean:.6e}  spread={result['time_axis']['dt_rel_spread']:.3e}")
    print(f"m={m:.10e} kg  r={r:.6e} m  mu_red={mu_red:.10e} kg")
    print(f"omega_fit={w:.4f} rad/s  T={T:.9e} s  T/4={q_step:.4f} steps  T/2={h_step:.4f} steps")
    print(f"fit r2={fit['r2']:.12f}  rms={fit['rms_resid_m_s']:.4e}  c0/v0={fit['c0']/v0_obs:.9f} (5/7={5/7:.9f})")
    c = result["P3_checks"]
    print(f"[1] F_t peak step={c['1_period_steps']['observed_F_t_peak_step']}  "
          f"v_rel min step={c['1_period_steps']['observed_v_rel_y_min_step']}  crossings={crossings}")
    print(f"[2] v@484/v0={ratio_484:.9f} (5/7={5/7:.9f}, err={c['2_velocity_ratios']['rel_err_484_vs_5_7']:.3e})  "
          f"v@969/v0={ratio_969:.9f} (3/7={3/7:.9f}, err={c['2_velocity_ratios']['rel_err_969_vs_3_7']:.3e})")
    print(f"[3] KE0={KE0:.9e} J  KEend={KE_end:.9e} J  ratio={KE_ratio*100:.5f}%  "
          f"(9/49={9/49*100:.5f}%, err={c['3_KE']['rel_err_vs_9_49']:.3e})")
    print(f"[4] m_eff=m/7={m_eff:.9e} kg  k_eff={k_eff:.6f} N/m  Fn-delta slope={kd:.6f} N/m")
    print(f"[5] kt*pi*r/2={k_ref:.6f} (dim N!)   k_eff/k_ref={k_eff/k_ref:.9f}  reldev={k_dev_rel:.4e}")
    print(f"[6] F_pred=k*v0/w={F_pred:.9e} N  F_meas={F_meas:.9e} N  reldev={c['6_Fmax']['rel_err']:.4e}")
    print(f"[7] dy_max={dy_max:.9e} m  s_max=v0/w={s_max:.9e} m  ratio={dy_max/s_max:.4f}  "
          f"R2(F_t,dy)={r2_dy:.6f}  R2_origin={r2_dy_origin:.4f}  F_naive={F_naive:.6f} N")
    print(f"broken set={result['identity']['broken_values']}  Fn_max={Fn.max():.6e} N")
    print(f"outputs: {out_json.name}, {out_csv.name}")


if __name__ == "__main__":
    main()
