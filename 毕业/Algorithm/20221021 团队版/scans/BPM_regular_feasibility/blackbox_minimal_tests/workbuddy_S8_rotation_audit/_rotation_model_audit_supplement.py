#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""第二阶段补充核算：KE 分解、R² 口径、漂移分离、F_pred 恒等式、模型因子来源。

只读；输入为本目录 _rotation_model_audit.py 的产物 + 原始 VTK 重建的 CSV。
输出：rotation_model_audit_supplement.json、fig_rotation_model_audit.png
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROWS = list(csv.DictReader((HERE / "rotation_model_audit_stepwise.csv").open(encoding="utf-8")))
J = json.loads((HERE / "rotation_model_audit_results.json").read_text(encoding="utf-8"))

m = J["identity"]["mass_kg"]
r = J["identity"]["radius_m"]
w = J["independent_harmonic_fit"]["omega_rad_s"]
c0 = J["independent_harmonic_fit"]["c0"]
A = J["independent_harmonic_fit"]["amplitude_m_s"]
k = J["P3_checks"]["4_effective_stiffness"]["k_eff_N_per_m"]
v0 = J["P3_checks"]["2_velocity_ratios"]["v0_obs_step1_m_s"]

t = np.array([float(x["t_s"]) for x in ROWS])
step = np.array([int(x["step"]) for x in ROWS])
vry = np.array([float(x["v_rel_y_m_s"]) for x in ROWS])
dy = np.array([float(x["dy_m"]) for x in ROWS])
KE = np.array([float(x["KE_trans_J"]) for x in ROWS])
Ft = np.array([float(x["F_t_N"]) if x["F_t_N"] else np.nan for x in ROWS])
s = np.array([float(x["s_model_m"]) for x in ROWS])
KE0 = KE[0]
ii = np.arange(1, 999)   # STEP 2..999（0-based）

# ---- A. KE 分解：9/49 到底对应哪一帧 ----
ke_decomp = {}
for st in (484, 969, 999, 1000):
    i = st - 1
    ke_y = 0.25 * m * vry[i] ** 2
    ke_decomp[f"step{st}"] = {
        "KE_trans_J": float(KE[i]),
        "KE_trans_ratio": float(KE[i] / KE0),
        "KE_y_only_J": float(ke_y),
        "KE_y_only_ratio": float(ke_y / KE0),
        "KE_x_residual_J": float(KE[i] - ke_y),
        "v_rel_y_over_v0": float(vry[i] / v0),
    }

# ---- B. 过原点 R² 的两种分母口径 ----
x = dy[ii]; y = Ft[ii]
k0 = float((x @ y) / (x @ x))
sse = float(((y - k0 * x) ** 2).sum())
sst_mean = float(((y - y.mean()) ** 2).sum())
sst_zero = float((y ** 2).sum())

# ---- C. 漂移分离：dy - c0*t ----
dy_osc = dy - c0 * t
kk = float((dy_osc[ii] @ Ft[ii]) / (dy_osc[ii] @ dy_osc[ii]))
res_c = Ft[ii] - kk * dy_osc[ii]
r2_c = 1 - float(res_c @ res_c) / sst_mean

# ---- D. F_t 与推断弹簧变形 s ----
ks = float((s[ii] @ Ft[ii]) / (s[ii] @ s[ii]))
res_s = Ft[ii] - ks * s[ii]
r2_s = 1 - float(res_s @ res_s) / sst_mean

# ---- E. F_pred 恒等式 ----
F_meas = J["P3_checks"]["6_Fmax"]["F_measured_abs_N"]

# ---- F. 模型因子 7 的来源 ----
I_solid = 0.4 * m * r ** 2

out = {
    "A_KE_decomposition": ke_decomp,
    "A_note": "9/49 = (3/7)^2 精确对应半周期谷值 STEP 969（18.365%），"
              "不是末帧 STEP 1000（18.489%，高 0.66%）。KE 仅由平动速度构成，"
              "不含任何转动动能项，因此 18.49% 是『平动 KE 占比』而非『总 KE 剩余』。",
    "B_R2_origin_two_definitions": {
        "k0_N_per_m": k0, "SSE": sse,
        "R2_vs_mean": 1 - sse / sst_mean, "R2_vs_zero": 1 - sse / sst_zero,
        "note": "上一轮 -0.682 用分母 Σ(y-ȳ)²；本轮 +0.636 用 Σy²。口径不同，不矛盾；"
                "两者都表明 F_t 不与 dy 成线性弹簧关系。",
    },
    "C_drift_separated": {
        "c0_m_s": c0, "c0_t_end_m": float(c0 * t[-1]), "dy_end_m": float(dy[-1]),
        "slope_Ft_vs_dy_minus_c0t_N_per_m": kk,
        "predicted_3p5_k_eff": 3.5 * k, "ratio": kk / (3.5 * k), "R2": r2_c,
        "note": "去掉零频滚动漂移后 F_t 与剩余位移近似线性（R²≈0.9995），"
                "但斜率与 3.5*k_eff 仍差约 1.9%，非精确闭合。",
    },
    "D_Ft_vs_s": {
        "slope_N_per_m": ks, "minus_k_eff": -k, "ratio": ks / -k, "R2": r2_s,
        "s_max_m": v0 / w, "A_over_w_m": A / w, "v0_over_A": v0 / A,
        "note": "s 由同一个 ω 构造、k_eff 由同一个 ω 反算，属模型自洽检验，非独立验证。",
    },
    "E_Fpred_identity": {
        "m_v0_w_over_7_N": m * v0 * w / 7,
        "mu_A_w_N": (m / 2) * A * w,
        "k_v0_over_w_N": k * v0 / w,
        "F_meas_N": F_meas,
        "note": "k_eff := m*w^2/7，故 k*v0/w = m*v0*w/7 = (m/2)*(2v0/7)*w = μ*A*w。"
                "预测与实测的吻合是把同一组拟合参数代回的代数恒等式，"
                "不构成对 k_eff 或转动惯量的独立验证。",
    },
    "F_model_origin": {
        "I_solid_sphere_kg_m2": I_solid,
        "factor_2_1_plus_mr2_over_I": 2 * (1 + m * r ** 2 / I_solid),
        "c0_over_v0_obs": float(c0 / v0), "c0_over_v0_model": 5 / 7,
        "v_half_over_v0_obs": float(vry[968] / v0), "v_half_over_v0_model": 3 / 7,
        "note": "7、5/7、3/7、9/49 全部由同一假设 I=(2/5)mr² 导出，"
                "彼此不是独立证据；且无任何 VTK 字段直接给出 I 或角速度。",
    },
}
(HERE / "rotation_model_audit_supplement.json").write_text(
    json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

# ---- 图：4 面板 ----
fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.0))
fit_v = np.array([float(x["v_fit_m_s"]) for x in ROWS])

ax[0, 0].plot(step, vry, lw=1.4, label="v_rel,y (VTK rebuilt)")
ax[0, 0].plot(step, fit_v, lw=1.0, ls="--", label="c0+c1cos+c2sin fit")
ax[0, 0].axhline(5 / 7 * v0, color="#c0392b", ls=":", lw=1.2, label="5/7 v0")
ax[0, 0].axhline(3 / 7 * v0, color="#27ae60", ls=":", lw=1.2, label="3/7 v0")
ax[0, 0].axvline(484, color="grey", lw=0.8); ax[0, 0].axvline(969, color="grey", lw=0.8)
ax[0, 0].set_title(f"v_rel,y: harmonic fit (w={w:.0f} rad/s, R2={J['independent_harmonic_fit']['r2']:.9f})")
ax[0, 0].set_xlabel("STEP"); ax[0, 0].set_ylabel("m/s"); ax[0, 0].legend(fontsize=8); ax[0, 0].grid(alpha=.3)

ax[0, 1].plot(step, dy * 1e6, lw=1.5, label="dy (centre separation, um)")
ax[0, 1].plot(step, c0 * t * 1e6, lw=1.0, ls="--", label="c0*t (rolling drift)")
ax[0, 1].plot(step, s * 1e6, lw=1.2, label="s = (v0/w) sin(wt) (inferred slip)")
ax[0, 1].set_title("dy is NOT the spring deformation (dy_max/s_max = %.3f)" % (dy[ii].max() / (v0 / w)))
ax[0, 1].set_xlabel("STEP"); ax[0, 1].set_ylabel("um"); ax[0, 1].legend(fontsize=8); ax[0, 1].grid(alpha=.3)

ax[1, 0].plot(step[ii], Ft[ii] * 1e3, lw=1.3, label="F_t rebuilt (mN)")
ax[1, 0].plot(step[ii], -k * s[ii] * 1e3, lw=1.0, ls="--", label="-k_eff * s (model identity)")
ax[1, 0].axhline(0, color="grey", lw=0.7)
ax[1, 0].set_title("F_t vs inferred slip s (self-consistency, NOT independent proof)")
ax[1, 0].set_xlabel("STEP"); ax[1, 0].set_ylabel("mN"); ax[1, 0].legend(fontsize=8); ax[1, 0].grid(alpha=.3)

ax[1, 1].plot(step, KE / KE0 * 100, lw=1.6, label="KE_trans / KE0 (%)")
ax[1, 1].axhline(9 / 49 * 100, color="#c0392b", ls=":", lw=1.3, label="9/49 = 18.367%")
ax[1, 1].axvline(969, color="grey", lw=0.9)
ax[1, 1].annotate("STEP 969: 18.365%", xy=(969, 18.365), xytext=(520, 32),
                  arrowprops=dict(arrowstyle="->", lw=0.8), fontsize=9)
ax[1, 1].set_title("Translational KE only (no rotational KE in VTK)")
ax[1, 1].set_xlabel("STEP"); ax[1, 1].set_ylabel("%"); ax[1, 1].legend(fontsize=8); ax[1, 1].grid(alpha=.3)

fig.suptitle("Case 4A-S8 rotation-model audit - independent re-check (read-only)", fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(HERE / "fig_rotation_model_audit.png", dpi=150)
plt.close(fig)
print("wrote rotation_model_audit_supplement.json, fig_rotation_model_audit.png")
