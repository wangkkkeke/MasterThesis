# -*- coding: utf-8 -*-
"""方案 A/B 实施设计比较：配图（只读，不启动计算）。标签用英文避免字体缺字。"""
import json, os, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle, FancyArrowPatch

OUT = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(OUT, "figs")
os.makedirs(FIG, exist_ok=True)
S = json.load(open(os.path.join(OUT, "planAB_design_estimates.json"), encoding="utf-8"))

plt.rcParams.update({
    "figure.facecolor": "white", "axes.facecolor": "white",
    "axes.edgecolor": "#444444", "text.color": "#1a1a1a",
    "axes.labelcolor": "#1a1a1a", "xtick.color": "#333333",
    "ytick.color": "#333333", "font.size": 9,
    "axes.grid": True, "grid.alpha": 0.3, "grid.linewidth": 0.6,
    "savefig.dpi": 150, "savefig.bbox": "tight",
})
C_A, C_B, C_R, C_G = "#1f77b4", "#d97706", "#c0392b", "#2c7a3f"

# ---------------------------------------------------------------- fig6 阶段流程
fig, ax = plt.subplots(2, 1, figsize=(10, 5.6), sharex=True)

def stage_panel(a, name, color, seat_label, switch_label, load_label):
    a.set_xlim(0, 100); a.set_ylim(-0.15, 1.15)
    a.add_patch(Rectangle((0, 0.05), 38, 0.9, fc=color, alpha=0.13, ec=color, lw=1.4))
    a.add_patch(Rectangle((38, 0.05), 8, 0.9, fc="#bbbbbb", alpha=0.35, ec="#888888", lw=1.0, hatch="//"))
    a.add_patch(Rectangle((46, 0.05), 54, 0.9, fc=C_R, alpha=0.09, ec=C_R, lw=1.4))
    a.text(19, 0.72, seat_label, ha="center", va="center", fontsize=9.5, weight="bold", color=color)
    a.text(42, 0.72, "t0\nswitch", ha="center", va="center", fontsize=8, color="#444444")
    a.text(73, 0.72, load_label, ha="center", va="center", fontsize=9.5, weight="bold", color=C_R)
    a.text(19, 0.30, "separate INP / out dir\nNOT written into P-delta", ha="center", fontsize=7.6, color="#555555")
    a.text(73, 0.30, "v_load applied from t0\nrecord P-delta here", ha="center", fontsize=7.6, color="#555555")
    a.annotate("", xy=(38, 1.04), xytext=(46, 1.04),
               arrowprops=dict(arrowstyle="->", color="#333333", lw=1.2))
    a.text(42, 1.08, switch_label, ha="center", fontsize=7.8, color="#333333")
    a.set_ylabel(name, fontsize=10, weight="bold", rotation=0, labelpad=48, va="center")
    a.set_yticks([])

stage_panel(ax[0], "Plan A", C_A,
            "Stage 1: GRAVITY seating\nGravitAcc=(0,-9.81,0)\nload_head FIXED (vy=0)\nhead gap > 0 (e.g. 1-5 um)",
            "*restore",
            "Stage 2: formal loading\nload_head vy=-v_load")
stage_panel(ax[1], "Plan B", C_B,
            "Stage 1: DISPLACEMENT seating\nno gravity\nsupports move up / specimen down\nuntil |FL|,|FR| reach Fseat",
            "*restore",
            "Stage 2: freeze supports\nload_head vy=-v_load")
ax[1].set_xlabel("relative step axis (schematic, NOT to scale)")
fig.suptitle("Plan A / B: two-stage seating with explicit phase separation", fontsize=11, weight="bold")
fig.tight_layout(rect=[0.12, 0, 1, 0.95])
fig.savefig(os.path.join(FIG, "fig6_AB_stage_design.png"))
plt.close(fig)

# ---------------------------------------------------------------- fig7 Fseat vs gravity
fs = [d["Fseat_N"] for d in S["Fseat_gravity_factor"]]
fac = [d["factor"] for d in S["Fseat_gravity_factor"]]
R = S["derived"]["R_support_steady_N"]
fig, ax = plt.subplots(figsize=(7.6, 4.2))
cols = [C_G if f <= 1 else C_R for f in fac]
bars = ax.bar([str(x) for x in fs], fac, color=cols, alpha=0.85, width=0.55)
ax.axhline(1.0, color="#333333", ls="--", lw=1.4)
ax.text(3.45, 1.12, "real gravity limit (1.0x)", ha="right", fontsize=8.5, color="#333333")
for b, f in zip(bars, fac):
    ax.text(b.get_x() + b.get_width()/2, f + 0.12, "%.2fx" % f,
            ha="center", fontsize=9, weight="bold",
            bbox=dict(fc="white", ec="none", alpha=0.9, pad=1.2))
ax.axhspan(1.0, max(fac)*1.15, color=C_R, alpha=0.06)
ax.text(0.02, 0.93, "FORBIDDEN: artificially amplify g\n(user constraint)",
        transform=ax.transAxes, fontsize=8.5, color=C_R, va="top")
ax.set_ylabel("required gravity multiplier  g / 9.81")
ax.set_xlabel("Fseat (N) per support  [thresholds used in Plan D t0 trial]")
ax.set_title("Real gravity gives R = %.2f N/support only" % R, fontsize=10.5, weight="bold")
ax.set_ylim(0, max(fac)*1.18)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig7_Fseat_vs_gravity.png"))
plt.close(fig)

# ---------------------------------------------------------------- fig8 就位成本
cost = S["seating_cost"]
_lab = {"5 x 2W 往返": "5x 2W round", "10 x 2W 往返": "10x 2W round",
        "1 x T1": "1x T1", "5 x T1": "5x T1",
        "10 x T1": "10x T1", "20 x T1": "20x T1"}
labels = [_lab.get(c["scenario"], c["scenario"]) for c in cost]
steps = [c["steps"] for c in cost]
wall = [c["wall_min"] for c in cost]
x = np.arange(len(labels))
fig, ax = plt.subplots(figsize=(8.6, 4.2))
b = ax.bar(x, np.array(steps)/1000, color=C_A, alpha=0.82, width=0.58)
ax.axhline(300, color=C_R, ls="--", lw=1.5)
ax.text(len(labels)-0.4, 312, "gap0 full run = 300k steps / 83 min",
        ha="right", fontsize=8.5, color=C_R)
for xi, s, w in zip(x, steps, wall):
    ax.text(xi, s/1000 + 8, "%.0f k\n%.0f min" % (s/1000, w), ha="center", fontsize=7.6)
ax.set_xticks(x); ax.set_xticklabels(labels, rotation=18, ha="right", fontsize=8)
ax.set_ylabel("seating-stage steps (thousands)")
ax.set_title("Plan A seating cost envelope (linear extrapolation from measured 83 min / 300k steps)",
             fontsize=9.8, weight="bold")
ax.set_ylim(0, max(steps)/1000*1.22)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig8_seating_cost.png"))
plt.close(fig)

# ---------------------------------------------------------------- fig9 加载区间量级
Pcr = S["derived"]["Pcr_mean_N"]
Fl_end, U_end = 211.21, S["derived"]["Uy_end_gap0_m"]
n_ref = S["inputs"]["nstep_gap0"]
n_need = n_ref * Pcr / Fl_end
fig, ax = plt.subplots(figsize=(8.2, 4.2))
cats = ["gap0 end\n(actual)", "Pcr order\n(linear-scale ref)"]
vals = [Fl_end, Pcr]
bars = ax.bar(cats, vals, color=[C_A, C_R], alpha=0.82, width=0.45, log=True)
ax.set_yscale("log")
ax.set_ylabel("Monitor Fy at load head (N, log)")
for b, v, txt in zip(bars, vals,
                     ["211 N @ 16.7 um\n300k steps / 83 min",
                      "%.0f N (literature beta=0)\n~%.1f M steps / ~%.0f h at same speed"
                      % (Pcr, n_need/1e6, n_need*83/n_ref/60)]):
    ax.text(b.get_x()+b.get_width()/2, v*1.25, txt, ha="center", fontsize=8.2)
ax.set_ylim(50, Pcr*8)
ax.set_title("Sufficient post-seating loading interval is a SEPARATE hard constraint",
             fontsize=10, weight="bold")
ax.text(0.01, 0.02, "Linear extrapolation is an order-of-magnitude reference only, NOT a prediction.\n"
        "gap0: damage_volume=0, all 7 VTK frames Damage/plastic=0 -> no crack initiation.",
        transform=ax.transAxes, fontsize=7.6, color="#555555", va="bottom")
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig9_loading_interval.png"))
plt.close(fig)

print("WROTE figs/fig6..fig9")
for f in sorted(os.listdir(FIG)):
    if f.startswith("fig6") or f.startswith("fig7") or f.startswith("fig8") or f.startswith("fig9"):
        print(" ", f)
