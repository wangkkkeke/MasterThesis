import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

plt.rcParams["font.family"] = "Microsoft YaHei"
plt.rcParams["axes.unicode_minus"] = False

C_NAVY   = "#1A2E4A"
C_BLUE   = "#2E6DA4"
C_ORANGE = "#C8401B"
C_GREEN  = "#2E8B57"
C_GRAY   = "#888888"

def gauss(x, mu, sig):
    return np.exp(-0.5 * ((x - mu) / sig) ** 2)

x  = np.linspace(0, 1, 3000)
xi = 0.5
k  = 22
sig_w = 0.10

# Panel 1: Normal transmission
y_n_left  = gauss(x, 0.28, sig_w) * np.sin(k * (x - 0.28))
y_n_right = gauss(x, 0.72, sig_w) * np.sin(k * (x - 0.72))
y_normal  = np.where(x < xi, y_n_left, y_n_right)

# Panel 2: Anomalous — incident + reflected + ghost
y_incident   = gauss(x, 0.27, sig_w) * np.sin(k * (x - 0.27))
y_reflected  = np.where(x < xi,
                   gauss(x, 0.41, 0.065) * np.sin(-k * (x - 0.41)) * 0.38, 0)
y_trans_main = np.where(x > xi,
                   gauss(x, 0.70, sig_w) * np.sin(k * (x - 0.70)) * 0.58, 0)
ghost        = np.where(x > xi,
                   0.22 * np.exp(-10 * (x - 0.53)**2) * np.sin(3.5 * k * (x - 0.50)), 0)
y_anom_right = np.where(x >= xi, y_trans_main + ghost, 0)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 8), facecolor="white")
ylim = (-1.65, 2.1)
xlim = (0, 1)

def style_ax(ax):
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_edgecolor("#DDDDDD")
    ax.axvline(xi, color=C_GRAY, lw=1.6, ls="--", zorder=6, alpha=0.9)
    ax.axhline(0,  color=C_GRAY, lw=0.6, alpha=0.5)
    ax.axvspan(0,  xi, alpha=0.04, color=C_BLUE)
    ax.axvspan(xi, 1,  alpha=0.04, color=C_GREEN)
    ax.text(0.25, 1.82, "FEM 区", fontsize=13, color=C_BLUE,
            ha="center", fontweight="bold")
    ax.text(0.75, 1.82, "DEM 区", fontsize=13, color=C_GREEN,
            ha="center", fontweight="bold")
    ax.text(xi,   2.00, "界  面", fontsize=11, color=C_GRAY, ha="center")
    ax.set_ylabel("应力  σ", fontsize=12, color=C_NAVY, labelpad=4)

# ── Panel 1 ────────────────────────────────────────────────────────
ax1.plot(x[x <  xi], y_normal[x <  xi], color=C_BLUE, lw=2.4, zorder=4)
ax1.plot(x[x >= xi], y_normal[x >= xi], color=C_BLUE, lw=2.4, zorder=4)
ax1.fill_between(x, y_normal, alpha=0.07, color=C_BLUE)
style_ax(ax1)
ax1.set_title("① 正常传播：应力波连续穿越 FEM–DEM 界面",
              fontsize=13, fontweight="bold", color=C_NAVY, pad=10)
ax1.annotate("",
    xy=(0.58, 0.72), xytext=(0.44, 0.72),
    arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=2.0))
ax1.text(0.51, 0.86, "波形连续传播", fontsize=11, color=C_BLUE, ha="center")

# ── Panel 2 ────────────────────────────────────────────────────────
ax2.plot(x, y_incident,  color=C_BLUE,   lw=2.4, zorder=4)
ax2.plot(x, y_reflected, color=C_ORANGE, lw=2.1, zorder=5)
ax2.plot(x, y_anom_right, color=C_ORANGE, lw=2.1, zorder=4)
style_ax(ax2)
ax2.set_title("② 界面异常：应力波反射 + Ghost 力效应",
              fontsize=13, fontweight="bold", color=C_NAVY, pad=10)

# arrow: incident direction
ax2.annotate("",
    xy=(0.38, 0.72), xytext=(0.24, 0.72),
    arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=2.0))

# reflected label
ax2.annotate("反射波\n（向左传播）",
    xy=(0.38, 0.35), xytext=(0.14, 1.05),
    fontsize=11, color=C_ORANGE, ha="center",
    arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.3,
                    connectionstyle="arc3,rad=0.25"))

# ghost label
ghost_vals = 0.22 * np.exp(-10*(x-0.53)**2) * np.sin(3.5*k*(x-0.50))
ghost_idx  = int(np.argmax(np.abs(ghost_vals)))
ax2.annotate("Ghost 力\n（非物理残差）",
    xy=(x[ghost_idx], ghost_vals[ghost_idx] + 0.06),
    xytext=(0.60, -1.25),
    fontsize=11, color=C_ORANGE, ha="center",
    arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.3,
                    connectionstyle="arc3,rad=-0.2"))

# transmitted amplitude attenuation label
ax2.annotate("透射波（幅值衰减）",
    xy=(0.74, 0.40), xytext=(0.84, 1.10),
    fontsize=11, color=C_ORANGE, ha="center",
    arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.3))

leg = [Line2D([0],[0], color=C_BLUE,   lw=2.2, label="入射波 / 正常透射"),
       Line2D([0],[0], color=C_ORANGE, lw=2.2, label="反射波 / 含 Ghost 力透射")]
ax2.legend(handles=leg, loc="lower right", fontsize=11,
           framealpha=0.92, edgecolor="#CCCCCC")

plt.tight_layout(pad=2.5)
out = r"d:\WK\开题\wave_comparison.png"
plt.savefig(out, dpi=200, bbox_inches="tight",
            facecolor="white", edgecolor="none")
print("Saved:", out)
plt.close()
