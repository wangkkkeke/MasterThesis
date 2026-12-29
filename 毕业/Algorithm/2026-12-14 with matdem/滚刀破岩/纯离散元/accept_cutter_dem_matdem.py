"""3D Disc Cutter Rock Breaking — Pure DEM Baseline (MatDEM 2026-12-14 GPU ctype=11).

Extracts rolling cutter reaction forces (Fy, Fx, Fz) across the pre-frozen acceptance
window Ux in [0.083, 0.240] m and broken-bond distributions at step 280,000,
establishing the same-version/same-hardware Pure DEM benchmark for Case 4 (2.6.2-1 / #39).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

WS = Path(__file__).resolve().parents[2]
OUT_DEM = WS / "out-disc_cutter_roll_dem_formal_full_st158"
ACC_DIR = Path(__file__).resolve().parent

UX0 = 0.083
UX1 = 0.240
DY = 0.0056
DEM_LAYERS = 0.005 + np.arange(13) * DY
SYM_SHARED_LAYERS = 0.0162 + np.arange(11) * DY


def _setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Microsoft YaHei", "SimHei", "Arial", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "font.size": 9.0,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.5,
            "legend.fontsize": 8.2,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def read_cutter_monitor(csv_path: Path) -> np.ndarray:
    """Read 15-column MatDEM zMonitor-Node-cutter.csv.

    Columns: 0=nhcstep, 1=ncmstep, 2=t_mech(s), 3=Ux(m), 4=Uy(m), 5=Uz(m), 6=U(m),
             7=Vx, 8=Vy, 9=Vz, 10=V, 11=Fx(N), 12=Fy(N), 13=Fz(N), 14=F(N)
    """
    rows = []
    with csv_path.open("r", encoding="utf-8-sig") as fp:
        reader = csv.reader(fp)
        header = [h.strip() for h in next(reader)]
        fx_idx = 11 if len(header) <= 16 else 15
        for r in reader:
            vals = [x.strip() for x in r if x.strip() != ""]
            if len(vals) >= fx_idx + 3:
                rows.append(
                    (
                        float(vals[0]),
                        float(vals[2]),
                        float(vals[3]),
                        float(vals[fx_idx]) / 1000.0,
                        float(vals[fx_idx + 1]) / 1000.0,
                        float(vals[fx_idx + 2]) / 1000.0,
                    )
                )
    return np.asarray(rows, dtype=float)


def read_broken_bonds(vtk_path: Path) -> tuple[np.ndarray, np.ndarray, int]:
    lines = vtk_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts = []
    flags = []
    mode = ""
    npts = 0
    for line in lines:
        if line.startswith("POINTS "):
            npts = int(line.split()[1])
            mode = "pts"
            continue
        if line.startswith("SCALARS broken"):
            mode = "lookup"
            continue
        if mode == "lookup":
            mode = "flags"
            continue
        if mode == "pts":
            if line[:1].isalpha():
                mode = ""
                continue
            parts = line.split()
            if len(parts) >= 3:
                pts.append((float(parts[0]), float(parts[1]), float(parts[2])))
                if len(pts) >= npts:
                    mode = ""
            continue
        if mode == "flags":
            t = line.strip()
            if not t:
                continue
            if t[0].isalpha():
                break
            flags.append(int(float(t)))
            if len(flags) >= npts // 2:
                break
    coords = np.asarray(pts, dtype=float)
    flg = np.asarray(flags, dtype=int)
    brk_idx = np.flatnonzero(flg == 1)
    mids_brk = 0.5 * (coords[2 * brk_idx] + coords[2 * brk_idx + 1])
    ends_brk = np.vstack((coords[2 * brk_idx], coords[2 * brk_idx + 1])) if len(brk_idx) else np.zeros((0, 3))
    uniq_particles = np.unique(np.round(ends_brk, 5), axis=0) if len(ends_brk) else np.zeros((0, 3))
    return mids_brk, uniq_particles, int(len(flg))


def main() -> None:
    _setup_style()
    mon = read_cutter_monitor(OUT_DEM / "zMonitor-Node-cutter.csv")
    steps, t_s, ux_m, fx_kn, fy_kn, fz_kn = mon.T

    win = (ux_m >= UX0) & (ux_m <= UX1)
    t_w0, t_w1 = float(t_s[win][0]), float(t_s[win][-1])
    p_contact = float(np.mean(fy_kn[win] > 0.100))
    fy_mean = float(np.mean(fy_kn[win]))
    fy_sd = float(np.std(fy_kn[win], ddof=1))
    fx_mean = float(np.mean(fx_kn[win]))
    fx_sd = float(np.std(fx_kn[win], ddof=1))
    fz_mean = float(np.mean(fz_kn[win]))

    bond_vtks = sorted(OUT_DEM.glob("*-dem-bonds-*.vtk"), key=lambda p: int(p.stem.split("-dem-bonds-")[-1]))
    mids_280, uniq_pts_280, n_total_bonds = read_broken_bonds(bond_vtks[-1])
    n_broken_280 = int(len(mids_280))
    n_broken_particles_280 = int(len(uniq_pts_280))

    # Also check 250k if available
    vtk_250 = OUT_DEM / "disc_cutter_roll_dem_formal_full_st158-dem-bonds-250000.vtk"
    n_broken_250 = None
    n_broken_particles_250 = None
    if vtk_250.exists():
        m250, u250, _ = read_broken_bonds(vtk_250)
        n_broken_250 = int(len(m250))
        n_broken_particles_250 = int(len(u250))

    # Layer distribution (13 layers y = 5.0 .. 72.2 mm)
    idx_layer = np.rint((uniq_pts_280[:, 1] - DEM_LAYERS[0]) / DY).astype(int)
    valid_l = (idx_layer >= 0) & (idx_layer < len(DEM_LAYERS))
    layer_counts = np.bincount(idx_layer[valid_l], minlength=len(DEM_LAYERS))

    # Longitudinal x bins (0 to 300 mm, step 25 mm)
    x_edges_mm = np.linspace(0.0, 300.0, 13)
    x_counts, _ = np.histogram(uniq_pts_280[:, 0] * 1000.0, bins=x_edges_mm)

    # Figure 1: Cutter Fy & Fx vs Ux and vs Time
    fig1, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.6, 5.8), constrained_layout=True)

    ax1.axvspan(UX0 * 1000, UX1 * 1000, color="#009E73", alpha=0.10, label="有效验收窗口 Ux ∈ [83, 240] mm")
    ax1.plot(ux_m * 1000, fy_kn, color="#0072B2", lw=1.4, label=f"纯离散元竖向力 Fy (窗口均值 {fy_mean:.1f} kN)")
    ax1.plot(ux_m * 1000, fx_kn, color="#D55E00", lw=1.1, alpha=0.9, label=f"纯离散元水平力 Fx (窗口均值 {fx_mean:+.2f} kN)")
    ax1.axhline(fy_mean, color="#0072B2", ls="--", lw=1.0)
    ax1.axhline(0.0, color="0.4", lw=0.6)
    ax1.set_xlabel("滚刀滚压水平位移 Ux (mm)")
    ax1.set_ylabel("滚刀接触反力 (kN)")
    ax1.set_title("滚刀破岩纯离散元基准：接触反力-位移曲线（MatDEM 280,000 步）")
    ax1.set_xlim(0, float(ux_m[-1] * 1000))
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    ax2.axvspan(t_w0 * 1000, t_w1 * 1000, color="#009E73", alpha=0.10, label=f"有效验收时间窗 t ∈ [{t_w0*1000:.1f}, {t_w1*1000:.1f}] ms")
    ax2.plot(t_s * 1000, fy_kn, color="#0072B2", lw=1.4, label=f"竖向力 Fy(t) [接触持续率 P(Fy>100N) = {p_contact:.3f}]")
    ax2.plot(t_s * 1000, fx_kn, color="#D55E00", lw=1.1, alpha=0.9, label="水平力 Fx(t)")
    ax2.axhline(0.0, color="0.4", lw=0.6)
    ax2.set_xlabel("时间 t (ms)")
    ax2.set_ylabel("滚刀接触反力 (kN)")
    ax2.set_title("滚刀破岩纯离散元基准：接触反力-时间历程曲线")
    ax2.set_xlim(0, float(t_s[-1] * 1000))
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    for ext in ("png", "pdf"):
        fig1.savefig(ACC_DIR / f"fig1_cutter_dem_forces_matdem.{ext}", bbox_inches="tight")
    plt.close(fig1)

    # Figure 2: Broken bond particles by depth layer y and longitudinal x-bin
    fig2, (ax_l, ax_x) = plt.subplots(1, 2, figsize=(9.0, 3.8), constrained_layout=True)

    y_mm = DEM_LAYERS * 1000.0
    ax_l.barh(y_mm, layer_counts, height=4.2, color="#0072B2", alpha=0.88)
    ax_l.axhline(16.2, color="#D55E00", ls="--", lw=1.0, label="共生耦合核心区底界 y = 16.2 mm")
    ax_l.set_xlabel("断键涉及颗粒数")
    ax_l.set_ylabel("岩样高度层 y (mm)")
    ax_l.set_title(f"(a) 末态断键颗粒深度分层分布 (共 {n_broken_280} 根断键)")
    ax_l.grid(True, ls=":", alpha=0.45)
    ax_l.legend(loc="lower right", frameon=True, fontsize=7.6)

    x_centers = 0.5 * (x_edges_mm[:-1] + x_edges_mm[1:])
    ax_x.bar(x_centers, x_counts, width=20.0, color="#2CA02C", alpha=0.88)
    ax_x.axvspan(UX0 * 1000, UX1 * 1000, color="#009E73", alpha=0.12, label="验收窗口 [83, 240] mm")
    ax_x.set_xlabel("纵向位置 x (mm)")
    ax_x.set_ylabel("断键涉及颗粒数")
    ax_x.set_title(f"(b) 末态断键颗粒沿滚压方向分布 ({n_broken_particles_280} 颗)")
    ax_x.grid(True, ls=":", alpha=0.45)
    ax_x.legend(loc="upper right", frameon=True, fontsize=7.6)

    for ext in ("png", "pdf"):
        fig2.savefig(ACC_DIR / f"fig2_cutter_dem_bonds_matdem.{ext}", bbox_inches="tight")
    plt.close(fig2)

    summary = {
        "case": "滚刀破岩纯离散元基准 (2.6.2-1 参考模型)",
        "solver": "MatDEM-MultiFracS 2026-12-14 (GPU CalculationType=11, DetectionContactForce=1)",
        "steps_completed": int(steps[-1]),
        "time_end_s": round(float(t_s[-1]), 6),
        "Ux_end_m": round(float(ux_m[-1]), 6),
        "particles": 10374,
        "initial_bonds": n_total_bonds,
        "window_Ux_m": [UX0, UX1],
        "window_t_s": [round(t_w0, 6), round(t_w1, 6)],
        "window_samples": int(np.sum(win)),
        "contact_persistence_P_Fy_gt_100N": round(p_contact, 4),
        "window_Fy_mean_kN": round(fy_mean, 3),
        "window_Fy_sd_kN": round(fy_sd, 3),
        "window_Fy_min_kN": round(float(np.min(fy_kn[win])), 3),
        "window_Fy_max_kN": round(float(np.max(fy_kn[win])), 3),
        "window_Fx_mean_kN": round(fx_mean, 3),
        "window_Fx_sd_kN": round(fx_sd, 3),
        "window_Fz_mean_kN": round(fz_mean, 3),
        "broken_bonds_250k": n_broken_250,
        "broken_particles_250k": n_broken_particles_250,
        "broken_bonds_280k": n_broken_280,
        "broken_particles_280k": n_broken_particles_280,
        "layer_y_mm": [round(float(v), 1) for v in y_mm],
        "layer_broken_particle_counts_280k": [int(v) for v in layer_counts],
    }
    (ACC_DIR / "cutter_dem_matdem_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
