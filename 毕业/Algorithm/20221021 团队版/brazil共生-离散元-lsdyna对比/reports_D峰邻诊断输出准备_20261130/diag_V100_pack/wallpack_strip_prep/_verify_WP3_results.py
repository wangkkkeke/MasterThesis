# -*- coding: utf-8 -*-
"""
只读验收分析：WP3-A 与 WP3-B V100 (ctype=11) 结果全面对标
对比对象：正式基准 D / WP2-B / WP3-A (sig_t +15%) / WP3-B (E=4.0G) / 全盘纯 DEM (d50_fin_b255) / LS-DYNA
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PREP = Path(__file__).resolve().parent
BASE_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比")


def resolve_out_dir(parent: Path, dirname: str, prefix: str) -> Path:
    d1 = parent / dirname
    if (d1 / f"z-BD-{prefix}.csv").exists():
        return d1
    d2 = d1 / dirname
    if (d2 / f"z-BD-{prefix}.csv").exists():
        return d2
    return d1


CASES = {
    "Formal_D": {
        "out": BASE_DIR / "共生" / "out-D_d50pack_symbiotic_v2p2_ctype11",
        "prefix": "D_d50pack_symbiotic_v2p2_ctype11",
        "xin": 0.00975,
    },
    "WP2B": {
        "out": resolve_out_dir(
            PREP,
            "out-D_trial_WP2B_xin16_E2p15G_wallpack_orf20k_stop240k_ctype11",
            "D_trial_WP2B_xin16_E2p15G_wallpack_orf20k_stop240k_ctype11",
        ),
        "prefix": "D_trial_WP2B_xin16_E2p15G_wallpack_orf20k_stop240k_ctype11",
        "xin": 0.016,
    },
    "WP3A": {
        "out": resolve_out_dir(
            PREP,
            "out-D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11",
            "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11",
        ),
        "prefix": "D_trial_WP3A_xin16_E2p15G_sigt2p9325_orf20k_stop240k_ctype11",
        "xin": 0.016,
    },
    "WP3B": {
        "out": resolve_out_dir(
            PREP,
            "out-D_trial_WP3B_xin16_E4p0G_sigt2p55_orf20k_stop240k_ctype11",
            "D_trial_WP3B_xin16_E4p0G_sigt2p55_orf20k_stop240k_ctype11",
        ),
        "prefix": "D_trial_WP3B_xin16_E4p0G_sigt2p55_orf20k_stop240k_ctype11",
        "xin": 0.016,
    },
}

BD_D50 = BASE_DIR / "z-BD-d50_fin_b255.csv"
BD_LSDYNA = BASE_DIR / "bd_e569_cdpm4_curve.csv"

FIG_DIR = PREP / "WP3_figs"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def load_bd(path: Path) -> np.ndarray:
    rows = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        rdr = csv.reader(f)
        next(rdr)
        for r in rdr:
            if r and r[0].strip():
                rows.append([float(x) for x in r])
    return np.asarray(rows, dtype=float)


def parse_console_meta(path: Path) -> dict:
    if not path.exists():
        return {"exists": False}
    txt = path.read_text(encoding="utf-8", errors="replace")
    m_gpu = re.search(r"Device 0:\s*([^\r\n]+)", txt)
    m_build = re.search(r"Build:\s*([0-9\-]+)", txt)
    m_ctype = re.search(r"ctype:\s*(\d+)", txt)
    steps = re.findall(r"step:\s+(\d+)", txt)
    return {
        "exists": True,
        "gpu": m_gpu.group(1).strip() if m_gpu else None,
        "build": m_build.group(1).strip() if m_build else None,
        "ctype": int(m_ctype.group(1)) if m_ctype else None,
        "last_step": int(steps[-1]) if steps else None,
    }


def parse_dem_bonds_vtk(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while not lines[i].startswith("POINTS"):
        i += 1
    npts = int(lines[i].split()[1])
    i += 1
    coords = []
    while len(coords) < npts * 3:
        coords.extend(float(x) for x in lines[i].split())
        i += 1
    pts = np.asarray(coords, dtype=float).reshape(npts, 3)

    while not lines[i].startswith("LINES"):
        i += 1
    nlines = int(lines[i].split()[1])
    i += 1
    conn = []
    while len(conn) < nlines:
        p = [int(x) for x in lines[i].split()]
        conn.append((p[1], p[2]))
        i += 1
    conn = np.asarray(conn, dtype=np.int64)

    while not lines[i].startswith("SCALARS broken"):
        i += 1
    i += 2
    broken = []
    while len(broken) < nlines:
        broken.extend(int(float(x)) for x in lines[i].split())
        i += 1
    broken = np.asarray(broken[:nlines], dtype=np.int8)
    mid = 0.5 * (pts[conn[:, 0]] + pts[conn[:, 1]])
    return {"n": nlines, "broken": broken, "mid": mid}


def parse_m_vtk_wings(path: Path, xin: float) -> dict:
    data = path.read_bytes()

    def read_after_line(marker: bytes, count: int, dtype: str, skip_extra_lines: int = 0):
        idx = data.find(marker)
        if idx < 0:
            return None
        p = data.find(b"\n", idx) + 1
        for _ in range(skip_extra_lines):
            p = data.find(b"\n", p) + 1
        return np.frombuffer(data, dtype=dtype, count=count, offset=p)

    m_pts = re.search(rb"POINTS\s+(\d+)\s+float", data)
    m_cells = re.search(rb"CELLS\s+(\d+)\s+(\d+)", data)
    if not m_pts or not m_cells:
        return {"error": "missing POINTS/CELLS"}
    n_pts = int(m_pts.group(1))
    n_cells = int(m_cells.group(1))
    n_ints = int(m_cells.group(2))

    pts = read_after_line(m_pts.group(0), n_pts * 3, ">f4").reshape(n_pts, 3).astype(np.float64)
    raw_cells = read_after_line(m_cells.group(0), n_ints, ">i4")

    cent = np.zeros((n_cells, 3), dtype=np.float64)
    cell_nodes = []
    pos = 0
    for c_idx in range(n_cells):
        k = int(raw_cells[pos])
        cn = raw_cells[pos + 1 : pos + 1 + k]
        pos += 1 + k
        cell_nodes.append(cn)
        cent[c_idx] = pts[cn].mean(axis=0)

    is_wing_L = (cent[:, 0] < -xin + 1e-4) & (np.abs(cent[:, 1]) < 0.025)
    is_wing_R = (cent[:, 0] > xin - 1e-4) & (np.abs(cent[:, 1]) < 0.025)

    res = {"n_cells_L": int(is_wing_L.sum()), "n_cells_R": int(is_wing_R.sum())}
    dmg = read_after_line(b"SCALARS Damage float 1", n_cells, ">f4", skip_extra_lines=1)
    if dmg is not None:
        res["damage_max_L"] = round(float(dmg[is_wing_L].max()), 5) if is_wing_L.any() else 0.0
        res["damage_max_R"] = round(float(dmg[is_wing_R].max()), 5) if is_wing_R.any() else 0.0
        res["n_damaged_gt0p01_L"] = int((dmg[is_wing_L] > 0.01).sum())
        res["n_damaged_gt0p01_R"] = int((dmg[is_wing_R] > 0.01).sum())

    es = read_after_line(b"SCALARS Es float 1", n_cells, ">f4", skip_extra_lines=1)
    if es is not None:
        res["Es_L_uJ"] = round(float(es[is_wing_L].sum() * 1e6), 3)
        res["Es_R_uJ"] = round(float(es[is_wing_R].sum() * 1e6), 3)

    u_vec = read_after_line(b"VECTORS U float", n_pts * 3, ">f4")
    if u_vec is not None:
        disp = u_vec.reshape(n_pts, 3).astype(np.float64)
        nodes_L = np.unique(np.concatenate([cell_nodes[i] for i in np.where(is_wing_L)[0]])) if is_wing_L.any() else np.array([], dtype=int)
        nodes_R = np.unique(np.concatenate([cell_nodes[i] for i in np.where(is_wing_R)[0]])) if is_wing_R.any() else np.array([], dtype=int)
        res["Ux_L_mean_um"] = round(float(disp[nodes_L, 0].mean() * 1e6), 2) if len(nodes_L) else None
        res["Uy_L_mean_um"] = round(float(disp[nodes_L, 1].mean() * 1e6), 2) if len(nodes_L) else None
        res["Ux_R_mean_um"] = round(float(disp[nodes_R, 0].mean() * 1e6), 2) if len(nodes_R) else None
        res["Uy_R_mean_um"] = round(float(disp[nodes_R, 1].mean() * 1e6), 2) if len(nodes_R) else None
    return res


def summarize_bd(arr: np.ndarray) -> dict:
    ipk = int(np.argmax(arr[:, 2]))
    pk_step = int(arr[ipk, 0])
    pk_uy = float(arr[ipk, 1] * 1e3)
    pk_fy = float(arr[ipk, 2])
    pk_sig = float(arr[ipk, 3] / 1e6)
    pk_ek = float(arr[ipk, 4] * 1e6)
    pk_es = float(arr[ipk, 5] * 1e6)

    pre = arr[(arr[:, 0] >= 20000) & (arr[:, 0] <= pk_step)]
    dfy = np.diff(pre[:, 2]) if len(pre) > 1 else np.array([0.0])
    s_hi = min(80000, pk_step)
    lin = arr[(arr[:, 0] >= 20000) & (arr[:, 0] <= s_hi)]
    slope = float(np.polyfit(lin[:, 1] * 1e3, lin[:, 2], 1)[0]) if len(lin) >= 2 else None

    by_step = {int(r[0]): r for r in arr}
    snap = {}
    for st in [1, 20000, 40000, 60000, 80000, 100000, 120000, 126000, 140000, 160000, 180000, 200000, 240000]:
        if st in by_step:
            r = by_step[st]
            snap[str(st)] = {
                "Uy_mm": round(float(r[1] * 1e3), 4),
                "Fy_N": round(float(r[2]), 2),
                "sigma_MPa": round(float(r[3] / 1e6), 5),
                "Ek_uJ": round(float(r[4] * 1e6), 3),
                "Es_uJ": round(float(r[5] * 1e6), 3),
            }

    return {
        "last_step": int(arr[-1, 0]),
        "step1_Fy_N": float(arr[0, 2]),
        "peak_step": pk_step,
        "peak_Uy_mm": round(pk_uy, 4),
        "peak_Fy_N": round(pk_fy, 3),
        "peak_sigma_MPa": round(pk_sig, 6),
        "vs_Formal_D_pct": round((pk_sig / 0.7848242 - 1.0) * 100.0, 2),
        "vs_WP2B_pct": round((pk_sig / 0.834415 - 1.0) * 100.0, 2),
        "vs_LSDYNA_0p949_pct": round((pk_sig / 0.949 - 1.0) * 100.0, 2),
        "vs_d50_1p0116_pct": round((pk_sig / 1.011621 - 1.0) * 100.0, 2),
        "slope_20k_to_min80k_pk_N_per_mm": round(slope, 1) if slope is not None else None,
        "pre_peak_worst_2k_drop_N": round(float(np.min(dfy)), 2),
        "pre_peak_max_Ek_uJ": round(float(np.max(pre[:, 4]) * 1e6), 3) if len(pre) else 0.0,
        "pre_peak_max_Es_uJ": round(float(np.max(pre[:, 5]) * 1e6), 3) if len(pre) else 0.0,
        "peak_Ek_uJ": round(pk_ek, 3),
        "peak_Es_uJ": round(pk_es, 3),
        "snapshots": snap,
    }


def bond_spatial_stats(mid: np.ndarray, broken: np.ndarray) -> dict:
    m = mid[broken == 1]
    nb = int(len(m))
    if nb == 0:
        return {"n_total": int(len(broken)), "n_broken": 0, "frac_pct": 0.0}
    return {
        "n_total": int(len(broken)),
        "n_broken": nb,
        "frac_pct": round(nb / len(broken) * 100.0, 3),
        "central_absx_lt5mm_pct": round(float((np.abs(m[:, 0]) < 0.005).mean() * 100.0), 2),
        "platen_absy_gt20mm_pct": round(float((np.abs(m[:, 1]) > 0.020).mean() * 100.0), 2),
        "left_x_lt0_pct": round(float((m[:, 0] < 0).mean() * 100.0), 2),
        "right_x_gt0_pct": round(float((m[:, 0] > 0).mean() * 100.0), 2),
        "median_x_mm": round(float(np.median(m[:, 0]) * 1e3), 3),
        "mean_x_mm": round(float(np.mean(m[:, 0]) * 1e3), 3),
    }


def main():
    report = {"bd_summary": {}, "console": {}, "wings_M_vtk": {}, "bonds_vtk": {}}
    bd_arrays = {}

    if BD_D50.exists():
        d50 = load_bd(BD_D50)
        bd_arrays["d50_fin_b255"] = d50
        report["bd_summary"]["d50_fin_b255"] = summarize_bd(d50)

    ls_uy, ls_sig = None, None
    if BD_LSDYNA.exists():
        rows = []
        with BD_LSDYNA.open("r", encoding="utf-8", errors="replace") as f:
            rdr = csv.reader(f)
            hdr = next(rdr)
            for r in rdr:
                if r and r[0].strip():
                    rows.append([float(x) for x in r])
        ls_arr = np.asarray(rows, dtype=float)
        ls_uy = ls_arr[:, 2]
        ls_sig = ls_arr[:, -1]

    for name, cfg in CASES.items():
        bd_path = cfg["out"] / f"z-BD-{cfg['prefix']}.csv"
        if not bd_path.exists():
            print(f"SKIP {name}: {bd_path} not found")
            continue
        arr = load_bd(bd_path)
        bd_arrays[name] = arr
        report["bd_summary"][name] = summarize_bd(arr)
        report["console"][name] = parse_console_meta(cfg["out"] / f"zConsolePrint-{cfg['prefix']}.dat")

    vtk_steps = [1, 40000, 80000, 100000, 120000, 140000, 160000, 180000, 200000, 240000]
    bond_cache = {}
    for name in ("WP3A", "WP3B"):
        cfg = CASES[name]
        report["wings_M_vtk"][name] = {}
        report["bonds_vtk"][name] = {}
        bond_cache[name] = {}
        for st in vtk_steps:
            m_path = cfg["out"] / f"{cfg['prefix']}-M-{st}.vtk"
            if m_path.exists():
                report["wings_M_vtk"][name][str(st)] = parse_m_vtk_wings(m_path, cfg["xin"])
            b_path = cfg["out"] / f"{cfg['prefix']}-dem-bonds-{st}.vtk"
            if b_path.exists():
                bd_vtk = parse_dem_bonds_vtk(b_path)
                bond_cache[name][st] = bd_vtk
                report["bonds_vtk"][name][str(st)] = bond_spatial_stats(bd_vtk["mid"], bd_vtk["broken"])

    # ---- Plot 1: Sigma vs Uy ----
    fig, ax = plt.subplots(figsize=(8.6, 5.0))
    styles = {
        "Formal_D": ("Formal D (x=±9.75, E=8G, sig_t=2.55)", "#7f7f7f", "--", 1.3),
        "WP2B": ("WP2-B (x=±16, E=2.15G, sig_t=2.55)", "#1f77b4", "-.", 1.7),
        "WP3A": ("WP3-A (x=±16, E=2.15G, sig_t=2.9325 +15%)", "#d62728", "-", 2.3),
        "WP3B": ("WP3-B (x=±16, E=4.0G, sig_t=2.55)", "#9467bd", "-", 2.0),
        "d50_fin_b255": ("Full DEM d50_fin_b255", "#2ca02c", ":", 1.9),
    }
    for k, (lbl, col, ls, lw) in styles.items():
        if k not in bd_arrays:
            continue
        arr = bd_arrays[k]
        mask = arr[:, 1] * 1e3 <= 0.48
        ax.plot(arr[mask, 1] * 1e3, arr[mask, 3] / 1e6, label=lbl, color=col, ls=ls, lw=lw)
    if ls_uy is not None:
        m = ls_uy <= 0.48
        ax.plot(ls_uy[m], ls_sig[m], label="LS-DYNA (0.949 MPa)", color="#111111", ls="--", lw=1.2, alpha=0.7)
    ax.axhspan(0.949, 1.012, color="#2ca02c", alpha=0.08, label="Target band (0.949–1.012 MPa)")
    ax.set_xlabel("Uy (mm)")
    ax.set_ylabel("Brazilian splitting stress sigma (MPa)")
    ax.set_title("WP3-A / WP3-B vs WP2-B / Formal D / Full DEM / LS-DYNA (V100 ctype=11)")
    ax.set_xlim(0, 0.48)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.2, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "01_sigma_Uy_comparison.png", dpi=170)
    plt.close(fig)

    # ---- Plot 2: Wing FEM Es & Ek vs Step ----
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.6, 6.2), sharex=True)
    for k in ("Formal_D", "WP2B", "WP3A", "WP3B"):
        if k not in bd_arrays:
            continue
        lbl, col, ls, lw = styles[k]
        arr = bd_arrays[k]
        m = arr[:, 0] <= 240000
        ax1.plot(arr[m, 0] / 1e3, arr[m, 5] * 1e6, label=lbl, color=col, ls=ls, lw=lw)
        ax2.plot(arr[m, 0] / 1e3, arr[m, 4] * 1e6, label=lbl, color=col, ls=ls, lw=lw)
    ax1.set_ylabel("FEM wings strain energy Es (uJ)")
    ax1.set_title("WP3-A / WP3-B vs WP2-B / Formal D: FEM Wings Es & Ek (0–240k)")
    ax1.grid(True, alpha=0.25)
    ax1.legend(fontsize=8.3)
    ax2.set_xlabel("Step (x1000)")
    ax2.set_ylabel("FEM kinetic energy Ek (uJ)")
    ax2.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "02_FEM_Es_Ek_comparison.png", dpi=170)
    plt.close(fig)

    # ---- Plot 3: Broken bond spatial distribution for WP3A & WP3B ----
    fig, axes = plt.subplots(2, 3, figsize=(11.5, 7.2), sharex=True, sharey=True)
    for r_idx, name in enumerate(("WP3A", "WP3B")):
        xin_mm = CASES[name]["xin"] * 1e3
        for c_idx, st in enumerate((120000, 140000, 200000)):
            ax = axes[r_idx, c_idx]
            d = bond_cache[name].get(st)
            if d is None:
                ax.set_title(f"{name} @ {st//1000}k (missing)")
                continue
            mid = d["mid"]
            brk = d["broken"] == 1
            ax.scatter(mid[:, 0] * 1e3, mid[:, 1] * 1e3, s=0.8, c="#d8d8d8", alpha=0.25, linewidths=0)
            if brk.any():
                ax.scatter(mid[brk, 0] * 1e3, mid[brk, 1] * 1e3, s=5, c="#c62828", alpha=0.75, linewidths=0)
            ax.axvline(-xin_mm, color="#1565c0", lw=0.9, ls="--", alpha=0.7)
            ax.axvline(xin_mm, color="#1565c0", lw=0.9, ls="--", alpha=0.7)
            ax.axvline(0, color="k", lw=0.4, alpha=0.4)
            st_info = report["bonds_vtk"][name][str(st)]
            ax.set_title(
                f"{name} @ {st//1000}k\nbrk={st_info['n_broken']} | L/R={st_info.get('left_x_lt0_pct',0):.1f}/{st_info.get('right_x_gt0_pct',0):.1f}%",
                fontsize=9,
            )
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlim(-26, 26)
            ax.set_ylim(-26, 26)
            if r_idx == 1:
                ax.set_xlabel("x (mm)")
            if c_idx == 0:
                ax.set_ylabel("y (mm)")
    fig.suptitle("WP3-A (sig_t +15%, E=2.15G) vs WP3-B (sig_t=2.55, E=4.0G): Broken DEM Bonds")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "03_WP3A_WP3B_broken_bonds_map.png", dpi=170)
    plt.close(fig)

    out_json = PREP / "12_WP3A_WP3B_V100对比验收.json"
    out_json.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print("WROTE", out_json)
    for k in ("Formal_D", "WP2B", "WP3A", "WP3B", "d50_fin_b255"):
        if k in report["bd_summary"]:
            s = report["bd_summary"][k]
            print(
                f"{k:14s}: peak={s['peak_sigma_MPa']:.4f} MPa ({s['peak_Fy_N']:.1f} N) @ step={s['peak_step']} (Uy={s['peak_Uy_mm']:.3f} mm) | "
                f"vsD={s['vs_Formal_D_pct']:+.2f}% | vsWP2B={s['vs_WP2B_pct']:+.2f}% | vsLS={s['vs_LSDYNA_0p949_pct']:+.2f}% | "
                f"slope={s['slope_20k_to_min80k_pk_N_per_mm']} | worst2k={s['pre_peak_worst_2k_drop_N']} | maxEs={s['pre_peak_max_Es_uJ']:.1f} | maxEk={s['pre_peak_max_Ek_uJ']:.1f}"
            )


if __name__ == "__main__":
    main()
