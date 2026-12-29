# -*- coding: utf-8 -*-
"""
Forensic Gate Verifier for Cornejo G2 Stage 3d Zero-Gap Elastic Equilibrium Probes.
Verifies:
  1. Console Build identity (8.7.97 / 2026-11-16), completion status, contact search count
  2. Time step (continuum dt & DEM dtdem) and z-contact.dat
  3. Step-1 zero initial shock, contact engagement step/Uy, F_head vs (F_L + F_R) equilibrium & L/R symmetry
  4. Exact discrete DEM kinetic energy + continuum Ek vs external work W_ext
  5. Lateral x = +-0.030 m FEM-DEM displacement continuity (M-*.vtk binary U vs dem-particles-*.vtk)
"""
from __future__ import annotations

import csv
import math
import re
import struct
import sys
from pathlib import Path


def parse_console(out_dir: Path) -> dict:
    cfiles = list(out_dir.glob("zConsolePrint-*.dat"))
    if not cfiles:
        return {"exists": False}
    txt = cfiles[0].read_bytes().decode("utf-8-sig", errors="replace")
    ver = re.findall(r"(8\.\d+\.\d+|Build:\s*\S+)", txt)
    steps = re.findall(r"step:\s*(\d+)\s+(\d{4}/\d{2}/\d{2}\s+\d{2}:\d{2}:\d{2})", txt)
    cs = re.findall(r"接触搜索频率:\s*([0-9.eE+-]+)\s*次/秒[,\s]+本段(?:次数)?:\s*(\d+)", txt)
    nz = [(i, float(f), int(c)) for i, (f, c) in enumerate(cs) if int(c) > 0 or float(f) > 0]
    return {
        "exists": True,
        "banner": ver[:2],
        "step_blocks": len(steps),
        "first_step": steps[0] if steps else None,
        "last_step": steps[-1] if steps else None,
        "cs_total_blocks": len(cs),
        "cs_nz_blocks": len(nz),
        "cs_sum_count": sum(c for _, _, c in nz),
        "cs_max_freq": max((f for _, f, _ in nz), default=0.0),
        "all_done": ("all-完成!" in txt) or ("计算-完成!" in txt),
    }


def parse_monitor(csv_path: Path) -> list[dict]:
    if not csv_path.exists():
        return []
    with csv_path.open("r", encoding="utf-8", errors="ignore") as f:
        reader = csv.reader(f)
        header = [h.strip() for h in next(reader)]
        idx_step = 0
        idx_t = next(i for i, h in enumerate(header) if h.startswith("t_mech"))
        idx_uy = next(i for i, h in enumerate(header) if h.startswith("Uy"))
        idx_vy = next(i for i, h in enumerate(header) if h.startswith("Vy"))
        idx_fx = next(i for i, h in enumerate(header) if h.startswith("Fx"))
        idx_fy = next(i for i, h in enumerate(header) if h.startswith("Fy"))
        idx_fz = next(i for i, h in enumerate(header) if h.startswith("Fz"))
        rows = []
        for r in reader:
            if len(r) <= idx_fy:
                continue
            rows.append(
                {
                    "step": int(float(r[idx_step])),
                    "t": float(r[idx_t]),
                    "uy": float(r[idx_uy]),
                    "vy": float(r[idx_vy]),
                    "fx": float(r[idx_fx]),
                    "fy": float(r[idx_fy]),
                    "fz": float(r[idx_fz]),
                }
            )
        return rows


def parse_particles_vtk(vtk_path: Path, vtk1_pts: list[tuple[float, float, float]] | None, rho: float, y_head_0: float, vy_head: float, t: float) -> dict:
    txt = vtk_path.read_text(encoding="utf-8", errors="ignore")
    m_pts = re.search(r"POINTS\s+(\d+)\s+\S+\n(.*?)(?=\n(?:VERTICES|CELLS|POINT_DATA|CELL_DATA)|\Z)", txt, re.S)
    n_pts = int(m_pts.group(1))
    coords = [float(x) for x in m_pts.group(2).split()]
    pts = [(coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]) for i in range(n_pts)]

    m_rad = re.search(r"SCALARS\s+radius\s+\S+(?:\s+\d+)?\nLOOKUP_TABLE\s+\S+\n(.*?)(?=\n(?:SCALARS|VECTORS|CELL_DATA)|\Z)", txt, re.S)
    rads = [float(x) for x in m_rad.group(1).split()[:n_pts]] if m_rad else [0.001] * n_pts

    m_vel = re.search(r"VECTORS\s+velocity\s+\S+\n(.*?)(?=\n(?:SCALARS|VECTORS|CELL_DATA)|\Z)", txt, re.S | re.I)
    vels = [(0.0, 0.0, 0.0)] * n_pts
    if m_vel:
        vf = [float(x) for x in m_vel.group(1).split()[: 3 * n_pts]]
        vels = [(vf[3 * i], vf[3 * i + 1], vf[3 * i + 2]) for i in range(n_pts)]

    ek_dem = 0.0
    vmax = 0.0
    y_head = y_head_0 + vy_head * t
    pen_max = -1.0
    n_ov = 0
    for (x, y, z), r, (vx, vy, vz) in zip(pts, rads, vels):
        v2 = vx * vx + vy * vy + vz * vz
        vmax = max(vmax, math.sqrt(v2))
        mass = rho * (4.0 / 3.0) * math.pi * (r ** 3)
        ek_dem += 0.5 * mass * v2
        if abs(x) <= 0.003 and abs(z) <= 0.005:
            pen = (y + r) - y_head
            pen_max = max(pen_max, pen)
            if pen > 0.0:
                n_ov += 1

    iface_dy = []
    if vtk1_pts and len(vtk1_pts) == n_pts:
        for i in range(n_pts):
            if abs(abs(vtk1_pts[i][0]) + rads[i] - 0.030) < 5e-5:
                iface_dy.append(pts[i][1] - vtk1_pts[i][1])

    return {
        "n_pts": n_pts,
        "pts": pts,
        "ek_dem": ek_dem,
        "vmax": vmax,
        "y_head": y_head,
        "pen_max": pen_max,
        "n_ov": n_ov,
        "iface_dy_mean": sum(iface_dy) / len(iface_dy) if iface_dy else None,
        "iface_dy_minmax": (min(iface_dy), max(iface_dy)) if iface_dy else None,
    }


def parse_fem_iface_uy(mvtk_path: Path) -> dict:
    if not mvtk_path.exists():
        return {}
    raw = mvtk_path.read_bytes()
    mp = re.search(rb"POINTS\s+(\d+)\s+float\r?\n", raw)
    mu = re.search(rb"VECTORS\s+U\s+float\r?\n", raw)
    if not mp or not mu:
        return {}
    nm = int(mp.group(1))
    mc = struct.unpack(">" + "f" * (3 * nm), raw[mp.end() : mp.end() + 12 * nm])
    u = struct.unpack(">" + "f" * (3 * nm), raw[mu.end() : mu.end() + 12 * nm])
    iface_uy = [u[3 * i + 1] for i in range(nm) if abs(abs(mc[3 * i]) - 0.030) < 1e-4 and mc[3 * i + 1] <= 0.0601]
    if not iface_uy:
        return {}
    return {"count": len(iface_uy), "mean": sum(iface_uy) / len(iface_uy), "minmax": (min(iface_uy), max(iface_uy))}


def parse_bonds_vtk(vtk_path: Path) -> dict:
    txt = vtk_path.read_text(encoding="utf-8", errors="ignore")
    m_lines = re.search(r"LINES\s+(\d+)\s+\d+", txt)
    n_bonds = int(m_lines.group(1)) if m_lines else 0
    m_brk = re.search(r"SCALARS\s+(?:broken|state|is_broken|damage)\s+\S+(?:\s+\d+)?\nLOOKUP_TABLE\s+\S+\n(.*?)(?=\n(?:SCALARS|VECTORS|POINT_DATA)|\Z)", txt, re.S | re.I)
    broken = 0
    if m_brk:
        vals = [float(x) for x in m_brk.group(1).split()[:n_bonds]]
        broken = sum(1 for v in vals if v > 0.5)
    return {"n_bonds": n_bonds, "broken": broken}


def main() -> None:
    out_dir = Path(sys.argv[1])
    rho = float(sys.argv[2]) if len(sys.argv) > 2 else 2400.0
    y_head_0 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.059924651

    print(f"=== STAGE 3D GATE VERIFICATION: {out_dir.name} ===")
    con = parse_console(out_dir)
    print("Console:", con)

    ts_file = out_dir / "z-time-step.dat"
    if ts_file.exists():
        print("z-time-step.dat:", ts_file.read_text(encoding="utf-8", errors="ignore").strip().splitlines()[:2])
    print("z-contact.dat exists:", (out_dir / "z-contact.dat").exists())

    lh = parse_monitor(out_dir / "zMonitor-Node-load_head.csv")
    sL = parse_monitor(out_dir / "zMonitor-Node-support_L.csv")
    sR = parse_monitor(out_dir / "zMonitor-Node-support_R.csv")

    w_ext = 0.0
    if lh:
        nz_lh = [r for r in lh if abs(r["fy"]) > 1.0]
        for i in range(1, len(lh)):
            du = abs(lh[i]["uy"] - lh[i - 1]["uy"])
            f_avg = 0.5 * (abs(lh[i]["fy"]) + abs(lh[i - 1]["fy"]))
            w_ext += f_avg * du
        print(f"load_head rows={len(lh)}, step1_Fy={lh[0]['fy']:.6e} N, first_|Fy|>1N={nz_lh[0] if nz_lh else None}")
        print(f"load_head end: step={lh[-1]['step']}, t={lh[-1]['t']:.6e}s, Uy={lh[-1]['uy']*1e3:.4f}mm, Fy={lh[-1]['fy']:.3f}N, peak_|Fy|={max(abs(r['fy']) for r in lh):.3f}N, W_ext={w_ext:.6e}J")

    if sL and sR and lh:
        nz_sL = [r for r in sL if abs(r["fy"]) > 1.0]
        nz_sR = [r for r in sR if abs(r["fy"]) > 1.0]
        f_h = abs(lh[-1]["fy"])
        f_l = sL[-1]["fy"]
        f_r = sR[-1]["fy"]
        f_lr = abs(f_l) + abs(f_r)
        eta_eq = abs(f_h - f_lr) / f_h if f_h > 1e-9 else float("nan")
        eta_sym = abs(abs(f_l) - abs(f_r)) / f_lr if f_lr > 1e-9 else float("nan")
        print(f"support_L first_|Fy|>1N={nz_sL[0]['step'] if nz_sL else None}, end_Fy={f_l:.3f}N, peak_|Fy|={max(abs(r['fy']) for r in sL):.3f}N")
        print(f"support_R first_|Fy|>1N={nz_sR[0]['step'] if nz_sR else None}, end_Fy={f_r:.3f}N, peak_|Fy|={max(abs(r['fy']) for r in sR):.3f}N")
        print(f"End Equilibrium: |F_head|={f_h:.3f}N vs (|F_L|+|F_R|)={f_lr:.3f}N -> eta_eq={eta_eq*100:.2f}%, eta_sym={eta_sym*100:.2f}%")
        k0 = max(0, int(0.85 * len(lh)))
        fh_win = sum(abs(r["fy"]) for r in lh[k0:]) / (len(lh) - k0)
        fl_win = sum(abs(r["fy"]) for r in sL[k0:]) / (len(sL) - k0)
        fr_win = sum(abs(r["fy"]) for r in sR[k0:]) / (len(sR) - k0)
        flr_win = fl_win + fr_win
        eta_eq_win = abs(fh_win - flr_win) / fh_win if fh_win > 1e-9 else float("nan")
        eta_sym_win = abs(fl_win - fr_win) / flr_win if flr_win > 1e-9 else float("nan")
        print(f"Last-15% Window Mean: |F_head|={fh_win:.3f}N, |F_L|={fl_win:.3f}N, |F_R|={fr_win:.3f}N, sum={flr_win:.3f}N -> eta_eq_win={eta_eq_win*100:.2f}%, eta_sym_win={eta_sym_win*100:.2f}%")

    zm = out_dir / "zmhis.csv"
    ek_fem_end = 0.0
    if zm.exists():
        with zm.open("r", encoding="utf-8", errors="ignore") as f:
            zr = list(csv.reader(f))
            zh = [h.strip() for h in zr[0]]
            last_z = [float(x) for x in zr[-1] if x.strip()]
            zmap = dict(zip(zh, last_z))
            ek_fem_end = zmap.get("Ek(J)", zmap.get("Ek", 0.0))
            print("zmhis end:", {k: zmap[k] for k in zmap if any(tag in k for tag in ("step", "Ek", "Es", "Ecn", "Edamp", "damage"))})

    pvtk = sorted(out_dir.glob("*-dem-particles-*.vtk"), key=lambda p: int(re.findall(r"(\d+)\.vtk$", p.name)[0]))
    bvtk = sorted(out_dir.glob("*-dem-bonds-*.vtk"), key=lambda p: int(re.findall(r"(\d+)\.vtk$", p.name)[0]))
    mvtk = sorted(out_dir.glob("*-M-*.vtk"), key=lambda p: int(re.findall(r"(\d+)\.vtk$", p.name)[0]))
    if pvtk and lh:
        dt_est = lh[-1]["t"] / lh[-1]["step"] if lh[-1]["step"] > 0 else 0.0
        vy_h = lh[-1]["vy"]
        first_info = parse_particles_vtk(pvtk[0], None, rho=rho, y_head_0=y_head_0, vy_head=vy_h, t=dt_est)
        pts1 = first_info["pts"]
        sample_list = [pvtk[0]] + ([pvtk[len(pvtk) // 2]] if len(pvtk) > 2 else []) + ([pvtk[-1]] if len(pvtk) > 1 else [])
        for p in sample_list:
            st = int(re.findall(r"(\d+)\.vtk$", p.name)[0])
            info = parse_particles_vtk(p, pts1, rho=rho, y_head_0=y_head_0, vy_head=vy_h, t=st * dt_est)
            bmatch = next((b for b in bvtk if b.name.endswith(f"-{st}.vtk")), None)
            binfo = parse_bonds_vtk(bmatch) if bmatch else {}
            mmatch = next((m for m in mvtk if m.name.endswith(f"-{st}.vtk")), None)
            minfo = parse_fem_iface_uy(mmatch) if mmatch else {}
            ratio = (info["ek_dem"] + ek_fem_end) / w_ext * 100.0 if w_ext > 1e-12 and p == pvtk[-1] else float("nan")
            print(
                f"VTK step {st:>7d}: n_ov={info['n_ov']:2d}, pen_max={info['pen_max']*1e3:+.4f}mm, vmax={info['vmax']:.5f}m/s, "
                f"Ek_DEM={info['ek_dem']:.4e}J, broken={binfo.get('broken')}/{binfo.get('n_bonds')}, Ek_tot/W_ext={ratio:.2f}%"
            )
            if info["iface_dy_mean"] is not None and minfo:
                print(
                    f"   Interface x=+-30mm Continuity: DEM_dy_mean={info['iface_dy_mean']*1e6:.2f}um {tuple(round(v*1e6,2) for v in info['iface_dy_minmax'])} vs "
                    f"FEM_Uy_mean={minfo['mean']*1e6:.2f}um {tuple(round(v*1e6,2) for v in minfo['minmax'])}"
                )


if __name__ == "__main__":
    main()
