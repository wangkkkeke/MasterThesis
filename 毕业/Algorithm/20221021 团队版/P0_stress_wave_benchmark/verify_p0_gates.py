# -*- coding: utf-8 -*-
"""
Forensic Output Verifier for P0 T2 Controlled Gates:
  - Mode 'gate200'   : Inspects 200-step initialization probe outputs (z-damp.dat, z-time-step.dat,
                       zConsolePrint, zMonitor-Node-load.csv, M-*.vtk, dem-particles-*.vtk, dem-bonds-*.vtk)
  - Mode 'gate10005' : Inspects independent 10,005-step full-pulse & shutoff check outputs at 1-step
                       resolution (exact shutoff step, exact plateau displacement, post-shutoff zero velocity,
                       broken == 0, Damage == 0)
"""
from __future__ import annotations

import csv
import json
import math
import re
import struct
import sys
from pathlib import Path

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")


def read_monitor_csv(csv_path: Path) -> list[dict]:
    rows = []
    with csv_path.open("r", encoding="utf-8", errors="ignore") as f:
        reader = csv.reader(f)
        header = [h.strip() for h in next(reader)]
        col = {h: idx for idx, h in enumerate(header)}
        idx_nhc = 0
        idx_ncm = 1
        idx_t = next(i for i, h in enumerate(header) if h.startswith("t_mech"))
        idx_ux = next(i for i, h in enumerate(header) if h.startswith("Ux"))
        idx_uy = next(i for i, h in enumerate(header) if h.startswith("Uy"))
        idx_uz = next(i for i, h in enumerate(header) if h.startswith("Uz"))
        idx_vx = next(i for i, h in enumerate(header) if h.startswith("Vx"))
        idx_vy = next(i for i, h in enumerate(header) if h.startswith("Vy"))
        idx_vz = next(i for i, h in enumerate(header) if h.startswith("Vz"))
        idx_fy = next(i for i, h in enumerate(header) if h.startswith("Fy"))
        idx_wy = next(i for i, h in enumerate(header) if h.startswith("Wy"))
        for r in reader:
            if len(r) <= idx_wy:
                continue
            rows.append(
                {
                    "nhcstep": int(float(r[idx_nhc])),
                    "ncmstep": int(float(r[idx_ncm])),
                    "t": float(r[idx_t]),
                    "ux": float(r[idx_ux]),
                    "uy": float(r[idx_uy]),
                    "uz": float(r[idx_uz]),
                    "vx": float(r[idx_vx]),
                    "vy": float(r[idx_vy]),
                    "vz": float(r[idx_vz]),
                    "fy": float(r[idx_fy]),
                    "wy": float(r[idx_wy]),
                }
            )
    return rows


def check_mvtk_max_damage(mvtk_path: Path) -> dict:
    raw = mvtk_path.read_bytes()
    mp = re.search(rb"POINTS\s+(\d+)\s+float\r?\n", raw)
    mv = re.search(rb"VECTORS\s+V\s+float\r?\n", raw)
    md = re.search(rb"SCALARS\s+Damage\s+float(?:\s+\d+)?\r?\nLOOKUP_TABLE\s+\S+\r?\n", raw)
    mc = re.search(rb"CELL_DATA\s+(\d+)\r?\n", raw)
    n_pts = int(mp.group(1))
    n_cells = int(mc.group(1))
    vels = struct.unpack(">" + "f" * (3 * n_pts), raw[mv.end() : mv.end() + 12 * n_pts])
    vmax = max(math.sqrt(vels[3 * i] ** 2 + vels[3 * i + 1] ** 2 + vels[3 * i + 2] ** 2) for i in range(n_pts))
    dmg_max = 0.0
    if md:
        dmgs = struct.unpack(">" + "f" * n_cells, raw[md.end() : md.end() + 4 * n_cells])
        dmg_max = float(max(dmgs))
    return {"n_pts": n_pts, "n_cells": n_cells, "vmax_m_s": float(vmax), "damage_max": dmg_max}


def check_dem_vtks(out_dir: Path, step_num: int) -> dict:
    pvtk = next(out_dir.glob(f"*-dem-particles-{step_num}.vtk"), None)
    bvtk = next(out_dir.glob(f"*-dem-bonds-{step_num}.vtk"), None)
    if not pvtk or not bvtk:
        return {"present": False}
    ptxt = pvtk.read_text(encoding="utf-8", errors="ignore")
    m_n = re.search(r"POINTS\s+(\d+)\s+\S+", ptxt)
    n_p = int(m_n.group(1))
    m_mass = re.search(r"SCALARS\s+mass\s+\S+(?:\s+\d+)?\nLOOKUP_TABLE\s+\S+\n(.*?)(?=\n(?:SCALARS|VECTORS|CELL_DATA)|\Z)", ptxt, re.S)
    masses = [float(x) for x in m_mass.group(1).split()[:n_p]]
    m_vel = re.search(r"VECTORS\s+velocity\s+\S+\n(.*?)(?=\n(?:SCALARS|VECTORS|CELL_DATA)|\Z)", ptxt, re.S)
    vf = [float(x) for x in m_vel.group(1).split()[: 3 * n_p]]
    vmax_p = max(math.sqrt(vf[3 * i] ** 2 + vf[3 * i + 1] ** 2 + vf[3 * i + 2] ** 2) for i in range(n_p))
    ps_tot = -sum(masses[i] * vf[3 * i + 1] for i in range(n_p))

    btxt = bvtk.read_text(encoding="utf-8", errors="ignore")
    m_l = re.search(r"LINES\s+(\d+)\s+\d+", btxt)
    n_b = int(m_l.group(1))
    m_brk = re.search(r"SCALARS\s+broken\s+\S+(?:\s+\d+)?\nLOOKUP_TABLE\s+\S+\n(.*?)(?=\n(?:SCALARS|VECTORS|POINT_DATA)|\Z)", btxt, re.S)
    brks = [int(float(x)) for x in m_brk.group(1).split()[:n_b]]
    return {
        "present": True,
        "n_particles": n_p,
        "mass_single_kg": masses[0],
        "mass_total_kg": sum(masses),
        "vmax_particle_m_s": vmax_p,
        "Ps_total_N_s": ps_tot,
        "n_pp_bonds": n_b,
        "broken_bonds": sum(brks),
    }


def audit_gate_run(run_json_path: Path, is_pulse_10005: bool) -> dict:
    meta = json.loads(run_json_path.read_text(encoding="utf-8"))
    out_dir = Path(meta["out_dir"])

    damp_txt = (out_dir / "z-damp.dat").read_text(encoding="utf-8", errors="ignore").strip()
    ts_txt = (out_dir / "z-time-step.dat").read_text(encoding="utf-8", errors="ignore").strip()
    cfiles = list(out_dir.glob("zConsolePrint-*.dat"))
    con_txt = cfiles[0].read_bytes().decode("utf-8-sig", errors="replace") if cfiles else ""

    load_rows = read_monitor_csv(out_dir / "zMonitor-Node-load.csv")
    mvtk_files = sorted(out_dir.glob("*-M-*.vtk"), key=lambda p: int(re.findall(r"(\d+)\.vtk$", p.name)[0]))
    last_step_vtk = int(re.findall(r"(\d+)\.vtk$", mvtk_files[-1].name)[0])
    mvtk_end = check_mvtk_max_damage(mvtk_files[-1])
    dem_end = check_dem_vtks(out_dir, last_step_vtk)
    dem_step1 = check_dem_vtks(out_dir, 1)

    res = {
        "inp": meta["inp"],
        "exit_code": meta["exit_code"],
        "elapsed_s": meta["elapsed_s"],
        "parsed_dem_console": meta["parsed_dem_console"],
        "z_damp_dat": damp_txt,
        "z_time_step_dat": ts_txt,
        "console_done": ("all-完成!" in con_txt) or ("计算-完成!" in con_txt),
        "load_row_count": len(load_rows),
        "load_first_row": load_rows[0] if load_rows else None,
        "load_last_row": load_rows[-1] if load_rows else None,
        "mvtk_last_step": last_step_vtk,
        "mvtk_end": mvtk_end,
        "dem_step1": dem_step1,
        "dem_end": dem_end,
    }

    if is_pulse_10005 and load_rows:
        # Inspect exact transition around steps 9995..10005
        tail_window = [r for r in load_rows if 9995 <= r["nhcstep"] <= 10005]
        active_rows = [r for r in load_rows if abs(r["vy"] - (-0.01)) < 1e-6]
        zero_rows = [r for r in load_rows if abs(r["vy"]) < 1e-12]
        uy_plat = [r["uy"] for r in zero_rows]
        res["pulse_10005_detail"] = {
            "active_vy_step_count": len(active_rows),
            "first_active_nhcstep": active_rows[0]["nhcstep"] if active_rows else None,
            "last_active_nhcstep": active_rows[-1]["nhcstep"] if active_rows else None,
            "last_active_t_us": active_rows[-1]["t"] * 1e6 if active_rows else None,
            "first_zero_nhcstep": zero_rows[0]["nhcstep"] if zero_rows else None,
            "first_zero_t_us": zero_rows[0]["t"] * 1e6 if zero_rows else None,
            "zero_step_count_after_shutoff": len(zero_rows),
            "uy_plateau_m": uy_plat[-1] if uy_plat else None,
            "us_plateau_m": -uy_plat[-1] if uy_plat else None,
            "uy_plateau_spread_m": (max(uy_plat) - min(uy_plat)) if uy_plat else None,
            "max_transverse_vx_m_s": max(abs(r["vx"]) for r in load_rows),
            "max_transverse_vz_m_s": max(abs(r["vz"]) for r in load_rows),
            "peak_load_Fs_N": max(-r["fy"] for r in load_rows),
            "post_shutoff_Fs_N": -zero_rows[-1]["fy"] if zero_rows else None,
            "end_Wy_J": load_rows[-1]["wy"],
            "transition_rows_9995_10005": tail_window,
        }
    return res


def main() -> None:
    mode = sys.argv[1]
    is_10005 = mode == "gate10005"
    gdir = BENCH_DIR / ("gate_10005" if is_10005 else "gate_200")
    out_summary = {}
    for jpath in sorted(gdir.glob("run_*.json")):
        out_summary[jpath.stem] = audit_gate_run(jpath, is_10005)
    out_file = gdir / f"verified_{mode}_summary.json"
    out_file.write_text(json.dumps(out_summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Saved {out_file}")
    for k, v in out_summary.items():
        print(
            f"  {k}: exit={v['exit_code']}, done={v['console_done']}, rows={v['load_row_count']}, "
            f"first_vy={v['load_first_row']['vy'] if v['load_first_row'] else None}, "
            f"last_vy={v['load_last_row']['vy'] if v['load_last_row'] else None}, "
            f"last_uy={v['load_last_row']['uy'] if v['load_last_row'] else None}"
        )


if __name__ == "__main__":
    main()
