"""
Batch runner for Mode-I Dynamic Cracked Plate (Stage 2 + Stage 3)
Runs sequentially on the same machine / same 12 CPU cores so §5.4 wall-clock
efficiency benchmarking (W40 / W60 / W80 / FullDEM) is 100% fair and reproducible.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
import time
from pathlib import Path

BASE_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
BENCH_DIR = BASE_DIR / "ModeI_layered_plate"
SOLVER_DIR = BASE_DIR / "团队版-2026-11-16"
SOLVER_EXE = SOLVER_DIR / "FemDem.exe"

sys.path.insert(0, str(BENCH_DIR))
import build_mode1_plate as bmp


CASES = [
    # Stage 2: DEM strip width sensitivity + §5.4 efficiency benchmark (all v=2.0 m/s, 20000 steps = 800 us)
    {"stage": "stage2_width", "name": "M1_W40_v2p0_800us", "w_mm": 40.0, "v": 2.0, "steps": 20000, "dt": 4.0e-8, "vtk_freq": 400},
    {"stage": "stage2_width", "name": "M1_W80_v2p0_800us", "w_mm": 80.0, "v": 2.0, "steps": 20000, "dt": 4.0e-8, "vtk_freq": 400},
    # Stage 3: Impact velocity sweep on W60
    {"stage": "stage3_vel",   "name": "M1_W60_v2p5_720us",  "w_mm": 60.0, "v": 2.5, "steps": 18000, "dt": 4.0e-8, "vtk_freq": 400},
    {"stage": "stage3_vel",   "name": "M1_W60_v1p5_1120us", "w_mm": 60.0, "v": 1.5, "steps": 28000, "dt": 4.0e-8, "vtk_freq": 400},
    # Stage 2 FullDEM reference (run last since it takes longest: ~34k particles, 20000 steps = 800 us)
    {"stage": "stage2_width", "name": "M1_FullDEM_v2p0_800us", "w_mm": 220.0, "v": 2.0, "steps": 20000, "dt": 4.0e-8, "vtk_freq": 400},
]


def parse_solver_summary(stdout_text: str) -> dict:
    info = {}
    m = re.search(
        r"初始化完成:\s*FEM四面体\s*(\d+),\s*DEM填充区域四面体\s*(\d+),\s*显式颗粒\s*(\d+),\s*颗粒总数\s*(\d+),\s*颗粒粘结\s*(\d+),\s*FEM面粘结\s*(\d+)",
        stdout_text,
    )
    if m:
        info["fem_tets"] = int(m.group(1))
        info["dem_particles"] = int(m.group(3))
        info["dem_bonds"] = int(m.group(5))
        info["fem_face_bonds"] = int(m.group(6))
    m_cfl = re.search(r"内部CFL\s*([0-9.eE+-]+)\s*s", stdout_text)
    if m_cfl:
        info["cfl_s"] = float(m_cfl.group(1))
    return info


def run_one(cfg: dict) -> dict:
    inp = BENCH_DIR / cfg["stage"] / f"{cfg['name']}.inp"
    meta = bmp.generate_mode1_case(
        case_name=cfg["name"],
        out_inp=inp,
        w_dem_mm=cfg["w_mm"],
        v_imp_m_s=cfg["v"],
        n_steps=cfg["steps"],
        dt_s=cfg["dt"],
        vtk_freq=cfg["vtk_freq"],
        mon_freq=20,
    )
    print(f"\n=== [{cfg['stage']}] START {cfg['name']} (W={meta['w_dem_actual_mm']} mm, N_dem={meta['n_dem_particles']}, N_fem={meta['n_fem_elems']}, steps={cfg['steps']}) ===", flush=True)
    t0 = time.perf_counter()
    proc = subprocess.run([str(SOLVER_EXE), str(inp)], cwd=str(SOLVER_DIR), capture_output=True)
    wall_s = time.perf_counter() - t0
    out_text = proc.stdout.decode("utf-8", errors="replace")
    (inp.parent / f"{cfg['name']}_stdout.log").write_text(out_text, encoding="utf-8")
    summary = parse_solver_summary(out_text)
    rec = {
        **meta,
        "stage": cfg["stage"],
        "exit_code": proc.returncode,
        "wall_time_s": round(wall_s, 3),
        "ms_per_step": round(wall_s * 1000.0 / cfg["steps"], 4),
        **summary,
    }
    print(
        f"=== DONE {cfg['name']}: exit={proc.returncode}, wall={wall_s:.2f} s ({rec['ms_per_step']:.3f} ms/step), "
        f"bonds={summary.get('dem_bonds')}, face_bonds={summary.get('fem_face_bonds')} ===",
        flush=True,
    )
    return rec


def main() -> None:
    only = set(sys.argv[1:]) if len(sys.argv) > 1 else None
    log_path = BENCH_DIR / "mode1_batch_timing.json"
    existing = {}
    if log_path.exists():
        for r in json.loads(log_path.read_text(encoding="utf-8")):
            existing[r["case"]] = r

    # Seed Stage 1 W60 baseline if not yet recorded
    if "M1_W60_v2p0_800us" not in existing:
        existing["M1_W60_v2p0_800us"] = {
            "case": "M1_W60_v2p0_800us",
            "stage": "stage1_full",
            "w_dem_target_mm": 60.0,
            "w_dem_actual_mm": 58.4148,
            "is_full_dem": False,
            "v_imp_m_s": 2.0,
            "n_steps": 20000,
            "dt_s": 4e-08,
            "total_time_us": 800.0,
            "n_fem_nodes": 1719,
            "n_fem_elems": 4920,
            "n_dem_particles": 9047,
            "dem_bonds": 45474,
            "fem_face_bonds": 564,
            "exit_code": 0,
            "wall_time_s": 256.95,
            "ms_per_step": round(256.95 * 1000.0 / 20000, 4),
        }

    for cfg in CASES:
        if only and cfg["name"] not in only:
            continue
        rec = run_one(cfg)
        existing[rec["case"]] = rec
        log_path.write_text(json.dumps(list(existing.values()), indent=2, ensure_ascii=False), encoding="utf-8")

    print("\nALL REQUESTED CASES FINISHED.", flush=True)


if __name__ == "__main__":
    main()
