# -*- coding: utf-8 -*-
"""
High-Precision 50-Step VTK -> NPZ Waveform Extractor, Completeness Verifier & 150-Step VTK Archiver
for P0 Task T3 (Models A, B-raw, B-match).

Strictly enforces:
  1. Slices physical FEM nodes [:n_phys_nodes] and elements [:n_phys_elems] to exclude the +64/+53 watermark logo.
  2. Unified coordinate convention: s = -y, vs = -vy, us = -uy, Ps = -sum(mp * vyp), sigma_ss = +sigma_yy (tensile-positive).
  3. Extracts ALL 921 50-step frames (step = 1, 50, 100, ..., 46000; dt_vtk = 0.150 us) into lossless compressed NPZ,
     verifies NPZ integrity & zero NaN, then retains every 150-step full-field VTK frame (plus step 1 & 46000).
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

DT = 3.0e-9
B_WIDTH = 0.012
A_AREA = B_WIDTH * B_WIDTH
N_CELLS_HALF = 82
C_HCP = 0.200 / N_CELLS_HALF
DY_LAYER = 0.5 * C_HCP
R_SPHERE = C_HCP / (2.0 * math.sqrt(8.0 / 3.0))


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        while True:
            b = f.read(1024 * 1024)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def load_monitor_csv(p: Path) -> dict[str, np.ndarray]:
    with p.open("r", encoding="utf-8", errors="ignore") as f:
        rows = list(csv.reader(f))
    hdr = [h.strip() for h in rows[0]]
    data = np.array([[float(x) for x in r[:23]] for r in rows[1:] if len(r) >= 23], dtype=np.float64)
    return {
        "nhcstep": data[:, 0],
        "t_s": data[:, 2],
        "ux": data[:, 3],
        "uy": data[:, 4],
        "uz": data[:, 5],
        "vx": data[:, 7],
        "vy": data[:, 8],
        "vz": data[:, 9],
        "fx": data[:, 15],
        "fy": data[:, 16],
        "fz": data[:, 17],
    }


def parse_mvtk_fast(mvtk_path: Path, n_phys_nodes: int, n_phys_elems: int, offsets_cache: dict) -> dict[str, np.ndarray]:
    raw = mvtk_path.read_bytes()
    # Find exact binary offsets cleanly via regex on each file (fast: ~2 ms per 8.9 MB file)
    mp = re.search(rb"POINTS\s+(\d+)\s+float\r?\n", raw)
    n_tot_pts = int(mp.group(1))
    mu = re.search(rb"VECTORS\s+U\s+float\r?\n", raw)
    mv = re.search(rb"VECTORS\s+V\s+float\r?\n", raw)
    mek = re.search(rb"SCALARS\s+Ek\s+float(?:\s+\d+)?\r?\nLOOKUP_TABLE\s+\S+\r?\n", raw)
    mc = re.search(rb"CELL_DATA\s+(\d+)\r?\n", raw)
    n_tot_cells = int(mc.group(1))
    msig = re.search(rb"TENSORS\s+sigma\s+float\r?\n", raw)
    mes = re.search(rb"SCALARS\s+Es\s+float(?:\s+\d+)?\r?\nLOOKUP_TABLE\s+\S+\r?\n", raw)
    mdmg = re.search(rb"SCALARS\s+Damage\s+float(?:\s+\d+)?\r?\nLOOKUP_TABLE\s+\S+\r?\n", raw)

    u = np.frombuffer(raw, dtype=">f4", count=3 * n_tot_pts, offset=mu.end()).reshape(n_tot_pts, 3)[:n_phys_nodes]
    v = np.frombuffer(raw, dtype=">f4", count=3 * n_tot_pts, offset=mv.end()).reshape(n_tot_pts, 3)[:n_phys_nodes]
    ek = np.frombuffer(raw, dtype=">f4", count=n_tot_pts, offset=mek.end())[:n_phys_nodes]
    sig = np.frombuffer(raw, dtype=">f4", count=9 * n_tot_cells, offset=msig.end()).reshape(n_tot_cells, 9)[:n_phys_elems]
    es = np.frombuffer(raw, dtype=">f4", count=n_tot_cells, offset=mes.end())[:n_phys_elems]
    dmg = np.frombuffer(raw, dtype=">f4", count=n_tot_cells, offset=mdmg.end())[:n_phys_elems]

    if "pts0" not in offsets_cache:
        pts0 = np.frombuffer(raw, dtype=">f4", count=3 * n_tot_pts, offset=mp.end()).reshape(n_tot_pts, 3)[:n_phys_nodes].astype(np.float64)
        # Reconstruct undeformed coordinates y0 = pts - u
        pts_ref = pts0 - u.astype(np.float64)
        mcells = re.search(rb"CELLS\s+\d+\s+(\d+)\r?\n", raw)
        n_ints = int(mcells.group(1))
        c_raw = np.frombuffer(raw, dtype=">i4", count=5 * n_phys_elems, offset=mcells.end()).reshape(n_phys_elems, 5)
        conn = c_raw[:, 1:5]
        elem_cent = pts_ref[conn].mean(axis=1)
        offsets_cache["pts_ref"] = pts_ref
        offsets_cache["elem_cent"] = elem_cent

    return {
        "u": u,
        "v": v,
        "ek": ek,
        "sig": sig,
        "es": es,
        "dmg": dmg,
    }


def parse_dem_particles_fast(pvtk_path: Path, n_particles: int, cache: dict) -> dict[str, np.ndarray]:
    txt = pvtk_path.read_text(encoding="utf-8")
    idx_pd = txt.index("POINT_DATA")
    if "pts0" not in cache:
        idx_pts = txt.index("POINTS")
        nl1 = txt.index("\n", idx_pts) + 1
        pts0 = np.fromstring(txt[nl1:idx_pd], sep=" ", count=3 * n_particles).reshape(n_particles, 3)
        idx_m = txt.index("SCALARS mass", idx_pd)
        nl_m = txt.index("\n", txt.index("LOOKUP_TABLE", idx_m)) + 1
        masses = np.fromstring(txt[nl_m:], sep=" ", count=n_particles)
        idx_r = txt.index("SCALARS radius", idx_pd)
        nl_r = txt.index("\n", txt.index("LOOKUP_TABLE", idx_r)) + 1
        rads = np.fromstring(txt[nl_r:], sep=" ", count=n_particles)
        cache["masses"] = masses
        cache["rads"] = rads
        # Recover exact reference coordinates y_ref = pts0 - disp0
        idx_d0 = txt.index("VECTORS displacement", idx_pd)
        nl_d0 = txt.index("\n", idx_d0) + 1
        disp0 = np.fromstring(txt[nl_d0:], sep=" ", count=3 * n_particles).reshape(n_particles, 3)
        cache["pts_ref"] = pts0 - disp0

    idx_v = txt.index("VECTORS velocity", idx_pd)
    nl_v = txt.index("\n", idx_v) + 1
    vel = np.fromstring(txt[nl_v:], sep=" ", count=3 * n_particles).reshape(n_particles, 3)

    idx_d = txt.index("VECTORS displacement", idx_v)
    nl_d = txt.index("\n", idx_d) + 1
    disp = np.fromstring(txt[nl_d:], sep=" ", count=3 * n_particles).reshape(n_particles, 3)
    return {"vel": vel, "disp": disp}


def parse_dem_bonds_fast(bvtk_path: Path, n_bonds: int, kn_val: float) -> tuple[int, float]:
    txt = bvtk_path.read_text(encoding="utf-8")
    idx_cd = txt.index("CELL_DATA")
    idx_b = txt.index("SCALARS broken", idx_cd)
    nl_b = txt.index("\n", txt.index("LOOKUP_TABLE", idx_b)) + 1
    brk = np.fromstring(txt[nl_b:], sep=" ", dtype=np.int32, count=n_bonds)
    idx_fn = txt.index("SCALARS normal_force", idx_b)
    nl_fn = txt.index("\n", txt.index("LOOKUP_TABLE", idx_fn)) + 1
    fn = np.fromstring(txt[nl_fn:], sep=" ", count=n_bonds)
    es_pp_n = float(0.5 * np.sum(fn * fn) / kn_val)
    return int(np.sum(brk > 0)), es_pp_n


def process_case(
    case_label: str,
    out_dir: Path,
    npz_out: Path,
    n_phys_nodes: int,
    n_phys_elems: int,
    fem_station_s: dict[str, float],
    has_dem: bool,
    n_particles: int = 0,
    n_bonds: int = 0,
    kn_val: float = 1.0,
    prune_to_150: bool = True,
) -> dict:
    assert out_dir.exists(), f"Missing out_dir: {out_dir}"

    # 1. Verify console completion, z-damp.dat, z-time-step.dat
    cfiles = list(out_dir.glob("zConsolePrint-*.dat"))
    assert cfiles, "Missing zConsolePrint!"
    con_txt = cfiles[0].read_bytes().decode("utf-8-sig", errors="replace")
    assert ("all-完成!" in con_txt) or ("计算-完成!" in con_txt), "Solver did not finish cleanly!"

    damp_txt = (out_dir / "z-damp.dat").read_text(encoding="utf-8").strip()
    ts_txt = (out_dir / "z-time-step.dat").read_text(encoding="utf-8").strip()

    # 2. Load all zMonitor-Node CSVs and zmhis.csv
    mon_dict: dict[str, np.ndarray] = {}
    for csv_f in sorted(out_dir.glob("zMonitor-Node-*.csv")):
        mname = csv_f.stem.replace("zMonitor-Node-", "")
        md = load_monitor_csv(csv_f)
        for k, arr in md.items():
            mon_dict[f"mon_{mname}_{k}"] = arr

    with (out_dir / "zmhis.csv").open("r", encoding="utf-8") as f:
        zr = list(csv.reader(f))
    zh = [h.strip() for h in zr[0]]
    zdata = np.array([[float(x) for x in r if x.strip()] for r in zr[1:] if any(x.strip() for x in r)], dtype=np.float64)
    for col_i, hname in enumerate(zh):
        if col_i < zdata.shape[1]:
            clean_h = re.sub(r"[^a-zA-Z0-9_]", "_", hname)
            mon_dict[f"zmhis_{clean_h}"] = zdata[:, col_i]

    # 3. Enumerate all 50-step M-*.vtk frames
    mvtk_files = sorted(out_dir.glob("*-M-*.vtk"), key=lambda p: int(re.findall(r"-(\d+)\.vtk$", p.name)[0]))
    steps = np.array([int(re.findall(r"-(\d+)\.vtk$", p.name)[0]) for p in mvtk_files], dtype=np.int64)
    n_frames = len(steps)
    assert n_frames >= 921 and steps[-1] == 46000, f"Incomplete VTK sequence: n_frames={n_frames}, last={steps[-1]}"
    t_vtk = steps.astype(np.float64) * DT

    fem_cache: dict = {}
    # First frame to build masks
    f0 = parse_mvtk_fast(mvtk_files[0], n_phys_nodes, n_phys_elems, fem_cache)
    pts_ref = fem_cache["pts_ref"]
    elem_cent = fem_cache["elem_cent"]
    s_nodes = -pts_ref[:, 1]
    s_elems = -elem_cent[:, 1]

    # Tributary area weights for 7x7 cross-section nodes
    wx = np.where(np.isclose(np.abs(pts_ref[:, 0]), 0.006, atol=1e-4), 0.5, 1.0)
    wz = np.where(np.isclose(np.abs(pts_ref[:, 2]), 0.006, atol=1e-4), 0.5, 1.0)
    w_node = wx * wz

    fem_node_masks = {}
    fem_elem_masks = {}
    for st_name, s_val in fem_station_s.items():
        nm = np.abs(s_nodes - s_val) < 1e-4
        em = np.abs(s_elems - s_val) <= 0.00205
        assert np.sum(nm) == 49 and np.sum(em) > 0, f"Bad FEM station mask {st_name} @ s={s_val}: nodes={np.sum(nm)}, elems={np.sum(em)}"
        fem_node_masks[st_name] = nm
        fem_elem_masks[st_name] = em

    # Axial 2mm bins for FEM space-time wavefield
    s_min_fem = float(np.round(s_nodes.min(), 3))
    s_max_fem = float(np.round(s_nodes.max(), 3))
    n_bins_fem = int(round((s_max_fem - s_min_fem) / 0.002)) + 1
    s_grid_fem = np.linspace(s_min_fem, s_max_fem, n_bins_fem)
    bin_node_masks = [np.abs(s_nodes - sv) < 1e-4 for sv in s_grid_fem]
    bin_elem_masks = [np.abs(s_elems - (s_min_fem + (i + 0.5) * 0.002)) < 1e-3 for i in range(n_bins_fem - 1)]

    ek_fem_t = np.zeros(n_frames, dtype=np.float64)
    es_fem_t = np.zeros(n_frames, dtype=np.float64)
    dmg_max_t = np.zeros(n_frames, dtype=np.float64)
    vs_fem_grid = np.zeros((n_frames, n_bins_fem), dtype=np.float64)
    sig_ss_fem_grid = np.zeros((n_frames, n_bins_fem - 1), dtype=np.float64)

    st_arrays: dict[str, np.ndarray] = {}
    for st_name in fem_station_s:
        for field in ("vs_unwt", "vs_area", "us_area", "vr_max", "vs_corner", "vs_center", "sig_ss", "sig_xx", "sig_zz"):
            st_arrays[f"fem_{st_name}_{field}"] = np.zeros(n_frames, dtype=np.float64)

    # DEM setup if present
    dem_cache: dict = {}
    dem_station_s = {
        "M1a": 0.060,
        "M1": 0.100,
        "M1b": 0.140,
        "M2p": 0.206,
        "M3a": 0.260,
        "M3": 0.300,
        "M3b": 0.340,
    }
    if has_dem:
        p0_file = out_dir / mvtk_files[0].name.replace("-M-", "-dem-particles-")
        parse_dem_particles_fast(p0_file, n_particles, dem_cache)
        p_ref = dem_cache["pts_ref"]
        masses = dem_cache["masses"]
        s_p = -p_ref[:, 1]

        # Exact layer centers along s
        s_layers = np.unique(np.round(s_p, 7))
        n_layers_dem = len(s_layers)
        layer_masks = [np.abs(s_p - sl) < 1e-5 for sl in s_layers]

        # Station frozen 1-unit-cell (2 adjacent layers: 1 A + 1 B = 128 spheres) masks
        dem_slice_masks = {}
        dem_cv_masks = {}
        for st_name, sv in dem_station_s.items():
            # Find the 2 closest layers (1 A + 1 B = 128 spheres)
            idx_sorted = np.argsort(np.abs(s_layers - sv))
            two_layers = idx_sorted[:2]
            mask_1cell = layer_masks[two_layers[0]] | layer_masks[two_layers[1]]
            assert int(np.sum(mask_1cell)) == 128, f"Expected 128 spheres in A+B cell at {st_name}, got {np.sum(mask_1cell)}"
            dem_slice_masks[st_name] = mask_1cell
            dem_cv_masks[st_name] = s_p >= float(s_layers[two_layers].min()) - 1e-6
            for field in ("vs", "us", "vr_rms", "Ps_cv"):
                st_arrays[f"dem_{st_name}_{field}"] = np.zeros(n_frames, dtype=np.float64)

        ek_dem_t = np.zeros(n_frames, dtype=np.float64)
        es_pp_n_t = np.zeros(n_frames, dtype=np.float64)
        broken_t = np.zeros(n_frames, dtype=np.int32)
        Ps_dem_all_t = np.zeros(n_frames, dtype=np.float64)
        vs_dem_layers = np.zeros((n_frames, n_layers_dem), dtype=np.float64)

    # 4. Main loop across all 921 frames
    for fi, mf in enumerate(mvtk_files):
        fd = parse_mvtk_fast(mf, n_phys_nodes, n_phys_elems, fem_cache)
        vs_n = -fd["v"][:, 1].astype(np.float64)
        us_n = -fd["u"][:, 1].astype(np.float64)
        vr_n = np.hypot(fd["v"][:, 0], fd["v"][:, 2]).astype(np.float64)
        sig_yy = fd["sig"][:, 4].astype(np.float64)  # TENSORS 3x3: [0=xx,1=xy,2=xz, 3=yx,4=yy,5=yz, 6=zx,7=zy,8=zz]
        sig_xx = fd["sig"][:, 0].astype(np.float64)
        sig_zz = fd["sig"][:, 8].astype(np.float64)

        ek_fem_t[fi] = float(np.sum(fd["ek"].astype(np.float64)))
        es_fem_t[fi] = float(np.sum(fd["es"].astype(np.float64)))
        dmg_max_t[fi] = float(np.max(fd["dmg"]))

        for bi, bm in enumerate(bin_node_masks):
            vs_fem_grid[fi, bi] = float(np.sum(w_node[bm] * vs_n[bm]) / np.sum(w_node[bm]))
        for bi, em in enumerate(bin_elem_masks):
            sig_ss_fem_grid[fi, bi] = float(np.mean(sig_yy[em]))

        for st_name in fem_station_s:
            nm = fem_node_masks[st_name]
            em = fem_elem_masks[st_name]
            pts_st = pts_ref[nm]
            vs_st = vs_n[nm]
            us_st = us_n[nm]
            wn_st = w_node[nm]
            corner_m = np.isclose(np.abs(pts_st[:, 0]), 0.006, atol=1e-4) & np.isclose(np.abs(pts_st[:, 2]), 0.006, atol=1e-4)
            center_m = np.isclose(pts_st[:, 0], 0.0, atol=1e-4) & np.isclose(pts_st[:, 2], 0.0, atol=1e-4)

            st_arrays[f"fem_{st_name}_vs_unwt"][fi] = float(np.mean(vs_st))
            st_arrays[f"fem_{st_name}_vs_area"][fi] = float(np.sum(wn_st * vs_st) / np.sum(wn_st))
            st_arrays[f"fem_{st_name}_us_area"][fi] = float(np.sum(wn_st * us_st) / np.sum(wn_st))
            st_arrays[f"fem_{st_name}_vr_max"][fi] = float(np.max(vr_n[nm]))
            st_arrays[f"fem_{st_name}_vs_corner"][fi] = float(np.mean(vs_st[corner_m]))
            st_arrays[f"fem_{st_name}_vs_center"][fi] = float(np.mean(vs_st[center_m]))
            st_arrays[f"fem_{st_name}_sig_ss"][fi] = float(np.mean(sig_yy[em]))
            st_arrays[f"fem_{st_name}_sig_xx"][fi] = float(np.mean(sig_xx[em]))
            st_arrays[f"fem_{st_name}_sig_zz"][fi] = float(np.mean(sig_zz[em]))

        if has_dem:
            st_num = int(steps[fi])
            pf = mf.with_name(mf.name.replace("-M-", "-dem-particles-"))
            bf = mf.with_name(mf.name.replace("-M-", "-dem-bonds-"))
            pd = parse_dem_particles_fast(pf, n_particles, dem_cache)
            vel_p = pd["vel"]
            disp_p = pd["disp"]
            vs_p = -vel_p[:, 1]
            us_p = -disp_p[:, 1]
            vr_p = np.hypot(vel_p[:, 0], vel_p[:, 2])

            ek_dem_t[fi] = float(0.5 * np.sum(masses * np.sum(vel_p * vel_p, axis=1)))
            Ps_dem_all_t[fi] = float(np.sum(masses * vs_p))

            brk_c, es_n = parse_dem_bonds_fast(bf, n_bonds, kn_val)
            broken_t[fi] = brk_c
            es_pp_n_t[fi] = es_n

            for li, lm in enumerate(layer_masks):
                vs_dem_layers[fi, li] = float(np.mean(vs_p[lm]))

            for st_name in dem_station_s:
                sm = dem_slice_masks[st_name]
                cvm = dem_cv_masks[st_name]
                st_arrays[f"dem_{st_name}_vs"][fi] = float(np.sum(masses[sm] * vs_p[sm]) / np.sum(masses[sm]))
                st_arrays[f"dem_{st_name}_us"][fi] = float(np.sum(masses[sm] * us_p[sm]) / np.sum(masses[sm]))
                st_arrays[f"dem_{st_name}_vr_rms"][fi] = float(np.sqrt(np.mean(vr_p[sm] ** 2)))
                st_arrays[f"dem_{st_name}_Ps_cv"][fi] = float(np.sum(masses[cvm] * vs_p[cvm]))

    # 5. Save compressed NPZ and verify reload
    payload = {
        "steps": steps,
        "t_s": t_vtk,
        "s_grid_fem": s_grid_fem,
        "vs_fem_grid": vs_fem_grid,
        "sig_ss_fem_grid": sig_ss_fem_grid,
        "ek_fem_t": ek_fem_t,
        "es_fem_t": es_fem_t,
        "dmg_max_t": dmg_max_t,
        **mon_dict,
        **st_arrays,
    }
    if has_dem:
        # Exact frozen interior periodic measurement region: 120 integer unit cells (240 layers: m = 20 .. 259)
        # spanning s in [20*dy_layer, 260*dy_layer] of exact length L_meas = 120 * C_HCP = 0.292682927 m!
        m_idx = np.arange(len(s_layers))
        in_meas = np.zeros(len(s_p), dtype=bool)
        for m_i in range(20, 260):
            in_meas |= layer_masks[m_i]
        vol_meas = A_AREA * (120.0 * C_HCP)
        mass_meas = float(np.sum(masses[in_meas]))
        payload.update(
            {
                "s_layers_dem": s_layers,
                "vs_dem_layers": vs_dem_layers,
                "ek_dem_t": ek_dem_t,
                "es_pp_n_t": es_pp_n_t,
                "broken_t": broken_t,
                "Ps_dem_all_t": Ps_dem_all_t,
                "dem_mp_single_kg": np.array([float(masses[0])]),
                "dem_mass_total_kg": np.array([float(np.sum(masses))]),
                "dem_meas_m_range": np.array([20, 259]),
                "dem_meas_n_cells": np.array([120]),
                "dem_meas_length_m": np.array([120.0 * C_HCP]),
                "dem_meas_volume_m3": np.array([vol_meas]),
                "dem_meas_mass_kg": np.array([mass_meas]),
                "dem_meas_rho_eff_kg_m3": np.array([mass_meas / vol_meas]),
            }
        )

    npz_out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(npz_out, **payload)

    # Verify reload & zero NaN
    chk = np.load(npz_out)
    assert len(chk["steps"]) == n_frames
    for k in chk.files:
        arr = chk[k]
        if np.issubdtype(arr.dtype, np.floating):
            assert not np.any(np.isnan(arr)), f"NaN in {k}!"
    chk.close()
    npz_sha = sha256_file(npz_out)

    # 6. Prune intermediate VTK frames so every 150-step full-field archive remains on disk
    pruned_count = 0
    kept_steps = []
    if prune_to_150:
        for vf in sorted(out_dir.glob("*.vtk")):
            m = re.search(r"-(\d+)\.vtk$", vf.name)
            if not m:
                continue
            st_num = int(m.group(1))
            if st_num == 1 or st_num == 46000 or (st_num % 150 == 0):
                if "-M-" in vf.name:
                    kept_steps.append(st_num)
            else:
                vf.unlink()
                pruned_count += 1

    summary = {
        "case": case_label,
        "out_dir": str(out_dir),
        "npz_path": str(npz_out),
        "npz_sha256": npz_sha,
        "npz_size_MB": round(npz_out.stat().st_size / (1024 * 1024), 3),
        "n_50step_frames_extracted": int(n_frames),
        "n_150step_frames_archived": len(kept_steps),
        "pruned_intermediate_vtk_files": pruned_count,
        "z_damp_dat": damp_txt,
        "z_time_step_dat": ts_txt,
        "damage_max_overall": float(np.max(dmg_max_t)),
        "broken_bonds_max": int(np.max(broken_t)) if has_dem else 0,
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return summary


if __name__ == "__main__":
    mode = sys.argv[1]
    bench = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")
    fdir = bench / "formal_46000"
    if mode == "A":
        process_case(
            "A",
            fdir / "out-P0_A_pure_fem",
            fdir / "waveforms_A_50step.npz",
            n_phys_nodes=9849,
            n_phys_elems=43200,
            fem_station_s={"load": 0.0, "M1a": 0.060, "M1": 0.100, "M1b": 0.140, "M2m": 0.194, "M3a": 0.260, "M3": 0.300, "M3b": 0.340},
            has_dem=False,
        )
    elif mode == "B_raw":
        kn_raw = 0.5 * math.pi * R_SPHERE * 28.0e9
        process_case(
            "B-raw",
            fdir / "out-P0_B_raw_dem",
            fdir / "waveforms_B_raw_50step.npz",
            n_phys_nodes=2989,
            n_phys_elems=12960,
            fem_station_s={"load": -0.120, "CapMid": -0.060, "CapIface": 0.000},
            has_dem=True,
            n_particles=20932,
            n_bonds=108566,
            kn_val=kn_raw,
        )
    elif mode == "B_match":
        kn_match = float(sys.argv[2])
        process_case(
            "B-match",
            fdir / "out-P0_B_match_dem",
            fdir / "waveforms_B_match_50step.npz",
            n_phys_nodes=2989,
            n_phys_elems=12960,
            fem_station_s={"load": -0.120, "CapMid": -0.060, "CapIface": 0.000},
            has_dem=True,
            n_particles=20932,
            n_bonds=108566,
            kn_val=kn_match,
        )
