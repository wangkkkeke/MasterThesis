# -*- coding: utf-8 -*-
"""
High-Precision 50-Step VTK -> NPZ Waveform Extractor & 150-Step VTK Archiver
for P0 Task T4 Coupled Cases (Model C-raw & Model C-match).

Geometry:
  - Upstream FEM:   s in [0.000, 0.200] m, n_phys_nodes = 4949, n_phys_elems = 21600
                    stations: load (0.000), M1a (0.060), M1 (0.100), M1b (0.140), M2m (0.194), IfaceFEM (0.200)
  - Downstream DEM: s in (0.200, 0.400) m, n_particles = 10436, n_bonds = 54036
                    stations: M2p (0.206), M3a (0.260), M3 (0.300), M3b (0.340) + IfaceDEM (layer 0) + TipDEM (last layer)
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

DT = 3.0e-9
BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P0_stress_wave_benchmark")
FDIR = BENCH_DIR / "formal_46000"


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


def parse_mvtk_fast(mvtk_path: Path, n_phys_nodes: int, n_phys_elems: int, cache: dict) -> dict[str, np.ndarray]:
    raw = mvtk_path.read_bytes()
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

    if "pts_ref" not in cache:
        pts0 = np.frombuffer(raw, dtype=">f4", count=3 * n_tot_pts, offset=mp.end()).reshape(n_tot_pts, 3)[:n_phys_nodes].astype(np.float64)
        pts_ref = pts0 - u.astype(np.float64)
        mcells = re.search(rb"CELLS\s+\d+\s+(\d+)\r?\n", raw)
        c_raw = np.frombuffer(raw, dtype=">i4", count=5 * n_phys_elems, offset=mcells.end()).reshape(n_phys_elems, 5)
        conn = c_raw[:, 1:5]
        elem_cent = pts_ref[conn].mean(axis=1)
        cache["pts_ref"] = pts_ref
        cache["elem_cent"] = elem_cent

    return {"u": u, "v": v, "ek": ek, "sig": sig, "es": es, "dmg": dmg}


def parse_dem_particles_fast(pvtk_path: Path, n_particles: int, cache: dict) -> dict[str, np.ndarray]:
    txt = pvtk_path.read_text(encoding="utf-8")
    idx_pd = txt.index("POINT_DATA")
    if "pts_ref" not in cache:
        idx_pts = txt.index("POINTS")
        nl1 = txt.index("\n", idx_pts) + 1
        pts0 = np.fromstring(txt[nl1:idx_pd], sep=" ", count=3 * n_particles).reshape(n_particles, 3)
        idx_m = txt.index("SCALARS mass", idx_pd)
        nl_m = txt.index("\n", txt.index("LOOKUP_TABLE", idx_m)) + 1
        masses = np.fromstring(txt[nl_m:], sep=" ", count=n_particles)
        idx_r = txt.index("SCALARS radius", idx_pd)
        nl_r = txt.index("\n", txt.index("LOOKUP_TABLE", idx_r)) + 1
        rads = np.fromstring(txt[nl_r:], sep=" ", count=n_particles)
        idx_d0 = txt.index("VECTORS displacement", idx_pd)
        nl_d0 = txt.index("\n", idx_d0) + 1
        disp0 = np.fromstring(txt[nl_d0:], sep=" ", count=3 * n_particles).reshape(n_particles, 3)
        cache["masses"] = masses
        cache["rads"] = rads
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


def process_coupled_case(case_label: str, out_dir: Path, npz_out: Path, kn_val: float, prune_to_150: bool = True) -> dict:
    assert out_dir.exists(), f"Missing out_dir: {out_dir}"
    n_phys_nodes = 4949
    n_phys_elems = 21600
    n_particles = 10436
    n_bonds = 54036

    cfiles = list(out_dir.glob("zConsolePrint-*.dat"))
    con_txt = cfiles[0].read_bytes().decode("utf-8-sig", errors="replace")
    assert ("all-完成!" in con_txt) or ("计算-完成!" in con_txt), f"{case_label}: Solver did not finish cleanly!"

    # Load all zMonitor CSVs and zmhis.csv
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

    mvtk_files = sorted(out_dir.glob("*-M-*.vtk"), key=lambda p: int(re.findall(r"-(\d+)\.vtk$", p.name)[0]))
    steps = np.array([int(re.findall(r"-(\d+)\.vtk$", p.name)[0]) for p in mvtk_files], dtype=np.int64)
    n_frames = len(steps)
    assert n_frames >= 921 and steps[-1] == 46000, f"{case_label}: Incomplete VTK: n={n_frames}, last={steps[-1]}"
    t_vtk = steps.astype(np.float64) * DT

    fem_cache: dict = {}
    parse_mvtk_fast(mvtk_files[0], n_phys_nodes, n_phys_elems, fem_cache)
    pts_ref = fem_cache["pts_ref"]
    elem_cent = fem_cache["elem_cent"]
    s_nodes = -pts_ref[:, 1]
    s_elems = -elem_cent[:, 1]

    wx = np.where(np.isclose(np.abs(pts_ref[:, 0]), 0.006, atol=1e-4), 0.5, 1.0)
    wz = np.where(np.isclose(np.abs(pts_ref[:, 2]), 0.006, atol=1e-4), 0.5, 1.0)
    w_node = wx * wz

    fem_station_s = {
        "load": 0.000,
        "M1a": 0.060,
        "M1": 0.100,
        "M1b": 0.140,
        "M2m": 0.194,
        "IfaceFEM": 0.200,
    }
    fem_node_masks = {}
    fem_elem_masks = {}
    for st_name, sv in fem_station_s.items():
        nm = np.abs(s_nodes - sv) < 1e-4
        em = np.abs(s_elems - sv) <= 0.00205
        assert np.sum(nm) == 49 and np.sum(em) > 0, f"Bad FEM mask {st_name}"
        fem_node_masks[st_name] = nm
        fem_elem_masks[st_name] = em

    s_grid_fem = np.linspace(0.0, 0.200, 101)
    bin_node_masks = [np.abs(s_nodes - sv) < 1e-4 for sv in s_grid_fem]
    bin_elem_masks = [np.abs(s_elems - ((i + 0.5) * 0.002)) < 1e-3 for i in range(100)]

    ek_fem_t = np.zeros(n_frames, dtype=np.float64)
    es_fem_t = np.zeros(n_frames, dtype=np.float64)
    dmg_max_t = np.zeros(n_frames, dtype=np.float64)
    vs_fem_grid = np.zeros((n_frames, 101), dtype=np.float64)
    sig_ss_fem_grid = np.zeros((n_frames, 100), dtype=np.float64)

    st_arrays: dict[str, np.ndarray] = {}
    for st_name in fem_station_s:
        for field in ("vs_unwt", "vs_area", "us_area", "vr_max", "sig_ss", "sig_xx", "sig_zz"):
            st_arrays[f"fem_{st_name}_{field}"] = np.zeros(n_frames, dtype=np.float64)

    # DEM setup
    dem_cache: dict = {}
    p0_file = out_dir / mvtk_files[0].name.replace("-M-", "-dem-particles-")
    parse_dem_particles_fast(p0_file, n_particles, dem_cache)
    p_ref = dem_cache["pts_ref"]
    masses = dem_cache["masses"]
    s_p = -p_ref[:, 1]
    s_layers = np.unique(np.round(s_p, 7))
    n_layers_dem = len(s_layers)
    layer_masks = [np.abs(s_p - sl) < 1e-5 for sl in s_layers]

    dem_station_s = {
        "M2p": 0.206,
        "M3a": 0.260,
        "M3": 0.300,
        "M3b": 0.340,
    }
    dem_slice_masks = {}
    dem_cv_masks = {}
    for st_name, sv in dem_station_s.items():
        idx_sorted = np.argsort(np.abs(s_layers - sv))
        two_layers = idx_sorted[:2]
        mask_1cell = layer_masks[two_layers[0]] | layer_masks[two_layers[1]]
        dem_slice_masks[st_name] = mask_1cell
        dem_cv_masks[st_name] = s_p >= float(s_layers[two_layers].min()) - 1e-6
        for field in ("vs", "us", "vr_rms", "Ps_cv"):
            st_arrays[f"dem_{st_name}_{field}"] = np.zeros(n_frames, dtype=np.float64)

    # Interface first layer (IfaceDEM, layer 0) and distal tip (TipDEM, last layer)
    dem_slice_masks["IfaceDEM"] = layer_masks[0]
    dem_cv_masks["IfaceDEM"] = np.ones(n_particles, dtype=bool)
    dem_slice_masks["TipDEM"] = layer_masks[-1]
    dem_cv_masks["TipDEM"] = layer_masks[-1]
    for st_name in ("IfaceDEM", "TipDEM"):
        for field in ("vs", "us", "vr_rms", "Ps_cv"):
            st_arrays[f"dem_{st_name}_{field}"] = np.zeros(n_frames, dtype=np.float64)

    ek_dem_t = np.zeros(n_frames, dtype=np.float64)
    es_pp_n_t = np.zeros(n_frames, dtype=np.float64)
    broken_t = np.zeros(n_frames, dtype=np.int32)
    Ps_dem_all_t = np.zeros(n_frames, dtype=np.float64)
    vs_dem_layers = np.zeros((n_frames, n_layers_dem), dtype=np.float64)

    for fi, mf in enumerate(mvtk_files):
        fd = parse_mvtk_fast(mf, n_phys_nodes, n_phys_elems, fem_cache)
        vs_n = -fd["v"][:, 1].astype(np.float64)
        us_n = -fd["u"][:, 1].astype(np.float64)
        vr_n = np.hypot(fd["v"][:, 0], fd["v"][:, 2]).astype(np.float64)
        sig_yy = fd["sig"][:, 4].astype(np.float64)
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
            wn_st = w_node[nm]
            st_arrays[f"fem_{st_name}_vs_unwt"][fi] = float(np.mean(vs_n[nm]))
            st_arrays[f"fem_{st_name}_vs_area"][fi] = float(np.sum(wn_st * vs_n[nm]) / np.sum(wn_st))
            st_arrays[f"fem_{st_name}_us_area"][fi] = float(np.sum(wn_st * us_n[nm]) / np.sum(wn_st))
            st_arrays[f"fem_{st_name}_vr_max"][fi] = float(np.max(vr_n[nm]))
            st_arrays[f"fem_{st_name}_sig_ss"][fi] = float(np.mean(sig_yy[em]))
            st_arrays[f"fem_{st_name}_sig_xx"][fi] = float(np.mean(sig_xx[em]))
            st_arrays[f"fem_{st_name}_sig_zz"][fi] = float(np.mean(sig_zz[em]))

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

        for st_name in dem_slice_masks:
            sm = dem_slice_masks[st_name]
            cvm = dem_cv_masks[st_name]
            st_arrays[f"dem_{st_name}_vs"][fi] = float(np.sum(masses[sm] * vs_p[sm]) / np.sum(masses[sm]))
            st_arrays[f"dem_{st_name}_us"][fi] = float(np.sum(masses[sm] * us_p[sm]) / np.sum(masses[sm]))
            st_arrays[f"dem_{st_name}_vr_rms"][fi] = float(np.sqrt(np.mean(vr_p[sm] ** 2)))
            st_arrays[f"dem_{st_name}_Ps_cv"][fi] = float(np.sum(masses[cvm] * vs_p[cvm]))

        if (fi + 1) % 200 == 0 or fi == n_frames - 1:
            print(f"  [{case_label}] parsed {fi + 1}/{n_frames} frames (step={steps[fi]})", flush=True)

    payload = {
        "steps": steps,
        "t_s": t_vtk,
        "s_grid_fem": s_grid_fem,
        "vs_fem_grid": vs_fem_grid,
        "sig_ss_fem_grid": sig_ss_fem_grid,
        "ek_fem_t": ek_fem_t,
        "es_fem_t": es_fem_t,
        "dmg_max_t": dmg_max_t,
        "s_layers_dem": s_layers,
        "vs_dem_layers": vs_dem_layers,
        "ek_dem_t": ek_dem_t,
        "es_pp_n_t": es_pp_n_t,
        "broken_t": broken_t,
        "Ps_dem_all_t": Ps_dem_all_t,
        "dem_masses": masses,
        "dem_s_ref": s_p,
        **st_arrays,
        **mon_dict,
    }
    np.savez_compressed(npz_out, **payload)

    # Verify reload and zero NaN
    chk = np.load(npz_out)
    for k in chk.files:
        arr = chk[k]
        if np.issubdtype(arr.dtype, np.floating):
            assert not np.any(np.isnan(arr)), f"NaN in {case_label}:{k}"
    npz_sha = sha256_file(npz_out)
    chk.close()

    # Archive 150-step VTKs (keep step 1, 46000, and step % 150 == 0)
    removed = 0
    if prune_to_150:
        for vtk_f in out_dir.glob("*.vtk"):
            m = re.search(r"-(\d+)\.vtk$", vtk_f.name)
            if not m:
                continue
            st = int(m.group(1))
            if st in (1, 46000) or (st % 150 == 0):
                continue
            vtk_f.unlink()
            removed += 1

    meta = {
        "case": case_label,
        "n_frames_extracted": int(n_frames),
        "npz_path": str(npz_out),
        "npz_size_bytes": int(npz_out.stat().st_size),
        "npz_sha256": npz_sha,
        "pp_broken_max": int(np.max(broken_t)),
        "fem_damage_max": float(np.max(dmg_max_t)),
        "pruned_intermediate_vtk_count": int(removed),
        "remaining_vtk_count": len(list(out_dir.glob("*.vtk"))),
    }
    print(f"DONE [{case_label}]: {json.dumps(meta, ensure_ascii=False)}", flush=True)
    return meta


if __name__ == "__main__":
    cases = [
        ("C_raw", FDIR / "out-P0_C_raw_coupled", FDIR / "waveforms_C_raw_50step.npz", 32845788.333413593),
        ("C_match", FDIR / "out-P0_C_match_coupled", FDIR / "waveforms_C_match_50step.npz", 12990729.0),
    ]
    res = {}
    for lbl, odir, npz, kn in cases:
        res[lbl] = process_coupled_case(lbl, odir, npz, kn, prune_to_150=True)
    (FDIR / "run_T4_extract_summary.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
