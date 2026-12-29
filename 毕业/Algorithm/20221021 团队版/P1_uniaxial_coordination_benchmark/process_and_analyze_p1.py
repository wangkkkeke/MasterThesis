# -*- coding: utf-8 -*-
"""
Comprehensive Quantitative Extractor & Analyzer for P1 Uniaxial Tension/Compression
Deformation Coordination Benchmark (Chapter 4).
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

BENCH_DIR = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\P1_uniaxial_coordination_benchmark")
B_WIDTH = 0.012
A_AREA = B_WIDTH * B_WIDTH
E_FEM = 28.0e9
NU_FEM = 0.25
C_HCP = 0.200 / 82.0
DY_LAYER = 0.5 * C_HCP
R_SPHERE = C_HCP / (2.0 * math.sqrt(8.0 / 3.0))
IFACE_GAP = 5.0e-6
L_WING = 0.020
N_CELLS_DEM = 8
M_LAYERS_DEM = 2 * N_CELLS_DEM + 1
L_DEM = N_CELLS_DEM * C_HCP + 2.0 * (R_SPHERE + IFACE_GAP)
L_TOT = 2.0 * L_WING + L_DEM
S_IFACE1 = L_WING
S_IFACE2 = L_WING + L_DEM
K_BAR_ANA = E_FEM * A_AREA / L_TOT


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
        "step": data[:, 0],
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


def load_zmhis(p: Path) -> dict[str, np.ndarray]:
    with p.open("r", encoding="utf-8", errors="ignore") as f:
        rows = list(csv.reader(f))
    hdr = [h.strip() for h in rows[0]]
    cols = len(hdr)
    data = np.array([[float(x) for x in r[:cols]] for r in rows[1:] if len(r) >= cols], dtype=np.float64)
    return {hdr[k]: data[:, k] for k in range(cols)}


def parse_mvtk(mvtk_path: Path, n_phys_nodes: int, n_phys_elems: int) -> dict[str, np.ndarray]:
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

    pts_cur = np.frombuffer(raw, dtype=">f4", count=3 * n_tot_pts, offset=mp.end()).reshape(n_tot_pts, 3)[:n_phys_nodes].astype(np.float64)
    u = np.frombuffer(raw, dtype=">f4", count=3 * n_tot_pts, offset=mu.end()).reshape(n_tot_pts, 3)[:n_phys_nodes].astype(np.float64)
    v = np.frombuffer(raw, dtype=">f4", count=3 * n_tot_pts, offset=mv.end()).reshape(n_tot_pts, 3)[:n_phys_nodes].astype(np.float64)
    ek = np.frombuffer(raw, dtype=">f4", count=n_tot_pts, offset=mek.end())[:n_phys_nodes].astype(np.float64)
    sig = np.frombuffer(raw, dtype=">f4", count=9 * n_tot_cells, offset=msig.end()).reshape(n_tot_cells, 9)[:n_phys_elems].astype(np.float64)
    es = np.frombuffer(raw, dtype=">f4", count=n_tot_cells, offset=mes.end())[:n_phys_elems].astype(np.float64)
    dmg = np.frombuffer(raw, dtype=">f4", count=n_tot_cells, offset=mdmg.end())[:n_phys_elems].astype(np.float64)

    pts_ref = pts_cur - u
    mcells = re.search(rb"CELLS\s+\d+\s+(\d+)\r?\n", raw)
    c_raw = np.frombuffer(raw, dtype=">i4", count=5 * n_phys_elems, offset=mcells.end()).reshape(n_phys_elems, 5)
    conn = c_raw[:, 1:5]
    elem_cent = pts_ref[conn].mean(axis=1)

    return {
        "pts_ref": pts_ref,
        "u": u,
        "v": v,
        "ek": ek,
        "sig": sig,
        "es": es,
        "dmg": dmg,
        "elem_cent": elem_cent,
    }


def parse_dem_particles(pvtk_path: Path, n_particles: int) -> dict[str, np.ndarray]:
    txt = pvtk_path.read_text(encoding="utf-8")
    idx_pd = txt.index("POINT_DATA")
    idx_pts = txt.index("POINTS")
    nl1 = txt.index("\n", idx_pts) + 1
    pts_cur = np.fromstring(txt[nl1:idx_pd], sep=" ", count=3 * n_particles).reshape(n_particles, 3)

    idx_m = txt.index("SCALARS mass", idx_pd)
    nl_m = txt.index("\n", txt.index("LOOKUP_TABLE", idx_m)) + 1
    masses = np.fromstring(txt[nl_m:], sep=" ", count=n_particles)

    idx_v = txt.index("VECTORS velocity", idx_pd)
    nl_v = txt.index("\n", idx_v) + 1
    vel = np.fromstring(txt[nl_v:], sep=" ", count=3 * n_particles).reshape(n_particles, 3)

    idx_d = txt.index("VECTORS displacement", idx_v)
    nl_d = txt.index("\n", idx_d) + 1
    disp = np.fromstring(txt[nl_d:], sep=" ", count=3 * n_particles).reshape(n_particles, 3)

    return {
        "pts_ref": pts_cur - disp,
        "masses": masses,
        "vel": vel,
        "disp": disp,
    }


def parse_dem_bonds(bvtk_path: Path) -> dict[str, np.ndarray | int]:
    txt = bvtk_path.read_text(encoding="utf-8")
    m_ln = re.search(r"LINES\s+(\d+)\s+\d+", txt)
    n_bonds = int(m_ln.group(1))
    idx_cd = txt.index("CELL_DATA")
    idx_b = txt.index("SCALARS broken", idx_cd)
    nl_b = txt.index("\n", txt.index("LOOKUP_TABLE", idx_b)) + 1
    brk = np.fromstring(txt[nl_b:], sep=" ", dtype=np.int32, count=n_bonds)
    idx_fn = txt.index("SCALARS normal_force", idx_b)
    nl_fn = txt.index("\n", txt.index("LOOKUP_TABLE", idx_fn)) + 1
    fn = np.fromstring(txt[nl_fn:], sep=" ", count=n_bonds)
    return {"n_bonds": n_bonds, "broken": brk, "fn": fn}


def parse_inp_header_meta(inp_path: Path) -> dict:
    n_nodes = 0
    n_elems = 0
    n_part = 0
    kn = 0.0
    kt = 0.0
    v_mode = 0.0
    rho_d = 0.0
    vy_load = 0.0
    n_steps = 0

    lines = inp_path.read_text(encoding="utf-8").splitlines()
    sec = None
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        if not ln or ln.startswith("//"):
            i += 1
            continue
        if ln.startswith("*"):
            low = ln.lower()
            if low == "*node":
                sec = "node"
            elif low.startswith("*element"):
                sec = "elem"
            elif low == "*materialparticle":
                sec = "matp"
            elif low == "*particleelement":
                sec = "part"
            elif low == "*fixboundary=end_load":
                i += 1
                ps = [x.strip() for x in lines[i].split(",") if x.strip()]
                vy_load = float(ps[1])
                sec = None
            elif low.startswith("*step"):
                n_steps = int(ln.split()[1])
                sec = None
            else:
                sec = None
            i += 1
            continue
        if sec == "node":
            n_nodes += 1
        elif sec == "elem":
            n_elems += 1
        elif sec == "part":
            n_part += 1
        elif sec == "matp":
            ps = [x.strip() for x in ln.split(",") if x.strip()]
            rho_d = float(ps[1])
            v_mode = float(ps[2])
            kn = float(ps[5])
            kt = float(ps[7])
        i += 1

    return {
        "n_nodes": n_nodes,
        "n_elems": n_elems,
        "n_particles": n_part,
        "has_dem": n_part > 0,
        "rho_dem": rho_d,
        "v_mode": v_mode,
        "kn": kn,
        "kt": kt,
        "vy_load": vy_load,
        "n_steps": n_steps,
    }


def analyze_single_case(inp_path: Path, run_json_path: Path | None = None) -> tuple[dict, dict[str, np.ndarray]]:
    meta = parse_inp_header_meta(inp_path)
    stem = inp_path.stem
    out_dir = inp_path.parent / f"out-{stem}"
    n_steps = meta["n_steps"]

    mon_fix = load_monitor_csv(out_dir / "zMonitor-Node-end_fix.csv")
    mon_load = load_monitor_csv(out_dir / "zMonitor-Node-end_load.csv")
    mon_if1 = load_monitor_csv(out_dir / "zMonitor-Node-Iface1_FEM.csv")
    mon_if2 = load_monitor_csv(out_dir / "zMonitor-Node-Iface2_FEM.csv")
    zm = load_zmhis(out_dir / "zmhis.csv")

    t_s = mon_load["t_s"]
    # s = -y convention: elongation dL = us(L) - us(0) = -uy_load - (-uy_fix) > 0 in tension, < 0 in compression
    dL_t = (-mon_load["uy"]) - (-mon_fix["uy"])
    # zMonitor-Node outputs internal force exerted BY elements ON boundary nodes:
    # In tension (vy_load < 0 at bottom y=-L): bar pulls UP (+Y) on end_load (fy_load > 0) and DOWN (-Y) on end_fix (fy_fix < 0).
    # External force applied TO end_load is F_ext_y = -fy_load, so external work is (-fy_load) * vy_load > 0.
    F_load_signed = +mon_load["fy"]
    F_fix_signed = -mon_fix["fy"]
    F_avg_signed = 0.5 * (F_load_signed + F_fix_signed)

    W_ext_total = float(np.trapezoid((-mon_load["fy"]) * mon_load["vy"], t_s))
    # End state & final 10% window equilibrium stats
    n_pts = len(t_s)
    w_tail = slice(int(0.90 * n_pts), n_pts)
    F_load_end = float(F_load_signed[-1])
    F_fix_end = float(F_fix_signed[-1])
    F_avg_end = float(F_avg_signed[-1])
    dL_end = float(dL_t[-1])

    imbal_end_pct = abs(F_load_end - F_fix_end) / max(abs(F_load_end), 1e-30) * 100.0
    imbal_tail_mean_pct = float(
        np.mean(np.abs(F_load_signed[w_tail] - F_fix_signed[w_tail]) / np.maximum(np.abs(F_load_signed[w_tail]), 1e-30)) * 100.0
    )

    K_bar_secant = F_avg_end / dL_end
    # Linear regression slope over [20%, 100%] of loading history
    w_lin = slice(int(0.20 * n_pts), n_pts)
    K_bar_linfit = float(np.polyfit(dL_t[w_lin], F_avg_signed[w_lin], 1)[0])
    F_ana_end = K_BAR_ANA * dL_end
    K_bar_err_vs_ana_pct = (K_bar_secant / K_BAR_ANA - 1.0) * 100.0

    # Last VTK snapshot full-field inspection
    mvtk_last = out_dir / f"{stem}-M-{n_steps}.vtk"
    fem_f = parse_mvtk(mvtk_last, meta["n_nodes"], meta["n_elems"])
    ek_fem_end = float(np.sum(fem_f["ek"]))
    es_fem_end = float(np.sum(fem_f["es"]))
    max_dmg_end = float(np.max(fem_f["dmg"]))
    sig_yy = fem_f["sig"][:, 4]  # [sxx, sxy, sxz, syx, syy, syz, szx, szy, szz] -> index 4 is sigma_yy (tensile +)
    sig_xx = fem_f["sig"][:, 0]
    sig_zz = fem_f["sig"][:, 8]

    # Layer-by-layer FEM axial & lateral Poisson profile
    s_nodes = -fem_f["pts_ref"][:, 1]
    x_nodes = fem_f["pts_ref"][:, 0]
    z_nodes = fem_f["pts_ref"][:, 2]
    us_nodes = -fem_f["u"][:, 1]
    ux_nodes = fem_f["u"][:, 0]
    uz_nodes = fem_f["u"][:, 2]

    s_rounded = np.round(s_nodes, 7)
    uniq_s_fem = np.unique(s_rounded)
    fem_s_prof = []
    fem_us_prof = []
    fem_eps_lat_prof = []
    for sv in uniq_s_fem:
        msk = np.abs(s_nodes - sv) < 1e-6
        fem_s_prof.append(float(np.mean(s_nodes[msk])))
        fem_us_prof.append(float(np.mean(us_nodes[msk])))
        exx = float(np.polyfit(x_nodes[msk], ux_nodes[msk], 1)[0])
        ezz = float(np.polyfit(z_nodes[msk], uz_nodes[msk], 1)[0])
        fem_eps_lat_prof.append(0.5 * (exx + ezz))

    fem_s_arr = np.array(fem_s_prof)
    fem_us_arr = np.array(fem_us_prof)
    fem_elat_arr = np.array(fem_eps_lat_prof)

    # Top & bottom FEM wing bulk strains & Poisson ratios (interior away from interface by >= 4 mm)
    top_msk = fem_s_arr <= (S_IFACE1 - 0.004)
    bot_msk = fem_s_arr >= (S_IFACE2 + 0.004)
    eps_fem_top = float(np.polyfit(fem_s_arr[top_msk], fem_us_arr[top_msk], 1)[0])
    eps_fem_bot = float(np.polyfit(fem_s_arr[bot_msk], fem_us_arr[bot_msk], 1)[0])
    nu_fem_top = -float(np.mean(fem_elat_arr[top_msk])) / eps_fem_top if abs(eps_fem_top) > 1e-15 else 0.0
    nu_fem_bot = -float(np.mean(fem_elat_arr[bot_msk])) / eps_fem_bot if abs(eps_fem_bot) > 1e-15 else 0.0

    ek_dem_end = 0.0
    es_pp_n_end = 0.0
    n_broken_end = 0
    n_pp_bonds = 0
    face_bonds_init = None
    if run_json_path and run_json_path.exists():
        rj = json.loads(run_json_path.read_text(encoding="utf-8"))
        face_bonds_init = rj.get("parsed_dem_console", {}).get("face_bonds")

    dem_s_arr = np.array([], dtype=np.float64)
    dem_us_arr = np.array([], dtype=np.float64)
    dem_elat_arr = np.array([], dtype=np.float64)
    dem_metrics = None

    if meta["has_dem"]:
        pvtk_last = out_dir / f"{stem}-dem-particles-{n_steps}.vtk"
        bvtk_last = out_dir / f"{stem}-dem-bonds-{n_steps}.vtk"
        pf = parse_dem_particles(pvtk_last, meta["n_particles"])
        bf = parse_dem_bonds(bvtk_last)

        v2 = np.sum(pf["vel"] ** 2, axis=1)
        ek_dem_end = float(0.5 * np.sum(pf["masses"] * v2))
        n_pp_bonds = int(bf["n_bonds"])
        n_broken_end = int(np.sum(bf["broken"] > 0))
        es_pp_n_end = float(0.5 * np.sum(bf["fn"] ** 2) / meta["kn"])

        sp = -pf["pts_ref"][:, 1]
        xp = pf["pts_ref"][:, 0]
        zp = pf["pts_ref"][:, 2]
        usp = -pf["disp"][:, 1]
        uxp = pf["disp"][:, 0]
        uzp = pf["disp"][:, 2]

        sp_round = np.round(sp, 7)
        uniq_sp = np.unique(sp_round)
        assert len(uniq_sp) == M_LAYERS_DEM, f"Expected {M_LAYERS_DEM} HCP layers, got {len(uniq_sp)}"

        ds_l, dus_l, delat_l = [], [], []
        for sv in uniq_sp:
            msk = np.abs(sp - sv) < 1e-6
            ds_l.append(float(np.mean(sp[msk])))
            dus_l.append(float(np.mean(usp[msk])))
            exx = float(np.polyfit(xp[msk], uxp[msk], 1)[0])
            ezz = float(np.polyfit(zp[msk], uzp[msk], 1)[0])
            delat_l.append(0.5 * (exx + ezz))

        dem_s_arr = np.array(ds_l)
        dem_us_arr = np.array(dus_l)
        dem_elat_arr = np.array(delat_l)

        # Interior DEM periodic bulk measurement (layers m = 3..13, i.e., 5 interior HCP unit cells)
        int_slice = slice(3, M_LAYERS_DEM - 3)
        p_dem_lin = np.polyfit(dem_s_arr[int_slice], dem_us_arr[int_slice], 1)
        eps_dem_int = float(p_dem_lin[0])
        sigma_ax_end = F_avg_end / A_AREA
        E_dem_bulk = sigma_ax_end / eps_dem_int if abs(eps_dem_int) > 1e-15 else 0.0
        nu_dem_bulk = -float(np.mean(dem_elat_arr[int_slice])) / eps_dem_int if abs(eps_dem_int) > 1e-15 else 0.0

        # Interface displacement jumps at Iface1 (s = 0.040 m) & Iface2 (s = 0.080528 m):
        # 1) Direct first-layer vs FEM-face difference
        us_fem_if1 = float(fem_us_arr[np.argmin(np.abs(fem_s_arr - S_IFACE1))])
        us_fem_if2 = float(fem_us_arr[np.argmin(np.abs(fem_s_arr - S_IFACE2))])
        du_raw_if1 = float(dem_us_arr[0] - us_fem_if1)
        du_raw_if2 = float(us_fem_if2 - dem_us_arr[-1])

        # 2) Extrapolated pure interface jump right at s = S_IFACE1 and s = S_IFACE2
        us_dem_extrap_if1 = float(np.polyval(p_dem_lin, S_IFACE1))
        us_dem_extrap_if2 = float(np.polyval(p_dem_lin, S_IFACE2))
        du_extrap_if1 = us_dem_extrap_if1 - us_fem_if1
        du_extrap_if2 = us_fem_if2 - us_dem_extrap_if2

        dem_metrics = {
            "n_pp_bonds": n_pp_bonds,
            "face_bonds_init": face_bonds_init,
            "n_broken_bonds": n_broken_end,
            "ek_dem_J": ek_dem_end,
            "es_pp_normal_J": es_pp_n_end,
            "max_abs_bond_fn_N": float(np.max(np.abs(bf["fn"]))),
            "mean_abs_bond_fn_N": float(np.mean(np.abs(bf["fn"]))),
            "eps_dem_interior": eps_dem_int,
            "E_dem_bulk_GPa": E_dem_bulk / 1e9,
            "E_dem_vs_E_fem_pct": (E_dem_bulk / E_FEM - 1.0) * 100.0,
            "nu_dem_eff": nu_dem_bulk,
            "us_fem_if1_um": us_fem_if1 * 1e6,
            "us_dem_layer0_um": float(dem_us_arr[0]) * 1e6,
            "us_dem_layer_last_um": float(dem_us_arr[-1]) * 1e6,
            "us_fem_if2_um": us_fem_if2 * 1e6,
            "du_firstlayer_if1_um": du_raw_if1 * 1e6,
            "du_firstlayer_if2_um": du_raw_if2 * 1e6,
            "du_extrap_jump_if1_um": du_extrap_if1 * 1e6,
            "du_extrap_jump_if2_um": du_extrap_if2 * 1e6,
            "rel_extrap_jump_if1_pct_dL": abs(du_extrap_if1 / dL_end) * 100.0,
            "rel_extrap_jump_if2_pct_dL": abs(du_extrap_if2 / dL_end) * 100.0,
        }

    # Combine full-bar profile (sorted by s) and compute RMSE against 1D analytical linear profile u_ana(s) = dL_end * s / L_TOT
    all_s = np.concatenate([fem_s_arr, dem_s_arr])
    all_us = np.concatenate([fem_us_arr, dem_us_arr])
    order = np.argsort(all_s)
    all_s = all_s[order]
    all_us = all_us[order]
    us_ana = dL_end * (all_s / L_TOT)
    prof_rmse_um = float(np.sqrt(np.mean((all_us - us_ana) ** 2))) * 1e6
    prof_max_err_pct = float(np.max(np.abs(all_us - us_ana)) / abs(dL_end)) * 100.0

    ek_tot_end = ek_fem_end + ek_dem_end
    ek_ratio_pct = (ek_tot_end / max(W_ext_total, 1e-30)) * 100.0

    summary = {
        "case": stem,
        "inp_sha256": sha256_file(inp_path),
        "meta": meta,
        "dL_end_um": dL_end * 1e6,
        "eps_nom_ue": (dL_end / L_TOT) * 1e6,
        "F_load_end_N": F_load_end,
        "F_fix_end_N": F_fix_end,
        "F_avg_end_N": F_avg_end,
        "F_ana_end_N": F_ana_end,
        "F_err_vs_ana_pct": (F_avg_end / F_ana_end - 1.0) * 100.0,
        "force_imbalance_end_pct": imbal_end_pct,
        "force_imbalance_tail10_pct": imbal_tail_mean_pct,
        "K_bar_secant_MN_m": K_bar_secant / 1e6,
        "K_bar_linfit_MN_m": K_bar_linfit / 1e6,
        "K_bar_ana_MN_m": K_BAR_ANA / 1e6,
        "K_bar_err_vs_ana_pct": K_bar_err_vs_ana_pct,
        "W_ext_mJ": W_ext_total * 1e3,
        "Es_fem_mJ": es_fem_end * 1e3,
        "Ek_fem_uJ": ek_fem_end * 1e6,
        "Ek_tot_ratio_pct": ek_ratio_pct,
        "max_fem_damage": max_dmg_end,
        "fem_mean_sig_yy_MPa": float(np.mean(sig_yy)) / 1e6,
        "fem_std_sig_yy_MPa": float(np.std(sig_yy)) / 1e6,
        "fem_max_abs_lat_sig_MPa": float(max(np.max(np.abs(sig_xx)), np.max(np.abs(sig_zz)))) / 1e6,
        "eps_fem_top_ue": eps_fem_top * 1e6,
        "eps_fem_bot_ue": eps_fem_bot * 1e6,
        "nu_fem_top": nu_fem_top,
        "nu_fem_bot": nu_fem_bot,
        "profile_rmse_vs_linear_um": prof_rmse_um,
        "profile_max_err_pct_dL": prof_max_err_pct,
        "dem_metrics": dem_metrics,
        "gates": {
            "G2_force_eq_lt_1pct": imbal_end_pct < 1.0,
            "G3_ek_ratio_lt_0p5pct": ek_ratio_pct < 0.5,
            "G5_zero_damage_and_break": (max_dmg_end == 0.0) and (n_broken_end == 0),
        },
    }

    arrays = {
        "t_s": t_s,
        "dL_um": dL_t * 1e6,
        "F_load_N": F_load_signed,
        "F_fix_N": F_fix_signed,
        "us_if1_mon_um": -mon_if1["uy"] * 1e6,
        "us_if2_mon_um": -mon_if2["uy"] * 1e6,
        "fem_s_m": fem_s_arr,
        "fem_us_um": fem_us_arr * 1e6,
        "fem_elat_ue": fem_elat_arr * 1e6,
        "dem_s_m": dem_s_arr,
        "dem_us_um": dem_us_arr * 1e6,
        "dem_elat_ue": dem_elat_arr * 1e6,
    }
    return summary, arrays


if __name__ == "__main__":
    target_dir = Path(sys.argv[1])
    cases = sys.argv[2:]
    out_summary = {}
    npz_dict = {}
    for c in cases:
        inp_p = target_dir / f"{c}.inp"
        rj_p = target_dir / f"run_{c}.json"
        s, arrs = analyze_single_case(inp_p, rj_p)
        out_summary[c] = s
        for k, v in arrs.items():
            npz_dict[f"{c}__{k}"] = v
        print(
            f"[{c}] dL={s['dL_end_um']:+.3f} um | F_avg={s['F_avg_end_N']:+.2f} N (ana {s['F_ana_end_N']:+.2f} N, "
            f"err={s['F_err_vs_ana_pct']:+.3f}%) | imbal={s['force_imbalance_end_pct']:.4f}% | Ek/W={s['Ek_tot_ratio_pct']:.4f}%"
        )
        if s["dem_metrics"]:
            dm = s["dem_metrics"]
            print(
                f"   DEM: face_bonds={dm['face_bonds_init']}, E_dem={dm['E_dem_bulk_GPa']:.4f} GPa "
                f"({dm['E_dem_vs_E_fem_pct']:+.3f}% vs FEM), nu_dem={dm['nu_dem_eff']:.4f}, "
                f"jump_if1={dm['du_extrap_jump_if1_um']:+.4f} um, jump_if2={dm['du_extrap_jump_if2_um']:+.4f} um"
            )

    tag = sys.argv[2] if len(cases) == 1 else "all_formal"
    (target_dir / f"analysis_{tag}.json").write_text(json.dumps(out_summary, indent=2, ensure_ascii=False), encoding="utf-8")
    np.savez_compressed(target_dir / f"profiles_{tag}.npz", **npz_dict)
