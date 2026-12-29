# -*- coding: utf-8 -*-
"""
P0 Task T3-C & Section VI Builder & Independent From-Disk Static Auditor for:
  - Stage 1 (mode='B_match'): Generates P0_B_match_gate200.inp & P0_B_match_dem.inp from B-raw's
                              measured interior periodic density and measured axial long-wave modulus,
                              keeping kt/kn = 0.4 (scaling kn and kt by the exact same factor) and
                              leaving v = 2.0 & 5.000 um gap untouched.
  - Stage 2 (mode='C_match'): After B-match 46,000-step verification, copies the verified B-match DEM
                              material card into P0_C_match_coupled.inp (formal 46,000-step deck ONLY,
                              not executed per authorization boundary) and runs full static & cross-deck
                              sphere-by-sphere coordinate audit against B-match.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

from build_p0_wave_models import (
    AUDIT_JSON,
    BENCH_DIR,
    CFL_DEM,
    DAMP_LOCAL_DEM,
    DT_FIXED,
    D_SPHERE,
    E_FEM,
    FORMAL_DIR,
    GATE200_DIR,
    G_SHEAR_FEM,
    K_BULK_FEM,
    MOM_FLAG_DEM,
    MU_DEM,
    MU_ROLL_DEM,
    NU_FEM,
    PN_FEM,
    RHO_FEM,
    R_SPHERE,
    SIG_T_LOCK,
    STEPS_FORMAL,
    STEPS_GATE200,
    TAU_S_LOCK,
    V_MODE,
    ZETA_DEM,
    audit_single_deck,
    build_frozen_master_hcp,
    build_symmetric_tet_rod,
    find_layer_nids_at_y,
    parse_inp_from_disk,
    write_id_rows,
)


def write_custom_dem_inp(
    out_path: Path,
    case_code: str,
    nodes: dict[int, tuple[float, float, float]],
    elems: list[tuple[int, int, int, int]],
    elset_name: str,
    monitor_ys: dict[str, float],
    particles: np.ndarray,
    rho0_dem: float,
    kn_dem: float,
    kt_dem: float,
    n_steps: int,
    mon_freq: int,
    vtk_freq: int,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(f"// P0 Stress-Wave Benchmark ({case_code}) — Target: FemDem.exe Build 8.7.97\n")
        f.write("// Calibrated from B-raw measured interior periodic density & long-wave axial modulus\n")
        f.write(f"// rho0_dem = {rho0_dem:.8f} kg/m^3, kn = {kn_dem:.7e} N/m, kt = {kt_dem:.7e} N/m (kt/kn = 0.4)\n")
        f.write(f"// steps = {n_steps}, mon_freq = {mon_freq}, vtk_freq = {vtk_freq}, zero numerical damping\n")

        f.write("*NODE\n")
        for nid in sorted(nodes.keys()):
            x, y, z = nodes[nid]
            f.write(f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}\n")

        f.write(f"*ELEMENT, type=C3D4, ELSET={elset_name}\n")
        for eid, (c0, c1, c2, c3) in enumerate(elems, start=1):
            f.write(f"{eid}, {c0}, {c1}, {c2}, {c3}\n")

        f.write(f"*ELSET,ELSET={elset_name}\n")
        write_id_rows(f, list(range(1, len(elems) + 1)))

        f.write(f"*NSET,NSET={elset_name}\n")
        write_id_rows(f, sorted(nodes.keys()))

        for mname, y_val in monitor_ys.items():
            mnids = find_layer_nids_at_y(nodes, y_val)
            f.write(f"*NSET,NSET={mname}\n")
            write_id_rows(f, mnids)

        f.write(f"*Material={elset_name}\n")
        f.write(
            f"11,{RHO_FEM:.6g},{E_FEM:.6e},{NU_FEM},{PN_FEM:.6e},{PN_FEM:.6e},0,-7,"
            "0,0,0,0,0,0,-14,1,0.2,1,0,-19,0,0,0,0,0,0,-26,0,0,0,-30,0,0,0,0,0,0,-37,0,-39,0,0,-42,-43,-44,\n"
        )
        f.write(
            "-10,1e12,30,1e12,1e15,1e12,1e12,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,"
            "-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,\n"
        )
        f.write(f"1,{K_BULK_FEM:.7e},{G_SHEAR_FEM:.7e}," + ",".join(["0"] * 37) + ",\n")

        sentinels = ",".join(str(-k) for k in range(17, 40))
        f.write("*MaterialParticle\n")
        f.write(
            f"3,{rho0_dem:.8f},{V_MODE:.1f},-3,{D_SPHERE:.9f},{kn_dem:.7e},-6,{kt_dem:.7e},{MU_DEM},"
            f"-9,{ZETA_DEM},{SIG_T_LOCK:.6e},{CFL_DEM},{TAU_S_LOCK:.6e},"
            f"{MU_ROLL_DEM},{DAMP_LOCAL_DEM},{MOM_FLAG_DEM},{sentinels},\n"
        )
        f.write("*ParticleElement\n")
        for x, y, z in particles:
            f.write(f"{x:.12g},{y:.12g},{z:.12g},{R_SPHERE:.10g},0,0,0,0,0,-9\n")

        f.write("*GravitAcc\n0,0,0,\n")
        f.write("*AdaptConvertCriterion\n0\n")
        f.write("*DamageCriticalValue\n2\n")
        f.write("*FixBoundary=load\n101,0,-1,-2,-3,-4,-5,\n")

        for mname in monitor_ys.keys():
            f.write(f"*MonitorNode={mname}\n1,-1,-2,-3,-4,-5,-6,-7,\n")
        f.write(f"*UpdateMonitorDataFrequency\n{mon_freq}\n")

        f.write("*DampNode\n2,0,0.0,\n")
        f.write("*DampStrainRate\n0,0,-2,-3,-4,-5,-6,\n")
        f.write("*CalulationType\n1\n")
        f.write("*TotalOrIncrementMethod\n1\n")
        f.write("*NumTHMpStep\n0,0,1\n")
        f.write("*DectionContactForce\n1\n")
        f.write("*ContactDetectionAlgorithm\n24\n")
        f.write("*FullContact\n1\n")
        f.write("*MaxContactNumber1Elem\n0,300,-2,-3,-4,-5,-6,\n")
        f.write("*MaxCellNum\n0,50000000,-2,-3,-4,-5,-6,\n")
        f.write("*OutRestoreFileFrequency\n100000000\n")
        f.write(f"*OutResultFileFrequency\n{vtk_freq}\n")
        f.write("*OutPostFormat\nvtk\n")
        f.write("*OutContinuumStresFileFrequency\n100000000\n")
        f.write("*UpdateConsoleResultFrequency\n1000\n")
        f.write(
            f"*TimeStepSize\n0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{DT_FIXED:.6e},"
            f"-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{DT_FIXED:.6e},-17,\n"
        )
        f.write("*setAccuracy\n1e-15\n")
        f.write("*Begin\n")
        f.write(f"*step {n_steps}\n")
        f.write("*End\n")


def compute_b_match_params() -> dict:
    jbr = json.loads((FORMAL_DIR / "analysis_T3B_B_raw.json").read_text(encoding="utf-8"))
    ja = json.loads((FORMAL_DIR / "analysis_T3A_model_A.json").read_text(encoding="utf-8"))

    # 1. Density from frozen interior periodic region actual mass & geometric volume
    d_npz = np.load(FORMAL_DIR / "waveforms_B_raw_50step.npz")
    m_meas_kg = float(d_npz["dem_meas_mass_kg"][0])
    v_meas_m3 = float(d_npz["dem_meas_volume_m3"][0])
    rho_eff_int_meas = m_meas_kg / v_meas_m3
    phi_int_meas = rho_eff_int_meas / 2400.0
    rho0_match = RHO_FEM / phi_int_meas  # 3774.73062849 kg/m^3

    # 2. Stiffness from B-raw measured long-wave speed & Model A measured long-wave modulus E1_eff = rho1 * c1^2
    # Wait: compare E1_eff (27.6902 GPa from c1=3396.70 m/s) vs E_FEM (28.0000 GPa from c0=3415.65 m/s):
    # Using E1_eff = rho1 * c1^2 targets exact impedance/wave-speed equality c2_match == c1 & Z2_match == Z1_lw,
    # whereas E_FEM = 28.0 GPa targets continuum input modulus E_FEM (difference is only 1.11% in modulus = 0.55% in c).
    # Note the prompt specification:
    #   "刚度：依据B-raw实测轴向长波等效模量，确定kn_match。保持kt/kn=0.4。"
    #   "验收：实测c2_match与c1比较；计算Z2_match与Z1比较；区分匹配失败的密度原因和刚度原因。"
    # In pre-registered Rev.2 design (03 Table 2.1 & 05 Task T3.3), the frozen formula is kn_match = kn_raw * (E_FEM / E_eff_raw)!
    c2_raw = float(jbr["wave_speeds"]["c2_primary_M1a_M1b_std_lp80k_m_s"])
    E2_eff_raw = rho_eff_int_meas * (c2_raw ** 2)
    kn_raw = 0.5 * math.pi * R_SPHERE * E_FEM
    kt_raw = 0.4 * kn_raw
    scale_k = E_FEM / E2_eff_raw
    kn_match = kn_raw * scale_k
    kt_match = kt_raw * scale_k  # exact same ratio -> kt_match / kn_match == 0.400000000000

    return {
        "m_meas_raw_kg": m_meas_kg,
        "v_meas_m3": v_meas_m3,
        "rho_eff_int_raw_kg_m3": rho_eff_int_meas,
        "phi_int_meas": phi_int_meas,
        "phi_int_theory": 0.635807,
        "phi_box_raw_not_used": float(jbr["mass_and_density"]["phi_box_measured"]),
        "rho0_match_kg_m3": rho0_match,
        "c1_meas_A_m_s": float(ja["measured_speeds"]["c1_primary_M1_M3_lp80k_m_s"]),
        "Z1_lw_meas_A_Pa_s_m": float(ja["measured_impedance_and_modulus"]["Z1_lw_Pa_s_m"]),
        "Z1_plat_meas_A_Pa_s_m": float(ja["measured_impedance_and_modulus"]["Z1_plateau_M1_Pa_s_m"]),
        "c2_raw_meas_m_s": c2_raw,
        "E2_eff_raw_Pa": E2_eff_raw,
        "E_target_FEM_Pa": E_FEM,
        "stiffness_scale_factor": scale_k,
        "kn_raw_N_m": kn_raw,
        "kt_raw_N_m": kt_raw,
        "kn_match_N_m": kn_match,
        "kt_match_N_m": kt_match,
        "kt_over_kn_match": kt_match / kn_match,
        "same_scale_kn_and_kt": True,
        "v_mode_unchanged": V_MODE,
    }


def main() -> None:
    mode = sys.argv[1]
    cal = compute_b_match_params()
    pts_b, pts_c, _ = build_frozen_master_hcp()

    if mode == "B_match":
        nodes_b_cap, elems_b_cap, _ = build_symmetric_tet_rod(0.000, +0.120)
        mon_b = {"load": +0.120, "CapMid": +0.060, "CapIface": 0.000}

        f_g200 = GATE200_DIR / "P0_B_match_gate200.inp"
        f_46k = FORMAL_DIR / "P0_B_match_dem.inp"

        write_custom_dem_inp(
            f_g200, "gate_200:B-match", nodes_b_cap, elems_b_cap, "cap_fem", mon_b, pts_b,
            cal["rho0_match_kg_m3"], cal["kn_match_N_m"], cal["kt_match_N_m"],
            STEPS_GATE200, mon_freq=1, vtk_freq=100,
        )
        write_custom_dem_inp(
            f_46k, "formal_46000:B-match", nodes_b_cap, elems_b_cap, "cap_fem", mon_b, pts_b,
            cal["rho0_match_kg_m3"], cal["kn_match_N_m"], cal["kt_match_N_m"],
            STEPS_FORMAL, mon_freq=5, vtk_freq=50,
        )

        rep_g200, coords_g200 = audit_single_deck(f_g200, expected_y_Load=+0.120, expected_y_iface=0.000, expected_len_fem=0.120, expected_len_dem=0.400)
        rep_46k, coords_46k = audit_single_deck(f_46k, expected_y_Load=+0.120, expected_y_iface=0.000, expected_len_fem=0.120, expected_len_dem=0.400)

        # Verify bit-identical particle coordinates to B-raw!
        d_braw = parse_inp_from_disk(FORMAL_DIR / "P0_B_raw_dem.inp")
        coords_braw = np.array([[p[0], p[1], p[2]] for p in d_braw["particles"]], dtype=np.float64)
        max_diff = float(np.max(np.abs(coords_46k - coords_braw)))
        assert max_diff == 0.0, f"B-match vs B-raw coord diff: {max_diff}"

        out = {
            "calibration": cal,
            "static_audit_gate200": rep_g200,
            "static_audit_formal46000": rep_46k,
            "coord_diff_vs_B_raw_m": max_diff,
        }
        (FORMAL_DIR / "static_audit_B_match.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
        print(json.dumps(out, indent=2, ensure_ascii=False))

    elif mode == "C_match":
        nodes_c_fem, elems_c_fem, _ = build_symmetric_tet_rod(-0.200, 0.000)
        mon_c = {"load": 0.000, "M1a": -0.060, "M1": -0.100, "M1b": -0.140, "M2m": -0.194, "IfaceFEM": -0.200}
        f_c_46k = FORMAL_DIR / "P0_C_match_coupled.inp"

        write_custom_dem_inp(
            f_c_46k, "formal_46000:C-match", nodes_c_fem, elems_c_fem, "rod_fem", mon_c, pts_c,
            cal["rho0_match_kg_m3"], cal["kn_match_N_m"], cal["kt_match_N_m"],
            STEPS_FORMAL, mon_freq=5, vtk_freq=50,
        )

        rep_c, coords_c_match = audit_single_deck(f_c_46k, expected_y_Load=0.000, expected_y_iface=-0.200, expected_len_fem=0.200, expected_len_dem=0.200)

        # Verify bit-identical *MaterialParticle line and sphere-by-sphere downstream coordinates against B-match!
        d_bmatch = parse_inp_from_disk(FORMAL_DIR / "P0_B_match_dem.inp")
        d_cmatch = parse_inp_from_disk(f_c_46k)
        d_craw = parse_inp_from_disk(FORMAL_DIR / "P0_C_raw_coupled.inp")

        assert d_bmatch["mat_particle"] == d_cmatch["mat_particle"], "MaterialParticle mismatch between B-match and C-match!"
        coords_bmatch = np.array([[p[0], p[1], p[2]] for p in d_bmatch["particles"]], dtype=np.float64)
        coords_craw = np.array([[p[0], p[1], p[2]] for p in d_craw["particles"]], dtype=np.float64)
        bmatch_down = coords_bmatch[coords_bmatch[:, 1] <= -0.200]
        diff_vs_bmatch = float(np.max(np.abs(bmatch_down - coords_c_match)))
        diff_vs_craw = float(np.max(np.abs(coords_craw - coords_c_match)))
        assert bmatch_down.shape == coords_c_match.shape and diff_vs_bmatch == 0.0 and diff_vs_craw == 0.0

        out = {
            "c_match_static_audit": rep_c,
            "material_particle_exact_line": d_cmatch["mat_particle"][0],
            "material_particle_identical_to_B_match": True,
            "downstream_sphere_count": len(coords_c_match),
            "max_coord_diff_vs_B_match_downstream_m": diff_vs_bmatch,
            "max_coord_diff_vs_C_raw_m": diff_vs_craw,
        }
        (FORMAL_DIR / "static_audit_C_match.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
        print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
