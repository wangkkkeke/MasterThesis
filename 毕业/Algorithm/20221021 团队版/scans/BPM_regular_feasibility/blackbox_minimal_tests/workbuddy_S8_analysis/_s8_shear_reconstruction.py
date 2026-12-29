# -*- coding: utf-8 -*-
"""
Case 4A-S8 READ-ONLY post-processing: reconstruct transverse particle force and
separate the axial (normal_force) projection from the tangential component.

Scope (strictly read-only on originals):
  - reads existing .inp / .vtk / .json / .md in the workspace
  - writes ONLY into ./workbuddy_S8_analysis/
  - does NOT launch any solver, does NOT modify any INP/VTK, does NOT create a case

Author: WorkBuddy handoff task (P0-P4)
"""
from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
S8 = ROOT / "out-case04A_two_particle_bond_shear_tau1e4_vsep4x_orf1"
S3 = ROOT / "out-case04A_two_particle_bond_break_sigT1e4_vsep4x_orf1"
S8_INP = ROOT / "case04A_two_particle_bond_shear_tau1e4_vsep4x_orf1.inp"
S3_INP = ROOT / "case04A_two_particle_bond_break_sigT1e4_vsep4x_orf1.inp"

R0 = 0.001                     # m, from ParticleElement / radius VTK scalar
KN_IN = 1.0e6                  # MaterialParticle kn (S8)
K_REF = KN_IN * math.pi * R0 / 2.0   # 1570.796... N/m, empirical from dyn-force audit
TAU_S = 1.0e4                  # Pa, S8 MaterialParticle
F_SHEAR_CRIT = TAU_S * math.pi * R0 ** 2   # 0.0314159... N  (CANDIDATE only)


# --------------------------------------------------------------------------- #
# VTK parser (no field-name guessing: field names are read from the file)
# --------------------------------------------------------------------------- #
def parse_vtk(path: Path) -> dict:
    lines = [l.strip() for l in path.read_text(encoding="utf-8", errors="ignore").splitlines()]
    d = {"scalars": {}, "vectors": {}, "field_names": []}
    i = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("TimeValue"):
            d["t"] = float(lines[i + 1]); i += 2; continue
        if L.startswith("STEP"):
            d["step"] = int(float(lines[i + 1])); i += 2; continue
        if L.startswith("POINTS"):
            n = int(L.split()[1]); i += 1
            d["points"] = [[float(x) for x in lines[i + k].split()] for k in range(n)]
            i += n; continue
        if L.startswith("LINES"):
            nc = int(L.split()[1]); i += 1
            d["lines"] = [[int(x) for x in lines[i + k].split()] for k in range(nc)]
            i += nc; continue
        if L.startswith("VERTICES"):
            nc = int(L.split()[1]); i += 1 + nc; continue
        if L.startswith("POINT_DATA"):
            d["n_point"] = int(L.split()[1]); i += 1; continue
        if L.startswith("CELL_DATA"):
            d["n_cell"] = int(L.split()[1]); i += 1; continue
        if L.startswith("SCALARS"):
            name = L.split()[1]
            d["field_names"].append(name)
            i += 1
            if i < len(lines) and lines[i].startswith("LOOKUP_TABLE"):
                i += 1
            vals = []
            while i < len(lines) and lines[i] and not lines[i][0].isalpha():
                vals.extend(float(x) for x in lines[i].split())
                i += 1
            d["scalars"][name] = vals
            continue
        if L.startswith("VECTORS"):
            name = L.split()[1]
            d["field_names"].append(name)
            i += 1
            nvec = d.get("n_point", d.get("n_cell"))
            vv = []
            for _ in range(nvec):
                vv.append([float(x) for x in lines[i].split()]); i += 1
            d["vectors"][name] = vv
            continue
        i += 1
    return d


def frame_map(outdir: Path, kind: str) -> dict:
    out = {}
    for p in (outdir / kind).glob("*.vtk"):
        m = re.search(r"-" + re.escape(kind) + r"-(\d+)\.vtk$", p.name)
        if m:
            out[int(m.group(1))] = p
    return out


def load_case(outdir: Path) -> dict:
    pm = frame_map(outdir, "dem-particles")
    bm = frame_map(outdir, "dem-bonds")
    if not (set(pm) == set(bm)):
        raise RuntimeError("particle/bond frame STEP sets differ")
    steps = sorted(pm)
    pars, bons = [], []
    for s in steps:
        p = parse_vtk(pm[s]); b = parse_vtk(bm[s])
        if p["step"] != s or b["step"] != s:
            raise RuntimeError(f"STEP/{p.name} mismatch at {s}")
        pars.append(p); bons.append(b)
    return {"steps": steps, "p": pars, "b": bons,
            "pm": pm, "bm": bm}


# --------------------------------------------------------------------------- #
# small stats helpers
# --------------------------------------------------------------------------- #
def corr(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if len(x) < 2 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def rms(x):
    x = np.asarray(x, float)
    return float(np.sqrt(np.mean(x * x))) if len(x) else float("nan")


def fit_ols(x, y, through_zero=False):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if through_zero:
        den = float(x @ x)
        if den == 0:
            return None
        a = float(x @ y / den)
        b = 0.0
    else:
        A = np.column_stack([x, np.ones_like(x)])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        a, b = float(coef[0]), float(coef[1])
    pred = a * x + b
    ss_res = float(((y - pred) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    return {"slope": a, "intercept": b,
            "r2": 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan"),
            "rms_resid": math.sqrt(ss_res / len(y)), "n": int(len(y))}


def fit_2var(x1, x2, y):
    X = np.column_stack([x1, x2, np.ones_like(y)])
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ coef
    ss_res = float(((y - pred) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    return {"a_x1": float(coef[0]), "a_x2": float(coef[1]), "c": float(coef[2]),
            "r2": 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan"),
            "rms_resid": math.sqrt(ss_res / len(y)), "n": int(len(y))}


# --------------------------------------------------------------------------- #
# P0: inventory + validation
# --------------------------------------------------------------------------- #
def inventory():
    s8 = load_case(S8)
    s3 = load_case(S3)
    steps = s8["steps"]

    inv = {
        "s8_outdir": str(S8.name), "s3_outdir": str(S3.name),
        "s8_inp": S8_INP.name, "s3_inp": S3_INP.name,
        "s8_frames_particles": len(s8["pm"]), "s8_frames_bonds": len(s8["bm"]),
        "s3_frames_particles": len(s3["pm"]), "s3_frames_bonds": len(s3["bm"]),
        "step_min": min(steps), "step_max": max(steps),
        "steps_contiguous": steps == list(range(min(steps), max(steps) + 1)),
        "particle_field_names_all_frames": sorted({f for p in s8["p"] for f in p["field_names"]}),
        "bond_field_names_all_frames": sorted({f for b in s8["b"] for f in b["field_names"]}),
        "mass_values_unique": sorted({v for p in s8["p"] for v in p["scalars"]["mass"]}),
        "radius_values_unique": sorted({v for p in s8["p"] for v in p["scalars"]["radius"]}),
        "n_points_per_frame": sorted({len(p["points"]) for p in s8["p"]}),
        "n_bonds_per_frame": sorted({len(b["lines"]) for b in s8["b"]}),
        "broken_values": sorted({v for b in s8["b"] for v in b["scalars"]["broken"]}),
        "shear_force_field_present": any("shear" in f.lower() for b in s8["b"] for f in b["field_names"]),
        "angular_velocity_field_present": any(
            ("omega" in f.lower() or "angular" in f.lower() or "rot" in f.lower())
            for p in s8["p"] for f in p["field_names"]),
        "particle_force_field_present": any(
            ("force" in f.lower()) for p in s8["p"] for f in p["field_names"]),
    }
    ts = np.array([p["t"] for p in s8["p"]], float)
    dts = np.diff(ts)
    inv["time"] = {
        "t_first": float(ts[0]), "t_last": float(ts[-1]),
        "dt_min": float(dts.min()), "dt_max": float(dts.max()),
        "dt_mean": float(dts.mean()), "dt_std": float(dts.std()),
        "dt_rel_spread": float((dts.max() - dts.min()) / dts.mean()),
        "dt_from_z_time_step_dat": 1.0e-7,
        "dt_constant_within": bool((dts.max() - dts.min()) / dts.mean() < 1e-8),
        "diff_uses_actual_timestamps": True,
    }
    # particle identity: point index 0/1 and the sign of x, vy over all frames
    inv["particle_identity"] = {
        "id_basis": "POINT index (0/1) in dem-particles VTK; no explicit ID field",
        "p0_x_all_negative": all(p["points"][0][0] < 0 for p in s8["p"]),
        "p1_x_all_positive": all(p["points"][1][0] > 0 for p in s8["p"]),
        "p0_vy_all_negative": all(p["vectors"]["velocity"][0][1] < 0 for p in s8["p"]),
        "p1_vy_all_positive": all(p["vectors"]["velocity"][1][1] > 0 for p in s8["p"]),
        "p0_step1": s8["p"][0]["points"][0], "p1_step1": s8["p"][0]["points"][1],
        "p0_step1_vel": s8["p"][0]["vectors"]["velocity"][0],
        "p1_step1_vel": s8["p"][0]["vectors"]["velocity"][1],
        "bond_p0_step1": s8["b"][0]["points"][0], "bond_p1_step1": s8["b"][0]["points"][1],
        "note": "dem-bonds POINTS are in REVERSED order (bond p0 = particle at +x). "
                "Bond axis is therefore computed from dem-particles positions only.",
    }
    inv["threshold"] = {"tau_s_Pa": TAU_S, "r_m": R0,
                        "F_shear_crit_N": F_SHEAR_CRIT,
                        "formula": "tau_s * pi * r^2 (CANDIDATE, not verified)"}
    return inv, s8, s3


# --------------------------------------------------------------------------- #
# P2 preparation: calibrate normal_force SIGN on the S3 tensile case
# --------------------------------------------------------------------------- #
def calibrate_sign_s3(s3):
    P, B = s3["p"], s3["b"]
    n = len(P)
    rows = []
    for i in range(1, n - 1):
        dt = P[i + 1]["t"] - P[i - 1]["t"]
        v1x_prev = P[i - 1]["vectors"]["velocity"][0][0]
        v1x_next = P[i + 1]["vectors"]["velocity"][0][0]
        v2x_prev = P[i - 1]["vectors"]["velocity"][1][0]
        v2x_next = P[i + 1]["vectors"]["velocity"][1][0]
        m1 = P[i]["scalars"]["mass"][0]; m2 = P[i]["scalars"]["mass"][1]
        a1x = (v1x_next - v1x_prev) / dt
        a2x = (v2x_next - v2x_prev) / dt
        rows.append({"step": P[i]["step"], "t": P[i]["t"],
                     "F1x": m1 * a1x, "F2x": m2 * a2x,
                     "Fn": B[i]["scalars"]["normal_force"][0],
                     "broken": B[i]["scalars"]["broken"][0]})
    intact = [r for r in rows if r["broken"] == 0 and abs(r["Fn"]) > 1e-4]
    F1x = [r["F1x"] for r in intact]; F2x = [r["F2x"] for r in intact]
    Fn = [r["Fn"] for r in intact]
    out = {
        "n_dyn_frames": len(rows),
        "n_intact_Fn_gt_1e-4": len(intact),
        "corr_F1x_vs_Fn": corr(F1x, Fn),
        "corr_F2x_vs_minusFn": corr(F2x, [-v for v in Fn]),
        "rms_F1x_minus_Fn": rms([a - b for a, b in zip(F1x, Fn)]),
        "rms_F2x_plus_Fn": rms([a + b for a, b in zip(F2x, Fn)]),
        "rms_F1x_plus_F2x": rms([a + b for a, b in zip(F1x, F2x)]),
        "mean_ratio_F1x_over_Fn": float(np.mean([a / b for a, b in zip(F1x, Fn)])),
        "mean_ratio_F2x_over_minusFn": float(np.mean([a / (-b) for a, b in zip(F2x, Fn)])),
        "branch_A_rms_axial_residual": rms([a + b for a, b in zip(F2x, Fn)]),
        "branch_B_rms_axial_residual": rms([a - b for a, b in zip(F2x, Fn)]),
        "first_rows": rows[:3], "sample_rows": rows[400:403],
    }
    branch_A_better = out["rms_F2x_plus_Fn"] < out["branch_B_rms_axial_residual"]
    out["branch_A_supported_by_S3"] = bool(branch_A_better)
    out["sign_conclusion"] = (
        "Fn>0 = TENSION; force on particle 2 = -Fn*n, force on particle 1 = +Fn*n"
        if branch_A_better else
        "OPPOSITE convention: force on particle 2 = +Fn*n (S3 data favours branch B)"
    )
    return out


# --------------------------------------------------------------------------- #
# P1-P3: S8 reconstruction
# --------------------------------------------------------------------------- #
def reconstruct(s8):
    P, B = s8["p"], s8["b"]
    n = len(P)
    p0 = np.array(P[0]["points"][1], float) - np.array(P[0]["points"][0], float)
    d0 = float(np.linalg.norm(p0))
    m1 = P[0]["scalars"]["mass"][0]; m2 = P[0]["scalars"]["mass"][1]
    mu = m1 * m2 / (m1 + m2)

    base = []
    for i in range(n):
        p = P[i]; b = B[i]
        x1 = np.array(p["points"][0], float); x2 = np.array(p["points"][1], float)
        v1 = np.array(p["vectors"]["velocity"][0], float)
        v2 = np.array(p["vectors"]["velocity"][1], float)
        r = x2 - x1
        d = float(np.linalg.norm(r))
        nhat = r / d
        # tangential unit vector: perpendicular to n in xy-plane, +y side
        that = np.array([-nhat[1], nhat[0], 0.0])
        that /= np.linalg.norm(that)
        Delta = r - p0                      # relative displacement from step-1 geometry
        base.append({
            "step": p["step"], "t": p["t"], "x1": x1, "x2": x2,
            "v1": v1, "v2": v2, "r": r, "d": d, "nhat": nhat, "that": that,
            "delta": d - 2 * R0, "dx": Delta[0], "dy": Delta[1],
            "Delta_t": float(Delta @ that), "Delta_n": float(Delta @ nhat),
            "v_rel": v2 - v1,
            "Fn": b["scalars"]["normal_force"][0],
            "broken": int(b["scalars"]["broken"][0]),
            "n_bonds": len(b["lines"]),
            "KE": 0.5 * m1 * float(v1 @ v1) + 0.5 * m2 * float(v2 @ v2),
        })

    rows = []
    for i in range(n):
        b = base[i]
        rec = dict(b)
        if 0 < i < n - 1:
            dt = base[i + 1]["t"] - base[i - 1]["t"]      # actual timestamps
            a1 = (base[i + 1]["v1"] - base[i - 1]["v1"]) / dt
            a2 = (base[i + 1]["v2"] - base[i - 1]["v2"]) / dt
            a_rel = a2 - a1
            F1 = m1 * a1; F2 = m2 * a2
            Fy_pair = mu * a_rel[1]          # = F2_y under momentum closure
            Fn_vec_2_A = -b["Fn"] * b["nhat"]      # branch A: Fn>0 tension
            Fn_vec_2_B = +b["Fn"] * b["nhat"]      # branch B: opposite sign
            Ft_A = F2 - Fn_vec_2_A
            Ft_B = F2 - Fn_vec_2_B
            rec.update({
                "a1": a1, "a2": a2, "a_rel": a_rel, "F1": F1, "F2": F2,
                "Fy_pair": Fy_pair, "Fsum": F1 + F2,
                "Fn_vec2_A": Fn_vec_2_A, "Fn_vec2_B": Fn_vec_2_B,
                "Ft_vec_A": Ft_A, "Ft_vec_B": Ft_B,
                "Ft_A": float(Ft_A @ b["that"]), "Ft_B": float(Ft_B @ b["that"]),
                "Ft_direct": float(F2 @ b["that"]),
                "F2_n": float(F2 @ b["nhat"]),
                "axial_res_A": float(F2 @ b["nhat"]) + b["Fn"],
                "axial_res_B": float(F2 @ b["nhat"]) - b["Fn"],
                "Ft_A_n": float(Ft_A @ b["nhat"]),
                "Ft_B_n": float(Ft_B @ b["nhat"]),
                "is_interior": True,
            })
        else:
            rec["is_interior"] = False
        rows.append(rec)

    dyn = [r for r in rows if r["is_interior"]]     # boundary frames excluded
    return {"rows": rows, "dyn": dyn, "m1": m1, "m2": m2, "mu": mu,
            "d0": d0, "K_REF": K_REF}


def statistics(rec, calib):
    dyn = rec["dyn"]
    steps = np.array([r["step"] for r in dyn])
    Fy_pair = np.array([r["Fy_pair"] for r in dyn])       # = F2_y
    F1y = np.array([r["F1"][1] for r in dyn])
    F2y = np.array([r["F2"][1] for r in dyn])
    Ft = np.array([r["Ft_direct"] for r in dyn])          # sign-invariant tangential comp.
    Fn = np.array([r["Fn"] for r in dyn])
    dy = np.array([r["dy"] for r in dyn])
    Delta_t = np.array([r["Delta_t"] for r in dyn])
    vrel_y = np.array([r["v_rel"][1] for r in dyn])
    delta = np.array([r["delta"] for r in dyn])
    Fsum = np.array([r["Fsum"] for r in dyn])
    KE = np.array([r["KE"] for r in rec["rows"]])

    def at(arr, idx):
        return {"step": int(steps[idx]), "t_s": float(dyn[idx]["t"]),
                "value": float(arr[idx])}

    imax_Ft = int(np.argmax(np.abs(Ft)))
    imax_Fy = int(np.argmax(np.abs(Fy_pair)))
    imax_Fn = int(np.argmax(np.abs(Fn)))
    imax_dy = int(np.argmax(np.abs(dy)))

    # elastic / viscous / mixed fits for the tangential residual
    fit_elastic = fit_ols(Delta_t, Ft)
    fit_elastic0 = fit_ols(Delta_t, Ft, through_zero=True)
    fit_viscous = fit_ols(vrel_y, Ft)
    fit_mixed = fit_2var(Delta_t, vrel_y, Ft)

    # work / energy closure, using midpoint velocities from consecutive frames
    allrows = rec["rows"]
    W = 0.0
    for i in range(len(allrows) - 1):
        v_rel_mid = 0.5 * (allrows[i]["v_rel"] + allrows[i + 1]["v_rel"])
        if allrows[i]["is_interior"]:
            F2_i = allrows[i]["F2"]
        else:
            # boundary: use nearest interior frame force (only affects 1 interval)
            F2_i = allrows[1]["F2"] if i == 0 else allrows[-2]["F2"]
        W += float(F2_i @ v_rel_mid) * (allrows[i + 1]["t"] - allrows[i]["t"])
    dKE = float(KE[-1] - KE[0])

    stats = {
        "n_total_frames": len(allrows),
        "n_dynamic_frames": len(dyn),
        "interior_step_range": [int(steps[0]), int(steps[-1])],
        "mass_kg": {"m1": rec["m1"], "m2": rec["m2"], "mu": rec["mu"]},
        "threshold_N": F_SHEAR_CRIT,
        "peak": {
            "max_abs_Fy_pair_N": at(Fy_pair, imax_Fy),
            "max_abs_Fy_pair_step_dy_m": float(dy[imax_Fy]),
            "max_abs_F1y_N": float(np.max(np.abs(F1y))),
            "max_abs_F2y_N": float(np.max(np.abs(F2y))),
            "max_abs_tangential_N": at(Ft, imax_Ft),
            "max_abs_tangential_step_dy_m": float(dy[imax_Ft]),
            "max_abs_tangential_step_Delta_t_m": float(Delta_t[imax_Ft]),
            "max_abs_tangential_step_v_rel_y": float(vrel_y[imax_Ft]),
            "max_abs_tangential_step_Fn_N": float(Fn[imax_Ft]),
            "max_abs_tangential_step_broken": int(dyn[imax_Ft]["broken"]),
            "max_abs_tangential_over_threshold": float(abs(Ft[imax_Ft]) / F_SHEAR_CRIT),
            "max_abs_Fn_N": at(Fn, imax_Fn),
            "max_abs_dy_m": at(dy, imax_dy),
        },
        "transverse_force_y_N": {
            "Fy_pair_first": float(Fy_pair[0]), "Fy_pair_last": float(Fy_pair[-1]),
            "Fy_pair_min": float(Fy_pair.min()), "Fy_pair_max": float(Fy_pair.max()),
            "F2y_min": float(F2y.min()), "F2y_max": float(F2y.max()),
        },
        "tangential_component_N": {
            "Ft_first": float(Ft[0]), "Ft_last": float(Ft[-1]),
            "Ft_min": float(Ft.min()), "Ft_max": float(Ft.max()),
            "sign_negative_fraction": float(np.mean(Ft < 0)),
        },
        "normal_force_N": {
            "Fn_min": float(Fn.min()), "Fn_max": float(Fn.max()),
            "delta_max_m": float(delta.max()),
            "Fn_over_delta_at_max_delta": float(Fn[imax_dy] / delta[imax_dy]) if delta[imax_dy] else None,
            "K_REF_empirical_N_per_m": K_REF,
            "fit_Fn_vs_delta_through0": fit_ols(delta, Fn, through_zero=True),
            "fit_Fn_vs_delta": fit_ols(delta, Fn),
            "corr_Fn_delta": corr(delta, Fn),
        },
        "closure": {
            "rms_Fsum_x_N": rms([f[0] for f in Fsum]),
            "rms_Fsum_y_N": rms([f[1] for f in Fsum]),
            "max_abs_Fsum_y_N": float(np.max(np.abs(Fsum[:, 1]))),
            "max_abs_Fsum_x_N": float(np.max(np.abs(Fsum[:, 0]))),
            "rms_Fy_pair_minus_F2y_N": rms(Fy_pair - F2y),
        },
        "axial_sign_branch": {
            "branch_A": "Fn>0 = tension; F_n,on_p2 = -Fn*n",
            "branch_B": "Fn>0 = compression / opposite; F_n,on_p2 = +Fn*n",
            "rms_axial_residual_A_N": rms([r["axial_res_A"] for r in dyn]),
            "rms_axial_residual_B_N": rms([r["axial_res_B"] for r in dyn]),
            "corr_F2n_vs_minusFn": corr([r["F2_n"] for r in dyn], [-r["Fn"] for r in dyn]),
            "corr_F2n_vs_plusFn": corr([r["F2_n"] for r in dyn], [r["Fn"] for r in dyn]),
            "Ft_direct_sign_invariant": True,
            "note": "F_t along t_hat is identical in both branches because Fn acts along n only.",
            "s3_calibration": calib["sign_conclusion"],
            "s3_rms_F2x_plus_Fn": calib["rms_F2x_plus_Fn"],
            "s3_rms_F2x_minus_Fn": calib["branch_B_rms_axial_residual"],
        },
        "tangential_model_fits": {
            "elastic_Ft_vs_Delta_t": fit_elastic,
            "elastic_through0": fit_elastic0,
            "viscous_Ft_vs_v_rel_y": fit_viscous,
            "mixed_Ft_vs_Delta_t_and_v_rel_y": fit_mixed,
            "corr_Ft_Delta_t": corr(Delta_t, Ft),
            "corr_Ft_v_rel_y": corr(vrel_y, Ft),
            "apparent_tangential_stiffness_N_per_m": (
                -fit_elastic0["slope"] if fit_elastic0 else None),
        },
        "energy": {
            "KE_first_J": float(KE[0]), "KE_last_J": float(KE[-1]),
            "dKE_J": dKE, "work_of_F2_on_v_rel_J": W,
            "work_minus_dKE_J": W - dKE,
            "elastic_PE_if_fit_elastic_J": (
                0.5 * (-fit_elastic0["slope"]) * float(Delta_t[-1] ** 2)
                if fit_elastic0 else None),
        },
        "broken": {
            "all_frames_zero": all(r["broken"] == 0 for r in allrows),
            "first_broken_step": next((r["step"] for r in allrows if r["broken"] != 0), None),
            "n_bonds_set": sorted({r["n_bonds"] for r in allrows}),
        },
        "kinematics": {
            "v_rel_y_first": float(vrel_y[0]), "v_rel_y_last": float(vrel_y[-1]),
            "v_rel_x_first": float(dyn[0]["v_rel"][0]),
            "v_rel_x_last": float(dyn[-1]["v_rel"][0]),
            "dy_first_m": float(dy[0]), "dy_last_m": float(dy[-1]),
            "dist_last_m": float(allrows[-1]["d"]),
            "dist_first_m": rec["d0"],
            "bond_axis_n_last": [float(x) for x in allrows[-1]["nhat"]],
            "bond_axis_t_last": [float(x) for x in allrows[-1]["that"]],
            "bond_axis_tilt_deg_last": float(math.degrees(math.atan2(
                allrows[-1]["nhat"][1], allrows[-1]["nhat"][0]))),
        },
    }
    return stats


# --------------------------------------------------------------------------- #
# SUPPLEMENTARY DIAGNOSTIC (MODEL-DEPENDENT INFERENCE, clearly labelled)
# Fit v_rel_y(t) = c0 + c1*cos(w t) + c2*sin(w t).
# This is a KINEMATIC fit (observation-level).  Any mechanical interpretation
# (rolling/rotational DOF, spring stiffness) is an INFERENCE, not source code.
# --------------------------------------------------------------------------- #
def harmonic_diagnostics(rec):
    dyn = rec["dyn"]
    t = np.array([r["t"] for r in dyn], float) - dyn[0]["t"]
    u = np.array([r["v_rel"][1] for r in dyn], float)      # v_rel_y = u'
    m = rec["m1"]; mu = rec["mu"]

    def best_at(w):
        X = np.column_stack([np.ones_like(t), np.cos(w * t), np.sin(w * t)])
        coef, *_ = np.linalg.lstsq(X, u, rcond=None)
        res = u - X @ coef
        return float(res @ res), coef

    best = None
    for w in np.linspace(10000.0, 60000.0, 2001):
        sse, coef = best_at(w)
        if best is None or sse < best[0]:
            best = (sse, w, coef)
    for w in np.linspace(best[1] - 20.0, best[1] + 20.0, 401):
        sse, coef = best_at(w)
        if sse < best[0]:
            best = (sse, w, coef)

    sse, w, coef = best
    c0, c1, c2 = [float(v) for v in coef]
    fit = c0 + c1 * np.cos(w * t) + c2 * np.sin(w * t)
    ss_tot = float(((u - u.mean()) ** 2).sum())
    v0_model = c0 + c1                      # u'(0)
    drift_ratio = c0 / v0_model
    k_implied = w * w * m / 7.0            # only under 2-DOF solid-sphere model

    # model-dependent rotational energy partition
    # s' = (7/2) u' - (5/2) v0 ;  s(0)=0 ;  q' = (5/2)(v0-u')
    s_prime = 3.5 * fit - 2.5 * v0_model
    s = np.concatenate([[0.0], np.cumsum(0.5 * (s_prime[1:] + s_prime[:-1]) * np.diff(t))])
    PE = 0.5 * k_implied * s[-1] ** 2
    q_prime = 2.5 * (v0_model - fit[-1])   # = r*(theta1'+theta2')
    theta_dot = q_prime / (2.0 * R0)       # each sphere, equal split
    I = 0.4 * m * R0 ** 2                  # solid sphere, (2/5) m r^2
    KE_rot = I * theta_dot ** 2            # 2 * (1/2 I theta_dot^2)
    KE0 = rec["rows"][0]["KE"]; KE1 = rec["rows"][-1]["KE"]

    return {
        "label": "MODEL-DEPENDENT INFERENCE - not a verified solver formula",
        "kinematic_fit": {
            "model": "v_rel_y(t) = c0 + c1*cos(w*t) + c2*sin(w*t)",
            "omega_rad_s": w, "period_s": 2 * math.pi / w,
            "quarter_period_step": math.pi / (2 * w) / 1e-7,
            "c0_drift_m_s": c0, "c1": c1, "c2": c2,
            "amplitude_m_s": math.hypot(c1, c2),
            "v0_model_m_s": v0_model, "v0_observed_step1_m_s": float(rec["rows"][0]["v_rel"][1]),
            "r2": 1.0 - sse / ss_tot, "rms_resid_m_s": math.sqrt(sse / len(t)),
            "drift_over_v0": drift_ratio,
            "ratio_5_over_7": 5.0 / 7.0,
            "rel_diff_vs_5_over_7": abs(drift_ratio - 5.0 / 7.0) / (5.0 / 7.0),
        },
        "mechanical_inference": {
            "assumption": "two free solid spheres, I=(2/5)m r^2, tangential contact spring, "
                          "one zero-frequency rolling mode + one oscillatory slip mode",
            "omega2_equals_7k_over_m": True,
            "k_implied_N_per_m": k_implied,
            "K_REF_kn_pi_r_over_2_N_per_m": K_REF,
            "k_implied_over_K_REF": k_implied / K_REF,
            "note": "The 7/... factor and the 5/7 drift ratio are consequences of the ASSUMED "
                    "rotational inertia, NOT measured from VTK (no angular-velocity field).",
        },
        "energy_partition_inferred": {
            "KE_trans_initial_J": float(KE0), "KE_trans_final_J": float(KE1),
            "KE_trans_loss_J": float(KE0 - KE1),
            "KE_rotational_inferred_J": float(KE_rot),
            "elastic_PE_inferred_J": float(PE),
            "sum_final_plus_storage_J": float(KE1 + KE_rot + PE),
            "balance_residual_J": float(KE0 - (KE1 + KE_rot + PE)),
            "balance_rel_to_KE0": float((KE0 - (KE1 + KE_rot + PE)) / KE0),
        },
        "predicted_F_t_amplitude_N": float(mu * math.hypot(c1, c2) * w),
        "observed_max_abs_F_t_N": float(np.max(np.abs([r["Ft_direct"] for r in dyn]))),
    }


# --------------------------------------------------------------------------- #
# CSV
# --------------------------------------------------------------------------- #
FIELDS = [
    "step", "t_s", "broken", "n_bonds", "Fn_N",
    "x1_x", "x1_y", "x2_x", "x2_y", "dx_m", "dy_m", "dist_m", "delta_m",
    "n_x", "n_y", "t_x", "t_y", "Delta_n_m", "Delta_t_m",
    "v1_x", "v1_y", "v2_x", "v2_y", "v_rel_x", "v_rel_y", "KE_J",
    "a1_x", "a1_y", "a2_x", "a2_y", "a_rel_x", "a_rel_y",
    "F1_x_N", "F1_y_N", "F2_x_N", "F2_y_N", "Fy_pair_N", "Fsum_x_N", "Fsum_y_N",
    "F_n_on_p2_A_x_N", "F_n_on_p2_A_y_N",
    "F_n_on_p2_B_x_N", "F_n_on_p2_B_y_N",
    "F_t_vec_A_x_N", "F_t_vec_A_y_N", "F_t_A_N",
    "F_t_vec_B_x_N", "F_t_vec_B_y_N", "F_t_B_N",
    "F_t_direct_N", "F2_n_N", "axial_res_A_N", "axial_res_B_N",
    "Ft_A_n_N", "Ft_B_n_N", "is_interior",
]


def write_csv(rec, path: Path):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        for r in rec["rows"]:
            row = {
                "step": r["step"], "t_s": r["t"], "broken": r["broken"],
                "n_bonds": r["n_bonds"], "Fn_N": r["Fn"],
                "x1_x": r["x1"][0], "x1_y": r["x1"][1],
                "x2_x": r["x2"][0], "x2_y": r["x2"][1],
                "dx_m": r["dx"], "dy_m": r["dy"], "dist_m": r["d"], "delta_m": r["delta"],
                "n_x": r["nhat"][0], "n_y": r["nhat"][1],
                "t_x": r["that"][0], "t_y": r["that"][1],
                "Delta_n_m": r["Delta_n"], "Delta_t_m": r["Delta_t"],
                "v1_x": r["v1"][0], "v1_y": r["v1"][1],
                "v2_x": r["v2"][0], "v2_y": r["v2"][1],
                "v_rel_x": r["v_rel"][0], "v_rel_y": r["v_rel"][1], "KE_J": r["KE"],
                "is_interior": int(r["is_interior"]),
            }
            if r["is_interior"]:
                row.update({
                    "a1_x": r["a1"][0], "a1_y": r["a1"][1],
                    "a2_x": r["a2"][0], "a2_y": r["a2"][1],
                    "a_rel_x": r["a_rel"][0], "a_rel_y": r["a_rel"][1],
                    "F1_x_N": r["F1"][0], "F1_y_N": r["F1"][1],
                    "F2_x_N": r["F2"][0], "F2_y_N": r["F2"][1],
                    "Fy_pair_N": r["Fy_pair"],
                    "Fsum_x_N": r["Fsum"][0], "Fsum_y_N": r["Fsum"][1],
                    "F_n_on_p2_A_x_N": r["Fn_vec2_A"][0], "F_n_on_p2_A_y_N": r["Fn_vec2_A"][1],
                    "F_n_on_p2_B_x_N": r["Fn_vec2_B"][0], "F_n_on_p2_B_y_N": r["Fn_vec2_B"][1],
                    "F_t_vec_A_x_N": r["Ft_vec_A"][0], "F_t_vec_A_y_N": r["Ft_vec_A"][1],
                    "F_t_A_N": r["Ft_A"],
                    "F_t_vec_B_x_N": r["Ft_vec_B"][0], "F_t_vec_B_y_N": r["Ft_vec_B"][1],
                    "F_t_B_N": r["Ft_B"],
                    "F_t_direct_N": r["Ft_direct"], "F2_n_N": r["F2_n"],
                    "axial_res_A_N": r["axial_res_A"], "axial_res_B_N": r["axial_res_B"],
                    "Ft_A_n_N": r["Ft_A_n"], "Ft_B_n_N": r["Ft_B_n"],
                })
            w.writerow(row)


# --------------------------------------------------------------------------- #
# Figures
# --------------------------------------------------------------------------- #
def make_figures(rec, stats, harm, outdir: Path):
    allrows = rec["rows"]; dyn = rec["dyn"]
    st = [r["step"] for r in allrows]; tt = [r["t"] * 1e6 for r in allrows]  # micro-second
    dst = [r["step"] for r in dyn]
    Fy = [r["Fy_pair"] for r in dyn]
    F1y = [r["F1"][1] for r in dyn]; F2y = [r["F2"][1] for r in dyn]
    Ft = [r["Ft_direct"] for r in dyn]
    Fn = [r["Fn"] for r in allrows]
    dy_um = [r["dy"] * 1e6 for r in dyn]
    Dt_um = [r["Delta_t"] * 1e6 for r in dyn]
    vry = [r["v_rel"][1] for r in dyn]
    broken = [r["broken"] for r in allrows]
    KE = [r["KE"] for r in allrows]
    crit = F_SHEAR_CRIT

    # 1) transverse net force vs step / time
    fig, ax = plt.subplots(2, 1, figsize=(9, 6.4), sharex=True)
    ax[0].plot(dst, F2y, lw=1.4, color="#1f4e9c", label="F2_y = mu*a_rel_y (p2)")
    ax[0].plot(dst, F1y, lw=1.0, ls="--", color="#c0392b", label="F1_y (p1)")
    ax[0].axhline(0, color="0.5", lw=0.7)
    ax[0].set_ylabel("net transverse force on particle (N)")
    ax[0].set_title("S8: reconstructed transverse particle force (interior frames only)")
    ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)
    ax[1].plot(dst, vry, lw=1.3, color="#2c7a4b", label="v_rel_y")
    ax[1].set_ylabel("v_rel_y (m/s)"); ax[1].set_xlabel("STEP  (t = step x 1e-7 s)")
    ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(outdir / "fig1_transverse_force_vs_step.png", dpi=150); plt.close(fig)

    # 2) tangential component vs transverse displacement
    fig, ax = plt.subplots(figsize=(8, 5.4))
    ax.plot(Dt_um, Ft, lw=1.3, color="#7b2cbf", label="F_t  (p2 net force, along t)")
    f = stats["tangential_model_fits"]["elastic_through0"]
    if f:
        xs = np.linspace(0, max(Dt_um), 100)
        ax.plot(xs, f["slope"] * xs * 1e-6, ls="--", lw=1.0, color="0.4",
                label="elastic fit k_t=%.1f N/m" % (-f["slope"]))
    ax.axhline(0, color="0.5", lw=0.7); ax.axvline(0, color="0.5", lw=0.7)
    ax.set_xlabel("relative tangential displacement Delta_t (um)")
    ax.set_ylabel("tangential component F_t (N)")
    ax.set_title("S8: tangential force component vs transverse offset")
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(outdir / "fig2_tangential_force_vs_displacement.png", dpi=150); plt.close(fig)

    # 3) normal_force vs tangential component
    fig, ax = plt.subplots(2, 1, figsize=(9, 6.4), sharex=True)
    ax[0].plot(st, Fn, lw=1.3, color="#c0392b", label="normal_force (bond VTK scalar, axial)")
    ax[0].set_ylabel("Fn (N)"); ax[0].grid(alpha=0.3); ax[0].legend(fontsize=8)
    ax[0].set_title("S8: normal_force vs tangential component (window maxima differ ~60x)")
    ax[1].plot(dst, np.abs(Ft), lw=1.3, color="#7b2cbf", label="|F_t| reconstructed")
    ax[1].axhline(crit, color="#e67e22", ls="--", lw=1.2,
                  label="candidate tau_s*pi*r^2 = %.5f N" % crit)
    ax[1].set_ylabel("|F_t| (N)"); ax[1].set_xlabel("STEP")
    ax[1].grid(alpha=0.3); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(outdir / "fig3_normal_vs_tangential.png", dpi=150); plt.close(fig)

    # 4) broken status overlay
    fig, ax = plt.subplots(figsize=(9, 4.6))
    ax.step(st, broken, where="post", color="#c0392b", lw=1.6, label="broken (bond VTK)")
    ax.set_ylim(-0.2, 1.4); ax.set_yticks([0, 1])
    ax.set_xlabel("STEP"); ax.set_ylabel("broken")
    ax.set_title("S8: broken flag stays 0 for all 1000 frames (no shear break in window)")
    imax = stats["peak"]["max_abs_tangential_N"]["step"]
    ax.axvline(imax, color="#7b2cbf", ls="--", lw=1.1,
               label="peak |F_t| at step %d" % imax)
    ax.legend(fontsize=8); ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(outdir / "fig4_broken_status.png", dpi=150); plt.close(fig)

    # 5) axial closure / sign branch
    fig, ax = plt.subplots(2, 1, figsize=(9, 6.4), sharex=True)
    f2n = [r["F2_n"] for r in dyn]
    ax[0].plot(dst, f2n, lw=1.3, color="#1f4e9c", label="F2 . n (reconstructed)")
    ax[0].plot(dst, [-r["Fn"] for r in dyn], lw=1.1, ls="--", color="#c0392b",
               label="-Fn (branch A: tension positive)")
    ax[0].plot(dst, [r["Fn"] for r in dyn], lw=1.0, ls=":", color="#2c7a4b",
               label="+Fn (branch B)")
    ax[0].set_ylabel("axial component (N)"); ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)
    ax[0].set_title("S8: axial force closure and normal_force sign check")
    ax[1].plot(dst, [r["axial_res_A"] for r in dyn], lw=1.2, color="#c0392b",
               label="residual branch A = F2.n + Fn")
    ax[1].plot(dst, [r["axial_res_B"] for r in dyn], lw=1.2, color="#2c7a4b",
               label="residual branch B = F2.n - Fn")
    ax[1].axhline(0, color="0.5", lw=0.7)
    ax[1].set_ylabel("residual (N)"); ax[1].set_xlabel("STEP")
    ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(outdir / "fig5_axial_closure_sign_branch.png", dpi=150); plt.close(fig)

    # 6) elastic vs viscous signature + energy
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4))
    ax[0].scatter(vry, Ft, s=5, color="#7b2cbf", alpha=0.6)
    fv = stats["tangential_model_fits"]["viscous_Ft_vs_v_rel_y"]
    if fv:
        xs = np.linspace(min(vry), max(vry), 100)
        ax[0].plot(xs, fv["slope"] * xs + fv["intercept"], color="0.3", lw=1.2,
                   label="linear fit R2=%.4f" % fv["r2"])
    ax[0].set_xlabel("v_rel_y (m/s)"); ax[0].set_ylabel("F_t (N)")
    ax[0].set_title("F_t vs relative velocity"); ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3)
    ax[1].plot(st, KE, lw=1.3, color="#1f4e9c")
    ax[1].set_xlabel("STEP"); ax[1].set_ylabel("translational KE (J)")
    ax[1].set_title("KE monotonic decrease (no rebound in window)")
    ax[1].grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(outdir / "fig6_viscous_signature_and_energy.png", dpi=150); plt.close(fig)

    # 7) supplementary harmonic-fit diagnostic (explicitly model dependent)
    kf = harm["kinematic_fit"]
    tt = np.array([r["t"] for r in dyn]) - dyn[0]["t"]
    fitv = kf["c0_drift_m_s"] + kf["c1"] * np.cos(kf["omega_rad_s"] * tt) \
           + kf["c2"] * np.sin(kf["omega_rad_s"] * tt)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.4))
    ax[0].plot(dst, vry, lw=1.4, color="#1f4e9c", label="v_rel_y (VTK)")
    ax[0].plot(dst, fitv, lw=1.2, ls="--", color="#e67e22",
               label="harmonic fit R2=%.5f" % kf["r2"])
    ax[0].axhline(kf["c0_drift_m_s"], color="0.5", ls=":", lw=1.0,
                  label="drift c0 = %.5f m/s" % kf["c0_drift_m_s"])
    ax[0].set_xlabel("STEP"); ax[0].set_ylabel("v_rel_y (m/s)")
    ax[0].set_title("Kinematic harmonic fit (observation-level)")
    ax[0].legend(fontsize=7); ax[0].grid(alpha=0.3)
    ep = harm["energy_partition_inferred"]
    labels = ["KE_trans\nfinal", "KE_rot\n(inferred)", "elastic PE\n(inferred)"]
    vals = [ep["KE_trans_final_J"], ep["KE_rotational_inferred_J"], ep["elastic_PE_inferred_J"]]
    ax[1].bar(labels, [v * 1e7 for v in vals], color=["#1f4e9c", "#7b2cbf", "#2c7a4b"])
    ax[1].axhline(ep["KE_trans_initial_J"] * 1e7, color="#c0392b", ls="--", lw=1.2,
                  label="initial KE_trans")
    ax[1].set_ylabel("energy (1e-7 J)")
    ax[1].set_title("Energy partition under ASSUMED rolling model")
    ax[1].legend(fontsize=7); ax[1].grid(alpha=0.3, axis="y")
    fig.tight_layout(); fig.savefig(outdir / "fig7_harmonic_fit_and_energy.png", dpi=150); plt.close(fig)


def main():
    inv, s8, s3 = inventory()
    calib = calibrate_sign_s3(s3)
    rec = reconstruct(s8)
    stats = statistics(rec, calib)
    harm = harmonic_diagnostics(rec)

    write_csv(rec, HERE / "s8_stepwise_reconstruction.csv")
    (HERE / "s8_data_inventory.json").write_text(
        json.dumps(inv, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    (HERE / "s8_s3_sign_calibration.json").write_text(
        json.dumps(calib, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    (HERE / "s8_summary.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    (HERE / "s8_harmonic_diagnostics.json").write_text(
        json.dumps(harm, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    make_figures(rec, stats, harm, HERE)

    print(json.dumps({
        "inventory": {k: inv[k] for k in
                      ["s8_frames_particles", "s8_frames_bonds", "particle_field_names_all_frames",
                       "bond_field_names_all_frames", "mass_values_unique", "broken_values",
                       "shear_force_field_present", "angular_velocity_field_present"]},
        "time": inv["time"],
        "s3_sign": {"rms_plus": calib["rms_F2x_plus_Fn"],
                    "rms_minus": calib["branch_B_rms_axial_residual"],
                    "conclusion": calib["sign_conclusion"]},
        "peak": stats["peak"],
        "closure": stats["closure"],
        "axial_sign_branch": stats["axial_sign_branch"],
        "fits": stats["tangential_model_fits"],
        "energy": stats["energy"],
        "broken": stats["broken"],
        "harmonic": harm,
    }, indent=2, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
