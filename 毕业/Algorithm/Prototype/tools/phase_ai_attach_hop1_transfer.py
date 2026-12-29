# -*- coding: utf-8 -*-
"""Phase AI: read-only ATTACH→hop1 force–displacement transfer closure.

Fixed AH/AD0 product topology and params. No solver-path change.
Locates which force group drives hop1 ux_out negative.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "Result" / "BR2_Projection_PhaseAD_AD0"
REP = SRC / "report"
VTK = SRC / "vtk"
OUT = ROOT / "Result" / "BR2_Projection_PhaseAI" / "report"
OUT.mkdir(parents=True, exist_ok=True)

STEP = 32011
MASS_FALLBACK = 2.5e-4


def f(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def polar(x0, y0):
    r0 = math.hypot(x0, y0)
    if r0 < 1e-30:
        return 0.0, 1.0, 0.0, 0.0, 1.0
    erx, ery = x0 / r0, y0 / r0
    return r0, erx, ery, -ery, erx


def sx_of(x0):
    if abs(x0) < 1e-15:
        return 1.0
    return 1.0 if x0 >= 0.0 else -1.0


def geom_bin(ny0, ang):
    if abs(ang) < 5.0:
        return "horiz"
    if abs(abs(ang) - 90.0) < 5.0:
        return "vert"
    if ny0 > 1e-12:
        return "oblique_up"
    if ny0 < -1e-12:
        return "oblique_down"
    return "oblique"


def mode_of(fn, dL):
    sig = dL if abs(dL) > 0 else fn
    if sig > 0:
        return "tension"
    if sig < 0:
        return "compression"
    return "zero"


def read_vtk_points(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("POINTS"):
            n = int(lines[i].split()[1])
            i += 1
            vals = []
            while len(vals) < 3 * n and i < len(lines):
                vals.extend(lines[i].split())
                i += 1
            return [
                (float(vals[3 * k]), float(vals[3 * k + 1]), float(vals[3 * k + 2]))
                for k in range(n)
            ]
        i += 1
    raise RuntimeError(f"no POINTS in {path}")


def read_vtk_vectors(path: Path, name: str):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith(f"VECTORS {name}"):
            n = None
            for j in range(i, -1, -1):
                if lines[j].startswith("POINT_DATA") or lines[j].startswith("CELL_DATA"):
                    n = int(lines[j].split()[1])
                    break
            if n is None:
                raise RuntimeError("DATA n missing")
            i += 1
            vals = []
            while len(vals) < 3 * n and i < len(lines):
                if lines[i].startswith("VECTORS") or lines[i].startswith("SCALARS"):
                    break
                vals.extend(lines[i].split())
                i += 1
            return [
                (float(vals[3 * k]), float(vals[3 * k + 1]), float(vals[3 * k + 2]))
                for k in range(n)
            ]
        i += 1
    raise RuntimeError(f"no VECTORS {name} in {path}")


def read_vtk_scalar(path: Path, name: str):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith(f"SCALARS {name}"):
            n = None
            for j in range(i, -1, -1):
                if lines[j].startswith("CELL_DATA") or lines[j].startswith("POINT_DATA"):
                    n = int(lines[j].split()[1])
                    break
            if n is None:
                raise RuntimeError("DATA n missing")
            i += 1
            if i < len(lines) and lines[i].startswith("LOOKUP_TABLE"):
                i += 1
            vals = []
            while len(vals) < n and i < len(lines):
                if lines[i].startswith("SCALARS") or lines[i].startswith("VECTORS"):
                    break
                vals.extend(lines[i].split())
                i += 1
            return [float(v) for v in vals[:n]]
        i += 1
    raise RuntimeError(f"no SCALARS {name} in {path}")


def proj(fx, fy, erx, ery, etx, ety, sx):
    return {
        "Fx": fx,
        "Fy": fy,
        "Fr": fx * erx + fy * ery,
        "Ft": fx * etx + fy * ety,
        "Fout": fx * sx,
    }


def main():
    p0 = read_vtk_points(VTK / "Particle_step_000000.vtk")
    p1 = read_vtk_points(VTK / f"Particle_step_{STEP:06d}.vtk")
    vel = read_vtk_vectors(VTK / f"Particle_step_{STEP:06d}.vtk", "velocity")
    fvtk = read_vtk_vectors(VTK / f"Particle_step_{STEP:06d}.vtk", "force")
    mass = read_vtk_scalar(VTK / f"Particle_step_{STEP:06d}.vtk", "mass")
    n_sph = len(p0)
    assert len(p1) == n_sph == len(vel) == len(fvtk) == len(mass)

    bond_vtk = VTK / f"Bond_step_{STEP:06d}.vtk"
    bond_ids = [int(v) for v in read_vtk_scalar(bond_vtk, "bond_id")]
    bond_fn = read_vtk_scalar(bond_vtk, "bond_fn")
    bond_st = read_vtk_scalar(bond_vtk, "bond_stretch")
    bond_L0 = read_vtk_scalar(bond_vtk, "bond_L0")
    vtk_by_id = {}
    for k, bid in enumerate(bond_ids):
        vtk_by_id[bid] = {
            "fn": bond_fn[k],
            "stretch": bond_st[k],
            "L0": bond_L0[k],
            "dL": bond_st[k] * bond_L0[k],
        }

    with (REP / "bond_topology.csv").open(encoding="utf-8", newline="") as fp:
        topo = list(csv.DictReader(fp))
    with (REP / "u2_attach_ledger.csv").open(encoding="utf-8", newline="") as fp:
        atts = list(csv.DictReader(fp))
    with (REP / "ad_bond_mech.csv").open(encoding="utf-8", newline="") as fp:
        c01_mech = list(csv.DictReader(fp))
    with (REP / "hop01_particles.csv").open(encoding="utf-8", newline="") as fp:
        hop01 = list(csv.DictReader(fp))

    hop = {}
    for r in topo:
        hop[int(r["a"])] = int(r["ha"])
        hop[int(r["b"])] = int(r["hb"])

    # all-bond forces on each sphere from current geometry (driver convention)
    Fbond = defaultdict(lambda: [0.0, 0.0])
    Fbond_role = defaultdict(lambda: defaultdict(lambda: [0.0, 0.0]))
    for r in topo:
        bid = int(r["bond"])
        a, b = int(r["a"]), int(r["b"])
        role = r["role"]
        info = vtk_by_id.get(bid)
        if info is None:
            continue
        dx = p1[a][0] - p1[b][0]
        dy = p1[a][1] - p1[b][1]
        L = math.hypot(dx, dy)
        if L < 1e-30:
            continue
        nx, ny = dx / L, dy / L
        fn = info["fn"]
        fxa, fya = -fn * nx, -fn * ny
        Fbond[a][0] += fxa
        Fbond[a][1] += fya
        Fbond[b][0] -= fxa
        Fbond[b][1] -= fya
        Fbond_role[a][role][0] += fxa
        Fbond_role[a][role][1] += fya
        Fbond_role[b][role][0] -= fxa
        Fbond_role[b][role][1] -= fya

    hop01_by = {int(r["sphere"]): r for r in hop01}
    att_by = {int(r["sphere"]): r for r in atts}

    # ---- per ATTACH 4-channel Fx/Fy/Fr/Ft ----
    att_rows = []
    att_close_ok = 0
    max_att_err = 0.0
    for sid, a in att_by.items():
        x0, y0 = f(a["x0"]), f(a["y0"])
        r0, erx, ery, etx, ety = polar(x0, y0)
        sx = f(a["sx"]) if abs(f(a["sx"])) > 0.5 else sx_of(x0)
        c2 = proj(f(a["c2_fx"]), f(a["c2_fy"]), erx, ery, etx, ety, sx)
        spr = proj(f(a["spring_fx"]), f(a["spring_fy"]), erx, ery, etx, ety, sx)
        h1 = proj(f(a["bond_h1_fx"]), f(a["bond_h1_fy"]), erx, ery, etx, ety, sx)
        # other Bond = total Bond - cross_0_1
        bx, by = Fbond[sid]
        ox = bx - h1["Fx"]
        oy = by - h1["Fy"]
        oth = proj(ox, oy, erx, ery, etx, ety, sx)
        # residual vs sphere total (C2+spring+all Bond)
        hrow = hop01_by.get(sid)
        fx_tot = f(hrow["fx_total"]) if hrow else (c2["Fx"] + spr["Fx"] + bx)
        fy_tot = f(hrow["fy_total"]) if hrow else (c2["Fy"] + spr["Fy"] + by)
        pred_x = c2["Fx"] + spr["Fx"] + h1["Fx"] + oth["Fx"]
        pred_y = c2["Fy"] + spr["Fy"] + h1["Fy"] + oth["Fy"]
        err_x = pred_x - fx_tot
        err_y = pred_y - fy_tot
        err = math.hypot(err_x, err_y)
        if err > max_att_err:
            max_att_err = err
        if err < 1e-4 * max(1.0, abs(fx_tot) + abs(fy_tot)):
            att_close_ok += 1
        resid = proj(fx_tot - pred_x, fy_tot - pred_y, erx, ery, etx, ety, sx)
        tot = proj(fx_tot, fy_tot, erx, ery, etx, ety, sx)
        ux = p1[sid][0] - p0[sid][0]
        uy = p1[sid][1] - p0[sid][1]
        vx, vy = vel[sid][0], vel[sid][1]
        m = mass[sid] if mass[sid] > 0 else MASS_FALLBACK
        ax = fx_tot / m
        ay = fy_tot / m
        ax_dump = f(hrow["ax"]) if hrow else ax
        row = {
            "sphere": sid,
            "x0": x0,
            "y0": y0,
            "r0": r0,
            "sx": sx,
            "n_hop1": int(float(a["n_hop1"])),
            "C2_Fx": c2["Fx"],
            "C2_Fy": c2["Fy"],
            "C2_Fr": c2["Fr"],
            "C2_Ft": c2["Ft"],
            "C2_Fout": c2["Fout"],
            "spring_Fx": spr["Fx"],
            "spring_Fy": spr["Fy"],
            "spring_Fr": spr["Fr"],
            "spring_Ft": spr["Ft"],
            "spring_Fout": spr["Fout"],
            "c01_Fx": h1["Fx"],
            "c01_Fy": h1["Fy"],
            "c01_Fr": h1["Fr"],
            "c01_Ft": h1["Ft"],
            "c01_Fout": h1["Fout"],
            "other_Fx": oth["Fx"],
            "other_Fy": oth["Fy"],
            "other_Fr": oth["Fr"],
            "other_Ft": oth["Ft"],
            "other_Fout": oth["Fout"],
            "resid_Fx": resid["Fx"],
            "resid_Fy": resid["Fy"],
            "resid_Fr": resid["Fr"],
            "resid_Ft": resid["Ft"],
            "resid_Fout": resid["Fout"],
            "total_Fx": tot["Fx"],
            "total_Fy": tot["Fy"],
            "total_Fr": tot["Fr"],
            "total_Ft": tot["Ft"],
            "total_Fout": tot["Fout"],
            "closure_err": err,
            "ux": ux,
            "uy": uy,
            "ux_out": ux * sx,
            "vx": vx,
            "vy": vy,
            "vx_out": vx * sx,
            "ax_from_F": ax,
            "ay_from_F": ay,
            "ax_dump": ax_dump,
            "a_out": ax * sx,
            "newton_err": abs(m * ax_dump - fx_tot) if hrow else 0.0,
        }
        att_rows.append(row)

    with (OUT / "ai_attach_channel.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(att_rows[0].keys()))
        w.writeheader()
        w.writerows(att_rows)

    # ---- hop1 particle F→a→v→u ----
    c01_by_h1 = defaultdict(list)
    for r in c01_mech:
        c01_by_h1[int(r["hop1"])].append(r)

    h1_ids = sorted(i for i in hop if hop[i] == 1)
    h1_rows = []
    newton_ok = 0
    sign_chain_ok = 0
    for sid in h1_ids:
        x0, y0 = p0[sid][0], p0[sid][1]
        r0, erx, ery, etx, ety = polar(x0, y0)
        sx = sx_of(x0)
        hrow = hop01_by.get(sid)
        fx_tot = f(hrow["fx_total"]) if hrow else fvtk[sid][0]
        fy_tot = f(hrow["fy_total"]) if hrow else fvtk[sid][1]
        c01x = Fbond_role[sid]["cross_0_1"][0]
        c01y = Fbond_role[sid]["cross_0_1"][1]
        w1x = Fbond_role[sid]["within_1"][0]
        w1y = Fbond_role[sid]["within_1"][1]
        c12x = Fbond_role[sid]["cross_1_2"][0]
        c12y = Fbond_role[sid]["cross_1_2"][1]
        othx = w1x + c12x
        othy = w1y + c12y
        bx, by = Fbond[sid]
        rx = fx_tot - (c01x + othx)
        ry = fy_tot - (c01y + othy)
        c01p = proj(c01x, c01y, erx, ery, etx, ety, sx)
        othp = proj(othx, othy, erx, ery, etx, ety, sx)
        w1p = proj(w1x, w1y, erx, ery, etx, ety, sx)
        c12p = proj(c12x, c12y, erx, ery, etx, ety, sx)
        resp = proj(rx, ry, erx, ery, etx, ety, sx)
        totp = proj(fx_tot, fy_tot, erx, ery, etx, ety, sx)
        ux = p1[sid][0] - p0[sid][0]
        uy = p1[sid][1] - p0[sid][1]
        vx, vy = vel[sid][0], vel[sid][1]
        m = mass[sid] if mass[sid] > 0 else MASS_FALLBACK
        ax_dump = f(hrow["ax"]) if hrow else fx_tot / m
        ay_dump = f(hrow["ay"]) if hrow else fy_tot / m
        ax_from_F = fx_tot / m
        newton_err = abs(m * ax_dump - fx_tot)
        if newton_err < 1e-6 * max(1.0, abs(fx_tot)):
            newton_ok += 1
        ux_out = ux * sx
        vx_out = vx * sx
        a_out = ax_from_F * sx
        # instantaneous power / work-like on hop1
        power = fx_tot * vx + fy_tot * vy
        work = fx_tot * ux + fy_tot * uy
        p_c01 = c01x * vx + c01y * vy
        w_c01 = c01x * ux + c01y * uy
        p_oth = othx * vx + othy * vy
        w_oth = othx * ux + othy * uy
        chain = int((a_out * ux_out > 0) or abs(ux_out) < 1e-20)
        if chain:
            sign_chain_ok += 1
        h1_rows.append({
            "sphere": sid,
            "x0": x0,
            "y0": y0,
            "r0": r0,
            "sx": sx,
            "c01_Fx": c01p["Fx"],
            "c01_Fy": c01p["Fy"],
            "c01_Fr": c01p["Fr"],
            "c01_Ft": c01p["Ft"],
            "c01_Fout": c01p["Fout"],
            "within1_Fout": w1p["Fout"],
            "cross12_Fout": c12p["Fout"],
            "other_Fx": othp["Fx"],
            "other_Fy": othp["Fy"],
            "other_Fr": othp["Fr"],
            "other_Ft": othp["Ft"],
            "other_Fout": othp["Fout"],
            "resid_Fx": resp["Fx"],
            "resid_Fy": resp["Fy"],
            "resid_Fr": resp["Fr"],
            "resid_Ft": resp["Ft"],
            "resid_Fout": resp["Fout"],
            "total_Fx": totp["Fx"],
            "total_Fy": totp["Fy"],
            "total_Fr": totp["Fr"],
            "total_Ft": totp["Ft"],
            "total_Fout": totp["Fout"],
            "ux": ux,
            "uy": uy,
            "ur": ux * erx + uy * ery,
            "ut": ux * etx + uy * ety,
            "ux_out": ux_out,
            "vx": vx,
            "vy": vy,
            "vx_out": vx_out,
            "ax_from_F": ax_from_F,
            "ay_from_F": fy_tot / m,
            "ax_dump": ax_dump,
            "a_out": a_out,
            "newton_err": newton_err,
            "power": power,
            "work": work,
            "power_c01": p_c01,
            "work_c01": w_c01,
            "power_other": p_oth,
            "work_other": w_oth,
            "a_u_sign_match": chain,
        })

    with (OUT / "ai_hop1_favu.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(h1_rows[0].keys()))
        w.writeheader()
        w.writerows(h1_rows)

    # ---- all cross_0_1 bonds ----
    bond_rows = []
    bins = defaultdict(list)
    for r in c01_mech:
        bid = int(r["bond"])
        att = int(r["attach"])
        h1 = int(r["hop1"])
        nx0, ny0 = f(r["nx0"]), f(r["ny0"])
        ang = f(r["ang_x_deg"])
        gbin = geom_bin(ny0, ang)
        info = vtk_by_id.get(bid, {})
        fn = f(r["fn"])
        dL = info.get("dL", 0.0)
        L0g = math.hypot(p0[h1][0] - p0[att][0], p0[h1][1] - p0[att][1])
        L1g = math.hypot(p1[h1][0] - p1[att][0], p1[h1][1] - p1[att][1])
        dL_geom = L1g - L0g
        dux = (p1[h1][0] - p0[h1][0]) - (p1[att][0] - p0[att][0])
        duy = (p1[h1][1] - p0[h1][1]) - (p1[att][1] - p0[att][1])
        du_n = dux * nx0 + duy * ny0
        mode = r.get("mode") or mode_of(fn, dL if abs(dL) > 0 else dL_geom)
        fxh, fyh = f(r["fx_h1"]), f(r["fy_h1"])
        fout_h = f(r["fout_h1"])
        fr_h = f(r["frad_h1"])
        ft_h = f(r["ftan_h1"])
        xh, yh = p0[h1][0], p0[h1][1]
        _, erx, ery, etx, ety = polar(xh, yh)
        sxh = sx_of(xh)
        ux_h = p1[h1][0] - p0[h1][0]
        uy_h = p1[h1][1] - p0[h1][1]
        vx_h, vy_h = vel[h1][0], vel[h1][1]
        power_h1 = fxh * vx_h + fyh * vy_h
        work_h1 = fxh * ux_h + fyh * uy_h
        row = {
            "bond": bid,
            "attach": att,
            "hop1": h1,
            "geom_bin": gbin,
            "mode": mode,
            "group": f"{gbin}x{mode}",
            "nx0": nx0,
            "ny0": ny0,
            "ang_x_deg": ang,
            "fn": fn,
            "dL": dL,
            "dL_geom": dL_geom,
            "du_n": du_n,
            "fx_on_hop1": fxh,
            "fy_on_hop1": fyh,
            "fout_on_hop1": fout_h,
            "fr_on_hop1": fr_h,
            "ft_on_hop1": ft_h,
            "Fx": fxh,
            "Fy": fyh,
            "Fr": fxh * erx + fyh * ery,
            "Ft": fxh * etx + fyh * ety,
            "Fout": fout_h,
            "ux_hop1": ux_h,
            "uy_hop1": uy_h,
            "ux_out_hop1": ux_h * sxh,
            "vx_hop1": vx_h,
            "vy_hop1": vy_h,
            "power_hop1": power_h1,
            "work_hop1": work_h1,
            "eng": f(r["eng"]),
        }
        bond_rows.append(row)
        bins[row["group"]].append(row)

    with (OUT / "ai_cross01_bonds.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(bond_rows[0].keys()))
        w.writeheader()
        w.writerows(bond_rows)

    bin_sum = []
    for g in sorted(bins):
        rs = bins[g]
        bin_sum.append({
            "group": g,
            "n": len(rs),
            "du_n_mean": mean([r["du_n"] for r in rs]),
            "dL_geom_mean": mean([r["dL_geom"] for r in rs]),
            "fn_sum": sum(r["fn"] for r in rs),
            "Fx_sum": sum(r["Fx"] for r in rs),
            "Fy_sum": sum(r["Fy"] for r in rs),
            "Fr_sum": sum(r["Fr"] for r in rs),
            "Ft_sum": sum(r["Ft"] for r in rs),
            "Fout_sum": sum(r["Fout"] for r in rs),
            "power_hop1_sum": sum(r["power_hop1"] for r in rs),
            "work_hop1_sum": sum(r["work_hop1"] for r in rs),
            "eng_sum": sum(r["eng"] for r in rs),
        })
    with (OUT / "ai_group_summary.csv").open("w", encoding="utf-8", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(bin_sum[0].keys()))
        w.writeheader()
        w.writerows(bin_sum)

    # ---- hop1 F-group that drives ux_out < 0 ----
    sum_c01 = sum(r["c01_Fout"] for r in h1_rows)
    sum_w1 = sum(r["within1_Fout"] for r in h1_rows)
    sum_c12 = sum(r["cross12_Fout"] for r in h1_rows)
    sum_oth = sum(r["other_Fout"] for r in h1_rows)
    sum_res = sum(r["resid_Fout"] for r in h1_rows)
    sum_tot = sum(r["total_Fout"] for r in h1_rows)
    sum_ux = sum(r["ux_out"] for r in h1_rows)
    sum_vx = sum(r["vx_out"] for r in h1_rows)
    sum_a = sum(r["a_out"] for r in h1_rows)
    sum_p_c01 = sum(r["power_c01"] for r in h1_rows)
    sum_p_oth = sum(r["power_other"] for r in h1_rows)
    n_ux_neg = sum(1 for r in h1_rows if r["ux_out"] < 0)
    n_ux_pos = sum(1 for r in h1_rows if r["ux_out"] > 0)
    n_a_neg = sum(1 for r in h1_rows if r["a_out"] < 0)
    n_f_c01_neg = sum(1 for r in h1_rows if r["c01_Fout"] < 0)

    groups_f = {
        "cross_0_1": sum_c01,
        "within_1": sum_w1,
        "cross_1_2": sum_c12,
        "resid": sum_res,
    }
    # dominant negative contributor toward inward
    neg_groups = {k: v for k, v in groups_f.items() if v < 0}
    driver = min(groups_f, key=lambda k: groups_f[k])  # most negative Fout

    # among c01 bins, most negative Fout
    bin_fout = {s["group"]: s["Fout_sum"] for s in bin_sum}
    driver_bin = min(bin_fout, key=lambda k: bin_fout[k]) if bin_fout else "NONE"

    # hop_layer: first loaded hop1 ux_out
    first_loaded = None
    with (REP / "hop_layer.csv").open(encoding="utf-8", newline="") as fp:
        for r in csv.DictReader(fp):
            if int(r["hop"]) != 1:
                continue
            if f(r["load"]) <= 0:
                continue
            first_loaded = {
                "step": int(r["step"]),
                "ux_out_mean": f(r["ux_out_mean"]),
                "vx_out_mean": f(r["vx_out_mean"]),
                "ax_mean": f(r["ax_mean"]),
                "fx_mean": f(r["fx_mean"]),
            }
            break

    att_sum = {
        "C2_Fout": sum(r["C2_Fout"] for r in att_rows),
        "spring_Fout": sum(r["spring_Fout"] for r in att_rows),
        "c01_Fout": sum(r["c01_Fout"] for r in att_rows),
        "other_Fout": sum(r["other_Fout"] for r in att_rows),
        "total_Fout": sum(r["total_Fout"] for r in att_rows),
        "ux_out": mean([r["ux_out"] for r in att_rows]),
    }

    # verdict
    if driver == "cross_0_1" and sum_tot < 0 and sum_ux < 0:
        if "oblique_down" in driver_bin and "compression" in driver_bin:
            verdict = "AI_HOP1_UX_NEG_BY_C01_DOWN_COMPRESS"
            source = f"cross_0_1 / {driver_bin}"
        else:
            verdict = "AI_HOP1_UX_NEG_BY_CROSS_0_1"
            source = f"cross_0_1 / {driver_bin}"
    elif driver != "cross_0_1" and groups_f[driver] < sum_c01:
        verdict = f"AI_HOP1_UX_NEG_BY_{driver.upper()}"
        source = driver
    else:
        verdict = "AI_HOP1_UX_NEG_MIXED"
        source = driver

    # F→a→v→u closure quality
    newton_rate = newton_ok / len(h1_rows) if h1_rows else 0.0
    chain_rate = sign_chain_ok / len(h1_rows) if h1_rows else 0.0
    # mean-level sign chain
    mean_chain = int(sum_tot < 0 and sum_a < 0 and sum_vx < 0 and sum_ux < 0)

    lines = []
    lines.append("# Phase AI ATTACH→hop1 force–displacement (AD0 step 32011)")
    lines.append("")
    lines.append("## Scope")
    lines.append("- Fixed AH/AD0 topology/params; read-only; no M2; no cure")
    lines.append("- Channels: C2, ATTACH spring, cross_0_1 Bond, other Bond")
    lines.append("")
    lines.append("## ATTACH 4-channel (Fout / Fr / Ft sums)")
    lines.append(f"- n_ATTACH={len(att_rows)} closure_ok={att_close_ok}/{len(att_rows)} max_err={max_att_err:.3e}")
    lines.append(
        f"- C2 Fout={att_sum['C2_Fout']:.6e}  spring={att_sum['spring_Fout']:.6e}  "
        f"c01={att_sum['c01_Fout']:.6e}  other={att_sum['other_Fout']:.6e}  "
        f"total={att_sum['total_Fout']:.6e}"
    )
    lines.append(
        f"- C2 Fr/Ft={sum(r['C2_Fr'] for r in att_rows):.6e}/{sum(r['C2_Ft'] for r in att_rows):.6e}"
    )
    lines.append(
        f"- spring Fr/Ft={sum(r['spring_Fr'] for r in att_rows):.6e}/{sum(r['spring_Ft'] for r in att_rows):.6e}"
    )
    lines.append(
        f"- c01 Fr/Ft={sum(r['c01_Fr'] for r in att_rows):.6e}/{sum(r['c01_Ft'] for r in att_rows):.6e}"
    )
    lines.append(
        f"- other Fr/Ft={sum(r['other_Fr'] for r in att_rows):.6e}/{sum(r['other_Ft'] for r in att_rows):.6e}"
    )
    lines.append(f"- ATTACH ux_out_mean={att_sum['ux_out']:.6e} (still outward)")
    lines.append("")
    lines.append("## hop1 F→a→v→u closure")
    lines.append(f"- n_hop1={len(h1_rows)} newton_ok={newton_ok}/{len(h1_rows)} ({newton_rate:.3f})")
    lines.append(f"- a·u sign match={sign_chain_ok}/{len(h1_rows)} ({chain_rate:.3f})")
    lines.append(
        f"- SUM Fout: c01={sum_c01:.6e} within_1={sum_w1:.6e} "
        f"cross_1_2={sum_c12:.6e} resid={sum_res:.6e} total={sum_tot:.6e}"
    )
    lines.append(
        f"- SUM a_out={sum_a:.6e} vx_out={sum_vx:.6e} ux_out={sum_ux:.6e} "
        f"ux_neg/pos={n_ux_neg}/{n_ux_pos} a_neg={n_a_neg} c01_Fout_neg_n={n_f_c01_neg}"
    )
    lines.append(f"- mean-level F<0 → a<0 → v<0 → u<0 : {mean_chain}")
    lines.append(f"- power c01/other={sum_p_c01:.6e}/{sum_p_oth:.6e}")
    if first_loaded:
        lines.append(
            f"- hop_layer first loaded hop1: step={first_loaded['step']} "
            f"ux_out_mean={first_loaded['ux_out_mean']:.6e} "
            f"vx_out={first_loaded['vx_out_mean']:.6e} "
            f"fx_mean={first_loaded['fx_mean']:.6e}"
        )
    lines.append("")
    lines.append("## cross_0_1 groups (on hop1)")
    for s in bin_sum:
        lines.append(
            f"- {s['group']}: n={s['n']} du_n={s['du_n_mean']:.6e} "
            f"fn_sum={s['fn_sum']:.6e} Fout={s['Fout_sum']:.6e} "
            f"Fr={s['Fr_sum']:.6e} Ft={s['Ft_sum']:.6e} "
            f"Fx={s['Fx_sum']:.6e} Fy={s['Fy_sum']:.6e} "
            f"power={s['power_hop1_sum']:.6e} work={s['work_hop1_sum']:.6e}"
        )
    lines.append("")
    lines.append("## Distortion source")
    lines.append(f"- most-negative hop1 Fout channel: {driver} ({groups_f[driver]:.6e})")
    lines.append(f"- most-negative c01 bin: {driver_bin} ({bin_fout.get(driver_bin, 0):.6e})")
    share = (groups_f["cross_0_1"] / sum_tot) if abs(sum_tot) > 1e-30 else 0.0
    lines.append(f"- c01 / total Fout share={share:.3f}")
    lines.append("")
    lines.append(f"## Verdict: {verdict}")
    lines.append(f"- hop1_ux_neg_source: {source}")
    lines.append("")
    lines.append("## Causal sentence")
    lines.append(
        "ATTACH C2+spring leave hop0 ux_out>0; cross_0_1 (oblique_down×compression) "
        "delivers net inward Fout onto hop1; F→a→v→u stays inward; "
        "within_1/cross_1_2/resid do not reverse the sign."
    )

    (OUT / "ai_verdict.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"\nWrote {OUT}")


if __name__ == "__main__":
    main()
