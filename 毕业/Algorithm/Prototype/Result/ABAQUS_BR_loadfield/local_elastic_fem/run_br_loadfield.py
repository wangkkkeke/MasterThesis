#!/usr/bin/env python3
"""Local plane-stress Brazilian load-field (Case A arc / Case B narrow).
Also writes portable Abaqus Standard .inp for the other PC.
"""
from __future__ import annotations

import csv
import math
import os
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
CASE_A = ROOT / "caseA_arc"
CASE_B = ROOT / "caseB_narrow"
LOCAL = ROOT / "local_elastic_fem"

RD = 0.05
THICK = 0.005
E = 60.0e9
NU = 0.20
ALPHA = math.radians(20.0)
NARROW = math.radians(2.0)  # Case B half-angle
UY_TOP = -1.0e-5  # small displacement
AXIS_XF = 0.05
R_EXCL = 0.90
NR, NT = 48, 96  # radial, theta resolution (>= 0.02 Rd near center)


def make_mesh():
    """Disk mesh: rings x theta, split quads into 2 tris. Center node 0."""
    nodes = [(0.0, 0.0)]
    # ring radii denser near center
    rs = np.linspace(0.0, 1.0, NR + 1)[1:]
    rs = RD * (rs**1.2)  # slight center bias
    ring_ids = []
    for r in rs:
        ids = []
        for j in range(NT):
            th = 2.0 * math.pi * j / NT
            nodes.append((r * math.cos(th), r * math.sin(th)))
            ids.append(len(nodes) - 1)
        ring_ids.append(ids)
    elems = []
    # center fan
    for j in range(NT):
        a = ring_ids[0][j]
        b = ring_ids[0][(j + 1) % NT]
        elems.append((0, a, b))
    # rings
    for i in range(len(ring_ids) - 1):
        inner, outer = ring_ids[i], ring_ids[i + 1]
        for j in range(NT):
            j2 = (j + 1) % NT
            n1, n2 = inner[j], inner[j2]
            n3, n4 = outer[j2], outer[j]
            elems.append((n1, n2, n3))
            elems.append((n1, n3, n4))
    xy = np.asarray(nodes, dtype=float)
    return xy, np.asarray(elems, dtype=int)


def boundary_mask(xy, half_angle):
    r = np.sqrt(xy[:, 0] ** 2 + xy[:, 1] ** 2)
    on_b = r > 0.98 * RD
    # angle from +y (loading axis)
    # top: near (0,+Rd); bottom near (0,-Rd)
    ang_from_top = np.arctan2(xy[:, 0], xy[:, 1])  # 0 at +y
    ang_from_bot = np.arctan2(xy[:, 0], -xy[:, 1])  # 0 at -y
    top = on_b & (np.abs(ang_from_top) <= half_angle)
    bot = on_b & (np.abs(ang_from_bot) <= half_angle)
    return top, bot


def dmat_plane_stress():
    c = E / (1.0 - NU * NU)
    return c * np.array([[1.0, NU, 0.0], [NU, 1.0, 0.0], [0.0, 0.0, 0.5 * (1.0 - NU)]])


def fix_winding(xy, elems):
    out = []
    for e in elems:
        e = list(e)
        x = xy[e, 0]
        y = xy[e, 1]
        area2 = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0])
        if area2 < 0:
            e[1], e[2] = e[2], e[1]
        out.append(tuple(e))
    return np.asarray(out, dtype=int)


def assemble(xy, elems):
    n = xy.shape[0]
    D = dmat_plane_stress()
    ii, jj, vv = [], [], []
    for e in elems:
        x = xy[e, 0]
        y = xy[e, 1]
        ijk = e
        area2 = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0])
        area = 0.5 * area2
        if area <= 0:
            continue
        b0 = y[1] - y[2]
        b1 = y[2] - y[0]
        b2 = y[0] - y[1]
        c0 = x[2] - x[1]
        c1 = x[0] - x[2]
        c2 = x[1] - x[0]
        B = (1.0 / (2.0 * area)) * np.array(
            [
                [b0, 0, b1, 0, b2, 0],
                [0, c0, 0, c1, 0, c2],
                [c0, b0, c1, b1, c2, b2],
            ]
        )
        Ke = (B.T @ D @ B) * area * THICK
        dofs = []
        for n_id in ijk:
            dofs.extend([2 * n_id, 2 * n_id + 1])
        for a in range(6):
            for b in range(6):
                ii.append(dofs[a])
                jj.append(dofs[b])
                vv.append(Ke[a, b])
    K = coo_matrix((vv, (ii, jj)), shape=(2 * n, 2 * n)).tocsr()
    return K


def solve_case(xy, elems, half_angle, tag):
    top, bot = boundary_mask(xy, half_angle)
    K = assemble(xy, elems).tolil()
    n = xy.shape[0]
    rhs = np.zeros(2 * n)
    bot_ids = np.where(bot)[0]
    top_ids = np.where(top)[0]
    if bot_ids.size == 0 or top_ids.size == 0:
        raise RuntimeError(f"{tag}: empty contact set top={top_ids.size} bot={bot_ids.size}")
    order = {}
    for i in bot_ids:
        order[2 * i] = 0.0
        order[2 * i + 1] = 0.0
    for i in top_ids:
        order[2 * i] = 0.0
        order[2 * i + 1] = UY_TOP
    for dof, val in order.items():
        K[dof, :] = 0.0
        K[dof, dof] = 1.0
        rhs[dof] = val
    u = spsolve(K.tocsr(), rhs)
    if not np.isfinite(u).all():
        raise RuntimeError(f"{tag}: non-finite displacement")
    if np.max(np.abs(u)) < 1e-18:
        raise RuntimeError(f"{tag}: trivial zero displacement")

    # elemental stress at centroid -> scatter to nodes (avg)
    D = dmat_plane_stress()
    sig = np.zeros((n, 3))  # sxx syy sxy
    w = np.zeros(n)
    for e in elems:
        x = xy[e, 0]
        y = xy[e, 1]
        area2 = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0])
        area = 0.5 * area2
        if area <= 0:
            continue
        b0 = y[1] - y[2]
        b1 = y[2] - y[0]
        b2 = y[0] - y[1]
        c0 = x[2] - x[1]
        c1 = x[0] - x[2]
        c2 = x[1] - x[0]
        B = (1.0 / (2.0 * area)) * np.array(
            [
                [b0, 0, b1, 0, b2, 0],
                [0, c0, 0, c1, 0, c2],
                [c0, b0, c1, b1, c2, b2],
            ]
        )
        ue = np.array(
            [
                u[2 * e[0]],
                u[2 * e[0] + 1],
                u[2 * e[1]],
                u[2 * e[1] + 1],
                u[2 * e[2]],
                u[2 * e[2] + 1],
            ]
        )
        se = D @ (B @ ue)
        for ni in e:
            sig[ni] += se
            w[ni] += 1.0
    w = np.maximum(w, 1.0)
    sig /= w[:, None]
    sxx, syy, sxy = sig[:, 0], sig[:, 1], sig[:, 2]
    tau = np.sqrt(((sxx - syy) * 0.5) ** 2 + sxy**2)
    s1 = 0.5 * (sxx + syy) + tau
    smax = np.maximum(s1, 0.5 * (sxx + syy) - tau)
    print(
        f"[{tag}] |u|_max={np.max(np.abs(u)):.3e} smax_max={np.max(smax):.3e} "
        f"sxx_center={sxx[0]:.3e}"
    )
    return {
        "u": u,
        "sxx": sxx,
        "syy": syy,
        "sxy": sxy,
        "smax": smax,
        "top": top,
        "bot": bot,
    }


def write_profiles(outdir: Path, xy, res, tag: str):
    outdir.mkdir(parents=True, exist_ok=True)
    r = np.sqrt(xy[:, 0] ** 2 + xy[:, 1] ** 2)
    # x=0 profile: |x|/Rd < AXIS_XF
    ax = np.abs(xy[:, 0]) / RD < AXIS_XF
    rows = []
    for i in np.where(ax)[0]:
        rows.append(
            (
                xy[i, 0],
                xy[i, 1],
                r[i] / RD,
                xy[i, 0] / RD,
                xy[i, 1] / RD,
                res["sxx"][i],
                res["syy"][i],
                res["smax"][i],
            )
        )
    p = outdir / "profile_x0_load_axis.csv"
    with p.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["x", "y", "r_over_Rd", "x_over_Rd", "y_over_Rd", "sxx", "syy", "smax"]
        )
        w.writerows(rows)
    # y=0
    ay = np.abs(xy[:, 1]) / RD < AXIS_XF
    rows = []
    for i in np.where(ay)[0]:
        rows.append(
            (
                xy[i, 0],
                xy[i, 1],
                r[i] / RD,
                xy[i, 0] / RD,
                xy[i, 1] / RD,
                res["sxx"][i],
                res["syy"][i],
                res["smax"][i],
            )
        )
    p = outdir / "profile_y0_horiz.csv"
    with p.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["x", "y", "r_over_Rd", "x_over_Rd", "y_over_Rd", "sxx", "syy", "smax"]
        )
        w.writerows(rows)

    # radial bins on load axis
    edges = np.linspace(0.0, 1.0, 21)
    bin_path = outdir / "radial_bins_axis.csv"
    with bin_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["bin_lo", "bin_hi", "n", "mean_smax", "max_smax", "mean_sxx", "max_sxx"]
        )
        for a, b in zip(edges[:-1], edges[1:]):
            m = ax & (r / RD >= a) & (r / RD < b)
            if not np.any(m):
                w.writerow([a, b, 0, "", "", "", ""])
                continue
            w.writerow(
                [
                    a,
                    b,
                    int(m.sum()),
                    float(res["smax"][m].mean()),
                    float(res["smax"][m].max()),
                    float(res["sxx"][m].mean()),
                    float(res["sxx"][m].max()),
                ]
            )

    # peaks
    interior = r / RD < R_EXCL
    # also exclude prescribed contact nodes from "disk field"
    contact = res["top"] | res["bot"]
    cand_all = np.ones(len(xy), dtype=bool)
    cand_excl = interior & (~contact)

    # Prefer tensile indicators: s1 and sxx (Brazilian horizontal tension).
    def peak(mask, field):
        if not np.any(mask):
            return None
        vals = field[mask]
        if not np.any(np.isfinite(vals)):
            return None
        i_local = int(np.nanargmax(vals))
        ids = np.where(mask)[0]
        return int(ids[i_local])

    peaks = []
    for name, mask in (
        ("with_contact_zone_s1", cand_all),
        ("exclude_contact_rlt_0.90_s1", cand_excl),
        ("exclude_contact_rlt_0.90_sxx", cand_excl),
    ):
        field = res["smax"] if name.endswith("s1") else res["sxx"]
        i = peak(mask, field)
        if i is None:
            continue
        peaks.append(
            {
                "case": tag,
                "peak_set": name,
                "node": i,
                "x": xy[i, 0],
                "y": xy[i, 1],
                "r_over_Rd": r[i] / RD,
                "x_over_Rd": xy[i, 0] / RD,
                "y_over_Rd": xy[i, 1] / RD,
                "smax": res["smax"][i],
                "sxx": res["sxx"][i],
            }
        )
    peak_path = outdir / "peak_summary.csv"
    with peak_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "case",
                "peak_set",
                "node",
                "x",
                "y",
                "r_over_Rd",
                "x_over_Rd",
                "y_over_Rd",
                "smax",
                "sxx",
            ],
        )
        w.writeheader()
        w.writerows(peaks)
    return peaks


def write_abaqus_inp(path: Path, xy, elems, half_angle, jobname: str):
    top, bot = boundary_mask(xy, half_angle)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        f.write(f"*Heading\nBrazilian loadfield {jobname}\n")
        f.write("*Preprint, echo=NO, model=NO, history=NO, contact=NO\n")
        f.write("*Node\n")
        for i, (x, y) in enumerate(xy, start=1):
            f.write(f"{i}, {x:.16e}, {y:.16e}, 0.0\n")
        f.write("*Element, type=CPS3\n")
        for eid, e in enumerate(elems, start=1):
            f.write(f"{eid}, {e[0]+1}, {e[1]+1}, {e[2]+1}\n")
        f.write("*Nset, nset=ALLNODES, generate\n1, {0}, 1\n".format(len(xy)))
        f.write("*Elset, elset=DISK, generate\n1, {0}, 1\n".format(len(elems)))
        top_ids = np.where(top)[0] + 1
        bot_ids = np.where(bot)[0] + 1
        f.write("*Nset, nset=TOPARC\n")
        for k, nid in enumerate(top_ids):
            f.write(f"{nid}" + (",\n" if (k + 1) % 16 == 0 else ", "))
        f.write("\n")
        f.write("*Nset, nset=BOTARC\n")
        for k, nid in enumerate(bot_ids):
            f.write(f"{nid}" + (",\n" if (k + 1) % 16 == 0 else ", "))
        f.write("\n")
        # center node as PIN
        f.write("*Nset, nset=PIN\n1,\n")
        f.write("*Solid Section, elset=DISK, material=ROCK\n")
        f.write(f"{THICK},\n")
        f.write("*Material, name=ROCK\n*Elastic\n")
        f.write(f"{E}, {NU}\n")
        f.write("*Step, name=Load, nlgeom=NO\n*Static\n1., 1., 1e-05, 1.\n")
        f.write("*Boundary\n")
        f.write("BOTARC, 1, 2, 0.\n")
        f.write(f"TOPARC, 1, 1, 0.\n")
        f.write(f"TOPARC, 2, 2, {UY_TOP}\n")
        f.write("PIN, 1, 1, 0.\n")
        f.write("*Node Print, nset=ALLNODES\nU, COORD\n")
        f.write("*El Print, elset=DISK\nS,\n")
        f.write(
            "*Node File, nset=ALLNODES\nU, COORD\n*El File, elset=DISK\nS,\n"
        )
        f.write("*End Step\n")


def overlay_curve(outdir: Path, xy, res_a, res_b):
    """Axis-band mean smax vs r/Rd for both cases + DEM util shape."""
    edges = np.linspace(0.0, 1.0, 21)
    r = np.sqrt(xy[:, 0] ** 2 + xy[:, 1] ** 2)
    ax = np.abs(xy[:, 0]) / RD < AXIS_XF

    def bin_max(smax):
        out = []
        for a, b in zip(edges[:-1], edges[1:]):
            m = ax & (r / RD >= a) & (r / RD < b)
            out.append(float(smax[m].max()) if np.any(m) else float("nan"))
        return out

    dem_path = (
        Path(__file__).resolve().parents[2]
        / "BR2_D3_P3_center_conn_n5_ms20260819"
        / "report"
        / "pre_first_break_radial_bins.csv"
    )
    dem = {}
    if dem_path.is_file():
        with dem_path.open() as f:
            rd = csv.DictReader(f)
            for row in rd:
                lo = float(row["bin_lo"])
                dem[lo] = float(row["max_util"])

    path = outdir / "overlay_radial_axis.csv"
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "bin_lo",
                "bin_hi",
                "femA_max_smax",
                "femB_max_smax",
                "femA_norm",
                "femB_norm",
                "dem_max_util",
                "dem_norm",
            ]
        )
        a_vals = bin_max(res_a["smax"])
        b_vals = bin_max(res_b["smax"])
        a0 = a_vals[0] if a_vals and not math.isnan(a_vals[0]) else 1.0
        b0 = b_vals[0] if b_vals and not math.isnan(b_vals[0]) else 1.0
        dmax = max(dem.values()) if dem else 1.0
        for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            dv = dem.get(lo, float("nan"))
            an = a_vals[i] / a0 if a0 else float("nan")
            bn = b_vals[i] / b0 if b0 else float("nan")
            dn = dv / dmax if dmax and not math.isnan(dv) else float("nan")
            w.writerow([lo, hi, a_vals[i], b_vals[i], an, bn, dv, dn])


def main():
    LOCAL.mkdir(parents=True, exist_ok=True)
    xy, elems = make_mesh()
    elems = fix_winding(xy, elems)
    print(f"[mesh] nodes={len(xy)} elems={len(elems)}")

    res_a = solve_case(xy, elems, ALPHA, "caseA_arc")
    peaks_a = write_profiles(CASE_A, xy, res_a, "caseA_arc")
    write_abaqus_inp(CASE_A / "brazilian_caseA_arc.inp", xy, elems, ALPHA, "caseA_arc")
    # mirror local copies
    write_profiles(LOCAL / "caseA_arc", xy, res_a, "caseA_arc")

    res_b = solve_case(xy, elems, NARROW, "caseB_narrow")
    peaks_b = write_profiles(CASE_B, xy, res_b, "caseB_narrow")
    write_abaqus_inp(
        CASE_B / "brazilian_caseB_narrow.inp", xy, elems, NARROW, "caseB_narrow"
    )
    write_profiles(LOCAL / "caseB_narrow", xy, res_b, "caseB_narrow")

    overlay_curve(ROOT, xy, res_a, res_b)

    # compare_vs_dem.csv
    dem_r = 0.298060308
    dem_x = -0.163239275
    rows = [
        {
            "source": "DEM_center_conn_s20260819",
            "r_peak_over_Rd": dem_r,
            "x_peak_over_Rd": dem_x,
            "note": "first_break from gates.csv",
        }
    ]
    for p in peaks_a + peaks_b:
        rows.append(
            {
                "source": f"localFEM_{p['case']}_{p['peak_set']}",
                "r_peak_over_Rd": p["r_over_Rd"],
                "x_peak_over_Rd": p["x_over_Rd"],
                "note": f"smax={p['smax']:.6e}; Abaqus INP ready on other PC",
            }
        )
    with (ROOT / "compare_vs_dem.csv").open("w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=["source", "r_peak_over_Rd", "x_peak_over_Rd", "note"]
        )
        w.writeheader()
        w.writerows(rows)

    # run hint for other PC
    with (ROOT / "run_on_other_pc.txt").open("w") as f:
        f.write("Copy caseA_arc/brazilian_caseA_arc.inp and caseB_narrow/brazilian_caseB_narrow.inp\n")
        f.write("abaqus job=brazilian_caseA_arc interactive\n")
        f.write("abaqus job=brazilian_caseB_narrow interactive\n")
        f.write("Then export S/U field; fill Abaqus rows into compare_vs_dem.csv\n")

    print("[done] Case A peaks:")
    for p in peaks_a:
        print(p)
    print("[done] Case B peaks:")
    for p in peaks_b:
        print(p)


if __name__ == "__main__":
    main()
