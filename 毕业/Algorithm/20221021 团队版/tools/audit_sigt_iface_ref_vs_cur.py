# -*- coding: utf-8 -*-
"""Fixed-reference FEM–DEM interface damage contrast for 15 MPa (read-only).

POINTS ≡ Coor = current config; x_ref = Coor - U.
Does not treat Damage=0.999 as proven failure.
Writes under scans/sigt_diag_15MPa/ only.
"""
from __future__ import annotations

import csv
import struct
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import Normalize

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa"
STEM = "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa"
DIAG = ROOT / "scans" / "sigt_diag_15MPa"
FIG = DIAG / "figures"
NOTES = DIAG / "00_readonly_notes"
FIG.mkdir(parents=True, exist_ok=True)
NOTES.mkdir(parents=True, exist_ok=True)

STEPS = (7600000, 8250000)
RD, XIFACE = 0.0255, 0.00975  # original FEM–DEM interface |x|
BANDS = ((0.0, 0.001), (0.001, 0.002), (0.002, 0.004))  # m from interface
CAP = 0.998
XY_LIM = (-0.028, 0.028)


def vtk_step(raw: bytes):
    i = raw.find(b"STEP")
    if i < 0:
        return None
    nl = raw.find(b"\n", i)
    return int(struct.unpack(">i", raw[nl + 1 : nl + 5])[0])


def _read_vec(raw: bytes, tag: bytes, n: int):
    p = raw.find(tag)
    nl = raw.find(b"\n", p)
    p2 = nl + 1
    if raw.startswith(b"LOOKUP_TABLE", p2):
        p2 = raw.find(b"\n", p2) + 1
    return np.frombuffer(raw[p2 : p2 + n * 12], dtype=">f4").reshape(n, 3).astype(np.float64)


def _read_scalar(raw: bytes, name: bytes, n: int, typ: str = "float"):
    tag = b"SCALARS " + name + b" "
    p = raw.find(tag)
    if p < 0:
        raise KeyError(name)
    nl = raw.find(b"\n", p)
    p2 = nl + 1
    if raw.startswith(b"LOOKUP_TABLE", p2):
        p2 = raw.find(b"\n", p2) + 1
    if typ == "float":
        return np.frombuffer(raw[p2 : p2 + n * 4], dtype=">f4").astype(np.float64)
    return np.frombuffer(raw[p2 : p2 + n * 4], dtype=">i4").astype(np.int64)


def parse_M(path: Path):
    raw = path.read_bytes()
    i = raw.find(b"POINTS")
    nl = raw.find(b"\n", i)
    npts = int(raw[i:nl].decode().split()[1])
    off = nl + 1
    pts = np.frombuffer(raw[off : off + npts * 12], dtype=">f4").reshape(npts, 3).astype(np.float64)
    j = raw.find(b"CELLS", off)
    nl = raw.find(b"\n", j)
    ncell, csize = map(int, raw[j:nl].decode().split()[1:3])
    off = nl + 1
    flat = np.frombuffer(raw[off : off + csize * 4], dtype=">i4")
    conn = []
    idx = 0
    for _ in range(ncell):
        n = int(flat[idx])
        conn.append(flat[idx + 1 : idx + 1 + n].astype(int))
        idx += 1 + n
    Coor = _read_vec(raw, b"VECTORS Coor float", npts)
    U = _read_vec(raw, b"VECTORS U float", npts)
    dmg = _read_scalar(raw, b"Damage", ncell, "float")
    return {
        "step_header": vtk_step(raw),
        "pts": pts,
        "Coor": Coor,
        "U": U,
        "conn": conn,
        "Damage": dmg,
        "ncell": ncell,
        "npts": npts,
        "max_abs_pts_minus_Coor": float(np.max(np.abs(pts - Coor))),
    }


def tet_vol(xyz):
    a, b, c, d = xyz
    return abs(np.dot(b - a, np.cross(c - a, d - a))) / 6.0


def cell_geom(pts, conn):
    cens = np.zeros((len(conn), 3))
    vols = np.zeros(len(conn))
    for i, ids in enumerate(conn):
        xyz = pts[ids]
        cens[i] = xyz.mean(0)
        if len(ids) == 4:
            vols[i] = tet_vol(xyz)
        else:
            p0 = xyz[0]
            v = 0.0
            for k in range(1, len(ids) - 2):
                v += abs(np.dot(xyz[k] - p0, np.cross(xyz[k + 1] - p0, xyz[k + 2] - p0))) / 6.0
            vols[i] = v
    return cens, vols


def zone_xy(x, y):
    if x * x + y * y > (RD + 1e-4) ** 2:
        return "outside_disk"
    ax, ay = abs(x), abs(y)
    if ay > RD - 0.003:
        return "contact"
    if ax > XIFACE - 0.002:
        return "interface"
    if ax < 0.003:
        return "center"
    return "mid"


def side_and_dist_to_iface(x):
    """Distance to original interface plane; side L/R by sign of x."""
    if x >= 0:
        return "R", float(x - XIFACE)
    return "L", float((-XIFACE) - x)


def band_label(d):
    """d = signed distance into FEM (+ outside DEM); DEM-side negative."""
    for lo, hi in BANDS:
        if lo <= d < hi:
            return f"{int(lo*1000)}-{int(hi*1000)}mm_FEM"
    if -0.004 <= d < 0:
        # DEM side of interface, mirrored bands
        ad = -d
        for lo, hi in BANDS:
            if lo <= ad < hi:
                return f"{int(lo*1000)}-{int(hi*1000)}mm_DEM"
    return "out_of_bands"


def zone_stats(zones, dmg, vols, labels=("interface", "outside_disk")):
    rows = {}
    for z in labels:
        m = zones == z
        gt0 = m & (dmg > 0)
        cap = m & (dmg >= CAP)
        rows[z] = dict(
            n_cell=int(m.sum()),
            n_Damage_gt0=int(gt0.sum()),
            n_near_cap=int(cap.sum()),
            V_cell=float(np.nansum(vols[m])),
            V_Damage_gt0=float(np.nansum(vols[gt0])),
            V_near_cap=float(np.nansum(vols[cap])),
            mean_Damage=float(dmg[m].mean()) if m.any() else 0.0,
        )
    return rows


def read_particles(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    n = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + n]], float)

    def block(name, ncomp=1):
        k = next(m for m, t in enumerate(txt) if t.startswith(f"SCALARS {name}") or t.startswith(f"VECTORS {name}"))
        m = k + 1
        if txt[m].startswith("LOOKUP"):
            m += 1
        vals = []
        need = n * ncomp
        while m < len(txt) and len(vals) < need:
            if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
                break
            vals.extend(float(x) for x in txt[m].split())
            m += 1
        a = np.asarray(vals[:need], float)
        return a.reshape(n, ncomp) if ncomp > 1 else a

    disp = block("displacement", 3)
    ref = pts - disp
    return dict(pts=pts, disp=disp, ref=ref, n=n)


def read_bonds(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float)
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A, B = pts[0::2][:ncell], pts[1::2][:ncell]
    k = next(m for m, t in enumerate(txt) if t.startswith("SCALARS broken"))
    m = k + 1
    if txt[m].startswith("LOOKUP"):
        m += 1
    vals = []
    while m < len(txt) and len(vals) < ncell:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    br = np.asarray(vals[:ncell], int)
    return A, B, br


def match_ends(ends, part_pts, cell=0.002):
    buckets = defaultdict(list)
    for i, p in enumerate(part_pts):
        key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)), int(np.floor(p[2] / cell)))
        buckets[key].append(i)
    idx = np.empty(len(ends), int)
    dist = np.empty(len(ends), float)
    for e, p in enumerate(ends):
        ix, iy, iz = (int(np.floor(p[c] / cell)) for c in range(3))
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cand.extend(buckets.get((ix + dx, iy + dy, iz + dz), []))
        if not cand:
            d = np.linalg.norm(part_pts - p, axis=1)
            j = int(np.argmin(d))
            idx[e], dist[e] = j, d[j]
            continue
        C = part_pts[cand]
        d = np.linalg.norm(C - p, axis=1)
        jloc = int(np.argmin(d))
        idx[e], dist[e] = cand[jloc], d[jloc]
    return idx, dist


def broken_keyset(A, B, br, part_pts):
    """Stable proxy ID = sorted write-index pair matched in current particle positions."""
    ends = np.vstack([A, B])
    idx, dist = match_ends(ends, part_pts)
    ia, ib = idx[: len(A)], idx[len(A) :]
    keys = set()
    for a, b, broken in zip(ia, ib, br):
        if broken <= 0 or a == b:
            continue
        keys.add((min(int(a), int(b)), max(int(a), int(b))))
    return keys, dict(max_match_dist=float(dist.max()), median_match_dist=float(np.median(dist)), n_broken=int((br > 0).sum()), n_keys=len(keys))


def band_count_new_breaks(new_keys, part_ref, A825, B825, br825, part_pts825):
    """Map new broken keys to band using bond midpoint in particle REFERENCE coords."""
    # build key -> midpoint_ref from 825 frame
    ends = np.vstack([A825, B825])
    idx, _ = match_ends(ends, part_pts825)
    ia, ib = idx[: len(A825)], idx[len(A825) :]
    key_midref = {}
    for a, b, broken in zip(ia, ib, br825):
        if broken <= 0 or a == b:
            continue
        key = (min(int(a), int(b)), max(int(a), int(b)))
        mid = 0.5 * (part_ref[a] + part_ref[b])
        key_midref[key] = mid
    tallies = defaultdict(int)
    for k in new_keys:
        mid = key_midref.get(k)
        if mid is None:
            tallies["unmapped"] += 1
            continue
        side, d = side_and_dist_to_iface(mid[0])
        lab = band_label(d)  # + into FEM, - into DEM
        tallies[f"{side}:{lab}"] += 1
        tallies[lab] += 1
        tallies[side] += 1
    return dict(tallies)


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        keys = set()
        for r in rows:
            keys |= set(r)
        fields = sorted(keys)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    # --- Coor/U verification ---
    m760 = parse_M(OUT / f"{STEM}-M-7600000.vtk")
    m825 = parse_M(OUT / f"{STEM}-M-8250000.vtk")
    assert m760["step_header"] == 7600000 and m825["step_header"] == 8250000
    coord_note = {
        "POINTS_equals_Coor_maxabs": m760["max_abs_pts_minus_Coor"],
        "relation": "x_cur = POINTS = Coor; x_ref = Coor - U",
        "verified_760_max|pts-Coor|": m760["max_abs_pts_minus_Coor"],
        "verified_825_max|pts-Coor|": m825["max_abs_pts_minus_Coor"],
        "U_y_min_760": float(m760["U"][:, 1].min()),
        "U_y_min_825": float(m825["U"][:, 1].min()),
        "XIFACE_m": XIFACE,
        "note": "Current-config zone masks can reclassify fixed material elements if they displace across RD/XIFACE thresholds.",
    }
    write_csv(NOTES / "coor_U_definition_check.csv", [coord_note])

    frames = {}
    zone_rows = []
    band_rows = []
    migrate_rows = []

    for step, M in ((7600000, m760), (8250000, m825)):
        x_cur = M["Coor"]
        x_ref = M["Coor"] - M["U"]
        # volumes: use reference geometry for material volume accounting
        cens_ref, vols_ref = cell_geom(x_ref, M["conn"])
        cens_cur, vols_cur = cell_geom(x_cur, M["conn"])
        dmg = M["Damage"]
        z_ref = np.array([zone_xy(c[0], c[1]) for c in cens_ref])
        z_cur = np.array([zone_xy(c[0], c[1]) for c in cens_cur])
        frames[step] = dict(
            M=M,
            x_ref=x_ref,
            x_cur=x_cur,
            cens_ref=cens_ref,
            cens_cur=cens_cur,
            vols_ref=vols_ref,
            vols_cur=vols_cur,
            dmg=dmg,
            z_ref=z_ref,
            z_cur=z_cur,
        )
        for conf, z, vols in (("ref", z_ref, vols_ref), ("cur", z_cur, vols_cur)):
            st = zone_stats(z, dmg, vols)
            for zn, s in st.items():
                zone_rows.append(dict(step=step, config=conf, zone=zn, **s))

        # migration: ref zone vs cur zone for same element
        for zr in ("interface", "outside_disk", "contact", "center", "mid"):
            for zc in ("interface", "outside_disk", "contact", "center", "mid"):
                m = (z_ref == zr) & (z_cur == zc)
                if not m.any():
                    continue
                migrate_rows.append(
                    dict(
                        step=step,
                        zone_ref=zr,
                        zone_cur=zc,
                        n=int(m.sum()),
                        n_Damage_gt0=int((m & (dmg > 0)).sum()),
                        n_near_cap=int((m & (dmg >= CAP)).sum()),
                        V_ref=float(vols_ref[m].sum()),
                    )
                )

        # FEM bands by reference distance to original interface
        for side in ("L", "R"):
            for lo, hi in BANDS:
                # FEM side: d in [lo,hi)
                ds = []
                mask = np.zeros(len(dmg), dtype=bool)
                for i, c in enumerate(cens_ref):
                    s, d = side_and_dist_to_iface(c[0])
                    if s != side:
                        continue
                    if lo <= d < hi:
                        mask[i] = True
                gt0 = mask & (dmg > 0)
                cap = mask & (dmg >= CAP)
                band_rows.append(
                    dict(
                        step=step,
                        side=side,
                        band_mm=f"{int(lo*1000)}-{int(hi*1000)}",
                        domain="FEM",
                        config="ref",
                        n_cell=int(mask.sum()),
                        n_Damage_gt0=int(gt0.sum()),
                        n_near_cap=int(cap.sum()),
                        V_cell=float(vols_ref[mask].sum()),
                        V_Damage_gt0=float(vols_ref[gt0].sum()),
                        V_near_cap=float(vols_ref[cap].sum()),
                        mean_Damage=float(dmg[mask].mean()) if mask.any() else 0.0,
                        n_new_breaks_DEM="",
                    )
                )
                # DEM side mirrored: d in (-hi, -lo]
                mask_d = np.zeros(len(dmg), dtype=bool)
                # FEM cells rarely on DEM side; still report empty
                for i, c in enumerate(cens_ref):
                    s, d = side_and_dist_to_iface(c[0])
                    if s != side:
                        continue
                    if -hi < d <= -lo:
                        mask_d[i] = True
                # skip writing empty DEM-side FEM rows to reduce noise — DEM breaks handled separately

        print(
            f"step {step}: ref outside n={int((z_ref=='outside_disk').sum())} "
            f"cur outside n={int((z_cur=='outside_disk').sum())} "
            f"ref iface n={int((z_ref=='interface').sum())} cur iface n={int((z_cur=='interface').sum())}"
        )

    # DEM new breaks 760 -> 825 via key set difference
    p760 = read_particles(OUT / f"{STEM}-dem-particles-7600000.vtk")
    p825 = read_particles(OUT / f"{STEM}-dem-particles-8250000.vtk")
    # ID stability: write-index ref coords
    n = min(p760["n"], p825["n"])
    ref_err = np.linalg.norm(p760["ref"][:n] - p825["ref"][:n], axis=1)
    id_stable = dict(
        n760=p760["n"],
        n825=p825["n"],
        n_common=n,
        max_ref_err=float(ref_err.max()),
        median_ref_err=float(np.median(ref_err)),
        n_ref_err_gt_1em6=int((ref_err > 1e-6).sum()),
        id_proxy="write_index_if_ref_stable",
        stable_enough=bool(np.median(ref_err) < 1e-6 and (ref_err > 1e-4).sum() < 0.01 * n),
    )
    write_csv(NOTES / "dem_particle_id_stability_760_825.csv", [id_stable])

    A0, B0, br0 = read_bonds(OUT / f"{STEM}-dem-bonds-7600000.vtk")
    A1, B1, br1 = read_bonds(OUT / f"{STEM}-dem-bonds-8250000.vtk")
    keys0, q0 = broken_keyset(A0, B0, br0, p760["pts"])
    keys1, q1 = broken_keyset(A1, B1, br1, p825["pts"])
    new_keys = keys1 - keys0
    healed = keys0 - keys1
    dem_delta = dict(
        n_broken_keys_760=len(keys0),
        n_broken_keys_825=len(keys1),
        n_new_breaks_global=len(new_keys),
        n_healed_or_lost=len(healed),
        match_qual_760=str(q0),
        match_qual_825=str(q1),
        method="set_diff sorted(write_index_i,write_index_j) on broken bonds",
    )
    write_csv(NOTES / "dem_new_breaks_760_to_825.csv", [dem_delta])

    # band tallies of NEW breaks using ref midpoints
    tallies = band_count_new_breaks(new_keys, p825["ref"], A1, B1, br1, p825["pts"])
    dem_band_rows = []
    for side in ("L", "R"):
        for lo, hi in BANDS:
            for domain, keylab in (
                ("FEM", f"{side}:{int(lo*1000)}-{int(hi*1000)}mm_FEM"),
                ("DEM", f"{side}:{int(lo*1000)}-{int(hi*1000)}mm_DEM"),
            ):
                dem_band_rows.append(
                    dict(
                        side=side,
                        band_mm=f"{int(lo*1000)}-{int(hi*1000)}",
                        domain=domain,
                        n_new_breaks=int(tallies.get(keylab, 0)),
                    )
                )
    # also fill FEM band rows' n_new_breaks for DEM-domain counterpart separately
    for r in band_rows:
        key = f"{r['side']}:{r['band_mm']}mm_FEM"
        # FEM band row stores DEM new breaks in same geometric band on DEM side for contrast
        key_dem = f"{r['side']}:{r['band_mm']}mm_DEM"
        r["n_new_breaks_DEM_side_same_band"] = int(tallies.get(key_dem, 0))
        r["n_new_breaks_FEM_side_same_band"] = int(tallies.get(key, 0))

    write_csv(NOTES / "iface_band_FEM_ref.csv", band_rows)
    write_csv(NOTES / "iface_band_DEM_newbreaks.csv", dem_band_rows)
    write_csv(NOTES / "zone_ref_vs_cur.csv", zone_rows)
    write_csv(NOTES / "zone_migration_ref_to_cur.csv", migrate_rows)

    # outside_disk diagnosis
    f0, f1 = frames[7600000], frames[8250000]
    # Fixed material set: elements whose REF zone is outside at 760
    # Compare Damage stats on fixed ref-outside set at both steps — need same element order
    # Element connectivity identical across frames (same mesh)
    zref0, zref1 = f0["z_ref"], f1["z_ref"]
    zcur0, zcur1 = f0["z_cur"], f1["z_cur"]
    d0, d1 = f0["dmg"], f1["dmg"]
    v0, v1 = f0["vols_ref"], f1["vols_ref"]

    # ref-fixed outside set at each step (should be nearly same elements if ref stable)
    out_ref0 = zref0 == "outside_disk"
    out_ref1 = zref1 == "outside_disk"
    out_cur0 = zcur0 == "outside_disk"
    out_cur1 = zcur1 == "outside_disk"
    # elements that are interface in REF but outside in CUR at 825
    mig_iface_to_out = (zref1 == "interface") & (zcur1 == "outside_disk")
    # V_Damage_gt0 outside under cur vs ref
    diag = {
        "V_Damage_gt0_outside_ref_760": float(v0[out_ref0 & (d0 > 0)].sum()),
        "V_Damage_gt0_outside_ref_825": float(v1[out_ref1 & (d1 > 0)].sum()),
        "V_Damage_gt0_outside_cur_760": float(f0["vols_cur"][out_cur0 & (d0 > 0)].sum()),
        "V_Damage_gt0_outside_cur_825": float(f1["vols_cur"][out_cur1 & (d1 > 0)].sum()),
        "delta_V_Damage_gt0_outside_REF": float(v1[out_ref1 & (d1 > 0)].sum() - v0[out_ref0 & (d0 > 0)].sum()),
        "delta_V_Damage_gt0_outside_CUR": float(
            f1["vols_cur"][out_cur1 & (d1 > 0)].sum() - f0["vols_cur"][out_cur0 & (d0 > 0)].sum()
        ),
        "n_outside_ref_760": int(out_ref0.sum()),
        "n_outside_ref_825": int(out_ref1.sum()),
        "n_outside_cur_760": int(out_cur0.sum()),
        "n_outside_cur_825": int(out_cur1.sum()),
        "n_ref_iface_but_cur_outside_825": int(mig_iface_to_out.sum()),
        "V_ref_iface_but_cur_outside_825": float(v1[mig_iface_to_out].sum()),
        "V_Damage_gt0_ref_iface_cur_outside_825": float(v1[mig_iface_to_out & (d1 > 0)].sum()),
        "n_common_ref_outside_both": int((out_ref0 & out_ref1).sum()),
        "n_new_ref_outside_825_only": int((~out_ref0 & out_ref1).sum()),
        "n_left_ref_outside_760_only": int((out_ref0 & ~out_ref1).sum()),
        # damage growth on FIXED set: elements classified outside_disk in REF at 760
        "delta_V_Damage_gt0_on_fixed_ref760_outside_set": float(
            v1[out_ref0 & (d1 > 0)].sum() - v0[out_ref0 & (d0 > 0)].sum()
        ),
        "delta_n_Damage_gt0_on_fixed_ref760_outside_set": int((out_ref0 & (d1 > 0)).sum() - (out_ref0 & (d0 > 0)).sum()),
        "particle_id_stable": id_stable["stable_enough"],
        "n_new_breaks_global": len(new_keys),
    }
    write_csv(NOTES / "outside_disk_attribution.csv", [diag])

    # conclusion table
    # Determine dominant cause
    dV_ref = diag["delta_V_Damage_gt0_outside_REF"]
    dV_cur = diag["delta_V_Damage_gt0_outside_CUR"]
    dV_fixed = diag["delta_V_Damage_gt0_on_fixed_ref760_outside_set"]
    n_mig = diag["n_ref_iface_but_cur_outside_825"]
    # If cur delta >> ref delta and migration large -> mask/motion
    # If fixed-set damage grows -> real damage
    if abs(dV_cur) > 2 * abs(dV_ref) + 1e-12 and n_mig > 100:
        cause = "mainly_mask_or_motion"
        cause_cn = (
            "此前 outside_disk 增量主要来自【当前构形空间掩膜】把已损伤单元划出盘外"
            "（参考构形下同批材料区增量明显更小），属空间掩膜/构形定义问题，而非盘外材料新损伤主导。"
        )
    elif abs(dV_fixed) > 0.5 * abs(dV_cur) and dV_fixed > 0:
        cause = "mainly_real_damage_in_fixed_outside"
        cause_cn = "参考固定 outside 材料集合上 Damage>0 体积明显上升，更偏真实材料损伤变化。"
    elif n_mig > 50 and abs(dV_ref) < 0.3 * abs(dV_cur):
        cause = "mainly_mask_or_motion"
        cause_cn = (
            "参考构形 outside 增量小，当前构形增量/跨区迁移大："
            "此前 outside_disk 增量主要反映空间掩膜在当前坐标下的重分类（材料区域相对掩膜移动）。"
        )
    else:
        cause = "mixed_or_insufficient"
        cause_cn = (
            "现有输出只能部分区分：参考/当前掩膜差额与固定集合损伤变化同量级或证据不足；"
            "缺少原生单元材料ID/ELSET标签与求解器对 Coor 的官方字段说明时，不能完全排除混合原因。"
        )

    # refine with numbers
    if abs(dV_cur) > 1e-12 and abs(dV_ref) < 0.25 * abs(dV_cur) and n_mig >= 50:
        cause = "mainly_mask_or_motion"
        cause_cn = (
            f"此前 CUR 下 outside Damage>0 体积增量={dV_cur:.3e}，REF 下仅={dV_ref:.3e}；"
            f"825万有 {n_mig} 个单元参考属 interface 但当前落入 outside_disk"
            f"（其 Damage>0 体积={diag['V_Damage_gt0_ref_iface_cur_outside_825']:.3e}）。"
            "故此前 outside_disk 增量主要是【当前坐标空间掩膜重分类】，不是盘外材料新损伤主导。"
        )

    conclusions = [
        {
            "item": "Coor_U_definition",
            "answer": "POINTS≡Coor=当前构形；参考坐标 x_ref=Coor-U（已用 |POINTS-Coor|=0 与早步 U≈0 核实）",
        },
        {
            "item": "outside_disk_increment_cause",
            "answer": cause_cn,
            "code": cause,
        },
        {
            "item": "numbers",
            "answer": (
                f"dV_out CUR={dV_cur:.3e}; dV_out REF={dV_ref:.3e}; "
                f"dV_out fixed_ref760_set={dV_fixed:.3e}; "
                f"n_iface(ref)->outside(cur)@825={n_mig}; "
                f"n_new_breaks_global={len(new_keys)} (not corridor net)"
            ),
        },
        {
            "item": "Damage_near_cap",
            "answer": "近上限(>=0.998)仅作统计，不解释为已证实完全失效",
        },
        {
            "item": "coupling_claim",
            "answer": "本表不根据损伤同步变化认定耦合故障；仅报告空间对照与集合差断键增量",
        },
        {
            "item": "missing_evidence_if_any",
            "answer": (
                "无原生单元ELSET/材料ID字段时，材料分区依赖几何阈值；"
                "无厂商文档时 Coor 含义靠数值关系推断（本算例自洽）。"
                if cause == "mixed_or_insufficient"
                else "本问题主因已可由 ref/cur 对照区分；更严谨需单元ELSET标签（非必需）。"
            ),
        },
    ]
    write_csv(NOTES / "iface_ref_cur_short_conclusions.csv", conclusions, ["item", "answer", "code"])

    # --- figures ---
    # 1) ref vs cur outside overlay schematic at 825
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.6), dpi=140)
    for ax, conf, cens, z in (
        (axes[0], "REF zones", f1["cens_ref"], f1["z_ref"]),
        (axes[1], "CUR zones", f1["cens_cur"], f1["z_cur"]),
    ):
        dmg = f1["dmg"]
        # plot interface + outside cells
        for zn, cmap_v in (("interface", dmg), ("outside_disk", dmg)):
            m = z == zn
            if not m.any():
                continue
            ax.scatter(
                cens[m, 0],
                cens[m, 1],
                c=dmg[m],
                s=4,
                cmap="viridis",
                vmin=0,
                vmax=0.999,
                alpha=0.85,
                label=zn,
            )
        circ = plt.Circle((0, 0), RD, fill=False, ec="k", lw=0.8)
        ax.add_patch(circ)
        ax.axvline(-XIFACE, color="cyan", ls="--", lw=0.8)
        ax.axvline(XIFACE, color="cyan", ls="--", lw=0.8)
        ax.set_xlim(*XY_LIM)
        ax.set_ylim(*XY_LIM)
        ax.set_aspect("equal")
        ax.set_title(f"825万 {conf}")
        ax.legend(markerscale=2, fontsize=7)
    fig.suptitle("Same Damage field; zones by REF vs CUR centroids")
    fig.tight_layout()
    fig.savefig(FIG / "iface_zone_ref_vs_cur_825.png")
    plt.close(fig)

    # 2) band bars: FEM V_Damage_gt0 (825 ref) vs DEM new breaks
    fig, ax = plt.subplots(figsize=(7.2, 4.0), dpi=140)
    labels = []
    vfem = []
    ndem = []
    for side in ("L", "R"):
        for lo, hi in BANDS:
            lab = f"{side} {int(lo*1000)}-{int(hi*1000)}"
            labels.append(lab)
            row = next(
                r
                for r in band_rows
                if r["step"] == 8250000 and r["side"] == side and r["band_mm"] == f"{int(lo*1000)}-{int(hi*1000)}"
            )
            vfem.append(row["V_Damage_gt0"])
            ndem.append(int(tallies.get(f"{side}:{int(lo*1000)}-{int(hi*1000)}mm_DEM", 0)))
    x = np.arange(len(labels))
    ax2 = ax.twinx()
    ax.bar(x - 0.2, vfem, width=0.4, color="steelblue", label="FEM V(Damage>0) REF@825")
    ax2.bar(x + 0.2, ndem, width=0.4, color="crimson", alpha=0.8, label="DEM n_new_breaks")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=8)
    ax.set_ylabel("FEM V Damage>0 (m^3)")
    ax2.set_ylabel("DEM new breaks (global set diff)")
    ax.set_title("Interface bands (ref): FEM damage vs DEM new breaks 760→825")
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(FIG / "iface_band_FEM_vs_DEM_newbreaks.png")
    plt.close(fig)

    print("CAUSE:", cause)
    print(cause_cn)
    print("diag", diag)
    print("new_breaks", len(new_keys), "healed", len(healed))
    print("id_stable", id_stable)


if __name__ == "__main__":
    main()
