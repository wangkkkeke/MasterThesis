# -*- coding: utf-8 -*-
"""Read-only FEM Damage vs DEM broken-bond spatial correlation for 15 MPa case.

Does not modify out- or inp. Writes only under scans/sigt_diag_15MPa/.
Does not claim Damage definition from source (workspace has no solver source).
"""
from __future__ import annotations

import csv
import struct
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import Normalize

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT_CASE = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa"
STEM = "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa"
INP = ROOT / "scans" / "sigt_scan_from12" / "sigt_15MPa" / f"{STEM}.inp"
DIAG = ROOT / "scans" / "sigt_diag_15MPa"
FIG = DIAG / "figures"
NOTES = DIAG / "00_readonly_notes"
FIG.mkdir(parents=True, exist_ok=True)
NOTES.mkdir(parents=True, exist_ok=True)

TARGETS = [2000000, 3500000, 4500000, 7600000, 8250000]
RD, XIN, H_C, W_I, X_C = 0.0255, 0.00975, 0.003, 0.002, 0.003
# FEM specimen strips (exclude plates): |x| >= XIN - W_I and |y| < RD - H_C roughly
# Use geometry zones for centroids (same as prior DEM audit).
ZONE_NAMES = ("center", "mid", "interface", "contact", "outside_disk")
DAMAGE_VMIN, DAMAGE_VMAX = 0.0, 0.999
XY_LIM = (-0.028, 0.028)
# View: XY plane, specimen disk, no plate clutter optional clip |y|<RD+0.001


def zone_of_xy(x: float, y: float) -> str:
    r2 = x * x + y * y
    if r2 > (RD + 1e-4) ** 2:
        return "outside_disk"
    ax, ay = abs(x), abs(y)
    if ay > RD - H_C:
        return "contact"
    if ax > XIN - W_I:
        return "interface"
    if ax < X_C:
        return "center"
    return "mid"


def read_bd(path: Path):
    rows = []
    with path.open(encoding="utf-8", errors="ignore") as f:
        hdr = [h.strip() for h in next(f).split(",")]
        for L in f:
            a = [x.strip() for x in L.split(",")]
            if len(a) >= 8:
                rows.append([float(x) for x in a[:8]])
    return hdr, np.asarray(rows)


def bd_at_step(bd: np.ndarray, step: int):
    """Nearest BD row; return dict with actual step and deltas."""
    i = int(np.argmin(np.abs(bd[:, 0] - step)))
    row = bd[i]
    return {
        "bd_step": int(row[0]),
        "bd_delta": int(row[0] - step),
        "Uy": float(row[1]),
        "Fy": float(row[2]),
        "sigma": float(row[3]),
        "Ek": float(row[4]),
        "Es": float(row[5]),
        "Eg": float(row[6]),
        "E": float(row[7]),
    }


def vtk_step_int(raw: bytes) -> int | None:
    i = raw.find(b"STEP")
    if i < 0:
        return None
    nl = raw.find(b"\n", i)
    blob = raw[nl + 1 : nl + 5]
    if len(blob) < 4:
        return None
    return int(struct.unpack(">i", blob)[0])


def parse_binary_unstructured(path: Path):
    """Parse MultiFracS BINARY unstructured VTK: points, cells, cell/point scalars."""
    raw = path.read_bytes()
    step = vtk_step_int(raw)

    i = raw.find(b"POINTS")
    nl = raw.find(b"\n", i)
    npts = int(raw[i:nl].decode().split()[1])
    dtype_pt = raw[i:nl].decode().split()[2].lower()
    assert dtype_pt == "float"
    off = nl + 1
    pts = np.frombuffer(raw[off : off + npts * 12], dtype=">f4").reshape(npts, 3).astype(np.float64)
    off += npts * 12

    j = raw.find(b"CELLS", off)
    nl = raw.find(b"\n", j)
    parts = raw[j:nl].decode().split()
    ncell, csize = int(parts[1]), int(parts[2])
    off = nl + 1
    cells_flat = np.frombuffer(raw[off : off + csize * 4], dtype=">i4")
    off += csize * 4

    conn = []
    idx = 0
    for _ in range(ncell):
        n = int(cells_flat[idx])
        ids = cells_flat[idx + 1 : idx + 1 + n].astype(int)
        conn.append(ids)
        idx += 1 + n

    # CELL_TYPES (skip payload)
    ct = raw.find(b"CELL_TYPES", off)
    if ct >= 0:
        nl = raw.find(b"\n", ct)
        nct = int(raw[ct:nl].decode().split()[1])
        off = nl + 1 + nct * 4

    cell_fields = {}
    point_fields = {}
    pos = 0
    while True:
        p = raw.find(b"SCALARS ", pos)
        if p < 0:
            break
        cd = raw.rfind(b"CELL_DATA", 0, p)
        pd = raw.rfind(b"POINT_DATA", 0, p)
        is_cell = cd > pd
        n = ncell if is_cell else npts
        try:
            name2, arr2 = _read_scalar_at(raw, p, n)
            if is_cell:
                cell_fields[name2] = arr2
            else:
                point_fields[name2] = arr2
        except Exception:
            pass
        pos = p + 8

    return {
        "path": path,
        "step_header": step,
        "pts": pts,
        "conn": conn,
        "ncell": ncell,
        "npts": npts,
        "cell": cell_fields,
        "point": point_fields,
    }


def _read_scalar_at(raw: bytes, p: int, n: int):
    nl = raw.find(b"\n", p)
    hdr = raw[p:nl].decode().split()
    name = hdr[1]
    typ = hdr[2].lower()
    ncomp = int(hdr[3]) if len(hdr) > 3 else 1
    p2 = nl + 1
    if raw.startswith(b"LOOKUP_TABLE", p2):
        nl2 = raw.find(b"\n", p2)
        p2 = nl2 + 1
    nbytes = 8 if typ == "double" else 4
    if typ == "float":
        arr = np.frombuffer(raw[p2 : p2 + n * ncomp * nbytes], dtype=">f4").astype(np.float64)
    elif typ == "double":
        arr = np.frombuffer(raw[p2 : p2 + n * ncomp * nbytes], dtype=">f8")
    elif typ == "int":
        arr = np.frombuffer(raw[p2 : p2 + n * ncomp * nbytes], dtype=">i4").astype(np.int64)
    else:
        raise ValueError(typ)
    if ncomp > 1:
        arr = arr.reshape(n, ncomp)
    return name, arr


def tet_volume(pts4: np.ndarray) -> float:
    a, b, c, d = pts4
    return abs(np.dot(b - a, np.cross(c - a, d - a))) / 6.0


def cell_centroids_volumes(pts: np.ndarray, conn: list):
    cens = np.zeros((len(conn), 3), float)
    vols = np.zeros(len(conn), float)
    for i, ids in enumerate(conn):
        xyz = pts[ids]
        cens[i] = xyz.mean(0)
        if len(ids) == 4:
            vols[i] = tet_volume(xyz)
        elif len(ids) == 3:
            # triangle area * unit thickness not defined; use area in XY as proxy marked separately
            vols[i] = 0.5 * abs(np.cross(xyz[1, :2] - xyz[0, :2], xyz[2, :2] - xyz[0, :2]))
        else:
            # general: convex hull approx via mean of face tets from first vertex
            if len(ids) >= 4:
                v = 0.0
                p0 = xyz[0]
                for k in range(1, len(ids) - 2):
                    v += abs(np.dot(xyz[k] - p0, np.cross(xyz[k + 1] - p0, xyz[k + 2] - p0))) / 6.0
                vols[i] = v
            else:
                vols[i] = np.nan
    return cens, vols


def read_bonds_ascii(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float)
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A, B = pts[0::2][:ncell], pts[1::2][:ncell]
    # broken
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
    br = np.asarray(vals[:ncell], float).astype(int)
    mid = 0.5 * (A + B)
    return A, B, br, mid


def match_files(step: int):
    m = OUT_CASE / f"{STEM}-M-{step}.vtk"
    s = OUT_CASE / f"{STEM}-stress-{step}.vtk"
    b = OUT_CASE / f"{STEM}-dem-bonds-{step}.vtk"
    row = {
        "target_step": step,
        "M_exists": m.is_file(),
        "stress_exists": s.is_file(),
        "bonds_exists": b.is_file(),
        "M_path": str(m.name) if m.is_file() else "",
        "stress_path": str(s.name) if s.is_file() else "",
        "bonds_path": str(b.name) if b.is_file() else "",
        "M_header_step": None,
        "stress_header_step": None,
        "M_delta": None,
        "stress_delta": None,
        "bonds_filename_step": step if b.is_file() else None,
        "bonds_delta": 0 if b.is_file() else None,
        "exact_match": False,
    }
    if m.is_file():
        raw = m.read_bytes()
        hs = vtk_step_int(raw)
        row["M_header_step"] = hs
        row["M_delta"] = None if hs is None else hs - step
    if s.is_file():
        raw = s.read_bytes()
        hs = vtk_step_int(raw)
        row["stress_header_step"] = hs
        row["stress_delta"] = None if hs is None else hs - step
    row["exact_match"] = (
        row["M_exists"]
        and row["stress_exists"]
        and row["bonds_exists"]
        and row["M_delta"] == 0
        and row["stress_delta"] == 0
        and row["bonds_delta"] == 0
    )
    return row, m, s, b


def damage_evidence_from_inp():
    """Collect available evidence; do NOT invent source definition."""
    notes = {
        "source_code_available": False,
        "DamageCriticalValue_keyword_in_inp": False,
        "material_card_line13_present": False,
        "material_card_contains_0p999": False,
        "observed_Damage_range_note": "from outputs: [0, 0.999]; n(Damage>=1)=0 in series",
        "definition_status": "未知",
        "evidence": [],
    }
    if not INP.is_file():
        notes["evidence"].append("inp missing")
        return notes
    text = INP.read_text(encoding="utf-8", errors="ignore")
    notes["DamageCriticalValue_keyword_in_inp"] = "*DamageCriticalValue" in text
    if "13,5.33333e+09" in text or "13,5.33333e+09,3.2e+09,5e+06" in text:
        notes["material_card_line13_present"] = True
    if ",0.999," in text or ",0.999,-10" in text:
        notes["material_card_contains_0p999"] = True
    notes["evidence"].append(
        "FEM material card third line starts with itype=13 and ends param block with 0.999 "
        "(same value as observed Damage ceiling). Field-by-field meaning of line 13 NOT documented in workspace."
    )
    notes["evidence"].append(
        "No *DamageCriticalValue in this inp. No solver source in workspace. "
        "Cannot confirm whether Damage is continuum damage variable, cohesive damage, or other."
    )
    notes["evidence"].append(
        "Therefore: Damage>0 = nonzero damage indicator only; Damage=0.999 = at output ceiling, "
        "NOT proven as complete element failure."
    )
    notes["definition_status"] = "未知"
    return notes


def analyze_frame(step: int, mpath: Path, spath: Path, bpath: Path, dmg_clim):
    M = parse_binary_unstructured(mpath)
    S = parse_binary_unstructured(spath)
    A, B, br, mid = read_bonds_ascii(bpath)

    # Prefer M Damage; cross-check stress Damage
    dmg = np.asarray(M["cell"]["Damage"], float)
    dmg_s = np.asarray(S["cell"]["Damage"], float) if "Damage" in S["cell"] else None
    plast_now = np.asarray(M["cell"].get("plastic_now", np.zeros(M["ncell"])), float)
    plast_past = np.asarray(M["cell"].get("plastic_past", np.zeros(M["ncell"])), float)

    cens, vols = cell_centroids_volumes(M["pts"], M["conn"])
    # Prefer deformed geometry: if POINT U available, use Coor or pts+U
    if "U" in M["point"]:
        U = np.asarray(M["point"]["U"], float).reshape(-1, 3)
        pts_def = M["pts"] + U
        cens, vols = cell_centroids_volumes(pts_def, M["conn"])
        pts_plot = pts_def
    else:
        pts_plot = M["pts"]

    zones = np.array([zone_of_xy(c[0], c[1]) for c in cens])
    gt0 = dmg > 0
    # near-ceiling: at material/output cap (not claimed as failed)
    near_cap = dmg >= 0.998

    V_tot = float(np.nansum(vols))
    V_gt0 = float(np.nansum(vols[gt0]))
    V_cap = float(np.nansum(vols[near_cap]))

    zone_stats = {}
    for z in ZONE_NAMES:
        msk = zones == z
        zone_stats[z] = {
            "n_cell": int(msk.sum()),
            "n_Damage_gt0": int((msk & gt0).sum()),
            "V_cell": float(np.nansum(vols[msk])),
            "V_Damage_gt0": float(np.nansum(vols[msk & gt0])),
            "mean_Damage": float(dmg[msk].mean()) if msk.any() else 0.0,
            "max_Damage": float(dmg[msk].max()) if msk.any() else 0.0,
            "n_near_cap": int((msk & near_cap).sum()),
        }

    # DEM broken
    broken = br > 0
    mid_b = mid[broken]
    A_b, B_b = A[broken], B[broken]
    dem_zone = np.array([zone_of_xy(m[0], m[1]) for m in mid_b]) if len(mid_b) else np.array([])
    dem_zone_counts = {z: int((dem_zone == z).sum()) for z in ZONE_NAMES}

    # Spatial overlap proxy: broken midpoints near FEM gt0 centroids (within 2 mm)
    overlap_note = "unknown"
    n_broken_near_fem_dmg = 0
    if broken.any() and gt0.any():
        fem_xy = cens[gt0][:, :2]
        # subsample if huge
        dem_xy = mid_b[:, :2]
        # coarse grid hash
        cell = 0.002
        buckets = {}
        for i, p in enumerate(fem_xy):
            key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)))
            buckets.setdefault(key, []).append(i)
        thr = 0.002
        thr2 = thr * thr
        for p in dem_xy:
            ix, iy = int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell))
            hit = False
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for j in buckets.get((ix + dx, iy + dy), []):
                        d = fem_xy[j] - p
                        if d[0] * d[0] + d[1] * d[1] <= thr2:
                            hit = True
                            break
                    if hit:
                        break
                if hit:
                    break
            if hit:
                n_broken_near_fem_dmg += 1
        overlap_note = f"broken mids within 2mm of any Damage>0 cell centroid: {n_broken_near_fem_dmg}/{int(broken.sum())}"

    # stress cross-check
    dmg_diff_max = None
    if dmg_s is not None and len(dmg_s) == len(dmg):
        dmg_diff_max = float(np.max(np.abs(dmg - dmg_s)))

    summary = {
        "step": step,
        "n_cell": int(M["ncell"]),
        "Damage_mean": float(dmg.mean()),
        "Damage_max": float(dmg.max()),
        "n_Damage_gt0": int(gt0.sum()),
        "frac_n_Damage_gt0": float(gt0.mean()),
        "V_tot": V_tot,
        "V_Damage_gt0": V_gt0,
        "frac_V_Damage_gt0": (V_gt0 / V_tot) if V_tot > 0 else float("nan"),
        "n_near_cap_0p998": int(near_cap.sum()),
        "V_near_cap": V_cap,
        "frac_V_near_cap": (V_cap / V_tot) if V_tot > 0 else float("nan"),
        "n_plastic_now": int((plast_now > 0).sum()),
        "n_plastic_past": int((plast_past > 0).sum()),
        "N_broken_DEM": int(broken.sum()),
        "N_bonds": int(len(br)),
        "dem_zone_counts": dem_zone_counts,
        "zone_stats": zone_stats,
        "overlap_2mm": overlap_note,
        "n_broken_near_fem_dmg": n_broken_near_fem_dmg,
        "M_vs_stress_Damage_maxabs": dmg_diff_max,
        "cell_field_names": sorted(M["cell"].keys()),
        "stress_field_names": sorted(S["cell"].keys()),
    }

    plot_pack = dict(
        pts=pts_plot,
        conn=M["conn"],
        cens=cens,
        dmg=dmg,
        A_b=A_b,
        B_b=B_b,
        mid_b=mid_b,
        zones=zones,
        gt0=gt0,
    )
    return summary, plot_pack


def draw_overlay(step: int, pack: dict, out_png: Path, clim=(DAMAGE_VMIN, DAMAGE_VMAX)):
    pts, conn, dmg = pack["pts"], pack["conn"], pack["dmg"]
    # Build XY polygons for tets projected (use nodes)
    polys = []
    colors = []
    for ids, d in zip(conn, dmg):
        xy = pts[ids][:, :2]
        # convex hull order approx: sort by angle around centroid
        c = xy.mean(0)
        ang = np.arctan2(xy[:, 1] - c[1], xy[:, 0] - c[0])
        order = np.argsort(ang)
        polys.append(xy[order])
        colors.append(d)
    fig, ax = plt.subplots(figsize=(6.2, 6.0), dpi=140)
    pc = PolyCollection(
        polys,
        array=np.asarray(colors),
        cmap="viridis",
        norm=Normalize(vmin=clim[0], vmax=clim[1]),
        linewidths=0.0,
        alpha=0.95,
    )
    ax.add_collection(pc)
    # DEM broken overlay — independent layer, solid red lines
    if len(pack["A_b"]):
        segs = np.stack([pack["A_b"][:, :2], pack["B_b"][:, :2]], axis=1)
        lc = LineCollection(segs, colors="red", linewidths=0.35, alpha=0.85, zorder=5, label="DEM broken")
        ax.add_collection(lc)
    # zone guides
    ax.axvline(-(XIN - W_I), color="cyan", ls="--", lw=0.7, alpha=0.8)
    ax.axvline(+(XIN - W_I), color="cyan", ls="--", lw=0.7, alpha=0.8, label="interface |x|")
    ax.axvline(-X_C, color="orange", ls=":", lw=0.7, alpha=0.8)
    ax.axvline(+X_C, color="orange", ls=":", lw=0.7, alpha=0.8, label="center |x|")
    ax.axhline(-(RD - H_C), color="magenta", ls="--", lw=0.6, alpha=0.7)
    ax.axhline(+(RD - H_C), color="magenta", ls="--", lw=0.6, alpha=0.7, label="contact |y|")
    circ = plt.Circle((0, 0), RD, fill=False, ec="k", lw=0.8)
    ax.add_patch(circ)
    ax.set_xlim(*XY_LIM)
    ax.set_ylim(*XY_LIM)
    ax.set_aspect("equal")
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(f"15 MPa step={step}: FEM Damage + DEM broken")
    cb = fig.colorbar(pc, ax=ax, fraction=0.046, pad=0.04)
    cb.set_label("FEM Damage (continuous; cap=0.999)")
    ax.legend(loc="upper right", fontsize=7, framealpha=0.85)
    fig.tight_layout()
    fig.savefig(out_png)
    plt.close(fig)


def write_csv(path: Path, rows: list, fieldnames=None):
    if not rows:
        return
    if fieldnames is None:
        keys = set()
        for r in rows:
            keys.update(r.keys())
        fieldnames = sorted(keys)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def main():
    match_rows = []
    paths = {}
    for step in TARGETS:
        row, m, s, b = match_files(step)
        match_rows.append(row)
        paths[step] = (m, s, b)
        print(
            f"match step={step} exact={row['exact_match']} "
            f"MΔ={row['M_delta']} stressΔ={row['stress_delta']} bondsΔ={row['bonds_delta']}"
        )

    write_csv(
        NOTES / "step_match_FEM_DEM.csv",
        match_rows,
        fieldnames=[
            "target_step",
            "exact_match",
            "M_exists",
            "stress_exists",
            "bonds_exists",
            "M_header_step",
            "stress_header_step",
            "bonds_filename_step",
            "M_delta",
            "stress_delta",
            "bonds_delta",
            "M_path",
            "stress_path",
            "bonds_path",
        ],
    )

    evid = damage_evidence_from_inp()
    with (NOTES / "Damage_definition_status.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["key", "value"])
        for k, v in evid.items():
            if k == "evidence":
                for i, e in enumerate(v):
                    w.writerow([f"evidence_{i+1}", e])
            else:
                w.writerow([k, v])

    hdr, bd = read_bd(OUT_CASE / f"z-BD-{STEM}.csv")
    print("BD hdr", hdr[:8])

    summaries = []
    zone_flat = []
    curve_rows = []
    packs = {}

    for step in TARGETS:
        row = next(r for r in match_rows if r["target_step"] == step)
        if not row["exact_match"]:
            print(f"SKIP plot/stats for {step}: not exact match")
            continue
        m, s, b = paths[step]
        summary, pack = analyze_frame(step, m, s, b, (DAMAGE_VMIN, DAMAGE_VMAX))
        packs[step] = pack
        summaries.append(summary)
        bdinfo = bd_at_step(bd, step)
        curve_rows.append(
            {
                "target_step": step,
                **{k: bdinfo[k] for k in bdinfo},
                "Damage_mean": summary["Damage_mean"],
                "Damage_max": summary["Damage_max"],
                "n_Damage_gt0": summary["n_Damage_gt0"],
                "frac_V_Damage_gt0": summary["frac_V_Damage_gt0"],
                "n_near_cap_0p998": summary["n_near_cap_0p998"],
                "frac_V_near_cap": summary["frac_V_near_cap"],
                "N_broken_DEM": summary["N_broken_DEM"],
                "n_broken_near_fem_dmg_2mm": summary["n_broken_near_fem_dmg"],
                "observation": "",
                "inference": "",
            }
        )
        for z, st in summary["zone_stats"].items():
            zone_flat.append({"step": step, "zone": z, **st})
        print(
            f"step {step}: Dam mean={summary['Damage_mean']:.4f} "
            f"n_gt0={summary['n_Damage_gt0']} Vfrac={summary['frac_V_Damage_gt0']:.4f} "
            f"broken={summary['N_broken_DEM']} near={summary['n_broken_near_fem_dmg']}"
        )

    # Fill observation vs inference for curve table (short)
    # Peak ~760万 for 15 MPa from prior audit
    for r in curve_rows:
        st = r["target_step"]
        if st == 2000000:
            r["observation"] = "Damage已出现非零；DEM已有断键"
            r["inference"] = "峰前早期：两域损伤并存，机制未定"
        elif st == 3500000:
            r["observation"] = "Damage体积占比与断键数相对200万上升"
            r["inference"] = "峰前扩展阶段（推断）"
        elif st == 4500000:
            r["observation"] = "Damage与断键继续升高"
            r["inference"] = "仍属加载上升段附近（需对照Fy）"
        elif st == 7600000:
            r["observation"] = "接近原审计峰值步；Damage高、断键多"
            r["inference"] = "峰时两域高损伤并存；是否单一贯穿机制=未证实"
        elif st == 8250000:
            r["observation"] = "相对760万 Damage与断键变化见delta表"
            r["inference"] = "峰后：看集中/扩展/偏转是否发生"

    # delta 760 -> 825
    s760 = next(s for s in summaries if s["step"] == 7600000)
    s825 = next(s for s in summaries if s["step"] == 8250000)
    delta_rows = [
        {
            "metric": "Damage_mean",
            "v760": s760["Damage_mean"],
            "v825": s825["Damage_mean"],
            "delta": s825["Damage_mean"] - s760["Damage_mean"],
            "kind": "observation",
        },
        {
            "metric": "n_Damage_gt0",
            "v760": s760["n_Damage_gt0"],
            "v825": s825["n_Damage_gt0"],
            "delta": s825["n_Damage_gt0"] - s760["n_Damage_gt0"],
            "kind": "observation",
        },
        {
            "metric": "frac_V_Damage_gt0",
            "v760": s760["frac_V_Damage_gt0"],
            "v825": s825["frac_V_Damage_gt0"],
            "delta": s825["frac_V_Damage_gt0"] - s760["frac_V_Damage_gt0"],
            "kind": "observation",
        },
        {
            "metric": "frac_V_near_cap",
            "v760": s760["frac_V_near_cap"],
            "v825": s825["frac_V_near_cap"],
            "delta": s825["frac_V_near_cap"] - s760["frac_V_near_cap"],
            "kind": "observation",
        },
        {
            "metric": "N_broken_DEM",
            "v760": s760["N_broken_DEM"],
            "v825": s825["N_broken_DEM"],
            "delta": s825["N_broken_DEM"] - s760["N_broken_DEM"],
            "kind": "observation",
        },
        {
            "metric": "n_broken_near_fem_dmg_2mm",
            "v760": s760["n_broken_near_fem_dmg"],
            "v825": s825["n_broken_near_fem_dmg"],
            "delta": s825["n_broken_near_fem_dmg"] - s760["n_broken_near_fem_dmg"],
            "kind": "observation",
        },
    ]
    for z in ZONE_NAMES:
        z0, z1 = s760["zone_stats"][z], s825["zone_stats"][z]
        delta_rows.append(
            {
                "metric": f"zone_{z}_V_Damage_gt0",
                "v760": z0["V_Damage_gt0"],
                "v825": z1["V_Damage_gt0"],
                "delta": z1["V_Damage_gt0"] - z0["V_Damage_gt0"],
                "kind": "observation",
            }
        )
        delta_rows.append(
            {
                "metric": f"zone_{z}_n_broken_DEM",
                "v760": s760["dem_zone_counts"].get(z, 0),
                "v825": s825["dem_zone_counts"].get(z, 0),
                "delta": s825["dem_zone_counts"].get(z, 0) - s760["dem_zone_counts"].get(z, 0),
                "kind": "observation",
            }
        )

    # annotate Fy etc
    for r in curve_rows:
        pass

    # observations for Fy alignment
    for r in curve_rows:
        r["observation"] = (
            f"Fy={r['Fy']:.4g} Uy={r['Uy']:.4g} Ek={r['Ek']:.4g}; "
            f"Dam_mean={r['Damage_mean']:.4f} Vgt0={r['frac_V_Damage_gt0']:.4f} "
            f"broken={r['N_broken_DEM']}; " + r["observation"]
        )

    write_csv(
        NOTES / "fem_damage_dem_summary.csv",
        [
            {
                "step": s["step"],
                "Damage_mean": s["Damage_mean"],
                "Damage_max": s["Damage_max"],
                "n_Damage_gt0": s["n_Damage_gt0"],
                "frac_n_Damage_gt0": s["frac_n_Damage_gt0"],
                "V_tot": s["V_tot"],
                "V_Damage_gt0": s["V_Damage_gt0"],
                "frac_V_Damage_gt0": s["frac_V_Damage_gt0"],
                "n_near_cap_0p998": s["n_near_cap_0p998"],
                "V_near_cap": s["V_near_cap"],
                "frac_V_near_cap": s["frac_V_near_cap"],
                "n_plastic_now": s["n_plastic_now"],
                "n_plastic_past": s["n_plastic_past"],
                "N_broken_DEM": s["N_broken_DEM"],
                "n_broken_near_fem_dmg_2mm": s["n_broken_near_fem_dmg"],
                "M_vs_stress_Damage_maxabs": s["M_vs_stress_Damage_maxabs"],
                "overlap_2mm": s["overlap_2mm"],
            }
            for s in summaries
        ],
    )
    write_csv(NOTES / "fem_damage_zone_stats.csv", zone_flat)
    write_csv(NOTES / "curve_Damage_Fy_Uy_Ek.csv", curve_rows)
    write_csv(NOTES / "delta_760_to_825.csv", delta_rows)

    # conclusion short table
    # Compute interface share of FEM damage volume and DEM breaks at 760/825
    def iface_shares(s):
        V_i = s["zone_stats"]["interface"]["V_Damage_gt0"]
        V_all = s["V_Damage_gt0"] + 1e-30
        Nb_i = s["dem_zone_counts"].get("interface", 0)
        Nb = s["N_broken_DEM"] + 1e-30
        return V_i / V_all, Nb_i / Nb

    v760i, b760i = iface_shares(s760)
    v825i, b825i = iface_shares(s825)
    # center
    def ctr_shares(s):
        V_c = s["zone_stats"]["center"]["V_Damage_gt0"]
        V_all = s["V_Damage_gt0"] + 1e-30
        Nb_c = s["dem_zone_counts"].get("center", 0)
        Nb = s["N_broken_DEM"] + 1e-30
        return V_c / V_all, Nb_c / Nb

    v760c, b760c = ctr_shares(s760)
    v825c, b825c = ctr_shares(s825)

    # spatial correspondence qualitative from numbers
    near_frac_760 = s760["n_broken_near_fem_dmg"] / max(s760["N_broken_DEM"], 1)
    near_frac_825 = s825["n_broken_near_fem_dmg"] / max(s825["N_broken_DEM"], 1)

    conclusions = [
        {
            "question": "FEM高损伤区是否与DEM断键密集区对应",
            "answer_type": "observation",
            "answer": (
                f"2mm邻域重叠: 760万 {s760['n_broken_near_fem_dmg']}/{s760['N_broken_DEM']}={near_frac_760:.3f}; "
                f"825万 {s825['n_broken_near_fem_dmg']}/{s825['N_broken_DEM']}={near_frac_825:.3f}. "
                f"界面区 Damage体积份额 760={v760i:.3f} 825={v825i:.3f}; "
                f"界面区断键份额 760={b760i:.3f} 825={b825i:.3f}; "
                f"中心区 Damage份额 760={v760c:.3f} 断键份额 760={b760c:.3f}."
            ),
        },
        {
            "question": "760->825万损伤分布是否集中/扩展/偏转",
            "answer_type": "observation",
            "answer": (
                f"Δn_gt0={s825['n_Damage_gt0']-s760['n_Damage_gt0']}, "
                f"ΔfracV_gt0={s825['frac_V_Damage_gt0']-s760['frac_V_Damage_gt0']:.4f}, "
                f"ΔfracV_cap={s825['frac_V_near_cap']-s760['frac_V_near_cap']:.4f}, "
                f"ΔN_broken={s825['N_broken_DEM']-s760['N_broken_DEM']}. "
                f"详见 delta_760_to_825.csv 与五帧图。"
            ),
        },
        {
            "question": "现有证据支持何种破坏机制",
            "answer_type": "inference_limit",
            "answer": (
                "仅能确认 FEM Damage 与 DEM 断键同时发展；"
                "因 Damage 精确定义=未知，且重叠度量是几何邻域代理，"
                "不能据此断言单一贯穿裂纹或单一界面剥离机制。"
            ),
        },
        {
            "question": "Damage是否等于完全断裂",
            "answer_type": "definition",
            "answer": "未知。Damage>0仅作非零损伤统计；0.999为输出/材料卡上限观测值，不证明单元完全失效。",
        },
        {
            "question": "最优先下一步调试方向",
            "answer_type": "recommendation",
            "answer": "",  # filled after numbers
        },
    ]

    # Choose priority debug direction from actual spatial pattern
    # If most FEM damage in interface and DEM breaks more center/mid -> interface FEM vs DEM path mismatch
    # If high near-overlap at interface -> prioritize FEM-DEM interface failure coupling check
    # If Damage expands in FEM while DEM breaks grow off-corridor -> dual mechanism
    iface_dmg_dom = v760i > 0.4
    center_brk_dom = b760c > 0.25
    if iface_dmg_dom and near_frac_760 < 0.35:
        priority = (
            "优先核查 FEM–DEM 交界：FEM 高损伤体积偏界面，但 DEM 断键与 FEM Damage>0 单元的 2mm 邻域重叠偏低，"
            "需在不改参数前提下用现有帧量化交界两侧损伤是否错位（而非先改 sig_t）。"
        )
    elif near_frac_760 >= 0.35 and (v760i + b760i) > 0.5:
        priority = (
            "优先核查 FEM 交界损伤机制定义：两域在界面邻域重叠较高，但 Damage 失效阈值未知，"
            "应先从材料卡 itype=13 字段文档/厂商说明确认 Damage→失效判据，再解释峰后扩展。"
        )
    else:
        priority = (
            "优先继续只读量化双域并行发展：现有空间证据更支持 FEM Damage 与 DEM 断键同时发展、"
            "而非单一机制；下一步用分区体积份额与断键增量对照峰后 760–825 万是否发生偏转。"
        )
    conclusions[-1]["answer"] = priority

    write_csv(
        NOTES / "short_conclusions.csv",
        conclusions,
        fieldnames=["question", "answer_type", "answer"],
    )

    # figures
    for step in TARGETS:
        if step not in packs:
            continue
        draw_overlay(step, packs[step], FIG / f"overlay_Damage_broken_step_{step}.png")

    # panel figure 1x5
    fig, axes = plt.subplots(1, 5, figsize=(16, 3.4), dpi=140)
    for ax, step in zip(axes, TARGETS):
        pack = packs[step]
        pts, conn, dmg = pack["pts"], pack["conn"], pack["dmg"]
        polys, colors = [], []
        for ids, d in zip(conn, dmg):
            xy = pts[ids][:, :2]
            c = xy.mean(0)
            ang = np.arctan2(xy[:, 1] - c[1], xy[:, 0] - c[0])
            polys.append(xy[np.argsort(ang)])
            colors.append(d)
        pc = PolyCollection(
            polys,
            array=np.asarray(colors),
            cmap="viridis",
            norm=Normalize(vmin=DAMAGE_VMIN, vmax=DAMAGE_VMAX),
            linewidths=0.0,
        )
        ax.add_collection(pc)
        if len(pack["A_b"]):
            segs = np.stack([pack["A_b"][:, :2], pack["B_b"][:, :2]], axis=1)
            ax.add_collection(LineCollection(segs, colors="red", linewidths=0.25, alpha=0.85, zorder=5))
        ax.set_xlim(*XY_LIM)
        ax.set_ylim(*XY_LIM)
        ax.set_aspect("equal")
        ax.set_title(f"{step}", fontsize=9)
        ax.tick_params(labelsize=7)
    fig.colorbar(pc, ax=axes.ravel().tolist(), fraction=0.02, pad=0.02, label="Damage")
    fig.suptitle("15 MPa unified view: FEM Damage + DEM broken (red)", fontsize=11)
    fig.savefig(FIG / "overlay_Damage_broken_panel_5steps.png", bbox_inches="tight")
    plt.close(fig)

    # curve sync figure
    steps = [r["target_step"] for r in curve_rows]
    fig, ax = plt.subplots(3, 1, figsize=(7, 7), sharex=True, dpi=140)
    ax[0].plot(steps, [r["Fy"] for r in curve_rows], "o-", label="Fy")
    ax[0].set_ylabel("Fy")
    ax[0].legend()
    ax[1].plot(steps, [r["Damage_mean"] for r in curve_rows], "s-", label="Damage_mean")
    ax[1].plot(steps, [r["frac_V_Damage_gt0"] for r in curve_rows], "^-", label="frac_V(Damage>0)")
    ax[1].set_ylabel("FEM Damage")
    ax[1].legend(fontsize=8)
    ax[2].plot(steps, [r["N_broken_DEM"] for r in curve_rows], "o-", color="red", label="N_broken")
    ax[2].plot(steps, [r["Ek"] for r in curve_rows], "x-", label="Ek")
    ax[2].set_ylabel("broken / Ek")
    ax[2].set_xlabel("step")
    ax[2].legend(fontsize=8)
    fig.suptitle("15 MPa keyframes: Fy / Damage / broken+Ek")
    fig.tight_layout()
    fig.savefig(FIG / "curve_Damage_Fy_broken_Ek.png")
    plt.close(fig)

    print("DONE")
    print("priority:", priority)
    for c in conclusions:
        print("-", c["question"], "=>", c["answer"][:180])


if __name__ == "__main__":
    main()
