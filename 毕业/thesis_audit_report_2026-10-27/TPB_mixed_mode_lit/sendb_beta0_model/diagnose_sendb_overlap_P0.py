# -*- coding: utf-8 -*-
"""P0 read-only: SENDB beta=0 initial pad-specimen geometric overlap vs early Monitor Fy.
No INP edit, no rerun, no Path-A.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
INP = ROOT / "SENDB_beta0_channel_cal.inp"
GEO = ROOT / "sendb_beta0.geo"
MON = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版"
    r"\out-SENDB_beta0_channel_cal"
)
OUT = ROOT / "channel_diag_P0"
OUT.mkdir(exist_ok=True)


def parse_geo_gap():
    text = GEO.read_text(encoding="utf-8", errors="replace")
    kv = {}
    for m in re.finditer(
        r"^\s*(L|W|B|a|d|pad_half_x|pad_h|gap|tn)\s*=\s*([^;]+);",
        text,
        re.M,
    ):
        kv[m.group(1)] = float(eval(m.group(2), {"__builtins__": {}}, {}))
    return kv


def parse_inp_sets(path: Path):
    nodes = {}
    nsets = {}
    elsets_nodes = {}  # elset -> set of node ids from C3D4
    cur_elset = None
    cur_nset = None
    mode = None
    with path.open(encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("//"):
                continue
            if line.startswith("*"):
                mode = None
                cur_elset = None
                cur_nset = None
                u = line.upper()
                if u.startswith("*NODE"):
                    mode = "node"
                elif u.startswith("*ELEMENT"):
                    mode = "elem"
                    m = re.search(r"ELSET\s*=\s*([^\s,]+)", line, re.I)
                    cur_elset = m.group(1) if m else None
                    if cur_elset and cur_elset not in elsets_nodes:
                        elsets_nodes[cur_elset] = set()
                elif u.startswith("*NSET"):
                    mode = "nset"
                    m = re.search(r"NSET\s*=\s*([^\s,]+)", line, re.I)
                    cur_nset = m.group(1) if m else None
                    if cur_nset and cur_nset not in nsets:
                        nsets[cur_nset] = []
                elif u.startswith("*ELSET"):
                    mode = None
                continue
            if mode == "node":
                parts = [p.strip() for p in line.split(",") if p.strip() != ""]
                if len(parts) >= 4:
                    nid = int(float(parts[0]))
                    nodes[nid] = (
                        float(parts[1]),
                        float(parts[2]),
                        float(parts[3]),
                    )
            elif mode == "elem" and cur_elset:
                parts = [p.strip() for p in line.split(",") if p.strip() != ""]
                if len(parts) >= 5:
                    for p in parts[1:5]:
                        elsets_nodes[cur_elset].add(int(float(p)))
            elif mode == "nset" and cur_nset:
                parts = [p.strip() for p in line.split(",") if p.strip() != ""]
                for p in parts:
                    nsets[cur_nset].append(int(float(p)))
    return nodes, nsets, elsets_nodes


def bbox(nodes, ids):
    pts = np.array([nodes[i] for i in ids], dtype=float)
    return {
        "n": len(ids),
        "xmin": float(pts[:, 0].min()),
        "xmax": float(pts[:, 0].max()),
        "ymin": float(pts[:, 1].min()),
        "ymax": float(pts[:, 1].max()),
        "zmin": float(pts[:, 2].min()),
        "zmax": float(pts[:, 2].max()),
    }


def face_nodes(nodes, ids, which, tol=1e-9):
    """which: ymin|ymax of the set."""
    ys = {i: nodes[i][1] for i in ids}
    y0 = min(ys.values()) if which == "ymin" else max(ys.values())
    return sorted(i for i, y in ys.items() if abs(y - y0) <= tol), y0


def xy_overlap_area(bb_a, bb_b):
    dx = max(0.0, min(bb_a["xmax"], bb_b["xmax"]) - max(bb_a["xmin"], bb_b["xmin"]))
    dz = max(0.0, min(bb_a["zmax"], bb_b["zmax"]) - max(bb_a["zmin"], bb_b["zmin"]))
    return dx * dz, dx, dz


def load_mon(name):
    rows = []
    with (MON / name).open(encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f):
            clean = {k.strip(): v.strip() for k, v in row.items()}
            rows.append(
                {
                    k: int(float(clean[k]))
                    if k in ("nhcstep", "ncmstep")
                    else float(clean[k])
                    for k in clean
                }
            )
    return rows


def main():
    geo = parse_geo_gap()
    nodes, nsets, elsets = parse_inp_sets(INP)
    lines = []
    lines.append("SENDB beta=0 P0 initial overlap read-only check")
    lines.append(f"INP={INP.name} GEO gap design={geo.get('gap')}")
    lines.append(f"geo keys={geo}")
    # design analytic overlaps from geo boxes
    gap = geo["gap"]
    pad_h = geo["pad_h"]
    W = geo["W"]
    # support top y = -(pad_h+gap)+pad_h = -gap ; specimen bottom=0
    # load bottom y = W+gap ; specimen top=W
    design_ov_sup = max(0.0, -gap) if gap < 0 else 0.0
    design_ov_load = max(0.0, -gap) if gap < 0 else 0.0
    design_gap_sup = gap  # signed: negative=overlap
    design_gap_load = gap
    lines.append(
        f"DESIGN signed_gap_support_to_specimen_y0 = {design_gap_sup:.6e} m "
        f"(overlap={design_ov_sup:.6e} m)"
    )
    lines.append(
        f"DESIGN signed_gap_load_to_specimen_yW = {design_gap_load:.6e} m "
        f"(overlap={design_ov_load:.6e} m)"
    )

    for name in ("specimen_fem", "support_L", "support_R", "load_head"):
        ids = sorted(elsets.get(name, set()) or set(nsets.get(name, [])))
        if name in nsets:
            ids = sorted(set(nsets[name]))
        else:
            ids = sorted(elsets[name])
        bb = bbox(nodes, ids)
        lines.append(
            f"BODY {name}: n={bb['n']} "
            f"x[{bb['xmin']:.6e},{bb['xmax']:.6e}] "
            f"y[{bb['ymin']:.6e},{bb['ymax']:.6e}] "
            f"z[{bb['zmin']:.6e},{bb['zmax']:.6e}]"
        )

    # prefer NSET for pads (exact monitor sets); specimen from elset nodes
    spec_ids = sorted(elsets["specimen_fem"])
    pairs = [
        ("load_head", "load_head", "ymax_spec", "ymin_pad"),
        ("support_L", "support_L", "ymin_spec", "ymax_pad"),
        ("support_R", "support_R", "ymin_spec", "ymax_pad"),
    ]

    # specimen faces
    spec_bot, y_sb = face_nodes(nodes, spec_ids, "ymin")
    spec_top, y_st = face_nodes(nodes, spec_ids, "ymax")
    lines.append(f"specimen face bot n={len(spec_bot)} y={y_sb:.10e}")
    lines.append(f"specimen face top n={len(spec_top)} y={y_st:.10e}")

    iface_rows = []
    for label, nset_name, _, _ in pairs:
        pad_ids = sorted(nsets[nset_name])
        if label.startswith("support"):
            pad_face, y_pf = face_nodes(nodes, pad_ids, "ymax")
            spec_face, y_sf = spec_bot, y_sb
            # signed gap: specimen_bot - pad_top ; negative => pad into specimen (overlap)
            signed = y_sf - y_pf
        else:
            pad_face, y_pf = face_nodes(nodes, pad_ids, "ymin")
            spec_face, y_sf = spec_top, y_st
            # signed gap: pad_bot - specimen_top ; negative => pad into specimen
            signed = y_pf - y_sf
        overlap = max(0.0, -signed)
        open_gap = max(0.0, signed)
        bb_p = bbox(nodes, pad_face)
        bb_s = bbox(nodes, spec_face)
        area, dx, dz = xy_overlap_area(bb_p, bb_s)
        # candidate contact nodes on pad: those whose (x,z) fall in pad face bbox
        # and y on pad face — already pad_face
        # count pad face nodes whose x,z within specimen face bbox (projection overlap)
        n_proj = 0
        for i in pad_face:
            x, _, z = nodes[i]
            if (
                bb_s["xmin"] - 1e-12 <= x <= bb_s["xmax"] + 1e-12
                and bb_s["zmin"] - 1e-12 <= z <= bb_s["zmax"] + 1e-12
            ):
                n_proj += 1
        iface_rows.append(
            {
                "label": label,
                "signed_gap_m": signed,
                "overlap_m": overlap,
                "open_gap_m": open_gap,
                "y_pad_face": y_pf,
                "y_spec_face": y_sf,
                "n_pad_face": len(pad_face),
                "n_pad_face_in_spec_xz": n_proj,
                "n_spec_face": len(spec_face),
                "proj_area_m2": area,
                "proj_dx": dx,
                "proj_dz": dz,
                "pad_face_bb": bb_p,
                "n_pad_all": len(pad_ids),
            }
        )
        lines.append(f"--- interface {label} ---")
        lines.append(
            f"  y_pad_face={y_pf:.10e} y_spec_face={y_sf:.10e} "
            f"signed_gap={signed:.6e} overlap={overlap:.6e} open={open_gap:.6e}"
        )
        lines.append(
            f"  n_pad_all={len(pad_ids)} n_pad_face={len(pad_face)} "
            f"n_pad_face_in_spec_xz={n_proj} n_spec_face={len(spec_face)}"
        )
        lines.append(
            f"  proj_xz_overlap area={area:.6e} m2 (dx={dx:.6e}, dz={dz:.6e})"
        )
        lines.append(
            f"  pad_face bbox x[{bb_p['xmin']:.4e},{bb_p['xmax']:.4e}] "
            f"z[{bb_p['zmin']:.4e},{bb_p['zmax']:.4e}]"
        )

    # early Fy
    L = load_mon("zMonitor-Node-load_head.csv")
    A = load_mon("zMonitor-Node-support_L.csv")
    B = load_mon("zMonitor-Node-support_R.csv")
    n_e = 50
    fy = {
        "load_head": np.array([r["Fy(N)"] for r in L[:n_e]]),
        "support_L": np.array([r["Fy(N)"] for r in A[:n_e]]),
        "support_R": np.array([r["Fy(N)"] for r in B[:n_e]]),
    }
    lines.append("--- early Monitor Fy (first 50 samples) ---")
    for k, arr in fy.items():
        lines.append(
            f"  {k}: mean={arr.mean():.6e} first={arr[0]:.6e} "
            f"end50={arr[-1]:.6e} |mean|={abs(arr.mean()):.6e}"
        )
    ratio = abs(fy["load_head"].mean()) / abs(
        fy["support_L"].mean() + fy["support_R"].mean()
    )
    lines.append(f"  early |load|/|L+R| mean={ratio:.6f}")

    # correlation note: compare |Fy| to overlap (all overlaps should be ~equal by design)
    lines.append("--- overlap vs |Fy| association ---")
    for row in iface_rows:
        k = row["label"]
        lines.append(
            f"  {k}: overlap={row['overlap_m']:.6e} m, "
            f"|Fy|_early_mean={abs(fy[k].mean()):.6e} N, "
            f"n_pad_face={row['n_pad_face']}, proj_area={row['proj_area_m2']:.6e}"
        )

    ov = [r["overlap_m"] for r in iface_rows]
    lines.append(
        f"overlap equal? max-min={max(ov)-min(ov):.6e} m; "
        f"all~design_0.2mm={all(abs(o - 2e-4) < 1e-9 for o in ov)}"
    )
    absF = [abs(fy[r["label"]].mean()) for r in iface_rows]
    lines.append(
        f"|Fy| early means: load/L/R = {absF[0]:.4e}/{absF[1]:.4e}/{absF[2]:.4e}; "
        f"max/min={max(absF)/min(absF):.4f}"
    )
    lines.append("")
    lines.append("VERDICT_HINTS (not root-cause proof):")
    lines.append(
        "- If three overlaps nearly equal and three |Fy| nearly equal -> "
        "compatible with equal initial overlap preload on three constrained pads."
    )
    lines.append(
        "- Does NOT prove overlap is the sole cause of ratio~0.5; need zero-overlap control (P1)."
    )
    lines.append("- Geometric face gap from mesh nodes; not solver contact-pair list.")

    text = "\n".join(lines) + "\n"
    outp = OUT / "P0_overlap_geometry.txt"
    outp.write_text(text, encoding="utf-8")
    print(text)
    print("WROTE", outp)


if __name__ == "__main__":
    main()
