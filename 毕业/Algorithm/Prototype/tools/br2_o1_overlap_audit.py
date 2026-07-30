#!/usr/bin/env python3
"""
O1 / O1.1 — BR2 sphere overlap audit + provenance.

O1:   d/(Ri+Rj) overlaps at step 0 vs later (geometry vs load).
O1.1: For step-0 overlaps, classify PP/PF/FF and GEN vs boundary_completion.

Boundary-completion spheres are appended after generator; console line
  [BR2] spheres=311 BC top+9 bot+9
implies n_gen = 311-18, ids [n_gen ..) are BC.

Usage:
  python tools/br2_o1_overlap_audit.py [vtk_dir ...]
"""
from __future__ import annotations

import csv
import math
import re
import sys
from pathlib import Path

RD = 0.050
SPACING = 0.005
BAND_Y = 2.0 * SPACING
OVERLAP_EPS = 1.0e-9
MODE_PROXY = 0
MODE_FREE = 1


def parse_particle_vtk(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    n = 0
    i = 0
    while i < len(text):
        m = re.match(r"POINTS\s+(\d+)", text[i])
        if m:
            n = int(m.group(1))
            i += 1
            pts = []
            while len(pts) < n and i < len(text):
                parts = text[i].split()
                for k in range(0, len(parts), 3):
                    if len(pts) >= n:
                        break
                    pts.append(
                        (float(parts[k]), float(parts[k + 1]), float(parts[k + 2]))
                    )
                i += 1
            break
        i += 1
    else:
        raise ValueError(f"no POINTS in {path}")

    def read_scalar(name: str):
        for j, line in enumerate(text):
            if line.startswith(f"SCALARS {name} "):
                k = j + 2
                vals = []
                while len(vals) < n and k < len(text):
                    if (
                        text[k].startswith("SCALARS ")
                        or text[k].startswith("VECTORS ")
                        or text[k].startswith("COLOR_SCALARS")
                    ):
                        break
                    vals.extend(float(x) for x in text[k].split())
                    k += 1
                if len(vals) < n:
                    raise ValueError(f"short scalar {name} in {path}")
                return vals[:n]
        raise ValueError(f"missing SCALARS {name} in {path}")

    radius = read_scalar("radius")
    try:
        mode = [int(v) for v in read_scalar("motion_mode")]
    except ValueError:
        mode = [-1] * n
    return pts, radius, mode


def classify_band(y: float) -> str:
    if y >= RD - BAND_Y:
        return "top"
    if y <= -(RD - BAND_Y):
        return "bottom"
    return "mid"


def pair_mode_label(ma: int, mb: int) -> str:
    if ma == MODE_PROXY and mb == MODE_PROXY:
        return "PP"
    if ma == MODE_FREE and mb == MODE_FREE:
        return "FF"
    if (ma == MODE_PROXY and mb == MODE_FREE) or (
        ma == MODE_FREE and mb == MODE_PROXY
    ):
        return "PF"
    return "OTHER"


def pair_src_label(ia: int, ib: int, n_gen: int) -> str:
    a_bc = ia >= n_gen
    b_bc = ib >= n_gen
    if not a_bc and not b_bc:
        return "GEN-GEN"
    if a_bc and b_bc:
        return "BC-BC"
    return "GEN-BC"


def find_bc_counts(case_root: Path, n_sphere: int) -> tuple[int, int, int]:
    """Return (n_gen, nt, nb). Prefer console BC line; else assume 0."""
    patterns = [
        case_root / "debug" / "console.txt",
        case_root / "debug" / "console_p1.txt",
        case_root / "debug" / "console_p2.txt",
        case_root / "debug" / "console_p3.txt",
        case_root / "log" / "console.txt",
    ]
    rx = re.compile(
        r"spheres\s*=\s*(\d+).*?BC\s+top\+(\d+)\s+bot\+(\d+)", re.I
    )
    for p in patterns:
        if not p.is_file():
            continue
        text = p.read_text(encoding="utf-8", errors="replace")
        m = rx.search(text)
        if m:
            ns, nt, nb = int(m.group(1)), int(m.group(2)), int(m.group(3))
            if ns == n_sphere:
                return ns - nt - nb, nt, nb
    # BR2 default known from archive
    if n_sphere == 311:
        return 293, 9, 9
    return n_sphere, 0, 0


def collect_overlaps(pts, radius, mode, n_gen: int):
    n = len(pts)
    overlaps = []
    min_ratio = float("inf")
    for a in range(n):
        xa, ya, za = pts[a]
        ra = radius[a]
        for b in range(a + 1, n):
            xb, yb, zb = pts[b]
            rb = radius[b]
            dx, dy, dz = xa - xb, ya - yb, za - zb
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            sum_r = ra + rb
            ratio = d / sum_r if sum_r > 0 else float("inf")
            if ratio < min_ratio:
                min_ratio = ratio
            if ratio >= 1.0 - OVERLAP_EPS:
                continue
            band_a, band_b = classify_band(ya), classify_band(yb)
            if band_a == "top" or band_b == "top":
                zone = "top"
            elif band_a == "bottom" or band_b == "bottom":
                zone = "bottom"
            else:
                zone = "mid"
            overlaps.append(
                {
                    "i": a,
                    "j": b,
                    "d": d,
                    "sum_r": sum_r,
                    "ratio": ratio,
                    "zone": zone,
                    "mode_i": mode[a],
                    "mode_j": mode[b],
                    "pair_type": pair_mode_label(mode[a], mode[b]),
                    "src_i": "BC" if a >= n_gen else "GEN",
                    "src_j": "BC" if b >= n_gen else "GEN",
                    "src_pair": pair_src_label(a, b, n_gen),
                    "yi": ya,
                    "yj": yb,
                }
            )
    if min_ratio == float("inf"):
        min_ratio = float("nan")
    return overlaps, min_ratio


def audit_step0_provenance(vtk0: Path, case_root: Path, out_dir: Path) -> None:
    pts, radius, mode = parse_particle_vtk(vtk0)
    n = len(pts)
    n_gen, nt, nb = find_bc_counts(case_root, n)
    overlaps, min_ratio = collect_overlaps(pts, radius, mode, n_gen)

    type_count = {"PP": 0, "PF": 0, "FF": 0, "OTHER": 0}
    src_count = {"GEN-GEN": 0, "GEN-BC": 0, "BC-BC": 0}
    for p in overlaps:
        type_count[p["pair_type"]] = type_count.get(p["pair_type"], 0) + 1
        src_count[p["src_pair"]] = src_count.get(p["src_pair"], 0) + 1

    out_dir.mkdir(parents=True, exist_ok=True)
    detail = out_dir / "o1_overlap_pairs_step0.csv"
    with detail.open("w", newline="", encoding="utf-8") as fp:
        fields = [
            "i",
            "j",
            "pair_type",
            "src_pair",
            "src_i",
            "src_j",
            "mode_i",
            "mode_j",
            "zone",
            "ratio",
            "d",
            "sum_r",
            "yi",
            "yj",
        ]
        w = csv.DictWriter(fp, fieldnames=fields)
        w.writeheader()
        for p in sorted(overlaps, key=lambda x: x["ratio"]):
            w.writerow({k: p[k] for k in fields})

    lines = [
        f"# O1.1 Overlap Provenance — {case_root.name} step=0",
        "",
        f"- spheres={n}  n_gen={n_gen}  BC top+{nt} bot+{nb}  (ids>={n_gen} => BC)",
        f"- overlaps={len(overlaps)}  min ratio={min_ratio:.6f}",
        "",
        "## By motion pair type",
        f"- PP (PROXY-PROXY) = {type_count['PP']}",
        f"- PF (PROXY-FREE)  = {type_count['PF']}",
        f"- FF (FREE-FREE)   = {type_count['FF']}",
        f"- OTHER            = {type_count['OTHER']}",
        "",
        "## By generation source",
        f"- GEN-GEN = {src_count['GEN-GEN']}",
        f"- GEN-BC  = {src_count['GEN-BC']}",
        f"- BC-BC   = {src_count['BC-BC']}",
        "",
        "## Interpretation hint",
    ]
    if src_count["GEN-BC"] == len(overlaps) and len(overlaps) > 0:
        lines.append(
            "- **All step-0 overlaps are GEN–BC pairs** → boundary_completion "
            "is the primary geometric suspect (not duplicate generator alone)."
        )
    elif src_count["GEN-GEN"] == len(overlaps) and len(overlaps) > 0:
        lines.append(
            "- **All overlaps are GEN–GEN** → prefer fixing sphere_generate / "
            "duplicate retention; do not start by retuning BC."
        )
    elif src_count["GEN-BC"] > 0:
        lines.append(
            "- Mixed / GEN–BC present → BC participates; inspect whether BC "
            "inserts beside an existing sphere that later classifies as PROXY."
        )
    if type_count["PP"] > 0 and type_count["FF"] == 0:
        lines.append(
            "- Overlaps are **PP-dominated** → BC inserts (if any) were later "
            "classified as PROXY (Host Tet in FEM), contrary to the 'stay FREE' intent."
        )
    lines.append("")
    lines.append("## Worst pairs")
    for p in sorted(overlaps, key=lambda x: x["ratio"])[:12]:
        lines.append(
            f"- ({p['i']},{p['j']}) {p['pair_type']} {p['src_pair']} "
            f"zone={p['zone']} ratio={p['ratio']:.4f} "
            f"modes={p['mode_i']}/{p['mode_j']} y=({p['yi']:.5f},{p['yj']:.5f})"
        )
    lines.append("")

    rep = out_dir / "o1_overlap_provenance_step0.md"
    rep.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[O1.1] wrote {detail}")
    print(f"[O1.1] wrote {rep}")
    for line in lines:
        if line.startswith("- ") or line.startswith("##"):
            print(line)


def step_from_name(p: Path) -> int:
    m = re.search(r"Particle_step_(\d+)", p.name)
    return int(m.group(1)) if m else -1


def audit_case_summary(vtk_dir: Path, out_dir: Path) -> None:
    """Keep light multi-step summary (original O1)."""
    files = sorted(vtk_dir.glob("Particle_step_*.vtk"), key=step_from_name)
    if not files:
        print(f"[O1] skip: {vtk_dir}")
        return
    case_root = vtk_dir.parent
    n_gen, _, _ = find_bc_counts(case_root, 311)
    pick = [files[0]]
    if len(files) > 1:
        pick.append(files[-1])
    rows = []
    for f in pick:
        pts, radius, mode = parse_particle_vtk(f)
        n_gen_f, _, _ = find_bc_counts(case_root, len(pts))
        overlaps, min_ratio = collect_overlaps(pts, radius, mode, n_gen_f)
        rows.append(
            {
                "step": step_from_name(f),
                "n_overlap": len(overlaps),
                "PP": sum(1 for p in overlaps if p["pair_type"] == "PP"),
                "PF": sum(1 for p in overlaps if p["pair_type"] == "PF"),
                "FF": sum(1 for p in overlaps if p["pair_type"] == "FF"),
                "GEN_BC": sum(1 for p in overlaps if p["src_pair"] == "GEN-BC"),
                "GEN_GEN": sum(1 for p in overlaps if p["src_pair"] == "GEN-GEN"),
                "BC_BC": sum(1 for p in overlaps if p["src_pair"] == "BC-BC"),
                "min_ratio": f"{min_ratio:.6f}",
            }
        )
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "o1_overlap_summary.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"[O1] wrote {csv_path}")


def main():
    root = Path(__file__).resolve().parents[1]
    args = [Path(a) for a in sys.argv[1:]]
    if not args:
        args = [
            root / "Result" / "BR2" / "vtk",
            root / "Result" / "BR2_F" / "vtk",
            root / "Result" / "BR2_F_obs" / "vtk",
        ]
    for vtk_dir in args:
        if not vtk_dir.is_dir():
            print(f"[O1] missing {vtk_dir}")
            continue
        case_root = vtk_dir.parent
        out_dir = case_root / "monitor"
        vtk0 = vtk_dir / "Particle_step_000000.vtk"
        if vtk0.is_file():
            audit_step0_provenance(vtk0, case_root, out_dir)
        audit_case_summary(vtk_dir, out_dir)


if __name__ == "__main__":
    main()
