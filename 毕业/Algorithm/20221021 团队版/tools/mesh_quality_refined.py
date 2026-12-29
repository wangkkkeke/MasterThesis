"""Quantitative mesh quality check for Pure FEM refined cantilever (C3D4)."""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "cantilever_fe_quasistatic_C1_fine.inp"
OUT = ROOT / "out-cantilever_fe_refined_validation"


def parse_mesh(path: Path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    nodes: dict[int, tuple[float, float, float]] = {}
    tets: list[tuple[int, int, int, int]] = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith("*NODE"):
            i += 1
            while i < len(lines):
                t = lines[i].strip()
                if t.startswith("*"):
                    break
                if t and not t.startswith("//"):
                    p = [x.strip() for x in t.split(",") if x.strip() != ""]
                    if len(p) >= 4:
                        nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
                i += 1
            continue
        if s.upper().startswith("*ELEMENT") and "C3D4" in s.upper():
            i += 1
            while i < len(lines):
                t = lines[i].strip()
                if t.startswith("*"):
                    break
                if t and not t.startswith("//"):
                    p = [x.strip() for x in t.split(",") if x.strip() != ""]
                    # id, n1,n2,n3,n4
                    if len(p) >= 5:
                        tets.append(tuple(int(x) for x in p[1:5]))  # type: ignore
                i += 1
            continue
        i += 1
    return nodes, tets


def tet_quality(pts: np.ndarray):
    """pts (4,3). Return edge lengths, volume, aspect, min dihedral (deg)."""
    # edges
    edges = []
    for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
        edges.append(float(np.linalg.norm(pts[b] - pts[a])))
    e_min, e_max = min(edges), max(edges)
    # volume
    v = abs(np.dot(pts[1] - pts[0], np.cross(pts[2] - pts[0], pts[3] - pts[0]))) / 6.0
    # inradius / circumradius based aspect alternative: edge aspect
    aspect = e_max / e_min if e_min > 0 else float("inf")
    # characteristic size ~ mean edge
    h_mean = sum(edges) / 6.0
    # dihedral angles: for each edge, angle between two face normals
    faces = (
        (0, 1, 2, 3),
        (0, 1, 3, 2),
        (0, 2, 3, 1),
        (1, 2, 3, 0),
    )
    # faces opposite vertex k: the other three
    face_verts = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]
    normals = []
    for a, b, c in face_verts:
        n = np.cross(pts[b] - pts[a], pts[c] - pts[a])
        nn = np.linalg.norm(n)
        normals.append(n / nn if nn > 0 else n)
    # edge -> two faces sharing it
    # face i opposite vertex i
    edge_faces = {
        frozenset((1, 2)): (0, 3),
        frozenset((1, 3)): (0, 2),
        frozenset((2, 3)): (0, 1),
        frozenset((0, 2)): (1, 3),
        frozenset((0, 3)): (1, 2),
        frozenset((0, 1)): (2, 3),
    }
    dihs = []
    for (fi, fj) in edge_faces.values():
        c = float(np.clip(np.dot(normals[fi], normals[fj]), -1.0, 1.0))
        # internal dihedral = pi - angle between outward normals if both outward
        # ensure normals point outward: from face centroid away from opposite vertex
        # rebuild with consistent orientation
        dihs.append(math.degrees(math.pi - math.acos(c)))
    # recompute dihedral with outward normals
    dihs = []
    for k, (a, b, c) in enumerate(face_verts):
        n = np.cross(pts[b] - pts[a], pts[c] - pts[a])
        cen = (pts[a] + pts[b] + pts[c]) / 3.0
        mid = pts.mean(axis=0)
        if np.dot(n, cen - mid) < 0:
            n = -n
        nn = np.linalg.norm(n)
        normals[k] = n / nn if nn > 0 else n
    for (fi, fj) in edge_faces.values():
        c = float(np.clip(np.dot(normals[fi], normals[fj]), -1.0, 1.0))
        dihs.append(math.degrees(math.pi - math.acos(c)))
    return {
        "e_min": e_min,
        "e_max": e_max,
        "aspect": aspect,
        "vol": v,
        "h_mean": h_mean,
        "dih_min": min(dihs),
        "dih_max": max(dihs),
    }


def thickness_layers(nodes: dict, axis: int = 1, thickness: float = 0.04) -> dict:
    """Estimate element layers across thickness by unique coordinate clustering."""
    coords = sorted({p[axis] for p in nodes.values()})
    # merge near-duplicates
    tol = 1e-4
    levels = []
    for c in coords:
        if not levels or abs(c - levels[-1]) > tol:
            levels.append(c)
    # layers of elements ≈ number of intervals spanning [0, thickness]
    in_span = [c for c in levels if -1e-6 <= c <= thickness + 1e-6]
    n_levels = len(in_span)
    n_layers_est = max(n_levels - 1, 0)
    return {
        "n_unique_levels": n_levels,
        "n_layers_est": n_layers_est,
        "levels_minmax": (min(in_span), max(in_span)) if in_span else None,
        "delta_mean": (in_span[-1] - in_span[0]) / (n_levels - 1) if n_levels > 1 else None,
    }


def size_along_x(nodes, tets, nbin=20):
    """Mean tet edge size vs x of tet centroid."""
    bins = [[] for _ in range(nbin)]
    L = 0.45
    for conn in tets:
        pts = np.array([nodes[i] for i in conn])
        xc = float(pts[:, 0].mean())
        q = tet_quality(pts)
        bi = min(int(xc / L * nbin), nbin - 1)
        if bi < 0:
            bi = 0
        bins[bi].append(q["h_mean"])
    rows = []
    for i, vals in enumerate(bins):
        x0, x1 = i * L / nbin, (i + 1) * L / nbin
        if vals:
            rows.append(
                {
                    "x_mid_m": 0.5 * (x0 + x1),
                    "x0_m": x0,
                    "x1_m": x1,
                    "n_tets": len(vals),
                    "mean_h_m": sum(vals) / len(vals),
                    "min_h_m": min(vals),
                    "max_h_m": max(vals),
                }
            )
        else:
            rows.append(
                {
                    "x_mid_m": 0.5 * (x0 + x1),
                    "x0_m": x0,
                    "x1_m": x1,
                    "n_tets": 0,
                    "mean_h_m": None,
                    "min_h_m": None,
                    "max_h_m": None,
                }
            )
    return rows


def main() -> None:
    OUT.mkdir(exist_ok=True)
    nodes, tets = parse_mesh(INP)
    coords = np.array(list(nodes.values()))
    print(f"nodes={len(nodes)} tets={len(tets)}")
    print(
        f"bbox x[{coords[:,0].min():.6f},{coords[:,0].max():.6f}] "
        f"y[{coords[:,1].min():.6f},{coords[:,1].max():.6f}] "
        f"z[{coords[:,2].min():.6f},{coords[:,2].max():.6f}]"
    )

    ly = thickness_layers(nodes, axis=1, thickness=0.04)
    lz = thickness_layers(nodes, axis=2, thickness=0.04)
    print("Y-thickness levels:", ly)
    print("Z-width levels:", lz)

    # sample all tets (16530 is fine)
    quals = []
    for conn in tets:
        pts = np.array([nodes[i] for i in conn], dtype=float)
        quals.append(tet_quality(pts))

    e_mins = [q["e_min"] for q in quals]
    e_maxs = [q["e_max"] for q in quals]
    aspects = [q["aspect"] for q in quals]
    dih_mins = [q["dih_min"] for q in quals]
    h_means = [q["h_mean"] for q in quals]
    vols = [q["vol"] for q in quals]

    # edge length distribution from all unique edges
    edge_set = {}
    for conn in tets:
        ids = conn
        for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            i, j = ids[a], ids[b]
            key = (i, j) if i < j else (j, i)
            if key not in edge_set:
                pa, pb = np.array(nodes[key[0]]), np.array(nodes[key[1]])
                edge_set[key] = float(np.linalg.norm(pb - pa))
    edge_lens = list(edge_set.values())

    # node spacing histograms in x,y,z of adjacent nodes along nearly-axis edges
    dxs, dys, dzs = [], [], []
    for (i, j), Lij in edge_set.items():
        pi, pj = nodes[i], nodes[j]
        d = abs(pj[0] - pi[0]), abs(pj[1] - pi[1]), abs(pj[2] - pi[2])
        # classify dominant direction
        m = max(d)
        if m < 1e-12:
            continue
        if d[0] == m and d[0] > 0.7 * Lij:
            dxs.append(d[0])
        if d[1] == m and d[1] > 0.7 * Lij:
            dys.append(d[1])
        if d[2] == m and d[2] > 0.7 * Lij:
            dzs.append(d[2])

    xdist = size_along_x(nodes, tets, nbin=20)
    with (OUT / "mesh_size_along_x.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(xdist[0].keys()))
        w.writeheader()
        for r in xdist:
            w.writerow(
                {
                    k: (f"{v:.6e}" if isinstance(v, float) else v)
                    for k, v in r.items()
                }
            )

    # variation along x
    mean_hs = [r["mean_h_m"] for r in xdist if r["mean_h_m"] is not None]
    h_x_min, h_x_max = min(mean_hs), max(mean_hs)
    h_x_ratio = h_x_max / h_x_min if h_x_min > 0 else float("inf")

    summary = {
        "inp": INP.name,
        "n_nodes": len(nodes),
        "n_tets_C3D4": len(tets),
        "Y_unique_levels": ly["n_unique_levels"],
        "Y_layers_est": ly["n_layers_est"],
        "Z_unique_levels": lz["n_unique_levels"],
        "Z_layers_est": lz["n_layers_est"],
        "edge_min_m": min(edge_lens),
        "edge_max_m": max(edge_lens),
        "edge_mean_m": sum(edge_lens) / len(edge_lens),
        "tet_h_mean_mean_m": sum(h_means) / len(h_means),
        "max_aspect_ratio": max(aspects),
        "mean_aspect_ratio": sum(aspects) / len(aspects),
        "p95_aspect_ratio": float(np.percentile(aspects, 95)),
        "min_dihedral_deg": min(dih_mins),
        "mean_min_dihedral_deg": sum(dih_mins) / len(dih_mins),
        "p5_min_dihedral_deg": float(np.percentile(dih_mins, 5)),
        "vol_min_m3": min(vols),
        "vol_max_m3": max(vols),
        "x_size_mean_min_m": h_x_min,
        "x_size_mean_max_m": h_x_max,
        "x_size_max_over_min": h_x_ratio,
        "dx_edge_mean": sum(dxs) / len(dxs) if dxs else None,
        "dy_edge_mean": sum(dys) / len(dys) if dys else None,
        "dz_edge_mean": sum(dzs) / len(dzs) if dzs else None,
        "dx_edge_min": min(dxs) if dxs else None,
        "dx_edge_max": max(dxs) if dxs else None,
        "dy_edge_min": min(dys) if dys else None,
        "dy_edge_max": max(dys) if dys else None,
        "dz_edge_min": min(dzs) if dzs else None,
        "dz_edge_max": max(dzs) if dzs else None,
    }

    # verdict for <1% benchmark readiness
    reasons = []
    ok = True
    if ly["n_layers_est"] < 4:
        ok = False
        reasons.append(f"Y thickness layers ~{ly['n_layers_est']} (<4); prefer >=4-6 for solid bending")
    if lz["n_layers_est"] < 4:
        ok = False
        reasons.append(f"Z width layers ~{lz['n_layers_est']} (<4)")
    if summary["max_aspect_ratio"] > 8:
        ok = False
        reasons.append(f"max aspect={summary['max_aspect_ratio']:.2f} (>8)")
    if summary["min_dihedral_deg"] < 10:
        ok = False
        reasons.append(f"min dihedral={summary['min_dihedral_deg']:.2f} deg (<10)")
    if h_x_ratio > 2.0:
        ok = False
        reasons.append(f"along-x mean size max/min={h_x_ratio:.2f} (>2, nonuniform)")
    # L/h=11.25 alone is a physics issue even if mesh ok
    reasons.append("Physics caveat: L/h=11.25 3D solid vs Euler elastica; mesh quality alone cannot guarantee <1% tip error")

    lines = [
        "Pure FEM refined mesh quality (cantilever_fe_quasistatic_C1_fine.inp)",
        f"nodes = {summary['n_nodes']}",
        f"C3D4 tets = {summary['n_tets_C3D4']}",
        "",
        "Thickness layers (unique nodal coordinates after 1e-4 merge):",
        f"  Y (height): levels={summary['Y_unique_levels']}, layers_est={summary['Y_layers_est']}",
        f"  Z (width):  levels={summary['Z_unique_levels']}, layers_est={summary['Z_layers_est']}",
        "",
        "Element size (edge lengths of unique tet edges):",
        f"  min = {summary['edge_min_m']:.6e} m",
        f"  max = {summary['edge_max_m']:.6e} m",
        f"  mean = {summary['edge_mean_m']:.6e} m",
        f"  mean tet characteristic h = {summary['tet_h_mean_mean_m']:.6e} m",
        "",
        "Quality:",
        f"  max aspect ratio (e_max/e_min) = {summary['max_aspect_ratio']:.3f}",
        f"  mean aspect = {summary['mean_aspect_ratio']:.3f}",
        f"  p95 aspect = {summary['p95_aspect_ratio']:.3f}",
        f"  min dihedral = {summary['min_dihedral_deg']:.3f} deg",
        f"  mean of per-tet min dihedral = {summary['mean_min_dihedral_deg']:.3f} deg",
        f"  p5 of per-tet min dihedral = {summary['p5_min_dihedral_deg']:.3f} deg",
        "",
        "Size along beam length (20 bins of tet mean edge):",
        f"  bin-mean h min = {summary['x_size_mean_min_m']:.6e} m",
        f"  bin-mean h max = {summary['x_size_mean_max_m']:.6e} m",
        f"  max/min = {summary['x_size_max_over_min']:.3f}",
        "",
        "Dominant-direction edge spacing:",
        f"  dx mean/min/max = {summary['dx_edge_mean']}, {summary['dx_edge_min']}, {summary['dx_edge_max']}",
        f"  dy mean/min/max = {summary['dy_edge_mean']}, {summary['dy_edge_min']}, {summary['dy_edge_max']}",
        f"  dz mean/min/max = {summary['dz_edge_mean']}, {summary['dz_edge_min']}, {summary['dz_edge_max']}",
        "",
        "Benchmark readiness for |e_tip|<1%:",
        ("  VERDICT: NOT READY" if not ok else "  VERDICT: MESH METRICS OK (physics still open)"),
    ]
    for r in reasons:
        lines.append(f"  - {r}")

    text = "\n".join(lines) + "\n"
    (OUT / "mesh_quality_refined.txt").write_text(text, encoding="utf-8")
    with (OUT / "mesh_quality_refined.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary.keys()))
        w.writeheader()
        w.writerow(summary)
    print(text)
    print("wrote", OUT / "mesh_quality_refined.txt")


if __name__ == "__main__":
    main()
