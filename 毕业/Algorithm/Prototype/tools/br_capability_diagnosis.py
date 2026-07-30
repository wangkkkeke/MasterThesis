#!/usr/bin/env python3
"""
Boundary Representation Capability Diagnosis

Question:
  Can Global Sphere Embedding serve as geometric approximation of the FEM
  exterior boundary under the "one-sphere-set + Proxy-as-unique-representative"
  architecture?

Three metrics (read-only; no Builder / Placement / ADR changes):
  1. Accuracy  — Boundary Approximation Error
                 e = signed_distance(sphere_surface, FEM exterior)
  2. Coverage  — Fraction of exterior faces covered by at least one sphere
  3. Ownership — Boundary-layer spheres: Proxy / Free / Interior(miss)

Input:
  Prototype/gmsh/brazilian/disk_br15.msh
  Same packing rule as gen_global_spheres (regular lattice, cull outside Rd-R)

Output:
  Result/BR_Capability_Diagnosis/
"""
from __future__ import annotations

import csv
import math
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MSH = ROOT / "gmsh" / "brazilian" / "disk_br15.msh"
OUT = ROOT / "Result" / "BR_Capability_Diagnosis"

RD = 0.050
SPACING = 0.005
R = 0.5 * SPACING
FEM_PHYS = {1, 3}  # RightFEM, LeftFEM (specimen continuum)
COVER_RADIUS = 1.5 * R  # face covered if centroid within this of a sphere center
BOUNDARY_BAND = 2.0 * R  # |sd_center| <= band => boundary-layer sphere


# ---------------------------------------------------------------------------
# Mesh
# ---------------------------------------------------------------------------

def parse_msh22(path: Path, fem_phys: set[int]):
    nodes = {}  # gmsh_id -> (x,y,z)
    tets = []   # list of (n0,n1,n2,n3) 0-based after remap
    with path.open() as f:
        line = f.readline()
        while line:
            if line.startswith("$Nodes"):
                n = int(f.readline())
                for _ in range(n):
                    parts = f.readline().split()
                    gid = int(parts[0])
                    nodes[gid] = (float(parts[1]), float(parts[2]), float(parts[3]))
            elif line.startswith("$Elements"):
                n = int(f.readline())
                for _ in range(n):
                    parts = f.readline().split()
                    elm_type = int(parts[1])
                    n_tags = int(parts[2])
                    tags = [int(parts[3 + k]) for k in range(n_tags)]
                    phys = tags[0] if tags else -1
                    if elm_type != 4:  # tet4
                        continue
                    if phys not in fem_phys:
                        continue
                    ids = [int(parts[3 + n_tags + k]) for k in range(4)]
                    tets.append(tuple(ids))
            line = f.readline()

    # compact remap
    used = sorted({i for t in tets for i in t})
    gid2i = {g: i for i, g in enumerate(used)}
    coords = np.array([nodes[g] for g in used], dtype=float)
    tet_idx = np.array([[gid2i[a], gid2i[b], gid2i[c], gid2i[d]] for a, b, c, d in tets],
                       dtype=int)
    return coords, tet_idx


def exterior_faces(coords: np.ndarray, tets: np.ndarray):
    """Return exterior triangles (n,3) node indices and outward unit normals."""
    face_count: dict[tuple[int, int, int], int] = {}
    face_owner: dict[tuple[int, int, int], tuple[int, tuple[int, int, int]]] = {}

    for ti, tet in enumerate(tets):
        n = [int(tet[0]), int(tet[1]), int(tet[2]), int(tet[3])]
        faces = [
            (n[1], n[2], n[3]),
            (n[0], n[3], n[2]),
            (n[0], n[1], n[3]),
            (n[0], n[2], n[1]),
        ]
        for f in faces:
            key = tuple(sorted(f))
            face_count[key] = face_count.get(key, 0) + 1
            face_owner[key] = (ti, f)

    tris = []
    normals = []
    centroids = []
    for key, cnt in face_count.items():
        if cnt != 1:
            continue
        ti, f = face_owner[key]
        a, b, c = f
        pa, pb, pc = coords[a], coords[b], coords[c]
        nvec = np.cross(pb - pa, pc - pa)
        nn = np.linalg.norm(nvec)
        if nn < 1e-18:
            continue
        n_hat = nvec / nn
        # orient outward: away from tet centroid
        tet = tets[ti]
        tc = 0.25 * (coords[tet[0]] + coords[tet[1]] + coords[tet[2]] + coords[tet[3]])
        fc = (pa + pb + pc) / 3.0
        if np.dot(n_hat, fc - tc) < 0.0:
            n_hat = -n_hat
            a, b, c = a, c, b  # flip winding
            pa, pb, pc = coords[a], coords[b], coords[c]
            fc = (pa + pb + pc) / 3.0
        tris.append((a, b, c))
        normals.append(n_hat)
        centroids.append(fc)

    return (np.array(tris, dtype=int),
            np.array(normals, dtype=float),
            np.array(centroids, dtype=float))


# ---------------------------------------------------------------------------
# Sphere packing + identity (matches Prototype)
# ---------------------------------------------------------------------------

def gen_global_spheres(rd: float = RD, r: float = R, sp: float = SPACING):
    N = int(rd / sp) + 2
    margin2 = (rd - r) * (rd - r)
    pts = []
    for ix in range(-N, N + 1):
        x = ix * sp
        for iy in range(-N, N + 1):
            y = iy * sp
            if x * x + y * y > margin2 + 1e-18:
                continue
            pts.append((x, y, 0.0))
    return np.array(pts, dtype=float)


def barycentric(p, a, b, c, d):
    """Return (w0,w1,w2,w3) for p in tet abcd; None if degenerate."""
    # Solve [b-a,c-a,d-a] * u = p-a; w0=1-sum(u), w1,u2,w3 = u
    M = np.column_stack((b - a, c - a, d - a))
    try:
        u = np.linalg.solve(M, p - a)
    except np.linalg.LinAlgError:
        return None
    w1, w2, w3 = u
    w0 = 1.0 - (w1 + w2 + w3)
    return w0, w1, w2, w3


def classify_spheres(centers: np.ndarray, coords: np.ndarray, tets: np.ndarray):
    """host>=0 -> Proxy; else Free. Matches ADR011 Host Tet Search strategy."""
    modes = []
    hosts = []
    eps = -1e-10
    for p in centers:
        host = -1
        for ti, tet in enumerate(tets):
            a, b, c, d = coords[tet[0]], coords[tet[1]], coords[tet[2]], coords[tet[3]]
            w = barycentric(p, a, b, c, d)
            if w is None:
                continue
            if w[0] >= eps and w[1] >= eps and w[2] >= eps and w[3] >= eps:
                host = ti
                break
        hosts.append(host)
        modes.append("Proxy" if host >= 0 else "Free")
    return np.array(hosts, dtype=int), np.array(modes)


# ---------------------------------------------------------------------------
# Closest point on triangle + signed distance
# ---------------------------------------------------------------------------

def closest_point_triangle(p, a, b, c):
    """Ericson: closest point on triangle abc to p."""
    ab = b - a
    ac = c - a
    ap = p - a
    d1 = np.dot(ab, ap)
    d2 = np.dot(ac, ap)
    if d1 <= 0.0 and d2 <= 0.0:
        return a.copy()
    bp = p - b
    d3 = np.dot(ab, bp)
    d4 = np.dot(ac, bp)
    if d3 >= 0.0 and d4 <= d3:
        return b.copy()
    vc = d1 * d4 - d3 * d2
    if vc <= 0.0 and d1 >= 0.0 and d3 <= 0.0:
        v = d1 / (d1 - d3)
        return a + v * ab
    cp = p - c
    d5 = np.dot(ab, cp)
    d6 = np.dot(ac, cp)
    if d6 >= 0.0 and d5 <= d6:
        return c.copy()
    vb = d5 * d2 - d1 * d6
    if vb <= 0.0 and d2 >= 0.0 and d6 <= 0.0:
        w = d2 / (d2 - d6)
        return a + w * ac
    va = d3 * d6 - d5 * d4
    if va <= 0.0 and (d4 - d3) >= 0.0 and (d5 - d6) >= 0.0:
        w = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        return b + w * (c - b)
    denom = 1.0 / (va + vb + vc)
    v = vb * denom
    w = vc * denom
    return a + ab * v + ac * w


def signed_distance_to_exterior(p, coords, tris, normals):
    """
    Signed distance of point p to FEM exterior:
      >0 outside domain, <0 inside.
    Uses closest triangle + that triangle's outward normal.
    """
    best_d2 = 1e300
    best_sd = 0.0
    best_q = None
    best_n = None
    for i, (ia, ib, ic) in enumerate(tris):
        a, b, c = coords[ia], coords[ib], coords[ic]
        q = closest_point_triangle(p, a, b, c)
        d2 = float(np.dot(p - q, p - q))
        if d2 < best_d2:
            best_d2 = d2
            n = normals[i]
            # sign from outward normal at closest point
            best_sd = float(np.dot(p - q, n))
            # if closest is on edge/vertex, normals may disagree; keep magnitude
            # from distance and sign from geometric side relative to this face
            best_q = q
            best_n = n
    dist = math.sqrt(best_d2)
    # Prefer continuous sign: if |proj| small near edge, use radial fallback
    if abs(best_sd) < 1e-14:
        # ambiguous; use disk analytic for thin plate geometry (z~0)
        rho = math.hypot(p[0], p[1])
        best_sd = rho - RD
    else:
        # use signed distance = sign * Euclidean distance to surface
        best_sd = math.copysign(dist, best_sd)
    return best_sd, best_q, best_n


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def compute_accuracy(centers, modes, coords, tris, normals, radius=R):
    rows = []
    for i, c in enumerate(centers):
        sd_c, q, n = signed_distance_to_exterior(c, coords, tris, normals)
        # Sphere surface vs FEM exterior (outward):
        # e = sd(center) + R
        #   ≈ 0  : sphere surface touches exterior
        #   < 0  : retracted inside
        #   > 0  : protrudes beyond FEM exterior
        e = sd_c + radius
        rows.append({
            "sphere_id": i,
            "cx": c[0], "cy": c[1], "cz": c[2],
            "radius": radius,
            "mode": modes[i],
            "sd_center": sd_c,
            "e_surface": e,
            "qx": q[0] if q is not None else float("nan"),
            "qy": q[1] if q is not None else float("nan"),
            "qz": q[2] if q is not None else float("nan"),
            "is_boundary_layer": abs(sd_c) <= BOUNDARY_BAND,
        })
    return rows


def face_class(normal: np.ndarray) -> str:
    """Classify exterior face by outward normal for thin-disk BR2."""
    az = abs(float(normal[2]))
    if az > 0.7:
        return "through_thickness"  # z-faces of thin disk
    return "rim"  # circumferential / loading-relevant


def compute_coverage(centroids, normals, centers, cover_r=COVER_RADIUS):
    """Each exterior face covered if some sphere center within cover_r of centroid."""
    if len(centers) == 0:
        return [], 0.0
    covered = []
    n_cov = 0
    for fi, fc in enumerate(centroids):
        d = np.linalg.norm(centers - fc, axis=1)
        j = int(np.argmin(d))
        dmin = float(d[j])
        ok = dmin <= cover_r
        if ok:
            n_cov += 1
        covered.append({
            "face_id": fi,
            "cx": fc[0], "cy": fc[1], "cz": fc[2],
            "nx": float(normals[fi][0]),
            "ny": float(normals[fi][1]),
            "nz": float(normals[fi][2]),
            "face_class": face_class(normals[fi]),
            "nearest_sphere": j,
            "dist_to_sphere": dmin,
            "covered": int(ok),
        })
    ratio = n_cov / len(centroids) if len(centroids) else 0.0
    return covered, ratio


def compute_ownership(acc_rows):
    """Ownership among boundary-layer spheres."""
    bl = [r for r in acc_rows if r["is_boundary_layer"]]
    ctr = Counter(r["mode"] for r in bl)
    n = len(bl) if bl else 1
    return {
        "n_boundary_layer": len(bl),
        "n_proxy": ctr.get("Proxy", 0),
        "n_free": ctr.get("Free", 0),
        "pct_proxy": 100.0 * ctr.get("Proxy", 0) / n,
        "pct_free": 100.0 * ctr.get("Free", 0) / n,
    }, bl


def summarize_error(values):
    a = np.array(values, dtype=float)
    return {
        "n": int(a.size),
        "min": float(a.min()) if a.size else float("nan"),
        "max": float(a.max()) if a.size else float("nan"),
        "mean": float(a.mean()) if a.size else float("nan"),
        "rms": float(np.sqrt(np.mean(a * a))) if a.size else float("nan"),
        "mean_abs": float(np.mean(np.abs(a))) if a.size else float("nan"),
    }


# ---------------------------------------------------------------------------
# Plots / IO
# ---------------------------------------------------------------------------

def write_csv(path: Path, rows: list[dict]):
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def plot_accuracy(bl_rows, out_png: Path):
    e = np.array([r["e_surface"] for r in bl_rows])
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    ax = axes[0]
    colors = ["C0" if r["mode"] == "Proxy" else "C1" for r in bl_rows]
    ax.scatter([r["cx"] for r in bl_rows], [r["cy"] for r in bl_rows],
               c=colors, s=18, alpha=0.85)
    th = np.linspace(0, 2 * np.pi, 256)
    ax.plot(RD * np.cos(th), RD * np.sin(th), "k-", lw=1.0, label="FEM Rd")
    ax.set_aspect("equal")
    ax.set_title("Boundary-layer spheres (Proxy=blue Free=orange)")
    ax.set_xlabel("x"); ax.set_ylabel("y")

    ax = axes[1]
    ax.hist(e, bins=30, color="0.35", edgecolor="white")
    ax.axvline(0.0, color="r", ls="--", label="e=0 (surface touch)")
    ax.axvline(-R, color="C0", ls=":", label=f"-R={-R:.3f}")
    ax.set_xlabel("e = sd(center)+R  (m)")
    ax.set_ylabel("count")
    ax.set_title("Boundary Approximation Error")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(out_png, dpi=140)
    plt.close(fig)


def plot_coverage(face_rows, out_png: Path):
    fig, ax = plt.subplots(figsize=(5.5, 5))
    cov = [r for r in face_rows if r["covered"]]
    unc = [r for r in face_rows if not r["covered"]]
    if unc:
        ax.scatter([r["cx"] for r in unc], [r["cy"] for r in unc],
                   c="C3", s=10, label=f"uncovered ({len(unc)})", alpha=0.8)
    if cov:
        ax.scatter([r["cx"] for r in cov], [r["cy"] for r in cov],
                   c="C2", s=10, label=f"covered ({len(cov)})", alpha=0.8)
    th = np.linspace(0, 2 * np.pi, 256)
    ax.plot(RD * np.cos(th), RD * np.sin(th), "k-", lw=1.0)
    ax.set_aspect("equal")
    ax.set_title(f"Exterior-face coverage (r_cover={COVER_RADIUS:.4f})")
    ax.legend(fontsize=8)
    ax.set_xlabel("x"); ax.set_ylabel("y")
    fig.tight_layout()
    fig.savefig(out_png, dpi=140)
    plt.close(fig)


def plot_ownership(bl_rows, out_png: Path):
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    for mode, color in (("Proxy", "C0"), ("Free", "C1")):
        sub = [r for r in bl_rows if r["mode"] == mode]
        if sub:
            ax.scatter([r["cx"] for r in sub], [r["cy"] for r in sub],
                       c=color, s=22, label=f"{mode} ({len(sub)})")
    th = np.linspace(0, 2 * np.pi, 256)
    ax.plot(RD * np.cos(th), RD * np.sin(th), "k-", lw=1.0)
    # plate corridors
    ax.axhline(RD, color="0.5", ls="--", lw=0.8)
    ax.axhline(-RD, color="0.5", ls="--", lw=0.8)
    ax.set_aspect("equal")
    ax.set_title("Boundary Ownership (spatial)")
    ax.legend(fontsize=8)

    ax = axes[1]
    ctr = Counter(r["mode"] for r in bl_rows)
    labels = list(ctr.keys()) or ["none"]
    vals = [ctr[k] for k in labels] or [0]
    ax.bar(labels, vals, color=["C0", "C1"][:len(labels)])
    ax.set_title("Boundary-layer Ownership counts")
    ax.set_ylabel("count")

    fig.tight_layout()
    fig.savefig(out_png, dpi=140)
    plt.close(fig)


def write_summary(path: Path, pack_n, n_proxy, n_free, n_face, cov_ratio,
                  err_all, err_bl, own, loading_note: str,
                  rim_cov=0.0, tt_cov=0.0, n_rim=0, n_tt=0):
    lines = [
        "# Boundary Representation Capability Diagnosis",
        "",
        "## Setup",
        f"- Mesh: `{MSH.relative_to(ROOT).as_posix()}`",
        f"- Packing: regular lattice + cull (Rd-R); SPACING={SPACING}, R={R}, Rd={RD}",
        f"- Spheres: n={pack_n} (Proxy={n_proxy}, Free={n_free})",
        f"- Exterior faces: {n_face} (rim={n_rim}, through-thickness={n_tt})",
        f"- Cover radius: {COVER_RADIUS}",
        f"- Boundary band (|sd_center|): {BOUNDARY_BAND}",
        "",
        "## 1. Accuracy — Boundary Approximation Error",
        "Definition: e = signed_distance(sphere_center, FEM_exterior) + R",
        "  e≈0 touch; e<0 retracted inside; e>0 protrudes outside.",
        "",
        "### All spheres",
        f"- n={err_all['n']}",
        f"- min={err_all['min']:.6e}",
        f"- max={err_all['max']:.6e}",
        f"- mean={err_all['mean']:.6e}",
        f"- mean|e|={err_all['mean_abs']:.6e}",
        f"- RMS={err_all['rms']:.6e}",
        "",
        "### Boundary-layer spheres only",
        f"- n={err_bl['n']}",
        f"- min={err_bl['min']:.6e}",
        f"- max={err_bl['max']:.6e}",
        f"- mean={err_bl['mean']:.6e}",
        f"- mean|e|={err_bl['mean_abs']:.6e}",
        f"- RMS={err_bl['rms']:.6e}",
        f"- RMS / SPACING = {err_bl['rms']/SPACING:.3f}",
        f"- mean|e| / R = {err_bl['mean_abs']/R:.3f}",
        "",
        "## 2. Coverage — Exterior Face Coverage Ratio",
        f"- all faces: {cov_ratio*100:.2f}%",
        f"- rim faces (loading-relevant): {rim_cov*100:.2f}%",
        f"- through-thickness (z) faces: {tt_cov*100:.2f}%",
        "",
        "## 3. Ownership — Boundary-layer Identity",
        f"- n_boundary_layer = {own['n_boundary_layer']}",
        f"- Proxy = {own['n_proxy']} ({own['pct_proxy']:.1f}%)",
        f"- Free  = {own['n_free']} ({own['pct_free']:.1f}%)",
        "",
        "## Loading-face note",
        loading_note,
        "",
        "## Interpretation template",
        "- If Accuracy ~ O(SPACING) and Coverage high but Ownership skewed Free/Proxy:",
        "  → Candidate A failure likely Ownership / Contact strategy, not missing geometry.",
        "- If Accuracy itself ~ R or larger:",
        "  → Research object is Global Sphere boundary generation, not Placement.",
        "- If Accuracy+Coverage+Ownership all OK:",
        "  → Revisit Contact coupling model.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("[BR-Cap] load mesh", MSH)
    coords, tets = parse_msh22(MSH, FEM_PHYS)
    print(f"[BR-Cap] nodes={len(coords)} fem_tets={len(tets)}")

    tris, normals, centroids = exterior_faces(coords, tets)
    print(f"[BR-Cap] exterior_faces={len(tris)}")

    centers = gen_global_spheres()
    print(f"[BR-Cap] spheres={len(centers)} (regular lattice cull)")

    print("[BR-Cap] classify Proxy/Free (Host Tet)...")
    hosts, modes = classify_spheres(centers, coords, tets)
    n_proxy = int(np.sum(modes == "Proxy"))
    n_free = int(np.sum(modes == "Free"))
    print(f"[BR-Cap] Proxy={n_proxy} Free={n_free}")

    print("[BR-Cap] Accuracy...")
    acc_rows = compute_accuracy(centers, modes, coords, tris, normals)
    write_csv(OUT / "accuracy_per_sphere.csv", acc_rows)

    e_all = [r["e_surface"] for r in acc_rows]
    err_all = summarize_error(e_all)
    own, bl_rows = compute_ownership(acc_rows)
    e_bl = [r["e_surface"] for r in bl_rows]
    err_bl = summarize_error(e_bl)
    write_csv(OUT / "accuracy_boundary_layer.csv", bl_rows)

    print("[BR-Cap] Coverage...")
    face_rows, cov_ratio = compute_coverage(centroids, normals, centers)
    write_csv(OUT / "coverage_per_face.csv", face_rows)

    rim = [r for r in face_rows if r["face_class"] == "rim"]
    tt = [r for r in face_rows if r["face_class"] == "through_thickness"]
    rim_cov = sum(r["covered"] for r in rim) / max(len(rim), 1)
    tt_cov = sum(r["covered"] for r in tt) / max(len(tt), 1)

    # Loading-face diagnostic (top/bottom plate corridor) — rim faces only
    plate_band = RD - 1.0 * SPACING
    top_faces = [r for r in rim if r["cy"] >= plate_band - 1e-12]
    bot_faces = [r for r in rim if r["cy"] <= -plate_band + 1e-12]
    top_cov = sum(r["covered"] for r in top_faces) / max(len(top_faces), 1)
    bot_cov = sum(r["covered"] for r in bot_faces) / max(len(bot_faces), 1)
    bl_top = [r for r in bl_rows if r["cy"] >= plate_band - 1e-12]
    bl_bot = [r for r in bl_rows if r["cy"] <= -plate_band + 1e-12]
    # also include near-loading geometric outer layer by |y|
    y_outer = RD - R - 1e-12  # packing limit radius for centers ≈ Rd-R
    near_load = [r for r in acc_rows if abs(r["cy"]) >= (RD - 1.5 * SPACING)]
    own_near = Counter(r["mode"] for r in near_load)
    own_top = Counter(r["mode"] for r in bl_top)
    own_bot = Counter(r["mode"] for r in bl_bot)
    loading_note = (
        f"- Rim faces overall: n={len(rim)}, coverage={rim_cov*100:.1f}%\n"
        f"- Through-thickness faces (z): n={len(tt)}, coverage={tt_cov*100:.1f}% "
        f"(spheres are mid-plane z=0; low coverage expected)\n"
        f"- Top rim corridor (y>= {plate_band:.4f}): faces={len(top_faces)}, "
        f"coverage={top_cov*100:.1f}%, BL Proxy/Free="
        f"{own_top.get('Proxy',0)}/{own_top.get('Free',0)}\n"
        f"- Bot rim corridor: faces={len(bot_faces)}, coverage={bot_cov*100:.1f}%, "
        f"BL Proxy/Free={own_bot.get('Proxy',0)}/{own_bot.get('Free',0)}\n"
        f"- Near-loading spheres (|y|>= {RD-1.5*SPACING:.4f}): n={len(near_load)}, "
        f"Proxy/Free={own_near.get('Proxy',0)}/{own_near.get('Free',0)}"
    )

    write_csv(OUT / "ownership_boundary_layer.csv", bl_rows)
    with (OUT / "ownership_summary.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        for k, v in own.items():
            w.writerow([k, v])
        w.writerow(["coverage_all", cov_ratio])
        w.writerow(["coverage_rim", rim_cov])
        w.writerow(["coverage_through_thickness", tt_cov])
        w.writerow(["top_rim_face_coverage", top_cov])
        w.writerow(["bot_rim_face_coverage", bot_cov])

    plot_accuracy(bl_rows, OUT / "accuracy_boundary_error.png")
    plot_coverage(rim, OUT / "coverage_faces.png")  # rim-only map
    plot_ownership(bl_rows if bl_rows else near_load, OUT / "ownership_boundary.png")

    write_summary(OUT / "summary.md",
                  len(centers), n_proxy, n_free, len(tris), cov_ratio,
                  err_all, err_bl, own, loading_note,
                  rim_cov=rim_cov, tt_cov=tt_cov,
                  n_rim=len(rim), n_tt=len(tt))

    print("[BR-Cap] done ->", OUT)
    print(f"  Accuracy BL: mean|e|={err_bl['mean_abs']:.4e}  RMS={err_bl['rms']:.4e}  "
          f"RMS/SP={err_bl['rms']/SPACING:.3f}")
    print(f"  Coverage all={cov_ratio*100:.2f}%  rim={rim_cov*100:.2f}%  z-faces={tt_cov*100:.2f}%")
    print(f"  Ownership BL: Proxy={own['pct_proxy']:.1f}% Free={own['pct_free']:.1f}%")
    print(f"  Loading top rim cov={top_cov*100:.1f}% bot={bot_cov*100:.1f}%")
    print(f"  Near-load spheres Proxy/Free={own_near.get('Proxy',0)}/{own_near.get('Free',0)}")


if __name__ == "__main__":
    main()
