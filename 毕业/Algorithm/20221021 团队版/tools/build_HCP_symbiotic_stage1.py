# -*- coding: utf-8 -*-
"""HCP symbiotic Brazil-disk stage 1: geometry, neighborhood, short-run INP.

No solver. MaterialParticle line is copied verbatim from the BCC skeleton.
"""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "BPM_regular_feasibility" / "workbuddy_HCP_symbiotic_stage1"
SKEL = ROOT / "scans" / "BPM_regular_feasibility" / "trial_inp" / "TRIAL_B1_BCC_phaseopt.inp"
BPM_PATH = ROOT / "tools" / "build_BPM_regular_feasibility.py"

spec = importlib.util.spec_from_file_location("bpm_feas", BPM_PATH)
bpm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bpm)

Rd, t, xin, r = bpm.Rd, bpm.t, bpm.xin, bpm.r
TOL = bpm.TOL_PAIR
# Geometric proximity used only to place the lattice near the interface plane.
# It is not evidence that the solver created FEM–DEM bonds.
IFACE_WINDOW = 2.0 * r
SHORT_STEP = 100000


def hcp_metrics(radius: float):
    a = 2.0 * radius
    c = a * np.sqrt(8.0 / 3.0)
    phi_ideal = np.pi / (3.0 * np.sqrt(2.0))
    return a, c, phi_ideal


def frame(c_hat: np.ndarray, twist: float):
    e3 = np.asarray(c_hat, float)
    e3 = e3 / np.linalg.norm(e3)
    tmp = np.array([0.0, 0.0, 1.0]) if abs(e3[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e1 = np.cross(tmp, e3)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(e3, e1)
    ct, st = np.cos(twist), np.sin(twist)
    return ct * e1 + st * e2, -st * e1 + ct * e2, e3


def lattice_vectors(radius: float, c_hat: np.ndarray, twist: float):
    a, c, phi = hcp_metrics(radius)
    e1, e2, e3 = frame(c_hat, twist)
    a1 = a * e1
    a2 = a * (-0.5 * e1 + (np.sqrt(3.0) / 2.0) * e2)
    a3 = c * e3
    basis2 = (2.0 / 3.0) * a1 + (1.0 / 3.0) * a2 + 0.5 * a3
    return a1, a2, a3, basis2, dict(a_m=a, c_m=c, c_over_a=c / a, phi_ideal=phi, nn_ideal_m=a)


def gen_hcp(c_hat, twist, frac_shift):
    a1, a2, a3, basis2, meta = lattice_vectors(r, c_hat, twist)
    A = np.column_stack([a1, a2, a3])
    Ainv = np.linalg.inv(A)
    margin = 2.0 * r
    corners = []
    for x in (-(xin - r) - margin, (xin - r) + margin):
        for y in (-(Rd - r) - margin, (Rd - r) + margin):
            for z in (r - margin, (t - r) + margin):
                corners.append([x, y, z])
    frac = np.asarray(corners) @ Ainv.T
    lo = np.floor(frac.min(axis=0)).astype(int) - 1
    hi = np.ceil(frac.max(axis=0)).astype(int) + 1
    ii, jj, kk = np.meshgrid(
        np.arange(lo[0], hi[0] + 1),
        np.arange(lo[1], hi[1] + 1),
        np.arange(lo[2], hi[2] + 1),
        indexing="ij",
    )
    ijk = np.column_stack([ii.ravel(), jj.ravel(), kk.ravel()]).astype(float)
    shift = A @ np.asarray(frac_shift, float)
    base = ijk @ A.T + shift
    P = np.vstack([base, base + basis2])
    P = P[bpm.center_ok(P)]
    P = np.unique(np.round(P, 12), axis=0)
    meta = dict(meta)
    meta.update(
        c_hat=np.asarray(c_hat, float).tolist(),
        twist_deg=float(np.degrees(twist)),
        frac_shift=np.asarray(frac_shift, float).tolist(),
        n=int(len(P)),
    )
    return P, meta


def pairs(P):
    if len(P) < 2:
        return np.zeros((0, 2), int), np.zeros(0)
    tree = cKDTree(P)
    raw = tree.query_pairs(2.0 * r * TOL, output_type="ndarray")
    if len(raw) == 0:
        return np.zeros((0, 2), int), np.zeros(0)
    d = np.linalg.norm(P[raw[:, 0]] - P[raw[:, 1]], axis=1)
    return raw, d


def coordination(n, edges):
    cn = np.zeros(n, dtype=int)
    if len(edges):
        np.add.at(cn, edges[:, 0], 1)
        np.add.at(cn, edges[:, 1], 1)
    return cn


def components(n, edges):
    parent = np.arange(n)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in edges:
        ra, rb = find(int(a)), find(int(b))
        if ra != rb:
            parent[rb] = ra
    roots = np.array([find(i) for i in range(n)])
    _, counts = np.unique(roots, return_counts=True)
    counts = np.sort(counts)[::-1]
    return dict(
        n_components=int(len(counts)),
        largest=int(counts[0]) if len(counts) else 0,
        largest_frac=float(counts[0] / n) if len(counts) else 0.0,
        n_isolated=int(np.sum(counts == 1)),
    )


def analyze(P):
    edges, dists = pairs(P)
    cn = coordination(len(P), edges)
    near = bpm.boundary_mask(P)
    interior = ~near
    fab = bpm.fabric_tensor(P, [tuple(e) for e in edges]) if len(edges) < 800000 else None
    if fab is None:
        v = P[edges[:, 1]] - P[edges[:, 0]]
        L = np.linalg.norm(v, axis=1)
        ns = v / L[:, None]
        F = (ns.T @ ns) / len(ns)
        w = np.sort(np.linalg.eigvalsh(F))[::-1]
        fab = dict(F=F.tolist(), eigvals=w.tolist(), anisotropy=float((w[0] - w[2]) / w.sum()))
    cc = components(len(P), edges)
    gap = xin - (np.abs(P[:, 0]) + r)
    near_plane = gap <= IFACE_WINDOW
    y_thr = 0.8 * (Rd - r)
    top = P[:, 1] > y_thr
    bot = P[:, 1] < -y_thr
    ov = (2.0 * r - dists) if len(dists) else np.zeros(0)
    return dict(
        N=int(len(P)),
        cn=cn,
        edges=edges,
        dists=dists,
        near=near,
        interior=interior,
        cn_mean=float(cn.mean()) if len(cn) else 0.0,
        cn_int=float(cn[interior].mean()) if interior.any() else None,
        cn_bnd=float(cn[near].mean()) if near.any() else None,
        frac_cn12_int=float(np.mean(cn[interior] == 12)) if interior.any() else None,
        rattler=float(np.mean(cn == 0)) if len(cn) else 1.0,
        cc=cc,
        fabric=fab,
        max_overlap=float(ov.max()) if len(ov) else 0.0,
        n_overlap=int(np.sum(ov > 1e-12)),
        nn_min=float(dists.min()) if len(dists) else None,
        n_iface_window=int(near_plane.sum()),
        n_iface_L=int((near_plane & (P[:, 0] < 0)).sum()),
        n_iface_R=int((near_plane & (P[:, 0] >= 0)).sum()),
        n_top=int(top.sum()),
        n_bot=int(bot.sum()),
        gap_min=float(gap.min()) if len(gap) else None,
        n_emp_030=int(np.sum(gap <= 0.00030)),
    )


def score(st):
    if st["max_overlap"] > 1e-9 or st["n_overlap"] > 0:
        return 1e9
    if st["cc"]["largest_frac"] < 0.98:
        return 1e9
    if st["rattler"] > 0.01:
        return 1e9
    if st["cn_bnd"] is None or st["cn_bnd"] < 2.0:
        return 1e9
    if st["n_iface_window"] < 100 or st["n_top"] + st["n_bot"] < 100:
        return 1e9
    tb = abs(st["n_top"] - st["n_bot"]) / max(st["n_top"] + st["n_bot"], 1)
    lr = abs(st["n_iface_L"] - st["n_iface_R"]) / max(st["n_iface_L"] + st["n_iface_R"], 1)
    cn_pen = 0.0
    if st["cn_int"] and st["cn_bnd"]:
        cn_pen = max(0.0, (st["cn_int"] - st["cn_bnd"]) / st["cn_int"] - 0.45)
    cn12_pen = 0.0 if st["frac_cn12_int"] is None else max(0.0, 0.95 - st["frac_cn12_int"])
    return 10 * tb + 10 * lr + 5 * st["rattler"] + 2 * cn_pen + 5 * cn12_pen + 0.1 * abs(st["fabric"]["anisotropy"])


def orientations():
    axes = {
        "c_parallel_Y_loading": np.array([0.0, 1.0, 0.0]),
        "c_parallel_X_interface": np.array([1.0, 0.0, 0.0]),
        "c_parallel_Z_thickness": np.array([0.0, 0.0, 1.0]),
    }
    twists = [0.0, np.deg2rad(15.0), np.deg2rad(30.0)]
    fracs = np.linspace(0.0, 1.0, 3, endpoint=False)
    for name, axis in axes.items():
        for tw in twists:
            for fx in fracs:
                for fy in fracs:
                    for fz in fracs:
                        yield name, axis, tw, (fx, fy, fz)


def self_check():
    """Unclipped 4x4x4 HCP: interior-like site should see 12 neighbors at distance a."""
    a1, a2, a3, basis2, meta = lattice_vectors(r, np.array([0.0, 0.0, 1.0]), 0.0)
    A = np.column_stack([a1, a2, a3])
    ii, jj, kk = np.meshgrid(np.arange(0, 4), np.arange(0, 4), np.arange(0, 4), indexing="ij")
    ijk = np.column_stack([ii.ravel(), jj.ravel(), kk.ravel()]).astype(float)
    base = ijk @ A.T
    P = np.vstack([base, base + basis2])
    tree = cKDTree(P)
    # a site at cell (2,2,2), basis 0
    origin = (np.array([2.0, 2.0, 2.0]) @ A.T)
    d, _ = tree.query(origin, k=13)
    assert abs(d[0]) < 1e-12
    nn = d[1:]
    assert np.allclose(nn, meta["a_m"], rtol=0, atol=1e-10), nn
    assert len(nn) == 12


def write_outputs(P, meta, st):
    OUT.mkdir(parents=True, exist_ok=True)
    xyz = OUT / "HCP_particles.xyz"
    with xyz.open("w", encoding="utf-8") as f:
        f.write(f"{len(P)}\n")
        f.write(
            f"HCP r={r} a={meta['a_m']} c={meta['c_m']} "
            f"c_hat={meta['c_hat']} twist_deg={meta['twist_deg']} shift={meta['frac_shift']}\n"
        )
        for x, y, z in P:
            f.write(f"C {x:.12g} {y:.12g} {z:.12g}\n")
    pe = OUT / "HCP_ParticleElement.txt"
    with pe.open("w", encoding="utf-8") as f:
        f.write("// *ParticleElement x,y,z,r,matid,vx,vy,vz,ifix,-9\n")
        for x, y, z in P:
            f.write(f"{x:.12g},{y:.12g},{z:.12g},{r:.12g},0,0,0,0,0,-9\n")

    cn = st["cn"]
    bins = np.bincount(cn, minlength=int(cn.max()) + 1)
    hist_path = OUT / "HCP_coordination_hist.csv"
    with hist_path.open("w", encoding="utf-8") as f:
        f.write("cn,count\n")
        for i, c in enumerate(bins):
            f.write(f"{i},{int(c)}\n")

    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    ax.bar(np.arange(len(bins)), bins, color="C0")
    ax.set_xlabel("geometric coordination (d <= 2 r * 1.005)")
    ax.set_ylabel("particles")
    ax.set_title("HCP clipped disk: coordination")
    fig.tight_layout()
    fig.savefig(OUT / "HCP_coordination_hist.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.4, 5.2))
    sc = ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, c=cn, s=2, cmap="plasma", linewidths=0)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.axvline(-xin * 1e3, color="C0", ls="--", lw=0.8)
    ax.axvline(xin * 1e3, color="C0", ls="--", lw=0.8)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("HCP geometric CN")
    fig.colorbar(sc, ax=ax, fraction=0.046, label="CN")
    fig.tight_layout()
    fig.savefig(OUT / "HCP_cn_map.png", dpi=140)
    plt.close(fig)

    summary = {
        "r_m": r,
        "r_mm": r * 1e3,
        "Rd_m": Rd,
        "t_m": t,
        "xin_m": xin,
        "lattice": meta,
        "N": st["N"],
        "r_min": r,
        "r_max": r,
        "cn_mean": st["cn_mean"],
        "cn_interior": st["cn_int"],
        "cn_boundary": st["cn_bnd"],
        "frac_interior_cn12": st["frac_cn12_int"],
        "n_interior": int(st["interior"].sum()),
        "n_boundary": int(st["near"].sum()),
        "rattler_frac": st["rattler"],
        "connectivity": st["cc"],
        "fabric": st["fabric"],
        "nn_min_m": st["nn_min"],
        "n_overlap_pairs": st["n_overlap"],
        "iface_window_m": IFACE_WINDOW,
        "n_iface_window": st["n_iface_window"],
        "n_iface_L": st["n_iface_L"],
        "n_iface_R": st["n_iface_R"],
        "n_top": st["n_top"],
        "n_bot": st["n_bot"],
        "gap_min_m": st["gap_min"],
        "n_within_0p30mm_NOT_bonds": st["n_emp_030"],
        "xyz": str(xyz),
        "particle_element": str(pe),
    }
    (OUT / "HCP_geometry_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def write_short_inp(pe_path: Path):
    """Splice particles into the existing skeleton. MaterialParticle line unchanged."""
    pe_lines = pe_path.read_text(encoding="utf-8").splitlines()
    pe_lines = [ln for ln in pe_lines if ln.strip() and not ln.startswith("//")]
    src = SKEL.read_text(encoding="utf-8", errors="ignore").splitlines()
    i_pe = next(i for i, ln in enumerate(src) if ln.startswith("*ParticleElement"))
    i_end = next(i for i in range(i_pe + 1, len(src)) if src[i].startswith("*"))
    mat = next(ln for ln in src if ln.startswith("3,2500,2.2,"))
    out_lines = [
        "// HCP stage-1 short input. Not a calibrated baseline and not a phaseopt comparison.",
        "// MaterialParticle copied verbatim. Only ParticleElement replaced and *step set to the short check.",
    ]
    out_lines.extend(src[: i_pe + 1])
    out_lines.extend(pe_lines)
    for ln in src[i_end:]:
        if ln.startswith("*step"):
            out_lines.append(f"*step {SHORT_STEP}")
        else:
            out_lines.append(ln)
    dest = OUT / "HCP_stage1_short.inp"
    dest.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    text = dest.read_text(encoding="utf-8")
    assert mat in text
    assert f"*step {SHORT_STEP}" in text
    assert "*step 12000000" not in text
    return dest, mat


def main():
    self_check()
    best = None
    rows = []
    for name, axis, tw, frac in orientations():
        P, meta = gen_hcp(axis, tw, frac)
        st = analyze(P)
        sc = score(st)
        row = dict(
            name=name,
            twist_deg=meta["twist_deg"],
            frac_shift=meta["frac_shift"],
            N=st["N"],
            score=sc,
            cn_int=st["cn_int"],
            frac_cn12_int=st["frac_cn12_int"],
            largest_frac=st["cc"]["largest_frac"],
            n_iface=st["n_iface_window"],
            lr=abs(st["n_iface_L"] - st["n_iface_R"]),
            tb=abs(st["n_top"] - st["n_bot"]),
        )
        rows.append(row)
        if best is None or sc < best[0]:
            best = (sc, P, meta, st)
        print(
            f"{name} tw={meta['twist_deg']:.0f} N={st['N']} score={sc:.4f} cn12={st['frac_cn12_int']}",
            flush=True,
        )
    sc, P, meta, st = best
    summary = write_outputs(P, meta, st)
    inp, mat = write_short_inp(OUT / "HCP_ParticleElement.txt")
    summary["selected_score"] = sc
    summary["material_particle_verbatim"] = mat
    summary["short_inp"] = str(inp)
    summary["n_orientations_scored"] = len(rows)
    (OUT / "HCP_geometry_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    # compact scan table
    with (OUT / "HCP_orientation_scan.csv").open("w", encoding="utf-8") as f:
        f.write("name,twist_deg,frac_shift,N,score,cn_int,frac_cn12_int,largest_frac,n_iface,lr_abs,tb_abs\n")
        for row in rows:
            f.write(
                f"{row['name']},{row['twist_deg']},{row['frac_shift']},{row['N']},{row['score']},"
                f"{row['cn_int']},{row['frac_cn12_int']},{row['largest_frac']},{row['n_iface']},{row['lr']},{row['tb']}\n"
            )
    print("SELECTED", meta, "score", sc, "N", st["N"])
    print("INP", inp)


if __name__ == "__main__":
    main()
