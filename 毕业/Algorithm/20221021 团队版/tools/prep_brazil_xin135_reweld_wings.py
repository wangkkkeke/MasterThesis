# -*- coding: utf-8 -*-
"""Reweld XIN=13.5mm wings: freeze old DEM core, densify wings with stitch bridges.

Outputs a NEW candidate inp (does not overwrite previous xin135 inp).
No FemDem run. Physical keywords copied unchanged from 15 MPa base.
"""
from __future__ import annotations

import csv
import math
import shutil
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import cell_pairs  # noqa: E402

ORIG = ROOT / "scans" / "sigt_scan_from12" / "sigt_15MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa.inp"
PREV = ROOT / "scans" / "xin135_prep" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135.inp"
OUT = ROOT / "scans" / "xin135_prep"
NOTES = OUT / "audit_reweld"
FIG = OUT / "figures_reweld"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

RD, T = 0.0255, 0.026
XIN_OLD, XIN_NEW, PW = 0.00975, 0.0135, 0.012
PHI_WING = 0.60
SEED = 20261029
TOL_AUDIT = 1.02
N_OLD = 26746


def parse_particles(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, L in enumerate(lines) if L.startswith("*ParticleElement"))
    rows, P, R = [], [], []
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        a = [x.strip() for x in lines[j].split(",")]
        if len(a) >= 4 and a[0]:
            rows.append(a)
            P.append([float(a[0]), float(a[1]), float(a[2])])
            R.append(float(a[3]))
        j += 1
    return np.asarray(P, float), np.asarray(R, float), rows, lines, i, j


def fmt(x):
    return f"{x:.10g}"


def in_wing_domain(p, x_inner, x_outer, rad_lim, zlo, zhi):
    ax = abs(p[0])
    if ax <= x_inner + 1e-12 or ax > x_outer + 1e-12:
        return False
    if p[0] * p[0] + p[1] * p[1] > rad_lim * rad_lim + 1e-12:
        return False
    if p[2] < zlo - 1e-12 or p[2] > zhi + 1e-12:
        return False
    return True


def project_wing(pos, x_inner, x_outer, rad_lim, zlo, zhi):
    """Project into wing annulus: x_inner < |x| <= x_outer ∩ disk ∩ z slab."""
    # push |x| into (x_inner, x_outer]
    ax = np.abs(pos[:, 0])
    # if too inner, move outward to x_inner + eps
    too_in = ax <= x_inner
    if too_in.any():
        s = np.sign(pos[too_in, 0])
        s[s == 0] = 1.0
        pos[too_in, 0] = s * (x_inner + 1e-6)
    np.clip(pos[:, 0], -x_outer, x_outer, out=pos[:, 0])
    # also ensure |x| > x_inner after clip
    ax = np.abs(pos[:, 0])
    too_in = ax <= x_inner
    if too_in.any():
        s = np.sign(pos[too_in, 0])
        s[s == 0] = 1.0
        pos[too_in, 0] = s * (x_inner + 1e-6)
    rho = np.hypot(pos[:, 0], pos[:, 1])
    over = rho > rad_lim
    if over.any():
        s = rad_lim / np.maximum(rho[over], 1e-30)
        pos[over, 0] *= s
        pos[over, 1] *= s
    # re-enforce x band
    ax = np.abs(pos[:, 0])
    too_in = ax <= x_inner
    if too_in.any():
        s = np.sign(pos[too_in, 0])
        s[s == 0] = 1.0
        pos[too_in, 0] = s * (x_inner + 1e-6)
    np.clip(pos[:, 0], -x_outer, x_outer, out=pos[:, 0])
    np.clip(pos[:, 2], zlo, zhi, out=pos[:, 2])


def sample_wing(n, rng, x_inner, x_outer, rad_lim, zlo, zhi):
    pos = np.empty((n, 3), float)
    filled = 0
    while filled < n:
        need = n - filled
        m = max(need * 4, 128)
        # sample both sides
        side = rng.choice([-1.0, 1.0], size=m)
        ax = rng.uniform(x_inner + 1e-6, x_outer, size=m)
        x = side * ax
        y = rng.uniform(-rad_lim, rad_lim, size=m)
        z = rng.uniform(zlo, zhi, size=m)
        ok = (x * x + y * y) <= rad_lim * rad_lim
        ok &= np.abs(x) > x_inner
        take = np.column_stack([x[ok], y[ok], z[ok]])
        n_take = min(len(take), need)
        if n_take == 0:
            continue
        pos[filled : filled + n_take] = take[:n_take]
        filled += n_take
    return pos


def seed_stitch(P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng):
    """Place candidates just outside old core near |x|~x_inner to bridge."""
    # old particles near outer edge
    edge = np.abs(P_old[:, 0]) > (x_inner - 2.5 * r)
    E = P_old[edge]
    pts = []
    for p in E:
        s = 1.0 if p[0] >= 0 else -1.0
        # try several outward offsets and small tangential jitter
        for fac in (1.85, 2.0, 2.15):
            for _ in range(2):
                q = p.copy()
                q[0] = p[0] + s * fac * r
                q[1] += rng.normal(0, 0.15 * r)
                q[2] += rng.normal(0, 0.15 * r)
                if in_wing_domain(q, x_inner, x_outer, rad_lim, zlo, zhi):
                    pts.append(q)
    if not pts:
        return np.zeros((0, 3))
    P = np.asarray(pts, float)
    # unique by grid
    keys = np.round(P / (1.6 * r)).astype(np.int64)
    _, idx = np.unique(keys, axis=0, return_index=True)
    return P[np.sort(idx)]


def min_dist_to_cloud(P, cloud, rcut):
    """Approximate min distance from each P to cloud via cell list."""
    if len(P) == 0 or len(cloud) == 0:
        return np.full(len(P), np.inf)
    cell = max(rcut, 1e-6)
    buckets = defaultdict(list)
    for i, p in enumerate(cloud):
        key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)), int(np.floor(p[2] / cell)))
        buckets[key].append(i)
    out = np.full(len(P), np.inf)
    for e, p in enumerate(P):
        ix, iy, iz = (int(np.floor(p[c] / cell)) for c in range(3))
        best = np.inf
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in buckets.get((ix + dx, iy + dy, iz + dz), []):
                        d = np.linalg.norm(p - cloud[j])
                        if d < best:
                            best = d
        out[e] = best
    return out


def relax_wings_vs_fixed(W, fixed, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=80, omega=0.75):
    """Relax wing particles; fixed old core is immovable obstacles."""
    if len(W) == 0:
        return W, 0.0
    rcut = 2.15 * r
    thr = 2.0 * r
    maxov = 0.0
    for it in range(iters):
        # wing-wing
        I, J = cell_pairs(W, rcut)
        if len(I):
            dvec = W[I] - W[J]
            L = np.linalg.norm(dvec, axis=1)
            ov = 2.0 * r - L
            m = (ov > 1e-8 * r) & (L > 1e-12)
            if m.any():
                maxov = max(maxov, float(ov[m].max() / (2.0 * r)))
                push = (0.5 * omega * ov[m] / L[m])[:, None] * dvec[m]
                np.add.at(W, I[m], push)
                np.add.at(W, J[m], -push)
        # wing vs fixed
        # cell list on fixed
        cell = rcut
        buckets = defaultdict(list)
        for i, p in enumerate(fixed):
            key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)), int(np.floor(p[2] / cell)))
            buckets[key].append(i)
        for e, p in enumerate(W):
            ix, iy, iz = (int(np.floor(p[c] / cell)) for c in range(3))
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for j in buckets.get((ix + dx, iy + dy, iz + dz), []):
                            dvec = W[e] - fixed[j]
                            L = float(np.linalg.norm(dvec))
                            if L < 1e-12:
                                W[e, 0] += 1e-6
                                continue
                            ov = thr - L
                            if ov > 1e-8 * r:
                                maxov = max(maxov, ov / thr)
                                W[e] += omega * ov * dvec / L
        project_wing(W, x_inner, x_outer, rad_lim, zlo, zhi)
        if it % 20 == 0:
            print(f"    relax {it}/{iters} maxRelOverlap~{100*maxov:.3f}%", flush=True)
            maxov = 0.0
    # final overlap measure vs all
    I, J = cell_pairs(W, rcut)
    maxov_ww = 0.0
    if len(I):
        L = np.linalg.norm(W[I] - W[J], axis=1)
        ov = np.clip(2 * r - L, 0, None)
        if len(ov):
            maxov_ww = float(ov.max() / (2 * r))
    dfix = min_dist_to_cloud(W, fixed, rcut)
    ov_f = np.clip(2 * r - dfix, 0, None)
    maxov_f = float(ov_f.max() / (2 * r)) if len(ov_f) else 0.0
    return W, max(maxov_ww, maxov_f)


def greedy_thin(W, fixed, r, min_sep_fac=1.001):
    """Remove wing particles that still overlap fixed or each other."""
    thr = 2.0 * r * min_sep_fac
    # vs fixed
    dfix = min_dist_to_cloud(W, fixed, 2.2 * r)
    keep = dfix >= thr
    W = W[keep]
    if len(W) == 0:
        return W
    # among wings
    order = np.argsort(np.abs(W[:, 0]))  # prefer outer? or random
    rng = np.random.default_rng(SEED)
    order = rng.permutation(len(W))
    accepted = []
    for i in order:
        p = W[i]
        ok = True
        for q in accepted:
            if np.linalg.norm(p - q) < thr:
                ok = False
                break
        if ok:
            accepted.append(p)
    return np.asarray(accepted, float)


def pairs_proxy(P, r, tol=TOL_AUDIT):
    I, J = cell_pairs(P, 2.2 * r)
    if len(I) == 0:
        return set()
    d = np.linalg.norm(P[I] - P[J], axis=1)
    m = d < 2.0 * r * tol
    return {(int(a), int(b)) for a, b in zip(I[m], J[m])}


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        ks = set()
        for r in rows:
            ks |= set(r)
        fields = sorted(ks)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def wing_volume(x_inner, x_outer, rad_lim, zlo, zhi, n=2_000_000, seed=0):
    rng = np.random.default_rng(seed)
    # Monte Carlo in bounding box
    x = rng.uniform(-x_outer, x_outer, n)
    y = rng.uniform(-rad_lim, rad_lim, n)
    z = rng.uniform(zlo, zhi, n)
    ax = np.abs(x)
    ok = (ax > x_inner) & (ax <= x_outer) & (x * x + y * y <= rad_lim * rad_lim)
    frac = float(ok.mean())
    return frac * (2 * x_outer) * (2 * rad_lim) * (zhi - zlo)


def main():
    P_old, R_old, old_rows, orig_lines, _, _ = parse_particles(ORIG)
    assert len(P_old) == N_OLD
    r = float(np.median(R_old))
    x_inner = XIN_OLD - r
    x_outer = XIN_NEW - r
    rad_lim = RD - r
    zlo, zhi = r, T - r
    print(f"freeze old N={N_OLD} r={r*1e3:.4f}mm x_inner={x_inner*1e3:.3f} x_outer={x_outer*1e3:.3f}")

    # target N from wing volume
    Vw = wing_volume(x_inner, x_outer, rad_lim, zlo, zhi)
    vs = 4.0 / 3.0 * math.pi * r**3
    n_target = int(round(PHI_WING * Vw / vs))
    print(f"wing volume~{Vw:.3e} n_target~{n_target}", flush=True)

    rng = np.random.default_rng(SEED)
    stitch = seed_stitch(P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng)
    print(f"stitch seeds {len(stitch)}", flush=True)
    # drop stitch overlapping old
    if len(stitch):
        d0 = min_dist_to_cloud(stitch, P_old, 2.2 * r)
        stitch = stitch[d0 >= 2.0 * r * 1.001]
    print(f"stitch after old-filter {len(stitch)}", flush=True)

    n_rest = max(0, n_target - len(stitch))
    rest = sample_wing(n_rest, rng, x_inner, x_outer, rad_lim, zlo, zhi) if n_rest else np.zeros((0, 3))
    W = np.vstack([stitch, rest]) if len(stitch) else rest
    # remove initial overlaps with old
    if len(W):
        d0 = min_dist_to_cloud(W, P_old, 2.2 * r)
        W = W[d0 >= 2.0 * r * 0.98]  # allow slight then relax
    print(f"initial wing N={len(W)}", flush=True)

    # grow-and-relax lightly: start with smaller effective r then increase
    for stage, fac in enumerate(np.linspace(0.85, 1.0, 8)):
        rc = r * fac
        print(f"  stage {stage+1}/8 rc/r={fac:.3f}", flush=True)
        W, mov = relax_wings_vs_fixed(
            W, P_old, rc, x_inner, x_outer, rad_lim, zlo, zhi, iters=60, omega=0.7
        )
    W, mov = relax_wings_vs_fixed(
        W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=120, omega=0.55
    )
    print(f"post-relax N={len(W)} maxov~{mov:.4f}", flush=True)
    W = greedy_thin(W, P_old, r, min_sep_fac=1.001)
    print(f"after thin N={len(W)}", flush=True)

    # optional second fill for voids: attempt more samples then thin
    for refill in range(2):
        extra_n = max(0, n_target - len(W))
        if extra_n < 50:
            break
        extra = sample_wing(extra_n, rng, x_inner, x_outer, rad_lim, zlo, zhi)
        W2 = np.vstack([W, extra])
        W2, _ = relax_wings_vs_fixed(
            W2, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=80, omega=0.6
        )
        W = greedy_thin(W2, P_old, r, min_sep_fac=1.001)
        print(f"refill {refill+1}: N={len(W)}", flush=True)

    nL = int(np.sum(W[:, 0] < 0))
    nR = int(np.sum(W[:, 0] > 0))
    P_new = np.vstack([P_old, W])

    # --- audit proxies ---
    keys_all = pairs_proxy(P_new, r)
    keys_old = pairs_proxy(P_old, r)
    oo = {(a, b) for a, b in keys_all if a < N_OLD and b < N_OLD}
    ow = {(a, b) for a, b in keys_all if (a < N_OLD) != (b < N_OLD)}
    ww = {(a, b) for a, b in keys_all if a >= N_OLD and b >= N_OLD}
    assert oo == keys_old
    assert len(oo) == 72227

    deg = np.zeros(len(P_new), int)
    for a, b in keys_all:
        deg[a] += 1
        deg[b] += 1
    deg_w = deg[N_OLD:]
    n0 = int((deg_w == 0).sum())
    n1 = int((deg_w == 1).sum())
    n_weak = int((deg_w < 3).sum())

    # gaps
    I, J = cell_pairs(P_new, 2.2 * r)
    d = np.linalg.norm(P_new[I] - P_new[J], axis=1) if len(I) else np.zeros(0)
    wing_m = (I >= N_OLD) | (J >= N_OLD)
    gap = (d - 2 * r)[wing_m] if len(d) else np.zeros(0)
    near = d[wing_m] < 2.2 * r if len(d) else np.zeros(0, bool)
    gap_near = gap[near] if len(gap) else np.zeros(0)
    overlap = int((gap_near < -1e-9).sum()) if len(gap_near) else 0

    # assemble inp from PREV mesh+keywords but replace ParticleElement
    prev_lines = PREV.read_text(encoding="utf-8").splitlines()
    i_pe = next(k for k, L in enumerate(prev_lines) if L.startswith("*ParticleElement"))
    j_pe = i_pe + 1
    while j_pe < len(prev_lines) and not prev_lines[j_pe].startswith("*"):
        j_pe += 1
    # find gravit
    out_inp = OUT / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld.inp"
    header = [
        f"// CANDIDATE xin=13.50mm REWELD wings — HOLD pending audit; NOT formal run",
        f"// Frozen old core N={N_OLD} exact from 15MPa; wings regenerated densified+stitched N={len(W)}",
        f"// old-old proxy must remain 72227; keywords unchanged from prev xin135 candidate mesh+materials",
        "// Geometric proxy connectivity ≠ solver bonds",
    ]
    with out_inp.open("w", encoding="utf-8", newline="\n") as f:
        for h in header:
            f.write(h + "\n")
        # keep prev from *NODE until *ParticleElement (skip old header comments of prev)
        start = next(k for k, L in enumerate(prev_lines) if L.startswith("*NODE"))
        for L in prev_lines[start:i_pe]:
            f.write(L + "\n")
        f.write("*ParticleElement\n")
        for row in old_rows:
            f.write(
                f"{fmt(float(row[0]))},{fmt(float(row[1]))},{fmt(float(row[2]))},{fmt(float(row[3]))},"
                + ",".join(row[4:])
                + "\n"
            )
        # sort wings for readability only (after old block)
        if len(W):
            o = np.argsort(W[:, 0] * 1e6 + W[:, 1] * 1e3 + W[:, 2], kind="stable")
            Ws = W[o]
        else:
            Ws = W
        for p in Ws:
            f.write(f"{fmt(p[0])},{fmt(p[1])},{fmt(p[2])},{fmt(r)},0,0,0,0,0,-9,\n")
        f.write("\n")
        for L in prev_lines[j_pe:]:
            f.write(L + "\n")

    # verify rewritten old block
    P_chk, _, _, _, _, _ = parse_particles(out_inp)
    assert len(P_chk) == N_OLD + len(W)
    assert float(np.max(np.abs(P_chk[:N_OLD] - P_old))) == 0.0

    # local density proxy: neighbors within 2.5 r for wing
    deg25 = np.zeros(len(W), int)
    I2, J2 = cell_pairs(P_new, 2.6 * r)
    if len(I2):
        d2 = np.linalg.norm(P_new[I2] - P_new[J2], axis=1)
        m2 = d2 < 2.5 * r
        for a, b in zip(I2[m2], J2[m2]):
            a, b = int(a), int(b)
            if a >= N_OLD:
                deg25[a - N_OLD] += 1
            if b >= N_OLD:
                deg25[b - N_OLD] += 1

    conclusions = [
        dict(
            item="old_core",
            answer=f"frozen N={N_OLD}, coord_err=0, old-old proxy={len(oo)} (expect 72227)",
            code="ok" if len(oo) == 72227 else "fail",
        ),
        dict(
            item="pair_split",
            answer=f"old-old={len(oo)}; old-wing={len(ow)}; wing-wing={len(ww)}; new-involving={len(ow)+len(ww)}",
            code="bridge_ok" if len(ow) >= 200 else ("bridge_improved" if len(ow) > 45 else "bridge_weak"),
        ),
        dict(
            item="wing_degree",
            answer=f"N={len(W)} L/R={nL}/{nR}; deg mean={deg_w.mean():.2f} med={np.median(deg_w):.1f} max={deg_w.max()}; deg0={n0} ({100*n0/max(len(W),1):.1f}%), deg1={n1}, deg<3={n_weak}",
            code="ok" if n0 / max(len(W), 1) < 0.15 else "still_sparse",
        ),
        dict(
            item="overlap",
            answer=f"overlap_near_pairs={overlap}; min_gap={float(gap_near.min()) if len(gap_near) else 'nan'}",
            code="ok" if overlap == 0 else "overlap",
        ),
        dict(
            item="limitation",
            answer="All adjacency = geometric proxy d<2r*1.02; NOT solver bonds/contacts.",
            code="limit",
        ),
        dict(
            item="pass_gate",
            answer="",
            code="",
        ),
    ]
    iso_frac = n0 / max(len(W), 1)
    bridge_ok = len(ow) >= 200
    no_mass_iso = iso_frac < 0.15
    no_overlap = overlap == 0
    old_ok = len(oo) == 72227
    if old_ok and no_overlap and no_mass_iso and bridge_ok:
        conclusions[-1]["answer"] = (
            "CONDITIONAL PASS for next input-review stage (NOT run approval): "
            "old core frozen; no mass isolation at proxy; old-wing bridges improved; still not solver bonds."
        )
        conclusions[-1]["code"] = "conditional_pass_input_review"
    else:
        conclusions[-1]["answer"] = (
            f"HOLD: old_ok={old_ok}, no_overlap={no_overlap}, no_mass_iso={no_mass_iso} (deg0_frac={iso_frac:.2f}), "
            f"bridge_ok={bridge_ok} (ow={len(ow)}). Reweld again or tune densify before formal inp."
        )
        conclusions[-1]["code"] = "hold"

    write_csv(
        NOTES / "reweld_counts.csv",
        [
            dict(
                n_old=N_OLD,
                n_wing=len(W),
                nL=nL,
                nR=nR,
                n_target=n_target,
                old_old=len(oo),
                old_wing=len(ow),
                wing_wing=len(ww),
                deg0=n0,
                deg1=n1,
                deg_lt3=n_weak,
                deg_mean=float(deg_w.mean()) if len(deg_w) else 0,
                deg_median=float(np.median(deg_w)) if len(deg_w) else 0,
                overlap_pairs=overlap,
                local_deg25_mean=float(deg25.mean()) if len(deg25) else 0,
            )
        ],
    )
    write_csv(NOTES / "reweld_short_conclusions.csv", conclusions, ["item", "answer", "code"])

    # figures
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6), dpi=140)
    for ax, mask, title in ((axes[0], W[:, 0] < 0, "Left"), (axes[1], W[:, 0] > 0, "Right")):
        pts = W[mask]
        ax.scatter(pts[:, 0], pts[:, 1], s=5, c="C1", alpha=0.75)
        for a, b in ww:
            ia, ib = a - N_OLD, b - N_OLD
            if mask[ia] and mask[ib]:
                ax.plot([W[ia, 0], W[ib, 0]], [W[ia, 1], W[ib, 1]], color="0.35", lw=0.3, alpha=0.5)
        for a, b in ow:
            wi = a - N_OLD if a >= N_OLD else b - N_OLD
            oi = b if a >= N_OLD else a
            if mask[wi]:
                ax.plot([W[wi, 0], P_old[oi, 0]], [W[wi, 1], P_old[oi, 1]], color="C0", lw=0.35, alpha=0.4)
        ax.axvline(XIN_OLD if title == "Right" else -XIN_OLD, color="gray", ls="--", lw=0.7)
        ax.axvline(XIN_NEW if title == "Right" else -XIN_NEW, color="C0", ls="-", lw=0.8)
        ax.axvline(PW if title == "Right" else -PW, color="C3", ls=":", lw=0.8)
        ax.set_aspect("equal")
        ax.set_title(f"{title} reweld wing proxy edges")
    fig.suptitle(f"Reweld geo-proxy (d<2r*{TOL_AUDIT}); ow={len(ow)} ww={len(ww)} deg0={n0}/{len(W)}")
    fig.tight_layout()
    fig.savefig(FIG / "reweld_wing_adjacency_LR.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.0, 3.8), dpi=140)
    ax.hist(deg_w, bins=np.arange(0, max(int(deg_w.max()) + 2, 2)), color="steelblue", edgecolor="k", lw=0.3)
    ax.set_title(f"Reweld wing degree (mean={deg_w.mean():.2f}, deg0={n0})")
    ax.set_xlabel("degree")
    fig.tight_layout()
    fig.savefig(FIG / "reweld_wing_degree_hist.png")
    plt.close(fig)

    # isolated map
    fig, ax = plt.subplots(figsize=(6.2, 5.8), dpi=140)
    iso = deg_w == 0
    ax.scatter(W[~iso, 0], W[~iso, 1], s=6, c="C2", alpha=0.6, label="deg>=1")
    ax.scatter(W[iso, 0], W[iso, 1], s=8, c="C3", alpha=0.8, label="deg0")
    ax.axvline(XIN_OLD, color="gray", ls="--")
    ax.axvline(-XIN_OLD, color="gray", ls="--")
    ax.axvline(XIN_NEW, color="C0")
    ax.axvline(-XIN_NEW, color="C0")
    ax.set_aspect("equal")
    ax.legend(fontsize=8)
    ax.set_title("Reweld: zero-proxy-neighbor wing particles")
    fig.tight_layout()
    fig.savefig(FIG / "reweld_wing_isolates.png")
    plt.close(fig)

    print("OUT", out_inp)
    print("oo/ow/ww", len(oo), len(ow), len(ww))
    print("deg0", n0, "frac", iso_frac, "overlap", overlap)
    print("GATE", conclusions[-1])


if __name__ == "__main__":
    main()
