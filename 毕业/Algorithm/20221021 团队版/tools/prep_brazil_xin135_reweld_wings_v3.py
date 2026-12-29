# -*- coding: utf-8 -*-
"""Reweld v3: freeze old DEM core; seed-growth + constrained wing-only relaxation.

Outputs xin135_reweld_v3.inp + audit_reweld_v3/ + figures_reweld_v3/.
Does NOT overwrite orig / xin135 / reweld_v2. Geo-proxy ≠ solver bonds.
No FemDem, no material-parameter changes.
"""
from __future__ import annotations

import csv
import hashlib
import math
import sys
from collections import defaultdict, deque
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import cell_pairs  # noqa: E402

ORIG = ROOT / "scans" / "sigt_scan_from12" / "sigt_15MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa.inp"
PREV = ROOT / "scans" / "xin135_prep" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135.inp"
OUT = ROOT / "scans" / "xin135_prep"
NOTES = OUT / "audit_reweld_v3"
FIG = OUT / "figures_reweld_v3"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

RD, T = 0.0255, 0.026
XIN_OLD, XIN_NEW = 0.00975, 0.0135
SEED = 20261031
TOL = 1.02
N_OLD = 26746
SEP = 1.001  # hard min center sep / (2r)
TARGET = 1.006  # preferred placement shell / (2r)
BANDS_MM = [(0.0, 1.0), (1.0, 2.0), (2.0, 4.0)]
LIMIT_NOTE = (
    "If freeze-core densification cannot jointly meet no-overlap, bridge, "
    "and wing density without unnatural distortion, STOP and HOLD."
)


def parse_particles(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, L in enumerate(lines) if L.startswith("*ParticleElement"))
    rows, P = [], []
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        a = [x.strip() for x in lines[j].split(",")]
        if len(a) >= 4 and a[0]:
            rows.append(a)
            P.append([float(a[0]), float(a[1]), float(a[2])])
        j += 1
    return np.asarray(P, float), rows, lines, i, j


def fmt(x):
    return f"{x:.10g}"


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


class CloudIndex:
    def __init__(self, cell):
        self.cell = cell
        self.buckets = defaultdict(list)
        self.pts = []

    def add(self, p):
        i = len(self.pts)
        self.pts.append(np.asarray(p, float))
        key = tuple(int(np.floor(c / self.cell)) for c in p)
        self.buckets[key].append(i)
        return i

    def rebuild(self, pts):
        self.buckets = defaultdict(list)
        self.pts = []
        for p in pts:
            self.add(p)

    def min_dist(self, p, exclude=None):
        if not self.pts:
            return np.inf
        ix, iy, iz = (int(np.floor(c / self.cell)) for c in p)
        best = np.inf
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in self.buckets.get((ix + dx, iy + dy, iz + dz), []):
                        if exclude is not None and j == exclude:
                            continue
                        d = float(np.linalg.norm(p - self.pts[j]))
                        if d < best:
                            best = d
        return best

    def nearest(self, p, exclude=None):
        if not self.pts:
            return None, np.inf
        ix, iy, iz = (int(np.floor(c / self.cell)) for c in p)
        best_j, best = None, np.inf
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in self.buckets.get((ix + dx, iy + dy, iz + dz), []):
                        if exclude is not None and j == exclude:
                            continue
                        d = float(np.linalg.norm(p - self.pts[j]))
                        if d < best:
                            best, best_j = d, j
        return best_j, best


def in_wing(p, x_inner, x_outer, rad_lim, zlo, zhi):
    ax = abs(p[0])
    return (
        ax > x_inner + 1e-12
        and ax <= x_outer + 1e-12
        and p[0] * p[0] + p[1] * p[1] <= rad_lim * rad_lim + 1e-12
        and zlo - 1e-12 <= p[2] <= zhi + 1e-12
    )


def project_wing(p, x_inner, x_outer, rad_lim, zlo, zhi):
    """Project a single point into the wing annulus (keep side sign)."""
    q = np.asarray(p, float).copy()
    s = 1.0 if q[0] >= 0 else -1.0
    ax = abs(q[0])
    ax = min(max(ax, x_inner + 1e-9), x_outer)
    q[0] = s * ax
    rho = math.hypot(q[0], q[1])
    if rho > rad_lim:
        q[0] *= rad_lim / rho
        q[1] *= rad_lim / rho
        # re-enforce |x| band after radial shrink
        ax = abs(q[0])
        if ax < x_inner + 1e-9:
            # push back to inner edge along x if collapsed into strip
            q[0] = s * (x_inner + 1e-9)
            rho2 = math.hypot(q[0], q[1])
            if rho2 > rad_lim:
                q[1] *= (math.sqrt(max(rad_lim * rad_lim - q[0] * q[0], 0.0)) / max(abs(q[1]), 1e-30)) * np.sign(q[1] or 1.0)
        elif ax > x_outer:
            q[0] = s * x_outer
    q[2] = min(max(q[2], zlo), zhi)
    return q


def pairs_proxy(P, r, tol=TOL):
    I, J = cell_pairs(P, 2.2 * r)
    if len(I) == 0:
        return set(), np.zeros(0), np.zeros(0, int), np.zeros(0, int)
    d = np.linalg.norm(P[I] - P[J], axis=1)
    m = d < 2.0 * r * tol
    keys = {(int(a), int(b)) for a, b in zip(I[m], J[m])}
    return keys, d[m], I[m].astype(int), J[m].astype(int)


def fib_dirs(n, rng):
    """Quasi-uniform directions on sphere + slight jitter."""
    ga = math.pi * (3.0 - math.sqrt(5.0))
    out = []
    for i in range(n):
        z = 1.0 - 2.0 * (i + 0.5) / n
        rad = math.sqrt(max(1.0 - z * z, 0.0))
        th = ga * i
        v = np.array([math.cos(th) * rad, math.sin(th) * rad, z], float)
        v += rng.normal(0, 0.04, 3)
        nrm = np.linalg.norm(v)
        if nrm > 1e-12:
            out.append(v / nrm)
    return out


def band_stats(P, r, x_inner, side_sign, outward: bool):
    """Band by distance to old–wing interface at |x|=x_inner (mm)."""
    rows = []
    ax = np.abs(P[:, 0])
    if outward:
        d_mm = (ax - x_inner) * 1e3
        mask_side = (np.sign(P[:, 0]) == side_sign) | ((P[:, 0] == 0) & (side_sign > 0))
        # for wing: require ax > x_inner
        base = (ax > x_inner - 1e-12) & (np.sign(P[:, 0]) == side_sign if side_sign != 0 else True)
        if side_sign != 0:
            base = (ax > x_inner - 1e-12) & (P[:, 0] * side_sign > 0)
        else:
            base = ax > x_inner - 1e-12
    else:
        d_mm = (x_inner - ax) * 1e3
        base = (ax <= x_inner + 1e-12) & (P[:, 0] * side_sign > 0 if side_sign != 0 else True)
        if side_sign != 0:
            base = (ax <= x_inner + 1e-12) & (P[:, 0] * side_sign > 0)
        else:
            base = ax <= x_inner + 1e-12

    keys, d_near, Ia, Ja = pairs_proxy(P, r)
    deg = np.zeros(len(P), int)
    for a, b in keys:
        deg[a] += 1
        deg[b] += 1

    # nearest-neighbor distance for every particle (cell list)
    Iall, Jall = cell_pairs(P, 6.0 * r)
    nn = np.full(len(P), np.inf)
    if len(Iall):
        dd = np.linalg.norm(P[Iall] - P[Jall], axis=1)
        for a, b, dist in zip(Iall, Jall, dd):
            if dist < nn[a]:
                nn[a] = dist
            if dist < nn[b]:
                nn[b] = dist

    for lo, hi in BANDS_MM:
        m = base & (d_mm >= lo) & (d_mm < hi)
        idx = np.where(m)[0]
        n = len(idx)
        if n == 0:
            rows.append(
                dict(
                    region="wing" if outward else "old_core",
                    side="R" if side_sign > 0 else ("L" if side_sign < 0 else "both"),
                    band_mm=f"{lo}-{hi}",
                    n=0,
                    deg_mean="",
                    deg_med="",
                    deg0_frac="",
                    nn_mean_over_2r="",
                    nn_med_over_2r="",
                    local_phi_est="",
                    proxy_pairs_in_band="",
                )
            )
            continue
        # local density estimate: N * Vs / (sum Voronoi~ ball4r volume capped) — use mean neighbors in 4r
        I4, J4 = cell_pairs(P[idx], 4.2 * r) if n > 1 else (np.zeros(0, int), np.zeros(0, int))
        # remap: better compute on full P with band mask for pairs both in band
        pair_in = 0
        for a, b in keys:
            if m[a] and m[b]:
                pair_in += 1
        # volume of band slab approx: MonteCarlo later; here use sphere packing proxy N*Vs/(n * (4/3 pi (2r)^3)) wrong
        # local phi via coordination: mean # of centers within 4r / packing of FCC
        cnt4 = np.zeros(n)
        # rebuild subset nn within 4r using full cloud distances to all
        cloud = CloudIndex(cell=2.0 * r)
        for p in P:
            cloud.add(p)
        for k, gi in enumerate(idx):
            # count neighbors within 4r
            p = P[gi]
            ix, iy, iz = (int(np.floor(c / cloud.cell)) for c in p)
            c = 0
            for dx in range(-2, 3):
                for dy in range(-2, 3):
                    for dz in range(-2, 3):
                        for j in cloud.buckets.get((ix + dx, iy + dy, iz + dz), []):
                            if j == gi:
                                continue
                            if np.linalg.norm(p - cloud.pts[j]) < 4.0 * r:
                                c += 1
            cnt4[k] = c
        # crude phi: (1+mean_cnt4) * Vs / V_ball4
        Vs = 4 / 3 * math.pi * r**3
        Vb = 4 / 3 * math.pi * (4 * r) ** 3
        phi_est = float((1.0 + cnt4.mean()) * Vs / Vb) if n else 0.0
        nn_b = nn[idx]
        nn_b = nn_b[np.isfinite(nn_b)]
        rows.append(
            dict(
                region="wing" if outward else "old_core",
                side="R" if side_sign > 0 else ("L" if side_sign < 0 else "both"),
                band_mm=f"{lo}-{hi}",
                n=n,
                deg_mean=float(deg[idx].mean()),
                deg_med=float(np.median(deg[idx])),
                deg0_frac=float((deg[idx] == 0).mean()),
                nn_mean_over_2r=float(nn_b.mean() / (2 * r)) if len(nn_b) else "",
                nn_med_over_2r=float(np.median(nn_b) / (2 * r)) if len(nn_b) else "",
                local_phi_est=phi_est,
                proxy_pairs_in_band=pair_in,
            )
        )
    return rows


def mirror_match_rate(W, r, tol_mm=0.15):
    """Fraction of L particles with a R mirror within tol (mm)."""
    L = W[W[:, 0] < 0]
    R = W[W[:, 0] > 0]
    if len(L) == 0 or len(R) == 0:
        return 0.0, 0.0, 0.0
    cloud = CloudIndex(cell=2.0 * r)
    for p in R:
        cloud.add(p)
    hits = 0
    dists = []
    tol = tol_mm * 1e-3
    for p in L:
        target = np.array([-p[0], p[1], p[2]], float)
        _, d = cloud.nearest(target)
        dists.append(d)
        if d <= tol:
            hits += 1
    dists = np.asarray(dists, float)
    return hits / len(L), float(np.median(dists) * 1e3), float(np.mean(dists) * 1e3)


def relax_wing_frozen(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=80, omega=0.85):
    """Overlap-only relaxation: move wing particles; old fixed as hard obstacles.

    Returns (W_out, max_rel_overlap).
    """
    if len(W) == 0:
        return np.zeros((0, 3), float), 0.0
    W = np.asarray(W, float).copy()
    n_old = len(P_old)
    rcut = 2.2 * r
    maxov = 0.0
    for it in range(iters):
        P = np.vstack([P_old, W])
        I, J = cell_pairs(P, rcut)
        if len(I) == 0:
            maxov = 0.0
            break
        dvec = P[I] - P[J]
        L = np.linalg.norm(dvec, axis=1)
        ov = 2.0 * r * SEP - L  # push to SEP clearance
        m = (ov > 1e-9) & (L > 1e-12)
        if not m.any():
            maxov = 0.0
            break
        maxov = float(ov[m].max() / (2 * r))
        acc = np.zeros_like(W)
        for a, b, o, Lv, dv in zip(I[m], J[m], ov[m], L[m], dvec[m]):
            corr = dv * (omega * o / (2.0 * Lv))
            a_w, b_w = a >= n_old, b >= n_old
            if a_w and b_w:
                acc[a - n_old] += corr
                acc[b - n_old] -= corr
            elif a_w and not b_w:
                acc[a - n_old] += 2.0 * corr
            elif b_w and not a_w:
                acc[b - n_old] -= 2.0 * corr
        W += acc
        for i in range(len(W)):
            W[i] = project_wing(W[i], x_inner, x_outer, rad_lim, zlo, zhi)
        if it % 20 == 0:
            print(f"    relax it={it} maxov/2r={maxov:.4e} N={len(W)}", flush=True)
    return W, maxov


def pull_isolates(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, rounds=3):
    """Gently pull geo-isolated wing particles toward nearest neighbor into proxy shell."""
    if len(W) == 0:
        return W
    W = np.asarray(W, float).copy()
    n_old = len(P_old)
    d_lo = 2.0 * r * SEP
    d_hi = 2.0 * r * TOL
    d_tgt = 2.0 * r * TARGET
    for _ in range(rounds):
        P = np.vstack([P_old, W])
        keys, _, _, _ = pairs_proxy(P, r)
        deg = np.zeros(len(P), int)
        for a, b in keys:
            deg[a] += 1
            deg[b] += 1
        cloud = CloudIndex(cell=2.0 * r)
        cloud.rebuild(P)
        moved = 0
        for wi in range(len(W)):
            gi = n_old + wi
            if deg[gi] > 0:
                continue
            j, d = cloud.nearest(W[wi], exclude=gi)
            if j is None or not np.isfinite(d) or d < 1e-12:
                continue
            # move toward neighbor to target distance
            direction = (P[j] - W[wi]) / d
            # place at d_tgt from neighbor
            cand = P[j] - direction * d_tgt
            cand = project_wing(cand, x_inner, x_outer, rad_lim, zlo, zhi)
            # check clearance vs all except self
            ok = True
            ix, iy, iz = (int(np.floor(c / cloud.cell)) for c in cand)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        for k in cloud.buckets.get((ix + dx, iy + dy, iz + dz), []):
                            if k == gi:
                                continue
                            if np.linalg.norm(cand - cloud.pts[k]) < d_lo:
                                ok = False
                                break
                        if not ok:
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if ok and in_wing(cand, x_inner, x_outer, rad_lim, zlo, zhi):
                W[wi] = cand
                moved += 1
        print(f"    pull_isolates moved={moved}", flush=True)
        if moved == 0:
            break
        W, _ = relax_wing_frozen(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=25, omega=0.8)
    return W


def seed_grow(P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, n_cap):
    """BFS contact-shell growth from old boundary into wings."""
    thr = 2.0 * r * SEP
    d_place = 2.0 * r * TARGET
    cloud = CloudIndex(cell=thr)
    for p in P_old:
        cloud.add(p)

    W = []
    # seeds: old particles near interface
    edge_idx = np.where(np.abs(P_old[:, 0]) > (x_inner - 3.0 * r))[0]
    q = deque()
    for i in edge_idx:
        q.append(("old", int(i)))

    dirs = fib_dirs(48, rng)
    # bias: also add strong +x / -x outward dirs
    dirs = list(dirs) + [
        np.array([1.0, 0, 0]),
        np.array([-1.0, 0, 0]),
        np.array([0.7, 0.5, 0]),
        np.array([0.7, -0.5, 0]),
        np.array([-0.7, 0.5, 0]),
        np.array([-0.7, -0.5, 0]),
        np.array([0.7, 0, 0.5]),
        np.array([0.7, 0, -0.5]),
        np.array([-0.7, 0, 0.5]),
        np.array([-0.7, 0, -0.5]),
    ]
    dirs = [v / np.linalg.norm(v) for v in dirs]

    accepted = 0
    attempts_local = 0
    seen_wing = set()
    max_queue_ops = 80_000

    def try_add(p, parent_side_hint=None):
        nonlocal accepted
        if not in_wing(p, x_inner, x_outer, rad_lim, zlo, zhi):
            return False
        if cloud.min_dist(p) < thr:
            return False
        cloud.add(p)
        W.append(p.copy())
        wi = len(W) - 1
        q.append(("wing", wi))
        accepted += 1
        return True

    ops = 0
    while q and len(W) < n_cap and ops < max_queue_ops:
        ops += 1
        kind, idx = q.popleft()
        center = P_old[idx] if kind == "old" else W[idx]
        # shuffle direction order for diversity
        order = rng.permutation(len(dirs))
        placed_from = 0
        for di in order:
            attempts_local += 1
            v = dirs[di].copy()
            # slight noise
            v = v + rng.normal(0, 0.03, 3)
            v /= np.linalg.norm(v)
            # prefer outward in |x| for old seeds
            if kind == "old":
                s = 1.0 if center[0] >= 0 else -1.0
                if v[0] * s < 0.15:
                    continue
            for scale in (d_place, 2.0 * r * 1.012, 2.0 * r * 1.02):
                cand = center + scale * v
                cand = project_wing(cand, x_inner, x_outer, rad_lim, zlo, zhi)
                if try_add(cand):
                    placed_from += 1
                    break
            if placed_from >= 4:  # limit children per parent
                break
        if ops % 5000 == 0:
            print(f"  grow ops={ops} N_wing={len(W)} queue={len(q)}", flush=True)

    print(f"seed_grow done N_wing={len(W)} ops={ops} attempts~{attempts_local}", flush=True)
    return np.asarray(W, float) if W else np.zeros((0, 3)), accepted


def fill_near_existing(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, n_cap, max_att=120000):
    """Contact-biased fill: sample near existing particles rather than uniform RSA."""
    thr = 2.0 * r * SEP
    d_place = 2.0 * r * TARGET
    cloud = CloudIndex(cell=thr)
    for p in P_old:
        cloud.add(p)
    W = list(np.asarray(W, float)) if len(W) else []
    for p in W:
        cloud.add(p)
    dirs = fib_dirs(32, rng)
    att = 0
    fails = 0
    while len(W) < n_cap and att < max_att:
        att += 1
        # pick host: 70% wing, 30% old-edge
        if W and rng.random() < 0.72:
            host = W[int(rng.integers(0, len(W)))]
        else:
            edge = P_old[np.abs(P_old[:, 0]) > (x_inner - 2.5 * r)]
            host = edge[int(rng.integers(0, len(edge)))]
        v = dirs[int(rng.integers(0, len(dirs)))].copy()
        v += rng.normal(0, 0.05, 3)
        v /= np.linalg.norm(v)
        scale = d_place * (1.0 + 0.02 * rng.normal())
        cand = project_wing(host + scale * v, x_inner, x_outer, rad_lim, zlo, zhi)
        if not in_wing(cand, x_inner, x_outer, rad_lim, zlo, zhi):
            fails += 1
            continue
        if cloud.min_dist(cand) < thr:
            fails += 1
            continue
        cloud.add(cand)
        W.append(cand)
        fails = 0
        if att % 20000 == 0:
            print(f"  fill att={att} N_wing={len(W)} fails_streak={fails}", flush=True)
        if fails > 25000 and len(W) > 0.55 * n_cap:
            break
    print(f"fill done N_wing={len(W)} att={att}", flush=True)
    return np.asarray(W, float)


def main():
    P_old, old_rows, _, _, _ = parse_particles(ORIG)
    assert len(P_old) == N_OLD
    r = float(np.median([float(row[3]) for row in old_rows]))
    x_inner, x_outer = XIN_OLD - r, XIN_NEW - r
    rad_lim = RD - r
    zlo, zhi = r, T - r
    print(f"r={r*1e3:.4f}mm domain x=({x_inner*1e3:.3f},{x_outer*1e3:.3f}] mm", flush=True)

    # --- reference stats on frozen old core near boundary ---
    ref_rows = []
    for s in (-1.0, 1.0):
        ref_rows.extend(band_stats(P_old, r, x_inner, s, outward=False))
    write_csv(NOTES / "reweld_v3_ref_old_boundary_bands.csv", ref_rows)
    print("wrote ref old-boundary band stats", flush=True)

    # capacity estimate
    rng = np.random.default_rng(SEED)
    nmc = 1_200_000
    x = rng.uniform(-x_outer, x_outer, nmc)
    y = rng.uniform(-rad_lim, rad_lim, nmc)
    ok = (np.abs(x) > x_inner) & (np.abs(x) <= x_outer) & (x * x + y * y <= rad_lim * rad_lim)
    Vw = float(ok.mean()) * (2 * x_outer) * (2 * rad_lim) * (zhi - zlo)
    vs = 4 / 3 * math.pi * r**3
    # target phi ~0.50–0.55 (RCP-ish lower); stop early if growth saturates
    n_cap = int(0.52 * Vw / vs)
    print(f"Vw={Vw:.3e} n_cap~{n_cap}", flush=True)

    # --- generate wings ---
    W, _ = seed_grow(P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, n_cap)
    W = fill_near_existing(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, n_cap)

    print("relax pass 1...", flush=True)
    W, ov1 = relax_wing_frozen(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=100, omega=0.85)
    print(f"  after relax1 maxov/2r={ov1:.4e}", flush=True)

    W = pull_isolates(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, rounds=4)

    # optional second fill after pull opened space near network
    W = fill_near_existing(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, n_cap, max_att=80000)
    print("relax pass 2...", flush=True)
    W, ov2 = relax_wing_frozen(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=120, omega=0.9)
    print(f"  after relax2 maxov/2r={ov2:.4e}", flush=True)
    W = pull_isolates(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, rng, rounds=2)
    W, ov3 = relax_wing_frozen(W, P_old, r, x_inner, x_outer, rad_lim, zlo, zhi, iters=60, omega=0.85)

    W = np.asarray(W, float)
    nL = int((W[:, 0] < 0).sum()) if len(W) else 0
    nR = int((W[:, 0] > 0).sum()) if len(W) else 0
    P_new = np.vstack([P_old, W]) if len(W) else P_old.copy()

    # --- freeze checks ---
    old_coord_err = float(np.max(np.abs(P_new[:N_OLD] - P_old)))
    keys_old_ref, _, _, _ = pairs_proxy(P_old, r)
    keys_all, d_proxy, Ia, Ja = pairs_proxy(P_new, r)
    oo = {k for k in keys_all if k[0] < N_OLD and k[1] < N_OLD}
    ow = {k for k in keys_all if (k[0] < N_OLD) != (k[1] < N_OLD)}
    ww = {k for k in keys_all if k[0] >= N_OLD and k[1] >= N_OLD}
    oo_diff = len(oo.symmetric_difference(keys_old_ref))
    assert len(keys_old_ref) == 72227
    old_ok = (old_coord_err == 0.0) and (oo == keys_old_ref) and (len(oo) == 72227)

    deg = np.zeros(len(P_new), int)
    for a, b in keys_all:
        deg[a] += 1
        deg[b] += 1
    deg_w = deg[N_OLD:] if len(W) else np.zeros(0, int)
    n0 = int((deg_w == 0).sum()) if len(deg_w) else 0
    n1 = int((deg_w == 1).sum()) if len(deg_w) else 0
    n_weak = int((deg_w < 3).sum()) if len(deg_w) else 0
    iso_frac = n0 / max(len(W), 1)

    # gaps / overlaps involving any wing particle
    I, J = cell_pairs(P_new, 2.2 * r)
    d = np.linalg.norm(P_new[I] - P_new[J], axis=1) if len(I) else np.zeros(0)
    wm = (I >= N_OLD) | (J >= N_OLD) if len(I) else np.zeros(0, bool)
    gap = (d - 2 * r)[wm] if len(d) else np.zeros(0)
    near = d[wm] < 2.2 * r if len(d) else np.zeros(0, bool)
    gap_near = gap[near] if len(gap) else np.zeros(0)
    overlap = int((gap_near < -1e-9).sum()) if len(gap_near) else 0
    min_d = float(d[wm].min()) if wm.any() else float("nan")
    min_gap = float(gap_near.min()) if len(gap_near) else float("nan")

    # NN distance distribution for wing particles
    I6, J6 = cell_pairs(P_new, 8.0 * r)
    nn = np.full(len(P_new), np.inf)
    if len(I6):
        dd = np.linalg.norm(P_new[I6] - P_new[J6], axis=1)
        for a, b, dist in zip(I6, J6, dd):
            if dist < nn[a]:
                nn[a] = dist
            if dist < nn[b]:
                nn[b] = dist
    nn_w = nn[N_OLD:]
    nn_w = nn_w[np.isfinite(nn_w)]

    # wing band stats
    wing_band_rows = []
    for s in (-1.0, 1.0):
        wing_band_rows.extend(band_stats(P_new, r, x_inner, s, outward=True))
    write_csv(NOTES / "reweld_v3_wing_boundary_bands.csv", wing_band_rows)

    mrate, mmed, mmean = mirror_match_rate(W, r, tol_mm=0.15)

    # LR asymmetry
    asym = abs(nL - nR) / max(nL + nR, 1)

    bridge_ok = len(ow) >= 200
    no_mass_iso = iso_frac < 0.15
    density_ok = (len(W) >= 0.35 * n_cap) and (float(deg_w.mean()) if len(deg_w) else 0) >= 2.0
    overlap_ok = overlap == 0 and (not math.isnan(min_d)) and (min_d >= 2.0 * r * SEP * 0.999)

    if old_ok and no_mass_iso and bridge_ok and overlap_ok and density_ok:
        gate = (
            "CONDITIONAL PASS for input-review only (NOT run): old frozen; "
            f"ow={len(ow)}, ww={len(ww)}, deg0_frac={iso_frac:.3f}; geo-proxy only."
        )
        code = "conditional_pass_input_review"
    else:
        # stop reason
        reasons = []
        if not old_ok:
            reasons.append("old_core_changed")
        if not no_mass_iso:
            reasons.append(f"mass_isolates(deg0={iso_frac:.3f})")
        if not bridge_ok:
            reasons.append(f"weak_bridge(ow={len(ow)})")
        if not overlap_ok:
            reasons.append(f"overlap_or_sep(overlap={overlap},min_d/2r={min_d/(2*r) if min_d==min_d else 'nan'})")
        if not density_ok:
            reasons.append(f"sparse_wing(N={len(W)}/{n_cap},mean_deg={float(deg_w.mean()) if len(deg_w) else 0:.2f})")
        gate = "HOLD: " + "; ".join(reasons) + f". {LIMIT_NOTE}"
        code = "hold"

    # write candidate inp (always write for review; gate may be HOLD)
    prev = PREV.read_text(encoding="utf-8").splitlines()
    i_pe = next(k for k, L in enumerate(prev) if L.startswith("*ParticleElement"))
    j_pe = i_pe + 1
    while j_pe < len(prev) and not prev[j_pe].startswith("*"):
        j_pe += 1
    start = next(k for k, L in enumerate(prev) if L.startswith("*NODE"))
    out_inp = OUT / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v3.inp"
    with out_inp.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// CANDIDATE xin=13.5mm REWELD_v3 seed-growth+wing-relax — audit before any run\n")
        f.write(f"// Frozen old N={N_OLD}; wing N={len(W)} (L={nL},R={nR}); keywords from xin135 mesh\n")
        f.write("// Geo-proxy adjacency ≠ solver bonds; GATE=" + code + "\n")
        for L in prev[start:i_pe]:
            f.write(L + "\n")
        f.write("*ParticleElement\n")
        for row in old_rows:
            f.write(
                f"{fmt(float(row[0]))},{fmt(float(row[1]))},{fmt(float(row[2]))},{fmt(float(row[3]))},"
                + ",".join(row[4:])
                + "\n"
            )
        if len(W):
            o = np.argsort(W[:, 0] * 1e6 + W[:, 1] * 1e3 + W[:, 2], kind="stable")
            for p in W[o]:
                f.write(f"{fmt(p[0])},{fmt(p[1])},{fmt(p[2])},{fmt(r)},0,0,0,0,0,-9,\n")
        f.write("\n")
        for L in prev[j_pe:]:
            f.write(L + "\n")

    # hash of old coords for audit trail
    h = hashlib.sha1(P_old.tobytes()).hexdigest()[:12]
    h2 = hashlib.sha1(P_new[:N_OLD].tobytes()).hexdigest()[:12]

    write_csv(
        NOTES / "reweld_v3_counts.csv",
        [
            dict(
                n_wing=len(W),
                nL=nL,
                nR=nR,
                asym_LR=asym,
                old_old=len(oo),
                old_wing=len(ow),
                wing_wing=len(ww),
                deg0=n0,
                deg1=n1,
                deg_lt3=n_weak,
                deg_mean=float(deg_w.mean()) if len(deg_w) else 0,
                deg_median=float(np.median(deg_w)) if len(deg_w) else 0,
                deg_max=int(deg_w.max()) if len(deg_w) else 0,
                overlap=overlap,
                min_d_over_2r=min_d / (2 * r) if min_d == min_d else None,
                min_surface_gap=min_gap if min_gap == min_gap else None,
                nn_mean_over_2r=float(nn_w.mean() / (2 * r)) if len(nn_w) else None,
                nn_med_over_2r=float(np.median(nn_w) / (2 * r)) if len(nn_w) else None,
                nn_p10_over_2r=float(np.percentile(nn_w, 10) / (2 * r)) if len(nn_w) else None,
                nn_p90_over_2r=float(np.percentile(nn_w, 90) / (2 * r)) if len(nn_w) else None,
                mirror_match_rate_0p15mm=mrate,
                mirror_med_dist_mm=mmed,
                mirror_mean_dist_mm=mmean,
                old_coord_err=old_coord_err,
                oo_symdiff=oo_diff,
                old_hash=h,
                new_old_hash=h2,
                max_rel_overlap_final=ov3,
                n_cap=n_cap,
            )
        ],
    )

    # NN histogram csv
    if len(nn_w):
        hist, edges = np.histogram(nn_w / (2 * r), bins=40, range=(0.9, 3.5))
        write_csv(
            NOTES / "reweld_v3_nn_hist.csv",
            [dict(bin_lo=float(edges[i]), bin_hi=float(edges[i + 1]), count=int(hist[i])) for i in range(len(hist))],
        )

    write_csv(
        NOTES / "reweld_v3_short_conclusions.csv",
        [
            dict(item="proxy_def", answer=f"d<2r*{TOL}; NOT bonds/contacts", code="geo_proxy"),
            dict(
                item="old_core",
                answer=f"coord_err={old_coord_err}; oo={len(oo)}; oo_symdiff={oo_diff}; hash {h}->{h2}",
                code="ok" if old_ok else "fail",
            ),
            dict(item="pair_split", answer=f"oo={len(oo)} ow={len(ow)} ww={len(ww)}", code=""),
            dict(
                item="wing_degree",
                answer=f"N={len(W)} L/R={nL}/{nR}; mean={float(deg_w.mean()) if len(deg_w) else 0:.2f} "
                f"med={float(np.median(deg_w)) if len(deg_w) else 0:.1f}; deg0={n0} ({100*iso_frac:.1f}%)",
                code="",
            ),
            dict(
                item="nn_dist",
                answer=f"wing nn/2r mean={float(nn_w.mean()/(2*r)) if len(nn_w) else float('nan'):.3f} "
                f"med={float(np.median(nn_w)/(2*r)) if len(nn_w) else float('nan'):.3f}",
                code="",
            ),
            dict(
                item="mirror",
                answer=f"match@0.15mm={mrate:.3f}; med_dist={mmed:.3f}mm; asym_LR={asym:.3f}",
                code="",
            ),
            dict(item="overlap", answer=f"overlap={overlap}; min_d/2r={min_d/(2*r) if min_d==min_d else float('nan'):.6f}; min_gap={min_gap}", code=""),
            dict(item="pass_gate", answer=gate, code=code),
            dict(
                item="limitation",
                answer="Approve only means next input review; solver bond/contact still unproven. " + LIMIT_NOTE,
                code="limit",
            ),
        ],
        ["item", "answer", "code"],
    )

    # figures
    if len(W):
        fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6), dpi=140)
        for ax, mask, title in ((axes[0], W[:, 0] < 0, "Left"), (axes[1], W[:, 0] > 0, "Right")):
            ax.scatter(W[mask, 0], W[mask, 1], s=5, c="C1", alpha=0.75)
            for a, b in list(ww)[:6000]:
                ia, ib = a - N_OLD, b - N_OLD
                if 0 <= ia < len(W) and 0 <= ib < len(W) and mask[ia] and mask[ib]:
                    ax.plot([W[ia, 0], W[ib, 0]], [W[ia, 1], W[ib, 1]], color="0.35", lw=0.25, alpha=0.45)
            for a, b in ow:
                wi = a - N_OLD if a >= N_OLD else b - N_OLD
                oi = b if a >= N_OLD else a
                if 0 <= wi < len(W) and mask[wi]:
                    ax.plot([W[wi, 0], P_old[oi, 0]], [W[wi, 1], P_old[oi, 1]], color="C0", lw=0.3, alpha=0.35)
            ax.axvline(XIN_OLD if title == "Right" else -XIN_OLD, color="gray", ls="--", lw=0.7)
            ax.axvline(XIN_NEW if title == "Right" else -XIN_NEW, color="C0", ls="-")
            ax.set_aspect("equal")
            ax.set_title(title)
        fig.suptitle(f"reweld_v3 proxy ow={len(ow)} ww={len(ww)} deg0={n0}/{len(W)}")
        fig.tight_layout()
        fig.savefig(FIG / "reweld_v3_adjacency_LR.png")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(6.0, 3.8), dpi=140)
        ax.hist(deg_w, bins=np.arange(0, max(int(deg_w.max()) + 2, 2)), color="steelblue", edgecolor="k", lw=0.3)
        ax.set_title(f"reweld_v3 degree (deg0={n0}, mean={deg_w.mean():.2f})")
        fig.tight_layout()
        fig.savefig(FIG / "reweld_v3_degree_hist.png")
        plt.close(fig)

        fig, ax = plt.subplots(figsize=(6.2, 5.8), dpi=140)
        iso = deg_w == 0
        ax.scatter(W[~iso, 0], W[~iso, 1], s=6, c="C2", alpha=0.55, label="deg>=1")
        ax.scatter(W[iso, 0], W[iso, 1], s=8, c="C3", alpha=0.85, label="deg0")
        ax.axvline(XIN_OLD, color="gray", ls="--")
        ax.axvline(-XIN_OLD, color="gray", ls="--")
        ax.axvline(XIN_NEW, color="C0")
        ax.axvline(-XIN_NEW, color="C0")
        ax.set_aspect("equal")
        ax.legend()
        ax.set_title("reweld_v3 zero-neighbor wing particles (geo-proxy)")
        fig.tight_layout()
        fig.savefig(FIG / "reweld_v3_isolates.png")
        plt.close(fig)

        if len(nn_w):
            fig, ax = plt.subplots(figsize=(6.0, 3.8), dpi=140)
            ax.hist(nn_w / (2 * r), bins=40, range=(0.9, 3.5), color="darkorange", edgecolor="k", lw=0.3)
            ax.axvline(TOL, color="C0", ls="--", label=f"proxy TOL={TOL}")
            ax.axvline(SEP, color="C3", ls=":", label=f"SEP={SEP}")
            ax.set_xlabel("nearest-neighbor distance / (2r)")
            ax.set_title("reweld_v3 wing NN distance (not only proxy threshold)")
            ax.legend()
            fig.tight_layout()
            fig.savefig(FIG / "reweld_v3_nn_hist.png")
            plt.close(fig)

    print("OUT", out_inp)
    print("oo/ow/ww", len(oo), len(ow), len(ww))
    print("deg0", n0, f"{100*iso_frac:.1f}%", "overlap", overlap, "min_d/2r", min_d / (2 * r) if min_d == min_d else None)
    print("GATE", code, gate)


if __name__ == "__main__":
    main()
