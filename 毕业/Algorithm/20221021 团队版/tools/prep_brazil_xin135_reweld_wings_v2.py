# -*- coding: utf-8 -*-
"""Reweld v2: freeze old core; RSA densify wings + stitch bridges; audit geo-proxy.

Writes xin135_reweld_v2.inp (does not overwrite orig / first xin135).
"""
from __future__ import annotations

import csv
import math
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
NOTES = OUT / "audit_reweld_v2"
FIG = OUT / "figures_reweld_v2"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

RD, T = 0.0255, 0.026
XIN_OLD, XIN_NEW = 0.00975, 0.0135
SEED = 20261030
TOL = 1.02
N_OLD = 26746
SEP = 1.001  # min center sep factor vs 2r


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

    def min_dist(self, p):
        if not self.pts:
            return np.inf
        ix, iy, iz = (int(np.floor(c / self.cell)) for c in p)
        best = np.inf
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in self.buckets.get((ix + dx, iy + dy, iz + dz), []):
                        d = float(np.linalg.norm(p - self.pts[j]))
                        if d < best:
                            best = d
        return best

    def as_array(self):
        return np.asarray(self.pts, float) if self.pts else np.zeros((0, 3))


def in_wing(p, x_inner, x_outer, rad_lim, zlo, zhi):
    ax = abs(p[0])
    return (
        ax > x_inner + 1e-12
        and ax <= x_outer + 1e-12
        and p[0] * p[0] + p[1] * p[1] <= rad_lim * rad_lim + 1e-12
        and zlo - 1e-12 <= p[2] <= zhi + 1e-12
    )


def pairs_proxy(P, r, tol=TOL):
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


def main():
    P_old, old_rows, _, _, _ = parse_particles(ORIG)
    assert len(P_old) == N_OLD
    r = float(np.median([float(row[3]) for row in old_rows]))
    x_inner, x_outer = XIN_OLD - r, XIN_NEW - r
    rad_lim = RD - r
    zlo, zhi = r, T - r
    thr = 2.0 * r * SEP
    print(f"r={r*1e3:.4f}mm thr={thr*1e3:.4f}mm domain x=({x_inner*1e3:.3f},{x_outer*1e3:.3f}]")

    rng = np.random.default_rng(SEED)
    cloud = CloudIndex(cell=thr)
    for p in P_old:
        cloud.add(p)

    W = []

    def try_add(p):
        if not in_wing(p, x_inner, x_outer, rad_lim, zlo, zhi):
            return False
        if cloud.min_dist(p) < thr:
            return False
        cloud.add(p)
        W.append(p.copy())
        return True

    # 1) Stitch: outward from old edge particles
    edge = P_old[np.abs(P_old[:, 0]) > (x_inner - 2.2 * r)]
    n_stitch = 0
    for p in edge:
        s = 1.0 if p[0] >= 0 else -1.0
        for fac in (2.02, 2.08, 2.15, 2.25):
            for _ in range(3):
                q = p.copy()
                q[0] = p[0] + s * fac * r
                q[1] += rng.normal(0, 0.2 * r)
                q[2] += rng.normal(0, 0.2 * r)
                if try_add(q):
                    n_stitch += 1
                    break
    print(f"stitch accepted {n_stitch}", flush=True)

    # 2) RSA fill both wings
    # estimate capacity ~ PHI*V / vs with PHI~0.55 of wing volume
    # Monte Carlo volume
    nmc = 1_500_000
    x = rng.uniform(-x_outer, x_outer, nmc)
    y = rng.uniform(-rad_lim, rad_lim, nmc)
    ok = (np.abs(x) > x_inner) & (np.abs(x) <= x_outer) & (x * x + y * y <= rad_lim * rad_lim)
    Vw = float(ok.mean()) * (2 * x_outer) * (2 * rad_lim) * (zhi - zlo)
    vs = 4 / 3 * math.pi * r**3
    n_cap = int(0.55 * Vw / vs)
    print(f"Vw={Vw:.3e} n_cap~{n_cap}", flush=True)

    attempts = 0
    max_attempts = max(80_000, 40 * n_cap)
    fails = 0
    while len(W) < n_cap and attempts < max_attempts:
        attempts += 1
        side = rng.choice([-1.0, 1.0])
        ax = rng.uniform(x_inner + 1e-6, x_outer)
        p = np.array(
            [side * ax, rng.uniform(-rad_lim, rad_lim), rng.uniform(zlo, zhi)], float
        )
        if p[0] * p[0] + p[1] * p[1] > rad_lim * rad_lim:
            continue
        if try_add(p):
            fails = 0
        else:
            fails += 1
            if fails > 20000 and len(W) > 0.7 * n_cap:
                break
        if attempts % 20000 == 0:
            print(f"  RSA attempts={attempts} N_wing={len(W)} fails_streak={fails}", flush=True)
    print(f"RSA done N_wing={len(W)} attempts={attempts}", flush=True)

    W = np.asarray(W, float)
    nL, nR = int((W[:, 0] < 0).sum()), int((W[:, 0] > 0).sum())
    P_new = np.vstack([P_old, W])

    # audit
    keys = pairs_proxy(P_new, r)
    keys_old = pairs_proxy(P_old, r)
    oo = {k for k in keys if k[0] < N_OLD and k[1] < N_OLD}
    ow = {k for k in keys if (k[0] < N_OLD) != (k[1] < N_OLD)}
    ww = {k for k in keys if k[0] >= N_OLD and k[1] >= N_OLD}
    assert oo == keys_old and len(oo) == 72227

    deg = np.zeros(len(P_new), int)
    for a, b in keys:
        deg[a] += 1
        deg[b] += 1
    deg_w = deg[N_OLD:]
    n0 = int((deg_w == 0).sum())
    n1 = int((deg_w == 1).sum())
    n_weak = int((deg_w < 3).sum())

    I, J = cell_pairs(P_new, 2.2 * r)
    d = np.linalg.norm(P_new[I] - P_new[J], axis=1) if len(I) else np.zeros(0)
    wm = (I >= N_OLD) | (J >= N_OLD)
    gap = (d - 2 * r)[wm] if len(d) else np.zeros(0)
    near = d[wm] < 2.2 * r if len(d) else np.zeros(0, bool)
    gap_near = gap[near] if len(gap) else np.zeros(0)
    overlap = int((gap_near < -1e-9).sum()) if len(gap_near) else 0
    min_d = float(d[wm].min()) if wm.any() else float("nan")

    # write inp
    prev = PREV.read_text(encoding="utf-8").splitlines()
    i_pe = next(k for k, L in enumerate(prev) if L.startswith("*ParticleElement"))
    j_pe = i_pe + 1
    while j_pe < len(prev) and not prev[j_pe].startswith("*"):
        j_pe += 1
    start = next(k for k, L in enumerate(prev) if L.startswith("*NODE"))
    out_inp = OUT / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135_reweld_v2.inp"
    with out_inp.open("w", encoding="utf-8", newline="\n") as f:
        f.write("// CANDIDATE xin=13.5mm REWELD_v2 RSA+stitch — audit before any run\n")
        f.write(f"// Frozen old N={N_OLD}; wing N={len(W)} (L={nL},R={nR}); keywords from xin135 mesh\n")
        f.write("// Geo-proxy adjacency ≠ solver bonds\n")
        for L in prev[start:i_pe]:
            f.write(L + "\n")
        f.write("*ParticleElement\n")
        for row in old_rows:
            f.write(
                f"{fmt(float(row[0]))},{fmt(float(row[1]))},{fmt(float(row[2]))},{fmt(float(row[3]))},"
                + ",".join(row[4:])
                + "\n"
            )
        o = np.argsort(W[:, 0] * 1e6 + W[:, 1] * 1e3 + W[:, 2], kind="stable")
        for p in W[o]:
            f.write(f"{fmt(p[0])},{fmt(p[1])},{fmt(p[2])},{fmt(r)},0,0,0,0,0,-9,\n")
        f.write("\n")
        for L in prev[j_pe:]:
            f.write(L + "\n")

    iso_frac = n0 / max(len(W), 1)
    bridge_ok = len(ow) >= 200
    no_mass_iso = iso_frac < 0.15
    old_ok = len(oo) == 72227 and overlap == 0
    if old_ok and no_mass_iso and bridge_ok:
        gate = (
            "CONDITIONAL PASS for input-review only (NOT run): old frozen; "
            f"ow={len(ow)}, ww={len(ww)}, deg0_frac={iso_frac:.3f}; still geo-proxy only."
        )
        code = "conditional_pass_input_review"
    else:
        gate = (
            f"HOLD: old_ok={old_ok}, no_mass_iso={no_mass_iso} (deg0_frac={iso_frac:.3f}), "
            f"bridge_ok={bridge_ok} (ow={len(ow)})."
        )
        code = "hold"

    write_csv(
        NOTES / "reweld_v2_counts.csv",
        [
            dict(
                n_wing=len(W),
                nL=nL,
                nR=nR,
                n_stitch=n_stitch,
                old_old=len(oo),
                old_wing=len(ow),
                wing_wing=len(ww),
                deg0=n0,
                deg1=n1,
                deg_lt3=n_weak,
                deg_mean=float(deg_w.mean()),
                deg_median=float(np.median(deg_w)),
                deg_max=int(deg_w.max()),
                overlap=overlap,
                min_d_over_2r=min_d / (2 * r) if min_d == min_d else None,
                min_gap=float(gap_near.min()) if len(gap_near) else None,
            )
        ],
    )
    write_csv(
        NOTES / "reweld_v2_short_conclusions.csv",
        [
            dict(item="proxy_def", answer=f"d<2r*{TOL}; NOT bonds/contacts", code="geo_proxy"),
            dict(item="old_core", answer=f"old-old={len(oo)} frozen", code="ok"),
            dict(item="pair_split", answer=f"oo={len(oo)} ow={len(ow)} ww={len(ww)}", code=""),
            dict(
                item="wing_degree",
                answer=f"N={len(W)}; mean={deg_w.mean():.2f} med={np.median(deg_w):.1f}; deg0={n0} ({100*iso_frac:.1f}%)",
                code="",
            ),
            dict(item="pass_gate", answer=gate, code=code),
            dict(
                item="limitation",
                answer="Approve only means next input review; solver bond/contact still unproven.",
                code="limit",
            ),
        ],
        ["item", "answer", "code"],
    )

    # figs
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6), dpi=140)
    for ax, mask, title in ((axes[0], W[:, 0] < 0, "Left"), (axes[1], W[:, 0] > 0, "Right")):
        ax.scatter(W[mask, 0], W[mask, 1], s=5, c="C1", alpha=0.75)
        for a, b in list(ww)[:5000]:
            ia, ib = a - N_OLD, b - N_OLD
            if mask[ia] and mask[ib]:
                ax.plot([W[ia, 0], W[ib, 0]], [W[ia, 1], W[ib, 1]], color="0.35", lw=0.25, alpha=0.45)
        for a, b in ow:
            wi = a - N_OLD if a >= N_OLD else b - N_OLD
            oi = b if a >= N_OLD else a
            if mask[wi]:
                ax.plot([W[wi, 0], P_old[oi, 0]], [W[wi, 1], P_old[oi, 1]], color="C0", lw=0.3, alpha=0.35)
        ax.axvline(XIN_OLD if title == "Right" else -XIN_OLD, color="gray", ls="--", lw=0.7)
        ax.axvline(XIN_NEW if title == "Right" else -XIN_NEW, color="C0", ls="-")
        ax.set_aspect("equal")
        ax.set_title(title)
    fig.suptitle(f"reweld_v2 proxy ow={len(ow)} ww={len(ww)} deg0={n0}/{len(W)}")
    fig.tight_layout()
    fig.savefig(FIG / "reweld_v2_adjacency_LR.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.0, 3.8), dpi=140)
    ax.hist(deg_w, bins=np.arange(0, max(int(deg_w.max()) + 2, 2)), color="steelblue", edgecolor="k", lw=0.3)
    ax.set_title(f"reweld_v2 degree (deg0={n0}, mean={deg_w.mean():.2f})")
    fig.tight_layout()
    fig.savefig(FIG / "reweld_v2_degree_hist.png")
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
    ax.set_title("reweld_v2 zero-neighbor wing particles (geo-proxy)")
    fig.tight_layout()
    fig.savefig(FIG / "reweld_v2_isolates.png")
    plt.close(fig)

    print("OUT", out_inp)
    print("oo/ow/ww", len(oo), len(ow), len(ww))
    print("deg0", n0, f"{100*iso_frac:.1f}%", "overlap", overlap, "min_d/2r", min_d / (2 * r))
    print("GATE", code, gate)


if __name__ == "__main__":
    main()
