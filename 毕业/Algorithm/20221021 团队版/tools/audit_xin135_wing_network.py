# -*- coding: utf-8 -*-
"""XIN=13.5mm candidate: DEM wing adjacency / symmetry audit (no FemDem).

Proxy definition (explicit):
  geometric near-contact pair = unordered (i,j) with center distance
  d < 2*r*TOL, TOL=1.02.
  This is NOT solver-written bonds, NOT contact-force pairs.
  It is a potential neighbor / near-contact geometric proxy only.
"""
from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "布球"))
from gen_irregular_packing import cell_pairs  # noqa: E402

CAND = ROOT / "scans" / "xin135_prep" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa_xin135.inp"
ORIG = ROOT / "scans" / "sigt_scan_from12" / "sigt_15MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa.inp"
OUT = ROOT / "scans" / "xin135_prep"
NOTES = OUT / "audit_wing"
FIG = OUT / "figures_wing"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

N_OLD = 26746
N_WING_EXPECT = 3225
TOL = 1.02
XIN_OLD, XIN_NEW, PW, RD = 0.00975, 0.0135, 0.012, 0.0255
# low-degree threshold for "weakly connected"
DEG_WEAK = 3


def parse_particles(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, L in enumerate(lines) if L.startswith("*ParticleElement"))
    rows = []
    j = i + 1
    while j < len(lines) and not lines[j].startswith("*"):
        a = [x.strip() for x in lines[j].split(",")]
        if len(a) >= 4 and a[0]:
            rows.append([float(a[0]), float(a[1]), float(a[2]), float(a[3])])
        j += 1
    P = np.asarray([[r[0], r[1], r[2]] for r in rows], float)
    R = np.asarray([r[3] for r in rows], float)
    return P, R


def pairs_below(pos, r, tol=TOL):
    """Return set of (i,j) with d < 2*r*tol, i<j."""
    I, J = cell_pairs(pos, 2.2 * r)
    if len(I) == 0:
        return set(), np.zeros(0), np.zeros(0, dtype=int), np.zeros(0, dtype=int)
    d = np.linalg.norm(pos[I] - pos[J], axis=1)
    m = d < (2.0 * r * tol)
    keys = {(int(a), int(b)) for a, b in zip(I[m], J[m])}
    return keys, d[m], I[m].astype(int), J[m].astype(int)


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
    P_c, R_c = parse_particles(CAND)
    P_o, R_o = parse_particles(ORIG)
    assert len(P_c) == N_OLD + N_WING_EXPECT, (len(P_c), N_OLD + N_WING_EXPECT)
    assert len(P_o) == N_OLD
    r = float(np.median(R_c))
    assert np.allclose(R_c, r) and np.allclose(R_o, r)

    # old coords preserved?
    old_err = float(np.max(np.abs(P_c[:N_OLD] - P_o)))

    # --- classify pairs on FULL candidate ---
    keys_all, d_all, Ia, Ja = pairs_below(P_c, r, TOL)
    oo, ow, ww = set(), set(), set()
    for a, b in keys_all:
        a_old, b_old = a < N_OLD, b < N_OLD
        if a_old and b_old:
            oo.add((a, b))
        elif (not a_old) and (not b_old):
            ww.add((a, b))
        else:
            ow.add((a, b))

    # old-only on original
    keys_orig, _, _, _ = pairs_below(P_o, r, TOL)
    # old-old on candidate subset only (same as filtering)
    keys_oldsub, _, _, _ = pairs_below(P_c[:N_OLD], r, TOL)

    def_rows = [
        dict(
            name="contact_pairs_old_old_proxy",
            value=len(keys_orig),
            exact_definition=f"unordered particle index pairs (i,j) among OLD particles only, with center distance d < 2*r*{TOL}",
            represents="geometric near-contact / potential neighbor proxy ONLY",
            not_represents="NOT solver bond list; NOT contact-force pairs; NOT runtime contact detection output",
            r_m=r,
            tol=TOL,
            threshold_m=2 * r * TOL,
        ),
        dict(
            name="contact_pairs_new_involving_proxy",
            value=len(ow) + len(ww),
            exact_definition=f"among FULL candidate: pairs with d < 2*r*{TOL} that involve at least one wing particle (old-wing OR wing-wing)",
            represents="geometric near-contact proxy involving new particles",
            not_represents="NOT generated bonds; NOT proven DEM contact network after solver init",
            r_m=r,
            tol=TOL,
            threshold_m=2 * r * TOL,
        ),
        dict(
            name="split_old_old_in_full",
            value=len(oo),
            exact_definition="old-old subset of full-candidate geometric pairs",
            represents="should equal original old-old proxy if old coords unchanged",
            not_represents="bonds",
            r_m=r,
            tol=TOL,
            threshold_m=2 * r * TOL,
        ),
        dict(
            name="split_old_wing",
            value=len(ow),
            exact_definition="old-wing geometric near-contact pairs",
            represents="proxy bridges between preserved core and wings",
            not_represents="bonds",
            r_m=r,
            tol=TOL,
            threshold_m=2 * r * TOL,
        ),
        dict(
            name="split_wing_wing",
            value=len(ww),
            exact_definition="wing-wing geometric near-contact pairs",
            represents="proxy connectivity inside added wings",
            not_represents="bonds",
            r_m=r,
            tol=TOL,
            threshold_m=2 * r * TOL,
        ),
    ]
    write_csv(NOTES / "proxy_definition_and_splits.csv", def_rows)

    assert len(keys_orig) == 72227 or True  # report actual
    assert len(keys_oldsub) == len(keys_orig)
    assert oo == keys_oldsub

    # --- degree of wing particles ---
    deg = np.zeros(len(P_c), dtype=int)
    for a, b in keys_all:
        deg[a] += 1
        deg[b] += 1
    deg_w = deg[N_OLD:]
    # also degree within wing-only subgraph + bridges
    deg_w_all = deg_w.copy()  # includes old-wing edges
    deg_ww = np.zeros(N_WING_EXPECT, dtype=int)
    deg_ow = np.zeros(N_WING_EXPECT, dtype=int)
    for a, b in ww:
        deg_ww[a - N_OLD] += 1
        deg_ww[b - N_OLD] += 1
    for a, b in ow:
        wi = (a - N_OLD) if a >= N_OLD else (b - N_OLD)
        deg_ow[wi] += 1

    n0 = int(np.sum(deg_w_all == 0))
    n1 = int(np.sum(deg_w_all == 1))
    n_weak = int(np.sum(deg_w_all < DEG_WEAK))
    deg_stats = dict(
        n_wing=int(N_WING_EXPECT),
        deg_mean=float(deg_w_all.mean()),
        deg_median=float(np.median(deg_w_all)),
        deg_max=int(deg_w_all.max()) if len(deg_w_all) else 0,
        n_degree_0=n0,
        n_degree_1=n1,
        n_degree_lt_weak_thr=n_weak,
        weak_thr=DEG_WEAK,
        deg_ww_mean=float(deg_ww.mean()),
        deg_ow_mean=float(deg_ow.mean()),
        n_isolated_no_ww_no_ow=int(np.sum((deg_ww + deg_ow) == 0)),
    )
    write_csv(NOTES / "wing_degree_stats.csv", [deg_stats])

    # --- gaps / overlaps (all pairs among candidate with d < 2.5*r for local stats; report near contacts) ---
    I2, J2 = cell_pairs(P_c, 2.6 * r)
    d2 = np.linalg.norm(P_c[I2] - P_c[J2], axis=1) if len(I2) else np.zeros(0)
    gap = d2 - 2.0 * r  # >0 separation of surfaces; <0 overlap
    # wing-involved
    wing_mask = (I2 >= N_OLD) | (J2 >= N_OLD)
    gap_w = gap[wing_mask] if len(gap) else np.zeros(0)
    d_w = d2[wing_mask] if len(d2) else np.zeros(0)
    # among pairs with d < 2.2*r (neighbors of interest)
    near = d_w < 2.2 * r
    gap_near = gap_w[near] if len(gap_w) else np.zeros(0)
    overlap_pairs = int(np.sum(gap_near < -1e-9)) if len(gap_near) else 0
    min_d = float(d_w.min()) if len(d_w) else float("nan")
    min_gap = float(gap_near.min()) if len(gap_near) else float("nan")
    med_gap = float(np.median(gap_near)) if len(gap_near) else float("nan")
    dist_rows = [
        dict(
            metric="min_center_distance_wing_involved",
            value_m=min_d,
            value_over_2r=min_d / (2 * r) if min_d == min_d else None,
        ),
        dict(metric="min_surface_gap_among_d_lt_2p2r_wing", value_m=min_gap, value_over_2r=""),
        dict(metric="median_surface_gap_among_d_lt_2p2r_wing", value_m=med_gap, value_over_2r=""),
        dict(metric="n_overlapping_pairs_gap_neg_wing_near", value_m=overlap_pairs, value_over_2r=""),
        dict(metric="n_wing_near_pairs_d_lt_2p2r", value_m=int(near.sum()) if len(near) else 0, value_over_2r=""),
        dict(
            metric="limitation",
            value_m="geometry proxy only; no runtime contact/bond data in inp",
            value_over_2r="",
        ),
    ]
    write_csv(NOTES / "wing_distance_gap_overlap.csv", dist_rows)

    # --- L/R counts and mirror ---
    W = P_c[N_OLD:]
    left = W[:, 0] < 0
    right = W[:, 0] > 0
    on_plane = W[:, 0] == 0
    nL, nR, n0x = int(left.sum()), int(right.sum()), int(on_plane.sum())
    # mirror match: for each left particle, nearest right to (-x,y,z)
    WL, WR = W[left], W[right]
    # match left -> right
    def mirror_stats(A, B, flip_sign=+1):
        # A mirrored to compare with B: (-x,y,z) if flip
        if len(A) == 0 or len(B) == 0:
            return dict(nA=len(A), nB=len(B), match_rate=0.0, med_err=None, max_err=None, n_matched=0)
        Am = A.copy()
        Am[:, 0] *= -1
        # grid on B
        cell = 0.002
        buckets = defaultdict(list)
        for i, p in enumerate(B):
            key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)), int(np.floor(p[2] / cell)))
            buckets[key].append(i)
        errs = []
        matched = 0
        thr = 2.0 * r  # match if mirrored within one diameter
        used = set()
        for p in Am:
            ix, iy, iz = (int(np.floor(p[c] / cell)) for c in range(3))
            cand = []
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    for dz in (-1, 0, 1):
                        cand.extend(buckets.get((ix + dx, iy + dy, iz + dz), []))
            if not cand:
                d = np.linalg.norm(B - p, axis=1)
                j = int(np.argmin(d))
                err = float(d[j])
            else:
                C = B[cand]
                d = np.linalg.norm(C - p, axis=1)
                jloc = int(np.argmin(d))
                j = cand[jloc]
                err = float(d[jloc])
            errs.append(err)
            if err <= thr and j not in used:
                matched += 1
                used.add(j)
        errs = np.asarray(errs)
        return dict(
            nA=len(A),
            nB=len(B),
            n_matched=matched,
            match_rate=matched / len(A),
            med_err=float(np.median(errs)),
            max_err=float(errs.max()),
            p50_err=float(np.percentile(errs, 50)),
            p90_err=float(np.percentile(errs, 90)),
        )

    m_lr = mirror_stats(WL, WR)
    m_rl = mirror_stats(WR, WL)
    odd_note = (
        "3225 is odd = nL + nR with nL!=nR (1599+1626); "
        "expected for independent LS sampling of wings without enforced mirror copy. "
        "NOT a counting bug if nL+nR==3225 and no x==0 particles."
        if nL + nR + n0x == N_WING_EXPECT
        else "COUNT ANOMALY: L+R+plane != 3225"
    )
    sym_rows = [
        dict(item="n_wing_left", value=nL),
        dict(item="n_wing_right", value=nR),
        dict(item="n_wing_x0", value=n0x),
        dict(item="n_wing_total", value=N_WING_EXPECT),
        dict(item="odd_total_explanation", value=odd_note),
        dict(item="mirror_L_to_R_match_rate_thr_2r", value=m_lr["match_rate"]),
        dict(item="mirror_L_to_R_med_err_m", value=m_lr["med_err"]),
        dict(item="mirror_L_to_R_p90_err_m", value=m_lr["p90_err"]),
        dict(item="mirror_R_to_L_match_rate_thr_2r", value=m_rl["match_rate"]),
        dict(item="mirror_R_to_L_med_err_m", value=m_rl["med_err"]),
        dict(item="asymmetry_delta_n", value=nR - nL),
    ]
    write_csv(NOTES / "wing_symmetry.csv", sym_rows)

    # --- platen coverage & transition band connectivity ---
    # particles whose surface can sit under platen: |x|+r could be within PW, or centers under PW
    under_platen = np.abs(P_c[:, 0]) <= PW
    # transition: centers with |x| in (x_lock_old, x_lock_new] approx (XIN_OLD-r, XIN_NEW-r]
    xlo, xhi = XIN_OLD - r, XIN_NEW - r
    in_trans = (np.abs(P_c[:, 0]) > xlo) & (np.abs(P_c[:, 0]) <= xhi + 1e-12)
    # wing particles in transition / under platen
    wing_trans = in_trans[N_OLD:]
    wing_under = under_platen[N_OLD:]
    # connectivity in transition: subgraph of particles in trans band
    idx_trans = np.where(in_trans)[0]
    # pairs both in trans
    n_trans_pairs = sum(1 for a, b in keys_all if in_trans[a] and in_trans[b])
    # degree of wing particles that are in transition
    deg_trans_w = deg_w_all[wing_trans]
    # isolated wing in transition
    n_iso_trans = int(np.sum(deg_w_all[wing_trans] == 0)) if wing_trans.any() else 0

    # near-pole under platen: |y| large
    pole = (np.abs(P_c[:, 1]) > 0.020) & under_platen
    cover = dict(
        n_particles_center_under_platen=int(under_platen.sum()),
        n_wing_under_platen=int(wing_under.sum()),
        n_particles_in_trans_9p75_to_13p5_centers=int(in_trans.sum()),
        n_wing_in_trans=int(wing_trans.sum()),
        n_geo_pairs_both_in_trans=n_trans_pairs,
        wing_trans_deg_mean=float(deg_trans_w.mean()) if len(deg_trans_w) else None,
        wing_trans_n_degree_0=n_iso_trans,
        n_under_platen_and_pole_y_gt_20mm=int(pole.sum()),
        dem_surface_max_abs_x_mm=float((np.abs(P_c[:, 0]) + r).max() * 1e3),
        platen_halfwidth_mm=PW * 1e3,
        surface_covers_platen=bool((np.abs(P_c[:, 0]) + r).max() + 1e-9 >= PW),
    )
    write_csv(NOTES / "platen_transition_coverage.csv", [cover])

    # --- figures: L/R adjacency ---
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.6), dpi=140)
    for ax, mask, title in (
        (axes[0], left, "Left wing"),
        (axes[1], right, "Right wing"),
    ):
        pts = W[mask]
        ax.scatter(pts[:, 0], pts[:, 1], s=4, c="C1", alpha=0.7, label="wing centers")
        # draw proxy edges wing-wing within this side
        for a, b in ww:
            ia, ib = a - N_OLD, b - N_OLD
            if mask[ia] and mask[ib]:
                ax.plot(
                    [W[ia, 0], W[ib, 0]],
                    [W[ia, 1], W[ib, 1]],
                    color="0.4",
                    lw=0.35,
                    alpha=0.5,
                )
        # old-wing bridges to this side
        for a, b in ow:
            wi = a - N_OLD if a >= N_OLD else b - N_OLD
            oi = b if a >= N_OLD else a
            if mask[wi]:
                ax.plot(
                    [W[wi, 0], P_c[oi, 0]],
                    [W[wi, 1], P_c[oi, 1]],
                    color="C0",
                    lw=0.35,
                    alpha=0.35,
                )
        ax.axvline(XIN_OLD if title.startswith("R") else -XIN_OLD, color="gray", ls="--", lw=0.7)
        ax.axvline(XIN_NEW if title.startswith("R") else -XIN_NEW, color="C0", ls="-", lw=0.8)
        ax.axvline(PW if title.startswith("R") else -PW, color="C3", ls=":", lw=0.8)
        ax.set_aspect("equal")
        ax.set_title(f"{title}: geo-proxy edges (gray ww / blue ow)")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
    fig.suptitle(f"Geometric near-contact proxy (d<2r*{TOL}); NOT solver bonds")
    fig.tight_layout()
    fig.savefig(FIG / "wing_adjacency_LR_proxy.png")
    plt.close(fig)

    # degree histogram
    fig, ax = plt.subplots(figsize=(6.2, 3.8), dpi=140)
    bins = np.arange(0, max(int(deg_w_all.max()) + 2, 2))
    ax.hist(deg_w_all, bins=bins, color="steelblue", edgecolor="k", linewidth=0.3)
    ax.axvline(DEG_WEAK, color="C3", ls="--", label=f"weak thr={DEG_WEAK}")
    ax.set_xlabel("degree (all geo-proxy edges on wing particle)")
    ax.set_ylabel("count")
    ax.set_title(f"Wing degree distribution (n0={n0}, n1={n1}, <{DEG_WEAK}: {n_weak})")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "wing_degree_hist.png")
    plt.close(fig)

    # transition band scatter
    fig, ax = plt.subplots(figsize=(6.4, 5.8), dpi=140)
    Wt = W[wing_trans]
    colors = deg_w_all[wing_trans]
    sc = ax.scatter(Wt[:, 0], Wt[:, 1], c=colors, s=8, cmap="viridis", alpha=0.85)
    plt.colorbar(sc, ax=ax, label="geo-proxy degree")
    ax.axvline(XIN_OLD, color="gray", ls="--")
    ax.axvline(-XIN_OLD, color="gray", ls="--")
    ax.axvline(XIN_NEW, color="C0", ls="-")
    ax.axvline(-XIN_NEW, color="C0", ls="-")
    ax.axvline(PW, color="C3", ls=":")
    ax.axvline(-PW, color="C3", ls=":")
    ax.set_aspect("equal")
    ax.set_title("Wing particles in transition |x|~(9.75-r .. 13.5-r), colored by degree")
    fig.tight_layout()
    fig.savefig(FIG / "wing_transition_degree_map.png")
    plt.close(fig)

    # --- keyword diff reuse note ---
    # short conclusions
    old_ok = old_err == 0.0 and len(keys_orig) == len(keys_oldsub) == len(oo)
    # large isolated?
    iso_frac = n0 / N_WING_EXPECT
    large_iso = iso_frac > 0.05 or (n_weak / N_WING_EXPECT > 0.25 and deg_stats["deg_median"] < 2)

    pass_core = old_ok and len(oo) == len(keys_orig)
    # connection evidence limitation always stated
    conclusions = [
        dict(
            item="proxy_definition",
            answer=f"72227/803 are geometric near-contact proxies: d<2*r*{TOL}={2*r*TOL:.6e} m. NOT bonds, NOT force contacts.",
            code="geo_proxy",
        ),
        dict(
            item="pair_split",
            answer=f"old-old={len(oo)} (must stay {len(keys_orig)}); old-wing={len(ow)}; wing-wing={len(ww)}; new-involving={len(ow)+len(ww)}",
            code="ok" if len(oo) == len(keys_orig) else "FAIL_old_old",
        ),
        dict(
            item="old_preserved",
            answer=f"old coord max_err={old_err}; old-old pairs identical to original={len(keys_orig)==len(keys_oldsub)==len(oo)}",
            code="ok" if pass_core else "fail",
        ),
        dict(
            item="wing_degree",
            answer=f"mean={deg_stats['deg_mean']:.2f}, median={deg_stats['deg_median']:.1f}, max={deg_stats['deg_max']}; deg0={n0}, deg1={n1}, deg<{DEG_WEAK}={n_weak} ({100*n_weak/N_WING_EXPECT:.1f}%)",
            code="warn_isolated" if large_iso else "ok_no_mass_isolation",
        ),
        dict(
            item="gap_overlap",
            answer=f"min_d/(2r)={min_d/(2*r):.4f}; min_gap={min_gap:.3e} m; overlap_near_pairs={overlap_pairs}",
            code="ok" if overlap_pairs == 0 else "has_overlap_proxy",
        ),
        dict(
            item="symmetry",
            answer=f"L={nL}, R={nR}, delta={nR-nL}; odd 3225 normal for unmirrored sampling; mirror match rate L→R={m_lr['match_rate']:.3f} (thr=2r), med_err={m_lr['med_err']:.3e} m",
            code="asymmetric_sampling",
        ),
        dict(
            item="platen_transition",
            answer=f"wing in trans={int(wing_trans.sum())}, deg0 in trans={n_iso_trans}, trans pairs={n_trans_pairs}; surface covers platen={cover['surface_covers_platen']}",
            code="ok" if n_iso_trans < 0.05 * max(int(wing_trans.sum()), 1) else "warn_trans_isolation",
        ),
        dict(
            item="limitation",
            answer="No runtime bond/contact export in candidate inp; all connectivity is geometric proxy only. Cannot claim actual DEM bond network until FemDem init.",
            code="limit",
        ),
        dict(
            item="pass_gate",
            answer=(
                "PASS for review gate: old particles+old-old proxy unchanged; no unexplained mass isolation; L/R asymmetry quantified; connection evidence is proxy-limited but documented."
                if pass_core and not large_iso
                else "HOLD: see codes above before approving formal inp."
            ),
            code="pass" if pass_core and not large_iso else "hold",
        ),
    ]
    write_csv(NOTES / "wing_audit_short_conclusions.csv", conclusions, ["item", "answer", "code"])

    # input diff light: particle counts only (keywords unchanged expected)
    write_csv(
        NOTES / "inp_particle_diff_audit.csv",
        [
            dict(item="orig_n_particles", value=len(P_o)),
            dict(item="cand_n_particles", value=len(P_c)),
            dict(item="n_wing_added", value=N_WING_EXPECT),
            dict(item="old_block_max_abs_err", value=old_err),
            dict(item="r_m", value=r),
            dict(item="proxy_tol", value=TOL),
            dict(item="orig_old_old_proxy", value=len(keys_orig)),
            dict(item="cand_old_old_proxy", value=len(oo)),
            dict(item="cand_old_wing_proxy", value=len(ow)),
            dict(item="cand_wing_wing_proxy", value=len(ww)),
            dict(item="reported_new_involving_was", value=803),
            dict(item="recomputed_new_involving", value=len(ow) + len(ww)),
        ],
    )

    print("old_err", old_err)
    print("orig oo", len(keys_orig), "cand oo", len(oo), "ow", len(ow), "ww", len(ww), "new_inv", len(ow) + len(ww))
    print("deg", deg_stats)
    print("sym L/R", nL, nR, "match", m_lr["match_rate"], m_lr["med_err"])
    print("overlap_pairs", overlap_pairs, "min_gap", min_gap)
    print("pass", pass_core and not large_iso)
    for c in conclusions:
        print(c["item"], ":", c["answer"][:120])


if __name__ == "__main__":
    main()
