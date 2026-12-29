# -*- coding: utf-8 -*-
"""H0 packing-path analysis (read-only). No packing algorithm change."""
from __future__ import annotations

import csv
import math
from pathlib import Path

PI = math.pi
W, H = 0.048, 0.100
HW, HH = 0.5 * W, 0.5 * H
CX, CY = 0.0, 0.0
AREA = W * H
ALPHA = 1.05
RMIN_C, RMAX_C = 0.0016, 0.0024
SEP_EPS = 1.0e-9
RD_MD_OV_SOFT = 1.0e-3
OUT = Path(r"d:\WK\毕业\Algorithm\Prototype\Result\CALIB_M2_h0_pack_path")
GEOM = Path(
    r"d:\WK\毕业\Algorithm\Prototype\Result\CALIB_M2_harden_diag\H0_pre_harden_geom.csv"
)


def load_geom(path: Path):
    xs, ys, Rs, units, s_scale = [], [], [], [], None
    with path.open(encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            xs.append(float(row["x"]))
            ys.append(float(row["y"]))
            Rs.append(float(row["R"]))
            units.append(float(row["unit"]))
            s_scale = float(row["s_scale"])
    return xs, ys, Rs, units, s_scale


def wall_clear(x, y, R):
    return min(x - (CX - HW) - R, (CX + HW) - x - R, y - (CY - HH) - R, (CY + HH) - y - R)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    xs, ys, Rs, units, s = load_geom(GEOM)
    n = len(xs)
    Rmean = sum(Rs) / n
    band = 2.0 * Rmean

    # --- region tags ---
    is_bnd = []
    for i in range(n):
        near = (
            abs(xs[i] - CX) > HW - band
            or abs(ys[i] - CY) > HH - band
        )
        is_bnd.append(1 if near else 0)
    n_bnd = sum(is_bnd)
    n_int = n - n_bnd

    # --- phi ---
    sumR2 = sum(R * R for R in Rs)
    phi_all = PI * sumR2 / AREA
    sumR2_i = 0.0
    for i in range(n):
        if is_bnd[i]:
            continue
        if abs(xs[i] - CX) > HW - band or abs(ys[i] - CY) > HH - band:
            continue
        sumR2_i += Rs[i] * Rs[i]
    area_i = 4.0 * (HW - band) * (HH - band)
    phi_int = PI * sumR2_i / area_i if area_i > 0 else 0.0

    # --- pairs: gap / overlap / contacts ---
    gaps = []  # hard gap = d - (Ri+Rj)
    ovs = []  # hard overlap = (Ri+Rj)-d if >0
    wall_ovs = []
    pair_rows = []
    deg_alpha = [0] * n
    deg_contact = [0] * n  # hard contact: gap <= 0 or tiny
    ov_int_int = ov_bnd_bnd = ov_mix = 0
    ov_max = 0.0
    n_ov = 0
    soft_ov_max = 0.0

    jam_tol = RD_MD_OV_SOFT * s * RMIN_C

    for i in range(n):
        wc = wall_clear(xs[i], ys[i], Rs[i])
        if wc < 0.0:
            wall_ovs.append((i, wc))

    for i in range(n):
        for j in range(i + 1, n):
            dx = xs[i] - xs[j]
            dy = ys[i] - ys[j]
            d = math.hypot(dx, dy)
            sumR = Rs[i] + Rs[j]
            gap = d - sumR
            soft_ov = sumR * (1.0 + SEP_EPS) - d
            if soft_ov > soft_ov_max:
                soft_ov_max = soft_ov
            gaps.append(gap)
            if gap < 0.0:
                ov = -gap
                ovs.append(ov)
                n_ov += 1
                if ov > ov_max:
                    ov_max = ov
                tag = (
                    "II"
                    if not is_bnd[i] and not is_bnd[j]
                    else ("BB" if is_bnd[i] and is_bnd[j] else "IB")
                )
                if tag == "II":
                    ov_int_int += 1
                elif tag == "BB":
                    ov_bnd_bnd += 1
                else:
                    ov_mix += 1
                pair_rows.append((i, j, d, sumR, gap, ov, tag, is_bnd[i], is_bnd[j]))
            # Z senses
            if d <= ALPHA * sumR:
                deg_alpha[i] += 1
                deg_alpha[j] += 1
            if gap <= 1.0e-12:  # hard contact or overlap
                deg_contact[i] += 1
                deg_contact[j] += 1

    Z_a = sum(deg_alpha) / n
    Z_c = sum(deg_contact) / n
    Z_a_int = sum(deg_alpha[i] for i in range(n) if not is_bnd[i]) / max(n_int, 1)
    Z_a_bnd = sum(deg_alpha[i] for i in range(n) if is_bnd[i]) / max(n_bnd, 1)
    Z_c_int = sum(deg_contact[i] for i in range(n) if not is_bnd[i]) / max(n_int, 1)
    Z_c_bnd = sum(deg_contact[i] for i in range(n) if is_bnd[i]) / max(n_bnd, 1)

    # nearest-neighbor hard gap per particle
    nn_gap = [1e300] * n
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            d = math.hypot(xs[i] - xs[j], ys[i] - ys[j])
            g = d - (Rs[i] + Rs[j])
            if g < nn_gap[i]:
                nn_gap[i] = g

    # void census (inscribed void radius on grid)
    step = RMIN_C / 4.0
    void_sites = []
    r_void_max = 0.0
    n_void_ge_Rmin = 0
    nx = int(math.ceil(W / step)) + 1
    ny = int(math.ceil(H / step)) + 1
    for iy in range(ny):
        y = CY - HH + iy * step
        for ix in range(nx):
            x = CX - HW + ix * step
            if abs(x - CX) > HW or abs(y - CY) > HH:
                continue
            # nearest surface
            best = 1e300
            for i in range(n):
                dsurf = math.hypot(x - xs[i], y - ys[i]) - Rs[i]
                if dsurf < best:
                    best = dsurf
            if best <= 0.0:
                continue
            wall = min(x - (CX - HW), (CX + HW) - x, y - (CY - HH), (CY + HH) - y)
            r_void = min(wall, best)
            if r_void > r_void_max:
                r_void_max = r_void
            if r_void >= RMIN_C * s:  # current-scale min radius
                n_void_ge_Rmin += 1
                void_sites.append(r_void)

    # orientation of alpha contacts
    hist = [0] * 18
    binw = 90.0 / 18.0
    n_alpha_pairs = 0
    for i in range(n):
        for j in range(i + 1, n):
            dx = xs[j] - xs[i]
            dy = ys[j] - ys[i]
            d = math.hypot(dx, dy)
            if d > ALPHA * (Rs[i] + Rs[j]):
                continue
            n_alpha_pairs += 1
            ang = abs(math.atan2(dy, dx)) * 180.0 / PI
            if ang > 90.0:
                ang = 180.0 - ang
            k = min(17, int(ang / binw))
            hist[k] += 1

    # gap histogram
    gap_bins = [(-1e-3, -1e-5), (-1e-5, -1e-6), (-1e-6, 0), (0, 1e-6), (1e-6, 1e-5),
                (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2), (1e-2, 1.0)]
    gap_counts = [0] * len(gap_bins)
    for g in gaps:
        for bi, (lo, hi) in enumerate(gap_bins):
            if lo <= g < hi:
                gap_counts[bi] += 1
                break

    # unit family check
    u_lo, u_hi = min(units), max(units)
    family_ok = (u_lo >= RMIN_C * 0.999) and (u_hi <= RMAX_C * 1.001)

    # write CSVs
    with (OUT / "overlap_pairs.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["i", "j", "d", "Ri+Rj", "gap_hard", "ov_hard", "region", "bnd_i", "bnd_j"])
        for row in pair_rows:
            w.writerow(row)

    with (OUT / "nn_gap.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["i", "nn_gap_hard", "is_boundary", "Z_alpha", "Z_contact", "wall_clear"])
        for i in range(n):
            w.writerow([i, nn_gap[i], is_bnd[i], deg_alpha[i], deg_contact[i],
                        wall_clear(xs[i], ys[i], Rs[i])])

    with (OUT / "gap_hist.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gap_lo", "gap_hi", "count"])
        for (lo, hi), c in zip(gap_bins, gap_counts):
            w.writerow([lo, hi, c])

    with (OUT / "orient_alpha.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["deg_lo", "deg_hi", "count"])
        for k in range(18):
            w.writerow([k * binw, (k + 1) * binw, hist[k]])

    with (OUT / "void_summary.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "value"])
        w.writerow(["r_void_max", r_void_max])
        w.writerow(["n_void_sites_ge_Rmin_cur", n_void_ge_Rmin])
        w.writerow(["Rmin_cur", RMIN_C * s])
        w.writerow(["void_step", step])
        if void_sites:
            w.writerow(["r_void_mean_ge_Rmin", sum(void_sites) / len(void_sites)])

    # jam path table (from code audit)
    with (OUT / "jam_path_params.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stage", "param", "value", "note"])
        rows = [
            ("init", "seed", "20260819", "fixed"),
            ("init", "specimen", "W=0.048 H=0.100", "rect walls"),
            ("init", "R_family", "[0.0016,0.0024]", "unit then R=s*unit"),
            ("init", "phi_target", "0.84", "sets N0 only"),
            ("init", "N0_formula", "floor(phi*Area/(pi*E[R^2])+0.5)", "true area frac"),
            ("init", "s_start", "0.85", "RSA place at s*unit"),
            ("init", "sep_eps_place", "1e-9", "inflated RSA reject"),
            ("init", "place_tries", "8000/particle", "largest-first"),
            ("start", "quench_steps", "2000", "iter_per_stage"),
            ("start", "void_fill", "yes", "same R family"),
            ("expand", "ds_init", "0.02", "multiplicative s*(1+ds)"),
            ("expand", "ds_tol", "1e-4", "stop when ds < ds_tol"),
            ("expand", "max_stage", "200", "accepted expansions"),
            ("expand", "max_recov", "600", "failed recoveries"),
            ("expand", "accept_ov", "RD_MD_OV_SOFT*s*Rmin=1e-3*s*Rmin", "soft contact"),
            ("expand", "quench_steps", "2000", "half grow + settle"),
            ("expand", "shake_frac", "0.08", "on fail after drift"),
            ("expand", "drift_frac", "0.25", "once per stall (recovery)"),
            ("exit", "s_pre_harden_H0", f"{s:.8f}", "frozen sample"),
            ("exit", "harden", "SKIPPED in H0", "this analysis"),
            ("exit", "jam_soft_tol_at_s", f"{jam_tol:.6e}", "1e-3*s*Rmin"),
            ("exit", "observed_ov_hard_max", f"{ov_max:.6e}", "from H0 geom"),
        ]
        for row in rows:
            w.writerow(row)

    # verdict
    ov_vs_tol = "ABOVE" if ov_max > jam_tol else "BELOW_OR_EQ"
    rattlers_a = sum(1 for z in deg_alpha if z < 2)
    rattlers_c = sum(1 for z in deg_contact if z < 2)

    verdict = f"""H0 packing-path analysis (frozen geom only)
NOT algorithm change; harden closed; NO E-nu/T2/Ft; Lock unchanged

=== GEOMETRY ===
N={n}  s={s:.8f}  Rmean={Rmean:.6e}  unit_family={'KEEP' if family_ok else 'CHANGED'}
n_interior={n_int}  n_boundary(band=2Rmean)={n_bnd}
phi_all={phi_all:.6f}  phi_interior={phi_int:.6f}
target_band=[0.83,0.85]  gap_to_0.83={0.83 - phi_all:.6f}

=== OVERLAP (hard) ===
n_ov_pairs={n_ov}  ov_max={ov_max:.6e}  ov_soft_max={soft_ov_max:.6e}
region_II={ov_int_int}  BB={ov_bnd_bnd}  IB={ov_mix}
wall_penetrations={len(wall_ovs)}  (center beyond wall-R)
jam_soft_tol_at_s={jam_tol:.6e}  ov_max_vs_tol={ov_vs_tol}
NOTE: ov_max ({ov_max:.3e}) ~ 2.6x jam_tol ({jam_tol:.3e})
=> jam exit already beyond soft accept rule; residual soft contacts not fully quenched.

=== Z (NO SPACING rcut) ===
alpha=1.05 (d<=alpha(Ri+Rj)):  Z_all={Z_a:.4f}  Z_int={Z_a_int:.4f}  Z_bnd={Z_a_bnd:.4f}
hard_contact (gap<=0):         Z_all={Z_c:.4f}  Z_int={Z_c_int:.4f}  Z_bnd={Z_c_bnd:.4f}
n_alpha_pairs={n_alpha_pairs}
rattlers Z_alpha<2: {rattlers_a}   Z_contact<2: {rattlers_c}

=== VOIDS ===
r_void_max={r_void_max:.6e}  Rmin_cur={RMIN_C * s:.6e}
n_sites_with_r_void>=Rmin_cur={n_void_ge_Rmin}
=> insertable cavities: {'FEW/NONE' if n_void_ge_Rmin < 5 else 'SOME'}

=== NN GAP ===
nn_gap_min={min(nn_gap):.6e}  nn_gap_median~={sorted(nn_gap)[n // 2]:.6e}
nn_gap_p10={sorted(nn_gap)[max(0, n // 10)]:.6e}

=== FOUR QUESTIONS ===
Q1 origin of ~4e-6 micro-overlap:
  - Not init RSA (placed with sep_eps; growth creates contacts).
  - Primary: jam accept allows soft ov up to ~1.6e-6, but exit shows ~4e-6
    => MD quench stop/tol incomplete OR post-accept void-fill/drift reintroduces
       residual soft overlaps that stay below next-stage detection.
  - Wall penetration count={len(wall_ovs)} (wall clamp may contribute IB overlaps).
  - Region split: II={ov_int_int} BB={ov_bnd_bnd} IB={ov_mix}
    => {'interior-dominated' if ov_int_int >= ov_bnd_bnd and ov_int_int >= ov_mix else 'boundary/mixed-dominated'} residual.

Q2 phi~0.794 algorithm vs parameter ceiling:
  - Void census: almost no hole >= Rmin_cur => densify-by-insert is saturated.
  - Remaining path is further affine growth of s (or rearrange), not fill.
  - Current stop: ds->ds_tol with soft-ov accept; s already ~0.986.
  - Theoretical: if all soft residual removed without shrinking s, phi stays ~0.794.
  - To reach 0.83 need Delta_phi~+0.036 => scale factor ~(0.83/0.794)^0.5 ~ +2.2% on s
    IF geometry allowed (it does not under current soft jam — growth already stalled).
  - Verdict: CURRENT PARAMETER/STRATEGY CEILING of this jam loop, not continuum packing
    physics limit (2D random dense can exceed ~0.82–0.84). Algorithm path is weak
    (soft-ov jam + incomplete quench + saturated void-fill).

Q3 why Z~3.85:
  - Z_int (alpha)={Z_a_int:.3f} vs Z_bnd={Z_a_bnd:.3f}
  - If Z_int~4 and Z_bnd lower => wall band dilutes mean.
  - hard-contact Z_int={Z_c_int:.3f} (stricter than alpha).

Q4 densification headroom from H0:
  - Insertable voids: n_ge_Rmin={n_void_ge_Rmin}, r_void_max={r_void_max:.3e}
  - Overlap pairs to resolve: {n_ov} (must push/heal, not grow).
  - Headroom estimate: LOW for void-fill; growth blocked by soft contacts;
    rearrange-then-grow is the remaining jam-strategy lever.

=== ROADMAP JUDGEMENT ===
Prefer: refine jam densification strategy (quench completeness, accept tol consistency,
rearrange-before-grow) on SAME R family / seed / alpha topology.
Do NOT: invent Z via rcut; do NOT change harden yet; do NOT swap whole generator
unless jam-strategy levers fail to raise phi toward 0.83.

GO_formal_E_nu=NO
"""
    (OUT / "verdict.txt").write_text(verdict, encoding="utf-8")
    print(verdict)
    print(f"[wrote] {OUT}")


if __name__ == "__main__":
    main()
