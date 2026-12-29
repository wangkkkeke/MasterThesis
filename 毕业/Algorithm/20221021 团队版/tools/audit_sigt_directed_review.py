# -*- coding: utf-8 -*-
"""Directed post-process review (read-only) for 5/10/15 MPa Brazil cases.

1) Connectivity sensitivity: endpoint-particle graph vs midpoint NN;
   Lmed factors 1.0..3.0; corridor half-width |x|<w with w=3/6/9 mm.
2) Continuous VTK frames across load-drop windows (10: 6.65-7.30M; 15: 7.60-8.65M).
3) Section-force inventory: declare insufficient if no full Fn/Ft/contact/FEM tractions.
4) Align Fy, Ek, Es, E, dN_broken on step axis (BD + nearest VTK).

Does NOT claim physical through-crack or proven load path.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
OUT = ROOT / "figures" / "brazil_sigt_directed_review"
Q = 1e7
RD = 0.0255
H_SPEC = 2.0 * RD
H_C = 0.003
POLE = RD - H_C - 0.0015

CASES = {
    "5MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050",
        stem="12brazil_vstrip_arc_lscirc_r050",
        sens_steps=[3400000, 4200000, 5700000],
        drop_lo=None,
        drop_hi=None,
    ),
    "10MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        sens_steps=[4200000, 5000000, 6650000, 7200000, 7300000],
        drop_lo=6650000,
        drop_hi=7300000,
    ),
    "15MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        sens_steps=[4200000, 6650000, 7600000, 8250000, 8650000],
        drop_lo=7600000,
        drop_hi=8650000,
    ),
}

LMED_FAC = (1.0, 1.5, 2.0, 2.5, 3.0)
HALF_W = (0.003, 0.006, 0.009)  # corridor half-width |x|<w


def read_mon(p: Path):
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        next(f)
        for L in f:
            a = L.split(",")
            if len(a) < 17:
                continue
            rows.append([float(a[0]), float(a[4]), float(a[16])])  # step,Uy,Fy
    return np.asarray(rows)


def read_bd(out: Path, stem: str):
    p = out / f"z-BD-{stem}.csv"
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        hdr = next(f).strip().split(",")
        hdr = [h.strip() for h in hdr]
        for L in f:
            a = [x.strip() for x in L.split(",")]
            if len(a) < 8:
                continue
            rows.append([float(x) for x in a[:8]])
    arr = np.asarray(rows)
    # step,Uy,Fy,sigma,Ek,Es,Eg,E
    return hdr, arr


def list_frames(out, stem):
    fr = [(int(p.stem.rsplit("-", 1)[-1]), p) for p in out.glob(f"{stem}-dem-bonds-*.vtk")]
    fr.sort()
    return fr


def nearest_vtk(fr, step):
    s, p = min(fr, key=lambda x: abs(x[0] - step))
    return s, p, abs(s - step)


def read_bonds(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray([[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float)
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A, B = pts[0::2][:ncell], pts[1::2][:ncell]

    def scalar(name):
        k = next(m for m, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
        vals = []
        m = k + 2
        while m < len(txt) and len(vals) < ncell:
            if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
                break
            s = txt[m].strip()
            if s:
                vals.append(float(s))
            m += 1
        return np.asarray(vals[:ncell])

    br = scalar("broken").astype(int)
    try:
        fn = scalar("normal_force")
    except StopIteration:
        fn = np.zeros(ncell)
    # inventory other scalars
    names = [t.split()[1] for t in txt if t.startswith("SCALARS")]
    return A, B, br, fn, names


def pid_of(xyz):
    q = np.round(xyz * Q).astype(np.int64)
    return q[:, 0] * 1000003 + q[:, 1] * 1000033 + q[:, 2]


class UF:
    def __init__(self):
        self.p = {}

    def find(self, a):
        self.p.setdefault(a, a)
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def in_spec(mids):
    return (np.abs(mids[:, 0]) <= 0.012) & (np.abs(mids[:, 1]) <= RD * 1.05)


def endpoint_cc(A, B, mask):
    if not np.any(mask):
        return dict(n=0, span=0.0, poles=False, ncomp=0, n_lc=0)
    Aa, Bb = A[mask], B[mask]
    mids = 0.5 * (Aa + Bb)
    pa, pb = pid_of(Aa), pid_of(Bb)
    uf = UF()
    for a, b in zip(pa, pb):
        uf.union(int(a), int(b))
    groups = defaultdict(list)
    for i, a in enumerate(pa):
        groups[uf.find(int(a))].append(i)
    root = max(groups, key=lambda r: len(groups[r]))
    lc = mids[np.asarray(groups[root])]
    clip = in_spec(lc)
    if not np.any(clip):
        return dict(n=int(mask.sum()), span=0.0, poles=False, ncomp=len(groups), n_lc=len(groups[root]))
    ys = lc[clip, 1]
    span = float(ys.max() - ys.min())
    poles = bool(ys.max() >= POLE and ys.min() <= -POLE)
    return dict(
        n=int(mask.sum()),
        span=span,
        poles=poles,
        ncomp=len(groups),
        n_lc=len(groups[root]),
        span_pct=100 * span / H_SPEC,
    )


def midpoint_nn(mids, thresh, maxn=3500):
    mids = mids[in_spec(mids)]
    n = len(mids)
    if n == 0:
        return dict(n=0, span=0.0, poles=False, n_lc=0, span_pct=0.0)
    if n > maxn:
        rng = np.random.default_rng(0)
        mids = mids[rng.choice(n, maxn, replace=False)]
        n = len(mids)
    uf = UF()
    cell = max(thresh, 1e-6)
    buckets = defaultdict(list)
    for i, p in enumerate(mids):
        buckets[(int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)))].append(i)
    thr2 = thresh * thresh
    for (ix, iy), ids in list(buckets.items()):
        neigh = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                neigh.extend(buckets.get((ix + dx, iy + dy), []))
        for a in ids:
            for b in neigh:
                if b <= a:
                    continue
                d = mids[a] - mids[b]
                if d[0] * d[0] + d[1] * d[1] < thr2:
                    uf.union(a, b)
    groups = defaultdict(list)
    for i in range(n):
        groups[uf.find(i)].append(i)
    best = max(groups.values(), key=len)
    ys = mids[best, 1]
    span = float(ys.max() - ys.min())
    poles = bool(ys.max() >= POLE and ys.min() <= -POLE)
    return dict(
        n=n,
        n_lc=len(best),
        span=span,
        poles=poles,
        span_pct=100 * span / H_SPEC,
        ncomp=len(groups),
    )


def through_label(span_pct, poles, n_lc, n_pool):
    """Report detection under THIS criterion only."""
    if n_pool == 0 or n_lc < 10:
        return "no_cluster"
    if span_pct >= 75 and poles and n_lc >= max(30, 0.15 * n_pool):
        return "through_detected"
    if span_pct >= 55:
        return "suspected"
    if span_pct >= 25:
        return "local_cluster"
    return "scattered"


def inventory_fields(out, stem, fr):
    """One-shot field inventory for section-force feasibility."""
    vs, vp, _ = nearest_vtk(fr, fr[len(fr) // 2][0])
    A, B, br, fn, bond_names = read_bonds(vp)
    part = next(out.glob(f"{stem}-dem-particles-{vs}.vtk"), None)
    part_names = []
    if part:
        for L in part.open(encoding="utf-8", errors="ignore"):
            if L.startswith("SCALARS") or L.startswith("VECTORS"):
                part_names.append(L.split()[1] if L.startswith("SCALARS") else L.split()[1])
    stress = next(out.glob(f"{stem}-stress-{vs}.vtk"), None)
    stress_note = "present" if stress else "missing"
    # peek stress content
    stress_fields = []
    if stress:
        for L in stress.open(encoding="utf-8", errors="ignore"):
            if L.startswith(("SCALARS", "VECTORS", "CELL_DATA", "POINT_DATA")):
                stress_fields.append(L.strip())
                if len(stress_fields) > 12:
                    break
    return dict(
        bond_scalars=bond_names,
        particle_fields=part_names,
        stress_note=stress_note,
        stress_fields=stress_fields,
        has_tangential="shear" in " ".join(bond_names).lower() or "tangent" in " ".join(bond_names).lower(),
        has_contact_force=any("force" in x.lower() for x in part_names),
        has_only_bond_Fn=("normal_force" in bond_names and len(bond_names) <= 2),
    )


def corridor_Lmed(A, B, br, half_w):
    mids = 0.5 * (A + B)
    corr = (br > 0) & (np.abs(mids[:, 0]) < half_w)
    if not np.any(corr):
        return 0.002, corr, mids
    L = np.linalg.norm(A[corr] - B[corr], axis=1)
    return float(np.median(L)), corr, mids


def sensitivity_one(A, B, br, half_w, L_ref=None):
    """NN thresholds use (a) per-frame Lmed and (b) fixed L_ref if provided.

    L_ref: fixed reference length [m], typically peak-frame median at |x|<6mm.
    Endpoint-graph labels do not depend on L.
    """
    Lmed, corr, mids = corridor_Lmed(A, B, br, half_w)
    n_corr = int(corr.sum())
    ep = endpoint_cc(A, B, corr)
    ep_lab = through_label(ep.get("span_pct", 0), ep["poles"], ep["n_lc"], n_corr)
    rows = []
    modes = [("per_frame_Lmed", Lmed)]
    if L_ref is not None and L_ref > 0:
        modes.append(("fixed_Lref", float(L_ref)))
    for Lmode, Lbase in modes:
        for fac in LMED_FAC:
            nn = midpoint_nn(mids[corr], fac * Lbase)
            nn_lab = through_label(nn["span_pct"], nn["poles"], nn["n_lc"], n_corr)
            rows.append(
                dict(
                    half_w_mm=half_w * 1e3,
                    L_mode=Lmode,
                    Lbase_mm=Lbase * 1e3,
                    Lmed_frame_mm=Lmed * 1e3,
                    fac=fac,
                    n_corridor=n_corr,
                    ep_n_lc=ep["n_lc"],
                    ep_span_pct=round(ep.get("span_pct", 0), 1),
                    ep_poles=ep["poles"],
                    ep_label=ep_lab,
                    nn_n_lc=nn["n_lc"],
                    nn_span_pct=round(nn["span_pct"], 1),
                    nn_poles=nn["poles"],
                    nn_label=nn_lab,
                )
            )
    return Lmed, rows


def robust_summary(sens_rows):
    """Across all (w, fac): how many through_detected for ep vs nn."""
    ep_t = sum(1 for r in sens_rows if r["ep_label"] == "through_detected")
    nn_t = sum(1 for r in sens_rows if r["nn_label"] == "through_detected")
    ep_s = sum(1 for r in sens_rows if r["ep_label"] == "suspected")
    nn_s = sum(1 for r in sens_rows if r["nn_label"] == "through_detected" or r["nn_label"] == "suspected")
    labels_ep = {r["ep_label"] for r in sens_rows}
    labels_nn = {r["nn_label"] for r in sens_rows}
    # robust if agreement and not swinging through/not
    if ep_t == 0 and nn_t == 0:
        verdict = "under_all_tested_criteria_no_through_detected"
        robust = True
    elif ep_t > 0 and nn_t > 0 and ep_t == len(sens_rows) and nn_t == len(sens_rows):
        verdict = "through_detected_all_criteria"
        robust = True
    else:
        verdict = "connectivity_not_robust_criterion_sensitive"
        robust = False
    return dict(
        ep_through_count=ep_t,
        nn_through_count=nn_t,
        ep_suspected_count=ep_s,
        labels_ep=sorted(labels_ep),
        labels_nn=sorted(labels_nn),
        verdict=verdict,
        robust=robust,
        n_tests=len(sens_rows),
    )


def continuous_drop(tag, out, stem, fr, mon, lo, hi):
    """All VTK frames in [lo,hi]; track cluster merge proxy + Fy.

    n_corr / delta_n_corridor: count of broken midpoints currently inside |x|<6mm
      (can decrease when particles move out of corridor — NOT new-break count).
    n_broken_global: total broken=1 flags in VTK.
    n_new_breaks / n_heal: bond-index 0->1 / 1->0 between consecutive frames
      (requires stable LINES order / same ncell; no native bond ID in VTK).
    """
    frames = [(s, p) for s, p in fr if lo <= s <= hi]
    prev_ncomp = None
    prev_nlc = None
    prev_n_corr = None
    prev_n_glob = None
    prev_br = None
    rows = []
    for s, p in frames:
        i = int(np.argmin(np.abs(mon[:, 0] - s)))
        uy, fy = float(mon[i, 1]), float(mon[i, 2])
        A, B, br, fn, _ = read_bonds(p)
        mids = 0.5 * (A + B)
        corr = (br > 0) & (np.abs(mids[:, 0]) < 0.006)
        ep = endpoint_cc(A, B, corr)
        n_corr = int(corr.sum())
        n_glob = int((br > 0).sum())
        delta_n_corridor = None if prev_n_corr is None else n_corr - prev_n_corr
        delta_n_global_count = None if prev_n_glob is None else n_glob - prev_n_glob
        n_new = n_heal = None
        id_note = "missing_native_bond_ID"
        if prev_br is not None and len(prev_br) == len(br):
            # proxy persistent ID = cell index (stable ncell / write order)
            n_new = int(((br > 0) & (prev_br == 0)).sum())
            n_heal = int(((br == 0) & (prev_br > 0)).sum())
            id_note = "cell_index_proxy_same_ncell"
        elif prev_br is not None:
            id_note = "ncell_changed_new_break_unavailable"
        event = ""
        if prev_ncomp is not None:
            if ep["ncomp"] < prev_ncomp - 5 and ep["n_lc"] > prev_nlc + 20:
                event = "cluster_merge?"
            elif ep["ncomp"] > prev_ncomp + 5:
                event = "split_or_new_clusters?"
            elif abs(ep.get("span_pct", 0) - rows[-1]["span_pct"]) > 5:
                event = "span_jump"
        lab = through_label(ep.get("span_pct", 0), ep["poles"], ep["n_lc"], n_corr)
        rows.append(
            dict(
                case=tag,
                vtk_step=s,
                uy_mm=uy * 1e3,
                fy=fy,
                n_corr=n_corr,
                delta_n_corridor=delta_n_corridor if delta_n_corridor is not None else 0,
                n_broken_global=n_glob,
                delta_n_global_count=(
                    delta_n_global_count if delta_n_global_count is not None else 0
                ),
                n_new_breaks_cellproxy=n_new if n_new is not None else "",
                n_heal_cellproxy=n_heal if n_heal is not None else "",
                bond_id_note=id_note,
                n_lc=ep["n_lc"],
                ncomp=ep["ncomp"],
                span_pct=round(ep.get("span_pct", 0), 1),
                poles=ep["poles"],
                label=lab,
                event=event,
            )
        )
        prev_ncomp, prev_nlc = ep["ncomp"], ep["n_lc"]
        prev_n_corr, prev_n_glob, prev_br = n_corr, n_glob, br.copy()
    return rows, None


def plot_drop(tag, rows, path):
    if not rows:
        return
    step = np.array([r["vtk_step"] for r in rows]) / 1e6
    fig, ax = plt.subplots(4, 1, figsize=(8, 8.5), sharex=True)
    ax[0].plot(step, [r["fy"] for r in rows], "o-", ms=3)
    ax[0].set_ylabel("Fy (N)")
    ax[0].set_title(f"{tag} drop window (VTK dt~50k); corridor net != new breaks")
    ax[1].plot(step, [r["n_corr"] for r in rows], "o-", ms=3, label="n_corr |x|<6mm")
    ax[1].plot(
        step, [r["n_broken_global"] for r in rows], "s-", ms=3, label="n_broken_global"
    )
    ax[1].legend(fontsize=8)
    ax[1].set_ylabel("counts")
    # deltas
    dcorr = [r["delta_n_corridor"] for r in rows]
    dglob = [r["delta_n_global_count"] for r in rows]
    dnew = [
        r["n_new_breaks_cellproxy"] if r["n_new_breaks_cellproxy"] != "" else np.nan
        for r in rows
    ]
    ax[2].bar(step - 0.012, dcorr, width=0.02, label="delta_n_corridor (net)")
    ax[2].bar(step + 0.012, dglob, width=0.02, label="delta_n_global_count")
    ax[2].plot(step, dnew, "k.-", ms=4, label="n_new_breaks (cell proxy)")
    ax[2].axhline(0, color="k", lw=0.5)
    ax[2].legend(fontsize=7)
    ax[2].set_ylabel("frame deltas")
    ax[3].plot(step, [r["span_pct"] for r in rows], "o-", ms=3, label="span %H")
    ax[3].plot(step, [r["ncomp"] for r in rows], "s-", ms=3, label="ncomp")
    ax[3].legend(fontsize=8)
    ax[3].set_xlabel("step / 1e6")
    ax[3].set_ylabel("span / ncomp")
    for a in ax:
        a.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_energy(tag, bd, vtk_series, path):
    """vtk_series: list of (step, n_broken_global, n_new_or_None)."""
    fig, ax = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
    st = bd[:, 0] / 1e6
    ax[0].plot(st, bd[:, 2], lw=0.8)
    ax[0].set_ylabel("Fy (N)")
    ax[0].set_title(f"{tag} Fy / energy / global new breaks (not corridor net)")
    ax[1].plot(st, bd[:, 4], lw=0.8, label="Ek")
    ax[1].plot(st, bd[:, 5], lw=0.8, label="Es")
    ax[1].plot(st, bd[:, 7], lw=0.8, label="E", alpha=0.7)
    ax[1].legend(fontsize=8)
    ax[1].set_ylabel("energy (J)")
    if vtk_series:
        vs = np.array([x[0] for x in vtk_series])
        news = []
        prev = None
        for s, ng, nnew in vtk_series:
            if nnew is not None:
                news.append(nnew)
            elif prev is None:
                news.append(0)
            else:
                news.append(ng - prev)
            prev = ng
        ax[2].bar(vs / 1e6, news, width=0.04, color="#555555")
    ax[2].set_ylabel("n_new_breaks / VTK")
    ax[2].set_xlabel("step / 1e6")
    for a in ax:
        a.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sens_all = []
    drop_all = []
    conclusion = []
    inventory_notes = []

    for tag, cfg in CASES.items():
        print("=" * 68, tag)
        out, stem = cfg["out"], cfg["stem"]
        mon = read_mon(out / "zMonitor-Node-plate_top.csv")
        hdr, bd = read_bd(out, stem)
        fr = list_frames(out, stem)
        # VTK interval
        dts = sorted({fr[i][0] - fr[i - 1][0] for i in range(1, min(30, len(fr)))})
        print(f"  VTK step interval sample: {dts}; n_frames={len(fr)}")
        print(f"  BD header: {hdr}")

        inv = inventory_fields(out, stem, fr)
        inventory_notes.append((tag, inv))
        print(f"  bond scalars: {inv['bond_scalars']}")
        print(f"  particle fields: {inv['particle_fields']}")
        print(f"  stress: {inv['stress_note']} {inv['stress_fields'][:6]}")
        force_ok = inv["has_tangential"] and inv["has_contact_force"]
        force_stmt = (
            "section_force_reconstructible"
            if force_ok
            else "INSUFFICIENT_to_prove_load_path (bonds: broken+normal_force only; "
            "no tangential/contact/FEM traction for complete section resultant)"
        )
        print(f"  force: {force_stmt}")

        # --- sensitivity at key steps ---
        case_sens = []
        for req in cfg["sens_steps"]:
            vs, vp, dd = nearest_vtk(fr, req)
            A, B, br, fn, _ = read_bonds(vp)
            i = int(np.argmin(np.abs(mon[:, 0] - vs)))
            fy, uy = float(mon[i, 2]), float(mon[i, 1])
            print(f"\n  SENS vtk={vs} (req {req}, d={dd}) Fy={fy:.0f} Uy={uy*1e3:.2f}")
            step_rows = []
            Lmed_ref = None
            for w in HALF_W:
                Lmed, rows = sensitivity_one(A, B, br, w)
                if w == 0.006:
                    Lmed_ref = Lmed
                for r in rows:
                    r.update(case=tag, vtk_step=vs, fy=fy, uy_mm=uy * 1e3)
                    sens_all.append(r)
                    step_rows.append(r)
                # print summary for w at fac=2.0
                r2 = [r for r in rows if r["fac"] == 2.0][0]
                print(
                    f"    |x|<{w*1e3:.0f}mm Lmed={Lmed*1e3:.3f}mm | "
                    f"EP {r2['ep_label']} span={r2['ep_span_pct']}% poles={r2['ep_poles']} | "
                    f"NN@2L {r2['nn_label']} span={r2['nn_span_pct']}% poles={r2['nn_poles']}"
                )
            rob = robust_summary(step_rows)
            print(f"    robust? {rob['robust']} verdict={rob['verdict']}")
            case_sens.append((vs, fy, uy, Lmed_ref, rob, step_rows))

        # --- continuous drop ---
        if cfg["drop_lo"] is not None:
            drows, _ = continuous_drop(
                tag, out, stem, fr, mon, cfg["drop_lo"], cfg["drop_hi"]
            )
            drop_all.extend(drows)
            plot_drop(tag, drows, OUT / f"{tag}_drop_window.png")
            # sync note
            fy_arr = np.array([r["fy"] for r in drows])
            imax = int(np.argmax(fy_arr)) if len(fy_arr) else 0
            imin_after = imax + int(np.argmin(fy_arr[imax:])) if len(fy_arr) > imax else imax
            print(
                f"\n  DROP window VTK frames={len(drows)} "
                f"Fy {drows[0]['fy']:.0f}->{drows[-1]['fy']:.0f} | "
                f"span% {drows[0]['span_pct']}->{drows[-1]['span_pct']} | "
                f"n_lc {drows[0]['n_lc']}->{drows[-1]['n_lc']}"
            )
            events = [r for r in drows if r["event"]]
            print(f"  morph events: {len(events)} flagged")
            for r in events[:8]:
                print(
                    f"    step={r['vtk_step']} {r['event']} Fy={r['fy']:.0f} "
                    f"dN={r['dN']} span={r['span_pct']} ncomp={r['ncomp']}"
                )
            # time resolution: monitor denser than VTK
            drop_note = (
                f"VTK_dt~50000 steps (~0.03mm |Uy| at vy=0.05); "
                f"cannot resolve sub-50k order of crack vs Fy; "
                f"Fy from monitor nearest-matched to VTK step"
            )
        else:
            drows = []
            drop_note = "no dedicated drop window (5MPa continuous soften)"

        # --- energy align: broken count on all VTK (expensive) — subsample every frame in window + sens ---
        need_steps = set(cfg["sens_steps"])
        if cfg["drop_lo"] is not None:
            need_steps |= {s for s, _ in fr if cfg["drop_lo"] <= s <= cfg["drop_hi"]}
        # also every 500k for overview
        need_steps |= {s for s, _ in fr if s % 500000 == 0}
        vtk_n = []
        cache = {}
        for s, p in fr:
            if s not in need_steps and s % 500000 != 0:
                continue
            A, B, br, fn, _ = read_bonds(p)
            n = int((br > 0).sum())
            vtk_n.append((s, n))
            cache[s] = n
        vtk_n.sort()
        # build dN series for plot: use all frames by reading only broken count faster?
        # For energy plot use 500k + drop window already in vtk_n
        plot_energy(tag, bd, vtk_n, OUT / f"{tag}_Fy_Ek_dN.png")

        # Ek change around global peak / drop
        g = int(np.argmax(np.abs(bd[:, 2])))
        # find soft-ish: Fy < 0.25 peak after peak
        peak_fy = abs(bd[g, 2])
        soft_i = None
        for i in range(g, len(bd)):
            if abs(bd[i, 2]) < 0.25 * peak_fy:
                soft_i = i
                break
        ek_peak = bd[g, 4]
        ek_soft = bd[soft_i, 4] if soft_i is not None else np.nan
        # max Ek after peak
        ek_max_post = float(np.max(bd[g:, 4])) if g < len(bd) - 1 else ek_peak
        fy_at_ekmax = float(bd[g + int(np.argmax(bd[g:, 4])), 2]) if g < len(bd) - 1 else bd[g, 2]

        # synthesize case conclusion row from last sens (global-ish) + drop
        # pick peak sens step
        peak_vs = cfg["sens_steps"][0] if tag != "15MPa" else 7600000
        if tag == "15MPa":
            peak_vs = 7600000
        elif tag == "10MPa":
            peak_vs = 4200000
        else:
            peak_vs = 3400000
        peak_block = [x for x in case_sens if abs(x[0] - peak_vs) < 50000]
        if not peak_block:
            peak_block = [case_sens[0]]
        _, _, _, Lmed_ref, rob_peak, _ = peak_block[0]

        # drop window robust from last frames in drows
        if drows:
            drop_through = any(r["label"] == "through_detected" for r in drows)
            drop_span0, drop_span1 = drows[0]["span_pct"], drows[-1]["span_pct"]
            # check if span jump sync with fy drop
            fy0, fy1 = drows[0]["fy"], drows[-1]["fy"]
            # largest fy drop between consecutive VTK
            dfy = [drows[i]["fy"] - drows[i + 1]["fy"] for i in range(len(drows) - 1)]
            i_drop = int(np.argmax(dfy)) if dfy else 0
            sync = (
                f"largest_Fy_drop_between_VTK {drows[i_drop]['vtk_step']}->"
                f"{drows[i_drop+1]['vtk_step']}: dFy={dfy[i_drop]:.0f}N; "
                f"dN={drows[i_drop+1]['dN']}, d_span={drows[i_drop+1]['span_pct']-drows[i_drop]['span_pct']:.1f}%H, "
                f"event={drows[i_drop+1]['event'] or 'none'}"
            )
        else:
            drop_through = False
            drop_span0 = drop_span1 = None
            sync = "n/a"
            fy0 = fy1 = None

        conclusion.append(
            dict(
                case=tag,
                Lmed_def="median length of broken bonds inside corridor |x|<w at that frame",
                Lmed_mm_at_peak_w6=round((Lmed_ref or 0) * 1e3, 4),
                corridor_def="half-width: keep bonds with |x|<w; w tested 3/6/9 mm",
                peak_connectivity_verdict=rob_peak["verdict"],
                peak_robust=rob_peak["robust"],
                peak_ep_labels=",".join(rob_peak["labels_ep"]),
                peak_nn_labels=",".join(rob_peak["labels_nn"]),
                drop_window=f"{cfg['drop_lo']}-{cfg['drop_hi']}" if cfg["drop_lo"] else "n/a",
                drop_any_through_detected=drop_through,
                drop_span_pct_start=drop_span0,
                drop_span_pct_end=drop_span1,
                drop_Fy_start=fy0,
                drop_Fy_end=fy1,
                drop_sync_note=sync,
                vtk_time_resolution=drop_note,
                section_force=force_stmt,
                Ek_at_global_peak=float(ek_peak),
                Ek_max_after_peak=ek_max_post,
                Fy_at_Ek_max_post=fy_at_ekmax,
                Ek_at_soft=float(ek_soft) if soft_i is not None else None,
                energy_fields="BD: Ek, Es, Eg, E (symbols as in file; Es~strain/bond?, Eg~grav?, E=total-like)",
                direct_vs_inference=(
                    "DIRECT: VTK broken geometry + BD Fy/Ek series + sensitivity labels. "
                    "INFERENCE ONLY: residual load path; that drop is caused by through-crack; "
                    "quasi-static vs dynamic completeness."
                ),
            )
        )

    # write tables
    sens_csv = OUT / "sensitivity_table.csv"
    if sens_all:
        with sens_csv.open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(sens_all[0].keys()))
            w.writeheader()
            w.writerows(sens_all)
    drop_csv = OUT / "drop_window_frames.csv"
    if drop_all:
        with drop_csv.open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(drop_all[0].keys()))
            w.writeheader()
            w.writerows(drop_all)
    conc_csv = OUT / "review_conclusion.csv"
    with conc_csv.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(conclusion[0].keys()))
        w.writeheader()
        w.writerows(conclusion)

    # compact overlay Fy for 3 cases already elsewhere; print conclusion
    print("\n" + "=" * 68)
    print("REVIEW CONCLUSION")
    for c in conclusion:
        print(f"\n[{c['case']}]")
        print(f"  Lmed(peak,|x|<6mm)={c['Lmed_mm_at_peak_w6']} mm; corridor=half-width |x|<w")
        print(f"  peak connectivity: {c['peak_connectivity_verdict']} robust={c['peak_robust']}")
        print(f"    EP labels={c['peak_ep_labels']} | NN labels={c['peak_nn_labels']}")
        print(f"  drop: {c['drop_window']} through_any={c['drop_any_through_detected']} "
              f"span {c['drop_span_pct_start']}->{c['drop_span_pct_end']} "
              f"Fy {c['drop_Fy_start']}->{c['drop_Fy_end']}")
        print(f"  sync: {c['drop_sync_note']}")
        print(f"  time: {c['vtk_time_resolution']}")
        print(f"  section: {c['section_force']}")
        print(
            f"  Ek peak={c['Ek_at_global_peak']:.3e} max_post={c['Ek_max_after_peak']:.3e} "
            f"soft={c['Ek_at_soft']}"
        )
        print(f"  evidence: {c['direct_vs_inference']}")
    print(f"\nOUT: {OUT}")
    print(f"  {sens_csv.name}, {drop_csv.name}, {conc_csv.name}")


if __name__ == "__main__":
    main()
