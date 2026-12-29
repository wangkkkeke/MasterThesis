# -*- coding: utf-8 -*-
"""Revision pass on directed review (read-only post-process).

Fixes:
  - delta_n_corridor = corridor occupancy net change (NOT new breaks)
  - n_new_breaks via cell-index proxy when ncell stable (no native bond ID)
  - sensitivity: per-frame Lmed AND fixed L_ref from peak |x|<6mm
Keeps: no-through-detected / insufficient section-force wording.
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
POLE = RD - 0.003 - 0.0015
LMED_FAC = (1.0, 1.5, 2.0, 2.5, 3.0)
HALF_W = (0.003, 0.006, 0.009)

CASES = {
    "5MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050",
        stem="12brazil_vstrip_arc_lscirc_r050",
        peak_req=3400000,
        sens_steps=[3400000, 4200000, 5700000],
        drop_lo=None,
        drop_hi=None,
    ),
    "10MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        peak_req=4200000,
        sens_steps=[4200000, 5000000, 6650000, 7200000, 7300000],
        drop_lo=6650000,
        drop_hi=7300000,
    ),
    "15MPa": dict(
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        peak_req=7600000,
        sens_steps=[4200000, 6650000, 7600000, 8250000, 8650000],
        drop_lo=7600000,
        drop_hi=8650000,
    ),
}


def read_mon(p):
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        next(f)
        for L in f:
            a = L.split(",")
            if len(a) >= 17:
                rows.append([float(a[0]), float(a[4]), float(a[16])])
    return np.asarray(rows)


def read_bd(out, stem):
    p = out / f"z-BD-{stem}.csv"
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        hdr = [h.strip() for h in next(f).split(",")]
        for L in f:
            a = [x.strip() for x in L.split(",")]
            if len(a) >= 8:
                rows.append([float(x) for x in a[:8]])
    return hdr, np.asarray(rows)


def list_frames(out, stem):
    fr = [(int(p.stem.rsplit("-", 1)[-1]), p) for p in out.glob(f"{stem}-dem-bonds-*.vtk")]
    return sorted(fr)


def nearest_vtk(fr, step):
    s, p = min(fr, key=lambda x: abs(x[0] - step))
    return s, p, abs(s - step)


def read_bonds(path):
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
    names = [t.split()[1] for t in txt if t.startswith("SCALARS")]
    return A, B, br, names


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
        return dict(n_lc=0, span_pct=0.0, poles=False, ncomp=0)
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
        return dict(n_lc=len(groups[root]), span_pct=0.0, poles=False, ncomp=len(groups))
    ys = lc[clip, 1]
    span = float(ys.max() - ys.min())
    poles = bool(ys.max() >= POLE and ys.min() <= -POLE)
    return dict(
        n_lc=len(groups[root]),
        span_pct=100 * span / H_SPEC,
        poles=poles,
        ncomp=len(groups),
    )


def midpoint_nn(mids, thresh, maxn=3500):
    mids = mids[in_spec(mids)]
    n = len(mids)
    if n == 0:
        return dict(n_lc=0, span_pct=0.0, poles=False)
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
    return dict(n_lc=len(best), span_pct=100 * span / H_SPEC, poles=poles)


def through_label(span_pct, poles, n_lc, n_pool):
    if n_pool == 0 or n_lc < 10:
        return "no_cluster"
    if span_pct >= 75 and poles and n_lc >= max(30, 0.15 * n_pool):
        return "through_detected"
    if span_pct >= 55:
        return "suspected"
    if span_pct >= 25:
        return "local_cluster"
    return "scattered"


def corridor_Lmed(A, B, br, half_w):
    mids = 0.5 * (A + B)
    corr = (br > 0) & (np.abs(mids[:, 0]) < half_w)
    if not np.any(corr):
        return 0.002, corr, mids
    return float(np.median(np.linalg.norm(A[corr] - B[corr], axis=1))), corr, mids


def sens_rows(A, B, br, half_w, L_ref):
    Lmed, corr, mids = corridor_Lmed(A, B, br, half_w)
    n_corr = int(corr.sum())
    ep = endpoint_cc(A, B, corr)
    ep_lab = through_label(ep["span_pct"], ep["poles"], ep["n_lc"], n_corr)
    out = []
    for Lmode, Lbase in (("per_frame_Lmed", Lmed), ("fixed_Lref", L_ref)):
        for fac in LMED_FAC:
            nn = midpoint_nn(mids[corr], fac * Lbase)
            out.append(
                dict(
                    half_w_mm=half_w * 1e3,
                    L_mode=Lmode,
                    Lbase_mm=Lbase * 1e3,
                    Lmed_frame_mm=Lmed * 1e3,
                    fac=fac,
                    n_corridor=n_corr,
                    ep_label=ep_lab,
                    ep_span_pct=round(ep["span_pct"], 1),
                    ep_poles=ep["poles"],
                    nn_label=through_label(nn["span_pct"], nn["poles"], nn["n_lc"], n_corr),
                    nn_span_pct=round(nn["span_pct"], 1),
                    nn_poles=nn["poles"],
                )
            )
    return Lmed, out


def robust_summary(rows):
    ep_t = sum(1 for r in rows if r["ep_label"] == "through_detected")
    nn_t = sum(1 for r in rows if r["nn_label"] == "through_detected")
    if ep_t == 0 and nn_t == 0:
        return True, "under_all_tested_criteria_no_through_detected", sorted({r["ep_label"] for r in rows}), sorted({r["nn_label"] for r in rows})
    if ep_t == len(rows) and nn_t == len(rows):
        return True, "through_detected_all_criteria", sorted({r["ep_label"] for r in rows}), sorted({r["nn_label"] for r in rows})
    return False, "connectivity_not_robust_criterion_sensitive", sorted({r["ep_label"] for r in rows}), sorted({r["nn_label"] for r in rows})


def drop_window(tag, fr, mon, lo, hi):
    frames = [(s, p) for s, p in fr if lo <= s <= hi]
    prev_corr = prev_glob = prev_br = prev_ncomp = prev_nlc = None
    rows = []
    for s, p in frames:
        i = int(np.argmin(np.abs(mon[:, 0] - s)))
        uy, fy = float(mon[i, 1]), float(mon[i, 2])
        A, B, br, _ = read_bonds(p)
        mids = 0.5 * (A + B)
        corr = (br > 0) & (np.abs(mids[:, 0]) < 0.006)
        ep = endpoint_cc(A, B, corr)
        n_corr = int(corr.sum())
        n_glob = int((br > 0).sum())
        dcorr = 0 if prev_corr is None else n_corr - prev_corr
        dglob = 0 if prev_glob is None else n_glob - prev_glob
        n_new = n_heal = ""
        id_note = "first_frame_or_missing"
        if prev_br is not None and len(prev_br) == len(br):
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
            elif rows and abs(ep["span_pct"] - rows[-1]["span_pct"]) > 5:
                event = "span_jump"
        rows.append(
            dict(
                case=tag,
                vtk_step=s,
                uy_mm=uy * 1e3,
                fy=fy,
                n_corr=n_corr,
                delta_n_corridor=dcorr,
                n_broken_global=n_glob,
                delta_n_global_count=dglob,
                n_new_breaks_cellproxy=n_new,
                n_heal_cellproxy=n_heal,
                bond_id_note=id_note,
                n_lc=ep["n_lc"],
                ncomp=ep["ncomp"],
                span_pct=round(ep["span_pct"], 1),
                poles=ep["poles"],
                label=through_label(ep["span_pct"], ep["poles"], ep["n_lc"], n_corr),
                event=event,
            )
        )
        prev_corr, prev_glob, prev_br = n_corr, n_glob, br.copy()
        prev_ncomp, prev_nlc = ep["ncomp"], ep["n_lc"]
    return rows


def plot_drop(tag, rows, path):
    step = np.array([r["vtk_step"] for r in rows]) / 1e6
    fig, ax = plt.subplots(4, 1, figsize=(8, 8.5), sharex=True)
    ax[0].plot(step, [r["fy"] for r in rows], "o-", ms=3)
    ax[0].set_ylabel("Fy (N)")
    ax[0].set_title(f"{tag}: delta_n_corridor = occupancy net (not new breaks)")
    ax[1].plot(step, [r["n_corr"] for r in rows], "o-", ms=3, label="n_corr |x|<6mm")
    ax[1].plot(step, [r["n_broken_global"] for r in rows], "s-", ms=3, label="n_broken_global")
    ax[1].legend(fontsize=8)
    ax[1].set_ylabel("counts")
    dcorr = [r["delta_n_corridor"] for r in rows]
    dglob = [r["delta_n_global_count"] for r in rows]
    dnew = [r["n_new_breaks_cellproxy"] if r["n_new_breaks_cellproxy"] != "" else np.nan for r in rows]
    ax[2].bar(step - 0.012, dcorr, width=0.02, label="delta_n_corridor")
    ax[2].bar(step + 0.012, dglob, width=0.02, label="delta_n_global_count")
    ax[2].plot(step, dnew, "k.-", ms=4, label="n_new_breaks (cell proxy)")
    ax[2].axhline(0, color="k", lw=0.5)
    ax[2].legend(fontsize=7)
    ax[2].set_ylabel("frame deltas")
    ax[3].plot(step, [r["span_pct"] for r in rows], "o-", ms=3, label="span %H")
    ax[3].plot(step, [r["ncomp"] for r in rows], "s-", ms=3, label="ncomp")
    ax[3].legend(fontsize=8)
    ax[3].set_xlabel("step / 1e6")
    for a in ax:
        a.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_energy(tag, bd, series, path):
    fig, ax = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
    st = bd[:, 0] / 1e6
    ax[0].plot(st, bd[:, 2], lw=0.8)
    ax[0].set_ylabel("Fy (N)")
    ax[0].set_title(f"{tag}: Fy / energy / n_new_breaks (not corridor net)")
    ax[1].plot(st, bd[:, 4], lw=0.8, label="Ek")
    ax[1].plot(st, bd[:, 5], lw=0.8, label="Es")
    ax[1].plot(st, bd[:, 7], lw=0.8, label="E", alpha=0.7)
    ax[1].legend(fontsize=8)
    ax[1].set_ylabel("energy (J)")
    if series:
        vs = np.array([x[0] for x in series]) / 1e6
        news = [0 if x[2] is None else x[2] for x in series]
        ax[2].bar(vs, news, width=0.04, color="#555555")
    ax[2].set_ylabel("n_new_breaks / VTK")
    ax[2].set_xlabel("step / 1e6")
    for a in ax:
        a.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sens_all, drop_all, conclusion = [], [], []
    force_stmt = (
        "INSUFFICIENT_to_prove_load_path (bonds: broken+normal_force only; "
        "no tangential/contact/FEM traction for complete section resultant)"
    )

    for tag, cfg in CASES.items():
        print("=" * 68, tag)
        out, stem = cfg["out"], cfg["stem"]
        mon = read_mon(out / "zMonitor-Node-plate_top.csv")
        hdr, bd = read_bd(out, stem)
        fr = list_frames(out, stem)
        print(f"  BD {hdr}; VTK n={len(fr)}")

        pvs, pvp, _ = nearest_vtk(fr, cfg["peak_req"])
        PA, PB, Pbr, _ = read_bonds(pvp)
        L_ref, _, _ = corridor_Lmed(PA, PB, Pbr, 0.006)
        print(f"  fixed L_ref @vtk{pvs} |x|<6mm = {L_ref*1e3:.4f} mm")

        case_sens = []
        for req in cfg["sens_steps"]:
            vs, vp, dd = nearest_vtk(fr, req)
            A, B, br, _ = read_bonds(vp)
            i = int(np.argmin(np.abs(mon[:, 0] - vs)))
            fy, uy = float(mon[i, 2]), float(mon[i, 1])
            print(f"\n  SENS vtk={vs} d={dd} Fy={fy:.0f}")
            step_rows = []
            for w in HALF_W:
                Lmed, rows = sens_rows(A, B, br, w, L_ref)
                for r in rows:
                    r.update(case=tag, vtk_step=vs, fy=fy, uy_mm=uy * 1e3, L_ref_mm=L_ref * 1e3)
                    sens_all.append(r)
                    step_rows.append(r)
                rpf = [r for r in rows if r["fac"] == 2.0 and r["L_mode"] == "per_frame_Lmed"][0]
                rfx = [r for r in rows if r["fac"] == 2.0 and r["L_mode"] == "fixed_Lref"][0]
                print(
                    f"    |x|<{w*1e3:.0f} Lmed={Lmed*1e3:.3f} EP={rpf['ep_label']} "
                    f"NN_pf={rpf['nn_label']}:{rpf['nn_span_pct']}% "
                    f"NN_fix={rfx['nn_label']}:{rfx['nn_span_pct']}%"
                )
            rob, verd, lep, lnn = robust_summary(step_rows)
            print(f"    robust={rob} {verd}")
            case_sens.append((vs, rob, verd, lep, lnn))

        if cfg["drop_lo"] is not None:
            drows = drop_window(tag, fr, mon, cfg["drop_lo"], cfg["drop_hi"])
            drop_all.extend(drows)
            plot_drop(tag, drows, OUT / f"{tag}_drop_window.png")
            dfy = [drows[i]["fy"] - drows[i + 1]["fy"] for i in range(len(drows) - 1)]
            i_drop = int(np.argmax(dfy))
            r0, r1 = drows[i_drop], drows[i_drop + 1]
            print(
                f"\n  DROP Fy {drows[0]['fy']:.0f}->{drows[-1]['fy']:.0f} "
                f"glob {drows[0]['n_broken_global']}->{drows[-1]['n_broken_global']}"
            )
            print(
                f"  steepest {r0['vtk_step']}->{r1['vtk_step']} dFy={dfy[i_drop]:.0f} "
                f"delta_n_corridor={r1['delta_n_corridor']} "
                f"n_new={r1['n_new_breaks_cellproxy']} dglob={r1['delta_n_global_count']}"
            )
            sum_new = sum(int(r["n_new_breaks_cellproxy"]) for r in drows[1:] if r["n_new_breaks_cellproxy"] != "")
            sum_dcorr = sum(r["delta_n_corridor"] for r in drows[1:])
            sync = (
                f"largest_Fy_drop {r0['vtk_step']}->{r1['vtk_step']}: dFy={dfy[i_drop]:.0f}N; "
                f"delta_n_corridor={r1['delta_n_corridor']}; "
                f"delta_n_global_count={r1['delta_n_global_count']}; "
                f"n_new_breaks_cellproxy={r1['n_new_breaks_cellproxy']}; "
                f"d_span={r1['span_pct']-r0['span_pct']:.1f}%H"
            )
            break_note = (
                f"drop_window sum n_new_breaks_cellproxy={sum_new}; "
                f"sum delta_n_corridor={sum_dcorr} (occupancy net, may be negative); "
                f"no native bond ID — cell-index proxy when ncell stable"
            )
            drop_through = any(r["label"] == "through_detected" for r in drows)
            fy0, fy1 = drows[0]["fy"], drows[-1]["fy"]
            sp0, sp1 = drows[0]["span_pct"], drows[-1]["span_pct"]
            drop_win = f"{cfg['drop_lo']}-{cfg['drop_hi']}"
        else:
            drows = []
            sync = break_note = "n/a"
            drop_through = False
            fy0 = fy1 = sp0 = sp1 = None
            drop_win = "n/a"

        # energy series
        need = set(cfg["sens_steps"])
        if cfg["drop_lo"]:
            need |= {s for s, _ in fr if cfg["drop_lo"] <= s <= cfg["drop_hi"]}
        need |= {s for s, _ in fr if s % 500000 == 0}
        series, prev_br = [], None
        for s, p in fr:
            if s not in need:
                continue
            A, B, br, _ = read_bonds(p)
            n = int((br > 0).sum())
            n_new = None
            if prev_br is not None and len(prev_br) == len(br):
                n_new = int(((br > 0) & (prev_br == 0)).sum())
            series.append((s, n, n_new))
            prev_br = br.copy()
        plot_energy(tag, bd, series, OUT / f"{tag}_Fy_Ek_dN.png")

        g = int(np.argmax(np.abs(bd[:, 2])))
        peak_fy = abs(bd[g, 2])
        soft_i = next((i for i in range(g, len(bd)) if abs(bd[i, 2]) < 0.25 * peak_fy), None)
        ek_peak = float(bd[g, 4])
        ek_max_post = float(np.max(bd[g:, 4]))
        ek_soft = float(bd[soft_i, 4]) if soft_i is not None else None
        fy_ekmax = float(bd[g + int(np.argmax(bd[g:, 4])), 2])

        peak_block = [x for x in case_sens if abs(x[0] - pvs) < 50000] or [case_sens[0]]
        _, rob, verd, lep, lnn = peak_block[0]

        conclusion.append(
            dict(
                case=tag,
                L_ref_mm_peak_w6=round(L_ref * 1e3, 4),
                Lmed_def="per_frame_Lmed=median broken length in corridor at that VTK; fixed_Lref=peak |x|<6mm median reused",
                corridor_def="half-width |x|<w; w=3/6/9 mm",
                peak_connectivity_verdict=verd,
                peak_robust=rob,
                peak_ep_labels=",".join(lep),
                peak_nn_labels=",".join(lnn),
                drop_window=drop_win,
                drop_any_through_detected=drop_through,
                drop_span_pct_start=sp0,
                drop_span_pct_end=sp1,
                drop_Fy_start=fy0,
                drop_Fy_end=fy1,
                drop_sync_note=sync,
                break_count_note=break_note,
                delta_n_corridor_meaning="net change of broken midpoints currently inside |x|<6mm; can decrease if midpoints leave corridor; NOT new-break count",
                section_force=force_stmt,
                Ek_at_global_peak=ek_peak,
                Ek_max_after_peak=ek_max_post,
                Fy_at_Ek_max_post=fy_ekmax,
                Ek_at_soft=ek_soft,
                energy_note="Ek rise near 10/15 drop supports dynamic participation; NOT proof whole process non-quasistatic; 5MPa Ek_max timing may differ from sharpest Fy drop",
                direct_vs_inference=(
                    "DIRECT: under tested criteria no through at peaks; "
                    "delta_n_corridor occupancy net; n_new_breaks cell-index proxy. "
                    "NOT proven: physical absence of through crack; section force path; "
                    "that drop is caused by through-crack."
                ),
            )
        )

    with (OUT / "sensitivity_table.csv").open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(sens_all[0].keys()))
        w.writeheader()
        w.writerows(sens_all)
    if drop_all:
        with (OUT / "drop_window_frames.csv").open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=list(drop_all[0].keys()))
            w.writeheader()
            w.writerows(drop_all)
    with (OUT / "review_conclusion.csv").open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(conclusion[0].keys()))
        w.writeheader()
        w.writerows(conclusion)

    print("\n" + "=" * 68)
    print("REVISED CONCLUSION")
    for c in conclusion:
        print(f"\n[{c['case']}] L_ref={c['L_ref_mm_peak_w6']}mm robust={c['peak_robust']} {c['peak_connectivity_verdict']}")
        print(f"  drop: {c['drop_sync_note']}")
        print(f"  breaks: {c['break_count_note']}")
        print(f"  section: {c['section_force']}")
        print(f"  Ek peak={c['Ek_at_global_peak']:.3e} max_post={c['Ek_max_after_peak']:.3e}")
    print(f"\nOUT {OUT}")


if __name__ == "__main__":
    main()
