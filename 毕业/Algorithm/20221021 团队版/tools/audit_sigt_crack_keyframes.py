# -*- coding: utf-8 -*-
"""Focused key-frame crack audit for 5/10/15 MPa (read-only).

Improvements vs noisy full peak scan:
  - only curated CSV-aligned key frames
  - span / pole-touch clipped to specimen |y|<=Rd*1.05, |x|<=xin+2mm
  - main-crack CC built from center+mid broken bonds only (splitting band)
  - full particle-graph CC also reported
  - zone % always / N_broken (mutex: contact > interface > center > mid)
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
OUTFIG = ROOT / "figures" / "brazil_sigt_crack_audit"
OUTCSV = OUTFIG / "conclusion_table.csv"

RD, XIN, H_C, W_I, X_C = 0.0255, 0.00975, 0.003, 0.002, 0.003
H_SPEC = 2.0 * RD
Q = 1e7

# curated: (tag, out_dir, stem, [(req_step, role), ...])
CASES = [
    (
        "5MPa",
        DEM / "out-12brazil_vstrip_arc_lscirc_r050",
        "12brazil_vstrip_arc_lscirc_r050",
        [
            (3404200, "global_peak"),
            (3600000, "postpeak_drop"),
            (4200000, "mid_softening"),
            (5000000, "near_soft"),
            (5700000, "soft"),
        ],
    ),
    (
        "10MPa",
        DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        "12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        [
            (4177600, "global_peak"),
            (5000000, "plateau_mid"),
            (6666600, "plateau_end"),
            (7208000, "fast_drop"),
            (7312600, "soft"),
        ],
    ),
    (
        "15MPa",
        DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        "12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        [
            (4215000, "local_peak1"),
            (5000000, "reload_mid"),
            (6666600, "reload_4mm"),
            (7584400, "global_peak"),
            (8260000, "postpeak"),
            (8648800, "soft"),
        ],
    ),
]


def read_mon(p: Path) -> np.ndarray:
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        next(f)
        for L in f:
            a = L.split(",")
            if len(a) < 17:
                continue
            rows.append(
                [float(a[0]), float(a[2]), float(a[4]), float(a[8]), float(a[16])]
            )
    return np.asarray(rows)


def nearest_mon(mon, step):
    i = int(np.argmin(np.abs(mon[:, 0] - step)))
    return i, mon[i]


def list_frames(out, stem):
    fr = []
    for p in out.glob(f"{stem}-dem-bonds-*.vtk"):
        fr.append((int(p.stem.rsplit("-", 1)[-1]), p))
    fr.sort()
    return fr


def nearest_vtk(fr, step):
    s, p = min(fr, key=lambda x: abs(x[0] - step))
    return s, p, abs(s - step)


def read_bonds(path: Path):
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray(
        [[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]], float
    )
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

    broken = scalar("broken").astype(int)
    try:
        fn = scalar("normal_force")
    except StopIteration:
        fn = np.zeros(ncell)
    return A, B, broken, fn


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


def zone_masks(mids):
    ax, ay = np.abs(mids[:, 0]), np.abs(mids[:, 1])
    contact = ay > (RD - H_C)
    interface = (~contact) & (ax > (XIN - W_I))
    rest = (~contact) & (~interface)
    center = rest & (ax < X_C)
    mid = rest & (ax >= X_C)
    return dict(contact=contact, interface=interface, center=center, mid=mid)


def in_specimen(mids):
    return (np.abs(mids[:, 0]) <= (XIN + 0.002)) & (np.abs(mids[:, 1]) <= (RD * 1.05))


def largest_cc(A, B, mask):
    """Particle-endpoint CC on bonds where mask True. Returns lc bond-local idx, mids, span clipped."""
    if not np.any(mask):
        return np.zeros(0, int), np.zeros((0, 3)), 0.0, False, 0
    Aa, Bb = A[mask], B[mask]
    mids = 0.5 * (Aa + Bb)
    pa, pb = pid_of(Aa), pid_of(Bb)
    uf = UF()
    for a, b in zip(pa, pb):
        uf.union(int(a), int(b))
    groups = defaultdict(list)
    for i, (a, b) in enumerate(zip(pa, pb)):
        groups[uf.find(int(a))].append(i)
    root = max(groups, key=lambda r: len(groups[r]))
    idx = np.asarray(groups[root], int)
    lc = mids[idx]
    clip = in_specimen(lc)
    if not np.any(clip):
        return idx, lc, 0.0, False, len(groups)
    ys = lc[clip, 1]
    span = float(ys.max() - ys.min())
    # pole touch within clipped set
    poles = (ys.max() >= (RD - H_C - 0.0015)) and (ys.min() <= -(RD - H_C - 0.0015))
    return idx, lc, span, poles, len(groups)


def nn_span(mids, thresh):
    mids = mids[in_specimen(mids)]
    n = len(mids)
    if n == 0:
        return 0, 0.0
    if n > 3500:
        rng = np.random.default_rng(0)
        mids = mids[rng.choice(n, 3500, replace=False)]
        n = len(mids)
    uf = UF()
    cell = max(thresh, 1e-6)
    buckets = defaultdict(list)
    for i, p in enumerate(mids):
        buckets[(int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)))].append(i)
    thr2 = thresh * thresh
    for (ix, iy), ids in buckets.items():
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
    return len(best), float(ys.max() - ys.min())


def conn_label(span_ratio, n_lc, n_band, poles):
    if n_band == 0:
        return "no_break"
    if n_lc < 15 or span_ratio < 0.25:
        return "scattered"
    if span_ratio < 0.55:
        return "local_cluster"
    if span_ratio >= 0.75 and poles and n_lc >= max(40, 0.20 * n_band):
        return "through_verified"
    if span_ratio >= 0.55:
        return "through_suspected"
    return "local_cluster"


def analyze(path, prev_n=0):
    A, B, broken, fn = read_bonds(path)
    br = broken > 0
    mids = 0.5 * (A + B)
    m_br = mids[br]
    z = zone_masks(m_br)
    N = int(br.sum())
    zc = {k: int(z[k].sum()) for k in z}
    zc["N"] = N
    for k in list(z):
        zc[f"{k}_pct"] = 100.0 * zc[k] / N if N else 0.0

    # main-crack corridor: |x|<6mm (classic Brazil tensile band), includes near-pole
    # contact bonds that sit on the load axis — NOT the mutex mid/center-only set
    corridor = np.zeros(len(broken), dtype=bool)
    if N:
        br_idx = np.flatnonzero(br)
        corr_local = np.abs(m_br[:, 0]) < 0.006
        corridor[br_idx[corr_local]] = True
    band = corridor
    n_band = int(band.sum())
    idx_b, lc_b, span_b, poles_b, ncomp_b = largest_cc(A, B, band)
    # also full broken CC (clipped)
    idx_f, lc_f, span_f, poles_f, ncomp_f = largest_cc(A, B, br)

    span_ratio = span_b / H_SPEC
    label = conn_label(span_ratio, len(idx_b), n_band, poles_b)

    L = np.linalg.norm(A[br] - B[br], axis=1) if N else np.array([0.002])
    Lmed = float(np.median(L)) if len(L) else 0.002
    nn = {}
    for fac in (1.5, 2.0, 2.5):
        # NN on splitting-band mids only
        bm = mids[band] if n_band else m_br
        ns, sp = nn_span(bm, fac * Lmed)
        nn[fac] = (ns, sp / H_SPEC)

    alive = broken == 0
    center = np.abs(mids[:, 0]) < X_C
    cross = (A[:, 1] * B[:, 1]) < 0
    sel = alive & center & cross & in_specimen(mids)
    intact = dict(
        n_center_cross=int(sel.sum()),
        fn_sum=float(np.abs(fn[sel]).sum()) if sel.any() else 0.0,
        n_contact_intact=int((alive & zone_masks(mids)["contact"]).sum()),
        n_intact=int(alive.sum()),
    )
    dom = max(
        (("contact", zc["contact"]), ("interface", zc["interface"]),
         ("center", zc["center"]), ("mid", zc["mid"])),
        key=lambda x: x[1],
    )[0]

    return dict(
        n_broken=N,
        dN=N - prev_n,
        zc=zc,
        dom=dom,
        n_band=n_band,
        n_lc_band=len(idx_b),
        ncomp_band=ncomp_b,
        span_mm=span_b * 1e3,
        span_pctH=100 * span_ratio,
        poles=poles_b,
        conn=label,
        span_full_mm=span_f * 1e3,
        poles_full=poles_f,
        n_lc_full=len(idx_f),
        nn=nn,
        Lmed_mm=Lmed * 1e3,
        intact=intact,
        m_br=m_br,
        lc_b=lc_b[in_specimen(lc_b)] if len(lc_b) else lc_b,
    )


def plot_overlay(mons, marks, path):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    col = {"5MPa": "#1f77b4", "10MPa": "#ff7f0e", "15MPa": "#2ca02c"}
    for tag, mon in mons.items():
        ax[0].plot(-mon[:, 2] * 1e3, mon[:, 4], color=col[tag], lw=1.0, label=tag)
        ax[1].plot(mon[:, 0] / 1e6, mon[:, 4], color=col[tag], lw=1.0, label=tag)
    for tag, ms in marks.items():
        for m in ms:
            ax[0].scatter(-m["uy"] * 1e3, m["fy"], c=col[tag], s=40, zorder=5, edgecolors="k", lw=0.4)
            ax[1].scatter(m["vs"] / 1e6, m["fy"], c=col[tag], s=40, zorder=5, edgecolors="k", lw=0.4)
            ax[1].annotate(m["role"][:10], (m["vs"] / 1e6, m["fy"]), fontsize=6, xytext=(3, 3),
                           textcoords="offset points")
    ax[0].set_xlabel("|Uy| (mm)"); ax[0].set_ylabel("Fy (N)"); ax[0].set_title("Fy-Uy")
    ax[1].set_xlabel("step / 1e6"); ax[1].set_ylabel("Fy (N)"); ax[1].set_title("Fy-step + key VTK")
    for a in ax:
        a.grid(True, alpha=0.3); a.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(path, dpi=150); plt.close(fig)


def plot_scatter(tag, vs, fy, uy, res, role, path):
    fig, ax = plt.subplots(figsize=(4.4, 4.8))
    m = res["m_br"]
    lc = res["lc_b"]
    if len(m):
        ax.scatter(m[:, 0] * 1e3, m[:, 1] * 1e3, s=2, c="#cccccc", label="broken")
    if len(lc):
        ax.scatter(lc[:, 0] * 1e3, lc[:, 1] * 1e3, s=7, c="#d62728",
                   label=f"mainCC n={res['n_lc_band']}")
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(RD * 1e3 * np.cos(th), RD * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.axvline(-X_C * 1e3, color="k", ls=":", lw=0.5)
    ax.axvline(X_C * 1e3, color="k", ls=":", lw=0.5)
    ax.axhline((RD - H_C) * 1e3, color="k", ls="--", lw=0.5)
    ax.axhline(-(RD - H_C) * 1e3, color="k", ls="--", lw=0.5)
    ax.set_aspect("equal"); ax.set_xlim(-28, 28); ax.set_ylim(-28, 28)
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")
    ax.set_title(
        f"{tag} {role}\nstep={vs} Fy={fy:.0f}N Uy={uy*1e3:.2f}mm\n"
        f"{res['conn']}  span={res['span_mm']:.1f}mm ({res['span_pctH']:.0f}%H) poles={res['poles']}"
    )
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout(); fig.savefig(path, dpi=140); plt.close(fig)


def main():
    OUTFIG.mkdir(parents=True, exist_ok=True)
    mons, marks, rows = {}, {}, []
    prev = {}

    for tag, out, stem, keys in CASES:
        print("=" * 68, tag)
        mon = read_mon(out / "zMonitor-Node-plate_top.csv")
        mons[tag] = mon
        fr = list_frames(out, stem)
        g = int(np.argmax(np.abs(mon[:, 4])))
        print(f"  CSV global peak step={mon[g,0]:.0f} Fy={mon[g,4]:.1f} Uy={mon[g,2]*1e3:.3f}")
        marks[tag] = []
        prev_n = 0
        for req, role in keys:
            vs, vp, dd = nearest_vtk(fr, req)
            _, rowm = nearest_mon(mon, vs)
            uy, fy = float(rowm[2]), float(rowm[4])
            res = analyze(vp, prev_n)
            nn_txt = "; ".join(
                f"{f}L:n={res['nn'][f][0]},{100*res['nn'][f][1]:.0f}%H" for f in (1.5, 2.0, 2.5)
            )
            # load-state
            if role.startswith("global"):
                state = "global_peak"
            elif role.startswith("local"):
                state = "local_peak"
            elif "plateau" in role:
                state = "plateau"
            elif "reload" in role:
                state = "reload"
            elif "soft" in role or "fast_drop" in role:
                state = "postpeak_drop"
            elif "postpeak" in role or "softening" in role:
                state = "postpeak_drop"
            else:
                state = role

            evidence = (
                "particle-endpoint graph on center+mid broken bonds (quantized coords); "
                "span clipped to specimen; intact=unbroken center-crossing bonds+|Fn| "
                "(NOT proven force path); NN midpoint graph = approx only"
            )
            conf = "direct VTK observation"
            if res["conn"] in ("through_suspected", "scattered", "local_cluster"):
                conf += "; through NOT verified"
            if res["intact"]["n_center_cross"] > 0:
                conf += "; residual capacity is inference from intact bonds"

            zc = res["zc"]
            r = dict(
                case=tag,
                role=role,
                load_state=state,
                req_step=req,
                vtk_step=vs,
                step_delta=dd,
                uy_mm=round(uy * 1e3, 3),
                fy=round(fy, 1),
                n_broken=res["n_broken"],
                dN=res["dN"] if prev_n else res["n_broken"],
                contact=zc["contact"],
                interface=zc["interface"],
                center=zc["center"],
                mid=zc["mid"],
                contact_pct=round(zc["contact_pct"], 1),
                interface_pct=round(zc["interface_pct"], 1),
                center_pct=round(zc["center_pct"], 1),
                mid_pct=round(zc["mid_pct"], 1),
                dom=res["dom"],
                conn_main=res["conn"],
                span_mm=round(res["span_mm"], 2),
                span_pctH=round(res["span_pctH"], 1),
                poles=res["poles"],
                n_lc_band=res["n_lc_band"],
                n_band=res["n_band"],
                ncomp_band=res["ncomp_band"],
                span_full_mm=round(res["span_full_mm"], 2),
                n_lc_full=res["n_lc_full"],
                nn_approx=nn_txt,
                n_center_cross_intact=res["intact"]["n_center_cross"],
                fn_sum_center_cross=round(res["intact"]["fn_sum"], 1),
                n_contact_intact=res["intact"]["n_contact_intact"],
                n_intact=res["intact"]["n_intact"],
                evidence=evidence,
                confidence=conf,
            )
            rows.append(r)
            print(
                f"  {role:14} vtk={vs} d={dd} Fy={fy:.0f} Uy={uy*1e3:.2f} "
                f"N={res['n_broken']} dN={r['dN']} conn={res['conn']} "
                f"span={res['span_pctH']:.0f}%H poles={res['poles']} "
                f"ctr%={zc['center_pct']:.0f} crossInt={res['intact']['n_center_cross']}"
            )
            print(f"    NN: {nn_txt}")
            marks[tag].append(dict(vs=vs, uy=uy, fy=fy, role=role))
            plot_scatter(tag, vs, fy, uy, res, role, OUTFIG / f"{tag}_{role}_{vs}.png")
            prev_n = res["n_broken"]

    plot_overlay(mons, marks, OUTFIG / "Fy_Uy_step_overlay.png")
    with OUTCSV.open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("\n" + "=" * 68)
    print("CONCLUSION")
    print(
        f"{'case':5} {'role':14} {'vtk':>8} {'Fy':>6} {'Uy':>5} {'N':>5} "
        f"{'conn':18} {'%H':>5} {'pol':>3} {'ctr%':>4} {'xInt':>4}"
    )
    for r in rows:
        print(
            f"{r['case']:5} {r['role']:14} {r['vtk_step']:8d} {r['fy']:6.0f} "
            f"{r['uy_mm']:5.2f} {r['n_broken']:5d} {r['conn_main']:18} "
            f"{r['span_pctH']:5.1f} {str(r['poles'])[:1]:>3} "
            f"{r['center_pct']:4.0f} {r['n_center_cross_intact']:4d}"
        )
    print(f"\nCSV: {OUTCSV}")
    print(f"FIG: {OUTFIG}")


if __name__ == "__main__":
    main()
