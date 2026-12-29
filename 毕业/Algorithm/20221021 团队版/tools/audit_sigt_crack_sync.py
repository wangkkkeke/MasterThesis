# -*- coding: utf-8 -*-
"""Sync audit: Fy curve vs broken-bond timing vs crack morphology (5/10/15 MPa).

Read-only: monitors + DEM bond VTKs. No inp/material/result modification.

Zones (mutually exclusive, midpoint):
  contact  : |y| > Rd - H_C
  interface: not contact AND |x| > xin - W_I
  center   : else AND |x| < X_C
  mid      : else
Denom for all % = N_broken at that frame.

Connectivity:
  Primary = particle graph from broken-bond endpoints (coords quantized -> ID).
  Secondary (approx) = midpoint nearest-neighbor graph; report threshold sensitivity.
Through-going only if particle-graph span + topology support load drop.
Intact residual = unbroken center-crossing bonds + |Fn|; not a proven force path.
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

RD, T, D = 0.0255, 0.026, 0.051
H_C, W_I, XIN, X_C = 0.003, 0.002, 0.00975, 0.003
H_SPEC = 2.0 * RD  # specimen height
Q = 1e7  # quantize 0.1 um for particle ID

CASES = [
    dict(
        tag="5MPa",
        sigt=5,
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050",
        stem="12brazil_vstrip_arc_lscirc_r050",
        # candidates (CSV will refine); roles for reporting
        candidates=[
            (3376000, "全局峰候选"),
            (3404200, "CSV峰附近"),
            (4200000, "峰后下降中"),
            (5700000, "soft附近"),
        ],
    ),
    dict(
        tag="10MPa",
        sigt=10,
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_10MPa",
        candidates=[
            (4188000, "全局峰候选"),
            (5000000, "平台中段"),
            (6666600, "平台末段~4mm"),
            (7208000, "快降起点候选"),
            (7312600, "soft附近"),
        ],
    ),
    dict(
        tag="15MPa",
        sigt=15,
        out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        stem="12brazil_vstrip_arc_lscirc_r050_sigt_15MPa",
        candidates=[
            (4167000, "前期局部峰候选"),
            (5000000, "再增载中段"),
            (6666600, "再增载~4mm"),
            (7581000, "全局峰候选"),
            (8260000, "峰后演化候选"),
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
    return np.asarray(rows)  # step,t,Uy,Vy,Fy


def find_peaks_fy(mon: np.ndarray, min_prom_frac=0.05, min_dist=50000):
    """Local maxima on |Fy|; return list of (istep, step, uy, fy)."""
    fy = np.abs(mon[:, 4])
    n = len(fy)
    if n < 5:
        return []
    # smooth lightly
    w = 21
    ker = np.ones(w) / w
    sm = np.convolve(fy, ker, mode="same")
    prom = min_prom_frac * float(sm.max())
    idxs = []
    i = 1
    while i < n - 1:
        if sm[i] >= sm[i - 1] and sm[i] >= sm[i + 1] and sm[i] > prom:
            # local window refine on raw
            lo, hi = max(0, i - 50), min(n, i + 51)
            j = lo + int(np.argmax(fy[lo:hi]))
            if not idxs or (mon[j, 0] - mon[idxs[-1], 0]) >= min_dist:
                idxs.append(j)
            else:
                if fy[j] > fy[idxs[-1]]:
                    idxs[-1] = j
            i = hi
        else:
            i += 1
    # always include global max
    g = int(np.argmax(fy))
    if not any(abs(mon[g, 0] - mon[k, 0]) < min_dist for k in idxs):
        idxs.append(g)
    idxs = sorted(set(idxs), key=lambda k: mon[k, 0])
    return [(k, float(mon[k, 0]), float(mon[k, 2]), float(mon[k, 4])) for k in idxs]


def soft_index(mon: np.ndarray, soft=0.25):
    fy = np.abs(mon[:, 4])
    ip = int(np.argmax(fy))
    thr = soft * fy[ip]
    for i in range(ip, len(fy)):
        if fy[i] < thr:
            return i
    return None


def list_bond_frames(out: Path, stem: str):
    frames = []
    for p in out.glob(f"{stem}-dem-bonds-*.vtk"):
        try:
            s = int(p.stem.rsplit("-", 1)[-1])
        except ValueError:
            continue
        frames.append((s, p))
    frames.sort()
    return frames


def nearest_frame(frames, step):
    if not frames:
        return None
    s, p = min(frames, key=lambda x: abs(x[0] - step))
    return s, p, abs(s - step)


def read_bonds(path: Path):
    """A,B (N,3), broken (N,), fn (N,)."""
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = np.asarray(
        [[float(v) for v in t.split()] for t in txt[i + 1 : i + 1 + npts]],
        dtype=float,
    )
    # bonds are consecutive pairs in this writer; verify LINES count
    j = next(k for k, t in enumerate(txt) if t.startswith("LINES"))
    ncell = int(txt[j].split()[1])
    A = pts[0::2][:ncell]
    B = pts[1::2][:ncell]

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


def pid_of(xyz: np.ndarray) -> np.ndarray:
    q = np.round(xyz * Q).astype(np.int64)
    # hash 3 ints
    return q[:, 0] * 1000003 + q[:, 1] * 1000033 + q[:, 2]


def zone_masks(mids: np.ndarray):
    ax = np.abs(mids[:, 0])
    ay = np.abs(mids[:, 1])
    contact = ay > (RD - H_C)
    interface = (~contact) & (ax > (XIN - W_I))
    rest = (~contact) & (~interface)
    center = rest & (ax < X_C)
    mid = rest & (ax >= X_C)
    return dict(contact=contact, interface=interface, center=center, mid=mid)


def zone_counts(mids: np.ndarray) -> dict:
    m = zone_masks(mids)
    N = len(mids)
    out = {"N": N}
    for k, mask in m.items():
        out[k] = int(mask.sum())
        out[f"{k}_pct"] = (100.0 * mask.sum() / N) if N else 0.0
    return out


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


def particle_components(A, B, broken):
    """Connected components of particles linked by broken bonds."""
    sel = broken > 0
    if not np.any(sel):
        return {}, np.array([], int), np.zeros(0), np.zeros((0, 3))
    Aa, Bb = A[sel], B[sel]
    pa, pb = pid_of(Aa), pid_of(Bb)
    uf = UF()
    for a, b in zip(pa, pb):
        uf.union(int(a), int(b))
    # component -> bond indices (into sel-local)
    groups = defaultdict(list)
    mids = 0.5 * (Aa + Bb)
    for i, (a, b) in enumerate(zip(pa, pb)):
        r = uf.find(int(a))
        groups[r].append(i)
    # sizes
    sizes = {r: len(v) for r, v in groups.items()}
    root = max(sizes, key=sizes.get)
    idx = np.asarray(groups[root], dtype=int)
    return groups, idx, sizes, mids


def classify_connectivity(span_ratio, n_lc, n_broken, y_touch_poles):
    """Label only; through requires span + size + pole touch."""
    if n_broken == 0:
        return "无断键"
    if n_lc < 8 or span_ratio < 0.25:
        return "零散损伤"
    if span_ratio < 0.55:
        return "局部连通簇"
    if span_ratio >= 0.75 and y_touch_poles and n_lc >= max(30, 0.15 * n_broken):
        return "已验证贯通(颗粒图)"
    if span_ratio >= 0.55:
        return "疑似贯通(未达双极+尺度)"
    return "局部连通簇"


def midpoint_nn_span(mids, thresh):
    """Approx CC via midpoint distance < thresh. Return max component size & y-span."""
    n = len(mids)
    if n == 0:
        return 0, 0.0
    if n > 4000:
        # subsample for speed, keep center-band preference
        rng = np.random.default_rng(0)
        keep = rng.choice(n, 4000, replace=False)
        mids = mids[keep]
        n = len(mids)
    uf = UF()
    # grid hash
    cell = thresh
    buckets = defaultdict(list)
    for i, p in enumerate(mids):
        key = (int(np.floor(p[0] / cell)), int(np.floor(p[1] / cell)))
        buckets[key].append(i)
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


def intact_center_cross(A, B, broken, fn):
    """Unbroken bonds with mid in center strip that cross y=0."""
    alive = broken == 0
    mids = 0.5 * (A + B)
    center = np.abs(mids[:, 0]) < X_C
    cross = (A[:, 1] * B[:, 1]) < 0
    sel = alive & center & cross
    n = int(sel.sum())
    fn_sum = float(np.abs(fn[sel]).sum()) if n else 0.0
    fn_max = float(np.abs(fn[sel]).max()) if n else 0.0
    # also unbroken contact-zone bonds (possible platen path)
    z = zone_masks(mids)
    n_contact_alive = int((alive & z["contact"]).sum())
    n_iface_alive = int((alive & z["interface"]).sum())
    return dict(
        n_center_cross_intact=n,
        fn_sum_center_cross=fn_sum,
        fn_max_center_cross=fn_max,
        n_contact_intact=n_contact_alive,
        n_iface_intact=n_iface_alive,
        n_intact_total=int(alive.sum()),
    )


def analyze_frame(path: Path, prev_broken_n=0):
    A, B, broken, fn = read_bonds(path)
    mids_all = 0.5 * (A + B)
    br = broken > 0
    mids = mids_all[br]
    zc = zone_counts(mids)
    groups, lc_idx, sizes, mids_br = particle_components(A, B, broken)
    n_broken = int(br.sum())
    n_lc = int(len(lc_idx)) if n_broken else 0
    if n_lc:
        ys = mids_br[lc_idx, 1]
        span = float(ys.max() - ys.min())
        # pole touch: within H_C of specimen poles along y
        y_touch = (ys.max() > (RD - H_C - 0.001)) and (ys.min() < -(RD - H_C - 0.001))
        # center share of largest component
        lc_mids = mids_br[lc_idx]
        zlc = zone_counts(lc_mids)
    else:
        span = 0.0
        y_touch = False
        zlc = {"center": 0, "mid": 0, "contact": 0, "interface": 0, "N": 0}
    span_ratio = span / H_SPEC if H_SPEC else 0.0
    label = classify_connectivity(span_ratio, n_lc, n_broken, y_touch)

    # mean bond length for NN thresholds
    L = np.linalg.norm(A[br] - B[br], axis=1) if n_broken else np.array([0.002])
    Lmed = float(np.median(L)) if len(L) else 0.002
    nn = {}
    for fac in (1.5, 2.0, 2.5):
        ns, sp = midpoint_nn_span(mids, fac * Lmed)
        nn[fac] = (ns, sp / H_SPEC if H_SPEC else 0.0)

    intact = intact_center_cross(A, B, broken, fn)
    dN = n_broken - prev_broken_n
    # dominant zone among all broken
    dom = max(
        ("contact", zc["contact"]),
        ("interface", zc["interface"]),
        ("center", zc["center"]),
        ("mid", zc["mid"]),
        key=lambda x: x[1],
    )[0]

    return dict(
        n_broken=n_broken,
        dN=dN,
        zones=zc,
        dom=dom,
        n_lc=n_lc,
        n_comp=len(sizes),
        span_mm=span * 1e3,
        span_ratio=span_ratio,
        y_touch_poles=y_touch,
        conn_label=label,
        zlc=zlc,
        nn=nn,
        Lmed_mm=Lmed * 1e3,
        intact=intact,
        mids=mids,
        lc_mids=mids_br[lc_idx] if n_lc else np.zeros((0, 3)),
    )


def load_state_role(mon, step, peaks, soft_i):
    """Assign load-state label from monitoring context."""
    fy = np.abs(mon[:, 4])
    i = int(np.argmin(np.abs(mon[:, 0] - step)))
    g = int(np.argmax(fy))
    uy = mon[i, 2]
    f = mon[i, 4]
    # near global peak?
    if abs(mon[i, 0] - mon[g, 0]) <= 80000:
        return "全局峰", uy, f
    # near any local peak
    for _, ps, _, _ in peaks:
        if abs(mon[i, 0] - ps) <= 80000:
            if ps < mon[g, 0] - 1:
                return "局部峰", uy, f
            return "全局峰附近", uy, f
    if soft_i is not None and i >= soft_i - 20:
        if i <= soft_i + 200:
            return "峰后快降/soft", uy, f
    if i > g and fy[i] < 0.9 * fy[g] and fy[i] > 0.3 * fy[g]:
        return "峰后平台/缓降", uy, f
    if i > g and fy[i] <= 0.3 * fy[g]:
        return "峰后低残荷", uy, f
    if i < g and fy[i] < 0.95 * fy[g]:
        return "主峰前增载", uy, f
    return "过渡", uy, f


def plot_curves(case_mons, markers, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    colors = {"5MPa": "#1f77b4", "10MPa": "#ff7f0e", "15MPa": "#2ca02c"}
    for tag, mon in case_mons.items():
        uy = -mon[:, 2] * 1e3
        fy = mon[:, 4]
        step = mon[:, 0]
        axes[0].plot(uy, fy, label=tag, color=colors.get(tag), lw=1.0)
        axes[1].plot(step / 1e6, fy, label=tag, color=colors.get(tag), lw=1.0)
    for tag, ms in markers.items():
        c = colors.get(tag)
        for m in ms:
            axes[0].scatter(
                -m["uy"] * 1e3, m["fy"], s=36, zorder=5, color=c, edgecolors="k", lw=0.4
            )
            axes[1].scatter(
                m["vtk_step"] / 1e6,
                m["fy"],
                s=36,
                zorder=5,
                color=c,
                edgecolors="k",
                lw=0.4,
            )
            axes[1].annotate(
                m["short"],
                (m["vtk_step"] / 1e6, m["fy"]),
                textcoords="offset points",
                xytext=(4, 4),
                fontsize=7,
            )
    axes[0].set_xlabel("|Uy| (mm)")
    axes[0].set_ylabel("Fy (N)")
    axes[0].set_title("Fy–Uy")
    axes[0].legend(fontsize=8)
    axes[0].grid(True, alpha=0.3)
    axes[1].set_xlabel("step (1e6)")
    axes[1].set_ylabel("Fy (N)")
    axes[1].set_title("Fy–step (markers = VTK audit frames)")
    axes[1].legend(fontsize=8)
    axes[1].grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_frame_scatter(tag, step, fy, uy, res, path):
    fig, ax = plt.subplots(figsize=(4.2, 4.6))
    m = res["mids"]
    lc = res["lc_mids"]
    if len(m):
        ax.scatter(m[:, 0] * 1e3, m[:, 1] * 1e3, s=2, c="#bbbbbb", label="broken")
    if len(lc):
        ax.scatter(
            lc[:, 0] * 1e3,
            lc[:, 1] * 1e3,
            s=6,
            c="#d62728",
            label=f"largest CC n={res['n_lc']}",
        )
    # zone guides
    ax.axvline(-X_C * 1e3, color="k", ls=":", lw=0.6)
    ax.axvline(X_C * 1e3, color="k", ls=":", lw=0.6)
    ax.axhline((RD - H_C) * 1e3, color="k", ls="--", lw=0.5)
    ax.axhline(-(RD - H_C) * 1e3, color="k", ls="--", lw=0.5)
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(RD * 1e3 * np.cos(th), RD * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.set_aspect("equal")
    ax.set_xlim(-28, 28)
    ax.set_ylim(-28, 28)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(
        f"{tag} step={step}\nFy={fy:.0f}N Uy={uy*1e3:.2f}mm | {res['conn_label']}\n"
        f"span={res['span_mm']:.1f}mm ({100*res['span_ratio']:.0f}%H)"
    )
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    OUTFIG.mkdir(parents=True, exist_ok=True)
    case_mons = {}
    markers = {}
    table = []

    for case in CASES:
        tag = case["tag"]
        out = case["out"]
        stem = case["stem"]
        mon_p = out / "zMonitor-Node-plate_top.csv"
        print("=" * 72)
        print(f"{tag}  out={out.name}")
        mon = read_mon(mon_p)
        case_mons[tag] = mon
        peaks = find_peaks_fy(mon)
        soft_i = soft_index(mon)
        print("  CSV peaks (step, Uy_mm, Fy):")
        for _, s, uy, fy in peaks:
            print(f"    step={s:.0f}  Uy={uy*1e3:.3f}  Fy={fy:.1f}")
        if soft_i is not None:
            print(
                f"  soft@ step={mon[soft_i,0]:.0f} Uy={mon[soft_i,2]*1e3:.3f} Fy={mon[soft_i,4]:.1f}"
            )
        g = int(np.argmax(np.abs(mon[:, 4])))
        print(f"  global_peak step={mon[g,0]:.0f} Fy={mon[g,4]:.1f}")

        frames = list_bond_frames(out, stem)
        # build audit step list: candidates + detected peaks + soft
        want = []
        for s, role in case["candidates"]:
            want.append((s, role))
        for _, s, _, _ in peaks:
            want.append((int(s), "CSV检出峰"))
        if soft_i is not None:
            want.append((int(mon[soft_i, 0]), "soft"))
        # unique by nearest vtk
        seen_vtk = set()
        audit = []
        for s, role in want:
            nf = nearest_frame(frames, s)
            if nf is None:
                continue
            vs, vp, dd = nf
            if vs in seen_vtk:
                # merge role note
                for a in audit:
                    if a[0] == vs:
                        if role not in a[2]:
                            a[2] = a[2] + "|" + role
                continue
            seen_vtk.add(vs)
            audit.append([vs, vp, role, s, dd])
        audit.sort(key=lambda x: x[0])

        # also add one frame before platform end for 10: ~4mm already in candidates
        markers[tag] = []
        prev_n = 0
        prev_step = None
        for vs, vp, role, s_req, dd in audit:
            print(f"\n  --- VTK {vs} (req {s_req}, d={dd}) role={role} ---")
            res = analyze_frame(vp, prev_broken_n=prev_n if prev_step is not None else 0)
            # if first frame, dN = n_broken (cumulative from 0) — better report delta vs previous audit frame
            state, uy, fy = load_state_role(mon, vs, peaks, soft_i)
            # overwrite state with better role if explicit
            if "全局峰" in role or (abs(vs - mon[g, 0]) < 60000):
                if abs(vs - mon[g, 0]) < 60000:
                    state = "全局峰"
            if "局部峰" in role:
                state = "局部峰"
            if "平台" in role:
                state = "平台"
            if "快降" in role or "soft" in role:
                state = "峰后快降/soft"
            if "再增载" in role or "主峰前" in role:
                if vs < mon[g, 0]:
                    state = "再增载/主峰前"

            z = res["zones"]
            nn_txt = "; ".join(
                f"{f}Lmed:n={res['nn'][f][0]},spanH={100*res['nn'][f][1]:.0f}%"
                for f in (1.5, 2.0, 2.5)
            )
            inv = res["intact"]
            # evidence note
            evidence = (
                "残键统计(中心跨中面完整键+Fn标量); 无节点反力路径重建; "
                "连通=断键端点颗粒图(量化坐标ID)"
            )
            confidence = "直接观测(VTK broken+端点图)"
            if "疑似" in res["conn_label"] or "零散" in res["conn_label"]:
                confidence += "; 贯通未证实"
            if inv["n_center_cross_intact"] > 0 and "贯通" in res["conn_label"]:
                confidence += "; 峰后承载仅为推断(残键仍在)"

            row = dict(
                case=tag,
                vtk_step=vs,
                req_step=s_req,
                step_delta=dd,
                uy_mm=uy * 1e3,
                fy=fy,
                load_state=state,
                role=role,
                n_broken=res["n_broken"],
                dN_vs_prev_frame=res["dN"] if prev_step is not None else res["n_broken"],
                contact=z["contact"],
                interface=z["interface"],
                center=z["center"],
                mid=z["mid"],
                contact_pct=round(z["contact_pct"], 1),
                interface_pct=round(z["interface_pct"], 1),
                center_pct=round(z["center_pct"], 1),
                mid_pct=round(z["mid_pct"], 1),
                dom_zone=res["dom"],
                conn=res["conn_label"],
                span_mm=round(res["span_mm"], 2),
                span_pctH=round(100 * res["span_ratio"], 1),
                n_lc=res["n_lc"],
                n_comp=res["n_comp"],
                y_touch_poles=res["y_touch_poles"],
                lc_center=res["zlc"].get("center", 0),
                lc_mid=res["zlc"].get("mid", 0),
                nn_approx=nn_txt,
                n_center_cross_intact=inv["n_center_cross_intact"],
                fn_sum_center_cross=round(inv["fn_sum_center_cross"], 1),
                n_contact_intact=inv["n_contact_intact"],
                n_intact_total=inv["n_intact_total"],
                evidence=evidence,
                confidence=confidence,
            )
            table.append(row)
            print(
                f"    Fy={fy:.1f} Uy={uy*1e3:.3f}mm state={state} broken={res['n_broken']} "
                f"(dN={row['dN_vs_prev_frame']})"
            )
            print(
                f"    zones% contact={z['contact_pct']:.0f} iface={z['interface_pct']:.0f} "
                f"center={z['center_pct']:.0f} mid={z['mid_pct']:.0f} dom={res['dom']}"
            )
            print(
                f"    conn={res['conn_label']} span={res['span_mm']:.1f}mm "
                f"({100*res['span_ratio']:.0f}%H) n_lc={res['n_lc']} comps={res['n_comp']} "
                f"poles={res['y_touch_poles']}"
            )
            print(f"    NN-approx: {nn_txt}")
            print(
                f"    intact center-cross={inv['n_center_cross_intact']} "
                f"Fn_sum={inv['fn_sum_center_cross']:.1f} "
                f"contact_intact={inv['n_contact_intact']} intact_tot={inv['n_intact_total']}"
            )

            short = role.split("|")[0][:6]
            markers[tag].append(
                dict(vtk_step=vs, uy=uy, fy=fy, short=f"{vs//10000/100:.2f}M")
            )
            # key morphology plots
            if any(
                k in role
                for k in ("峰", "平台", "快降", "soft", "增载", "局部", "全局", "CSV")
            ):
                figp = OUTFIG / f"{tag}_bonds_{vs}.png"
                plot_frame_scatter(tag, vs, fy, uy, res, figp)
                print(f"    fig -> {figp.name}")

            prev_n = res["n_broken"]
            prev_step = vs

    plot_curves(case_mons, markers, OUTFIG / "Fy_Uy_step_overlay.png")
    # write csv
    if table:
        keys = list(table[0].keys())
        with OUTCSV.open("w", newline="", encoding="utf-8-sig") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(table)
    print("\n" + "=" * 72)
    print(f"figures: {OUTFIG}")
    print(f"table:   {OUTCSV}")
    # compact conclusion print
    print("\nCONCLUSION TABLE (compact)")
    print(
        f"{'case':6} {'vtk':>10} {'state':14} {'Fy':>7} {'Uy':>6} {'Nbrk':>6} "
        f"{'dN':>5} {'conn':22} {'span%H':>6} {'ctr%':>5} {'crossInt':>8}"
    )
    for r in table:
        print(
            f"{r['case']:6} {r['vtk_step']:10d} {r['load_state'][:14]:14} "
            f"{r['fy']:7.0f} {r['uy_mm']:6.2f} {r['n_broken']:6d} "
            f"{r['dN_vs_prev_frame']:5d} {r['conn'][:22]:22} "
            f"{r['span_pctH']:6.1f} {r['center_pct']:5.1f} {r['n_center_cross_intact']:8d}"
        )


if __name__ == "__main__":
    main()
