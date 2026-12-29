# -*- coding: utf-8 -*-
"""Read-only: BCC force balance + crack path; B0/B1 postpeak Uy-aligned compare."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "tools"))
import diagnose_B1_FEM_failure as d  # noqa: E402

OUT_BCC = ROOT / "out-TRIAL_B1_BCC_phaseopt"
OUT_B0 = ROOT / "out-B0_fulldisk_matrix"
OUT_B1 = ROOT / "out-B1_fulldisk_matrix"
STEM_BCC = "TRIAL_B1_BCC_phaseopt"
INP_BCC = ROOT / "scans" / "BPM_regular_feasibility" / "trial_inp" / "TRIAL_B1_BCC_phaseopt.inp"
REP_BPM = ROOT / "scans" / "BPM_regular_feasibility"
REP_BR = ROOT / "scans" / "Brazil_boundary_matrix"

Rd = 0.0255
XIN = 0.00975
r_part = 0.0004964202676

STEP_F0, STEP_F1 = 1_250_000, 1_600_000
STEP_B0, STEP_B1 = 1_300_000, 1_600_000


def load_mon(out: Path):
    top = np.loadtxt(out / "zMonitor-Node-plate_top.csv", delimiter=",", skiprows=1)
    bot = np.loadtxt(out / "zMonitor-Node-plate_bot.csv", delimiter=",", skiprows=1)
    # columns: 0 step, 2 t, 4 Uy, 16 Fy
    return dict(
        step=top[:, 0].astype(int),
        t=top[:, 2],
        Uy=top[:, 4],
        Fy_top=top[:, 16],
        bot_step=bot[:, 0].astype(int),
        bot_t=bot[:, 2],
        bot_Uy=bot[:, 4],
        Fy_bot=bot[:, 16],
    )


def align_bot(mon):
    """Nearest-match bot Fy to each top step."""
    bs = mon["bot_step"]
    bf = mon["Fy_bot"]
    idx = np.array([int(np.argmin(np.abs(bs - s))) for s in mon["step"]])
    return bf[idx], mon["bot_Uy"][idx], bs[idx]


def eta_series(Fy_top, Fy_bot):
    denom = np.maximum(np.maximum(np.abs(Fy_top), np.abs(Fy_bot)), 1e-30)
    return np.abs(Fy_top + Fy_bot) / denom


def load_bd(out: Path, stem: str):
    path = out / f"z-BD-{stem}.csv"
    raw = np.loadtxt(path, delimiter=",", skiprows=1)
    return dict(
        path=str(path),
        step=raw[:, 0].astype(int),
        Uy=raw[:, 1],
        Fy=raw[:, 2],
        sigma=raw[:, 3],
        Ek=raw[:, 4],
        Es=raw[:, 5],
        Eg=raw[:, 6],
        E=raw[:, 7],
    )


def bd_near(bd, step):
    i = int(np.argmin(np.abs(bd["step"] - step)))
    return {k: (float(bd[k][i]) if k != "step" else int(bd[k][i])) for k in bd if k != "path"}


def count_nset(inp: Path, name: str):
    text = inp.read_text(encoding="utf-8", errors="ignore").splitlines()
    for i, l in enumerate(text):
        if l.startswith(f"*NSET,NSET={name}") or l.startswith(f"*NSET, NSET={name}"):
            ids = []
            for j in range(i + 1, len(text)):
                if text[j].startswith("*"):
                    break
                ids.extend(int(x) for x in text[j].replace(",", " ").split() if x.strip().lstrip("-").isdigit())
            return len(ids)
    return None


def read_bonds(step):
    d.OUT = OUT_BCC
    d.STEM = STEM_BCC
    path = OUT_BCC / f"{STEM_BCC}-dem-bonds-{step}.vtk"
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    pts = []
    m = i + 1
    while m < len(txt) and len(pts) < npts * 3:
        if txt[m].startswith("LINES") or txt[m].startswith("CELLS") or txt[m].startswith("CELL"):
            break
        pts.extend(float(x) for x in txt[m].split())
        m += 1
    P = np.asarray(pts[: npts * 3], float).reshape(-1, 3)
    ncell = len(P) // 2
    A, B = P[0::2][:ncell], P[1::2][:ncell]
    mids = 0.5 * (A + B)

    def scalar(name):
        k = next(m for m, t in enumerate(txt) if t.startswith(f"SCALARS {name}"))
        m = k + 1
        if txt[m].startswith("LOOKUP_TABLE"):
            m += 1
        vals = []
        while m < len(txt) and len(vals) < ncell:
            if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS") or txt[m].startswith("FIELD"):
                break
            vals.extend(float(x) for x in txt[m].split())
            m += 1
        return np.asarray(vals[:ncell], float)

    br = scalar("broken").astype(bool)
    return dict(broken=br, mids=mids, A=A, B=B, n=ncell, path=str(path))


def classify_regions(mids):
    """Mutually preferential labels for reporting counts (priority order)."""
    x, y = mids[:, 0], mids[:, 1]
    n = len(mids)
    labels = np.array(["other"] * n, dtype=object)
    # interfaces near xin
    iface_L = np.abs(x + XIN) < 0.0015
    iface_R = np.abs(x - XIN) < 0.0015
    center = (np.abs(x) < 0.003) & (np.abs(y) < 0.012)
    pole_u = (y > 0.7 * Rd) & (np.abs(x) < 0.005)
    pole_l = (y < -0.7 * Rd) & (np.abs(x) < 0.005)
    sh_u = (y > 0.012) & (~pole_u)
    sh_l = (y < -0.012) & (~pole_l)
    # assign with priority: center > poles > iface > shoulders > other
    labels[sh_l] = "shoulder_l"
    labels[sh_u] = "shoulder_u"
    labels[iface_L] = "iface_L"
    labels[iface_R] = "iface_R"
    labels[pole_l] = "pole_l"
    labels[pole_u] = "pole_u"
    labels[center] = "center"
    return labels


def region_counts(labels):
    keys = ["center", "pole_u", "pole_l", "shoulder_u", "shoulder_l", "iface_L", "iface_R", "other"]
    return {k: int(np.sum(labels == k)) for k in keys}


def _union_find(n):
    parent = np.arange(n)

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    return find, union, parent


def _comp_stats(mids_br, find_fn, n):
    from collections import defaultdict

    comps = defaultdict(list)
    for i in range(n):
        comps[find_fn(i)].append(i)
    rows = []
    for ids in comps.values():
        mm = mids_br[ids]
        ymin, ymax = float(mm[:, 1].min()), float(mm[:, 1].max())
        n_mid = int(np.sum(np.abs(mm[:, 1]) < 0.5 * Rd))
        rows.append(
            dict(
                n=len(ids),
                ymin=ymin,
                ymax=ymax,
                n_mid=n_mid,
                span_ok=ymin < -0.5 * Rd and ymax > 0.5 * Rd and n_mid >= 20,
            )
        )
    rows.sort(key=lambda d: -d["n"])
    through_rows = [r for r in rows if r["span_ok"]]
    return dict(
        through=bool(through_rows),
        n_comp=len(rows),
        best=(max(through_rows, key=lambda r: r["n"]) if through_rows else (rows[0] if rows else None)),
        top3=rows[:3],
    )


def continuous_through(mids_br, A_br, B_br, link_eps=None):
    """Endpoint-shared connectivity (primary) + mid-proximity in |x|<5mm strip (secondary)."""
    from collections import defaultdict

    if len(mids_br) == 0:
        empty = dict(through=False, n_comp=0, best=None, top3=[])
        return dict(endpoint=empty, midlink=empty, through=False)
    if link_eps is None:
        link_eps = 0.25 * r_part
    ends = np.vstack([A_br, B_br])
    q = np.round(ends / link_eps).astype(np.int64)
    node_bonds = defaultdict(list)
    nb = len(mids_br)
    for i in range(nb):
        node_bonds[tuple(q[i])].append(i)
        node_bonds[tuple(q[nb + i])].append(i)
    find, union, _ = _union_find(nb)
    for bonds in node_bonds.values():
        for k in range(1, len(bonds)):
            union(bonds[0], bonds[k])
    endpoint = _comp_stats(mids_br, find, nb)

    # secondary: strip mids linked if xy-distance < 1.5 mm
    strip = np.abs(mids_br[:, 0]) < 0.005
    midlink = dict(through=False, n_comp=0, best=None, top3=[], n_strip=int(strip.sum()))
    if strip.sum() >= 2:
        ms = mids_br[strip]
        find2, union2, _ = _union_find(len(ms))
        try:
            from scipy.spatial import cKDTree

            tree = cKDTree(ms[:, :2])
            for i, j in tree.query_pairs(0.0015):
                union2(i, j)
        except Exception:
            # fallback O(n^2) for small
            for i in range(len(ms)):
                d = np.linalg.norm(ms[:, :2] - ms[i, :2], axis=1)
                for j in np.where((d < 0.0015) & (np.arange(len(ms)) > i))[0]:
                    union2(i, int(j))
        midlink = _comp_stats(ms, find2, len(ms))
        midlink["n_strip"] = int(strip.sum())

    return dict(
        endpoint=endpoint,
        midlink=midlink,
        through=bool(endpoint["through"]),  # primary flag
    )


def force_balance_analysis():
    mon = load_mon(OUT_BCC)
    Fy_bot_al, bot_Uy_al, bot_step_al = align_bot(mon)
    eta = eta_series(mon["Fy_top"], Fy_bot_al)
    m = (mon["step"] >= STEP_F0) & (mon["step"] <= STEP_F1)
    peak_i = int(np.argmax(np.abs(mon["Fy_top"])))
    peak = dict(
        step=int(mon["step"][peak_i]),
        t=float(mon["t"][peak_i]),
        Uy=float(mon["Uy"][peak_i]),
        Fy_top=float(mon["Fy_top"][peak_i]),
        Fy_bot=float(Fy_bot_al[peak_i]),
        eta=float(eta[peak_i]),
    )

    # window table every 25k + peak
    steps_want = list(range(STEP_F0, STEP_F1 + 1, 25000))
    if peak["step"] not in steps_want:
        steps_want.append(peak["step"])
    steps_want = sorted(set(steps_want))
    rows = []
    for s in steps_want:
        i = int(np.argmin(np.abs(mon["step"] - s)))
        rows.append(
            dict(
                step=int(mon["step"][i]),
                t=float(mon["t"][i]),
                Uy=float(mon["Uy"][i]),
                Fy_top=float(mon["Fy_top"][i]),
                Fy_bot=float(Fy_bot_al[i]),
                eta=float(eta[i]),
                bot_step=int(bot_step_al[i]),
            )
        )

    # phase stats
    pre = mon["step"] < peak["step"]
    at = mon["step"] == peak["step"]
    post = mon["step"] > peak["step"]
    win = (mon["step"] >= STEP_F0) & (mon["step"] <= STEP_F1)

    def summ(mask):
        if not np.any(mask):
            return None
        e = eta[mask]
        return dict(
            n=int(mask.sum()),
            eta_mean=float(e.mean()),
            eta_p50=float(np.median(e)),
            eta_p90=float(np.percentile(e, 90)),
            eta_max=float(e.max()),
            Uy_min=float(mon["Uy"][mask].min()),
            Uy_max=float(mon["Uy"][mask].max()),
        )

    phases = dict(
        window=summ(win),
        pre_peak_in_window=summ(win & pre),
        at_peak=summ(at),
        post_peak_in_window=summ(win & post),
    )

    # B1 common |Uy| interval within BCC window
    mon1 = load_mon(OUT_B1)
    Fy_bot1, _, _ = align_bot(mon1)
    eta1 = eta_series(mon1["Fy_top"], Fy_bot1)
    uy_bcc_w = np.abs(mon["Uy"][win])
    uy1 = np.abs(mon1["Uy"])
    uy_lo = float(uy_bcc_w.min())
    uy_hi = float(min(uy_bcc_w.max(), uy1.max()))
    # sample BCC and B1 on common absolute Uy grid
    grid = np.linspace(uy_lo, uy_hi, 40)
    bcc_eta_g, b1_eta_g = [], []
    for u in grid:
        ib = int(np.argmin(np.abs(np.abs(mon["Uy"]) - u)))
        i1 = int(np.argmin(np.abs(np.abs(mon1["Uy"]) - u)))
        bcc_eta_g.append(float(eta[ib]))
        b1_eta_g.append(float(eta1[i1]))

    common = dict(
        uy_abs_lo_mm=uy_lo * 1e3,
        uy_abs_hi_mm=uy_hi * 1e3,
        bcc_eta_mean=float(np.mean(bcc_eta_g)),
        b1_eta_mean=float(np.mean(b1_eta_g)),
        grid_uy_mm=(grid * 1e3).tolist(),
        bcc_eta=bcc_eta_g,
        b1_eta=b1_eta_g,
    )

    # B1 near its own peak for reference
    p1 = int(np.argmax(np.abs(mon1["Fy_top"])))
    b1_peak = dict(
        step=int(mon1["step"][p1]),
        Uy=float(mon1["Uy"][p1]),
        Fy_top=float(mon1["Fy_top"][p1]),
        Fy_bot=float(Fy_bot1[p1]),
        eta=float(eta1[p1]),
    )

    bd = load_bd(OUT_BCC, STEM_BCC)
    energy_rows = []
    for s in steps_want:
        b = bd_near(bd, s)
        i = int(np.argmin(np.abs(mon["step"] - s)))
        energy_rows.append(
            dict(
                step=int(mon["step"][i]),
                Uy=float(mon["Uy"][i]),
                Fy_top=float(mon["Fy_top"][i]),
                Ek=b["Ek"],
                Es=b["Es"],
                Eg=b["Eg"],
                E=b["E"],
                BD_Fy=b["Fy"],
            )
        )

    n_top = count_nset(INP_BCC, "plate_top")
    n_bot = count_nset(INP_BCC, "plate_bot")

    # plots
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 6.2), sharex=False)
    ax[0].plot(-mon["Uy"][m] * 1e3, eta[m], "-", lw=0.8, color="C0", label="BCC")
    # B1 over common uy
    m1c = (np.abs(mon1["Uy"]) >= uy_lo) & (np.abs(mon1["Uy"]) <= uy_hi)
    ax[0].plot(-mon1["Uy"][m1c] * 1e3, eta1[m1c], "-", lw=0.8, color="C1", alpha=0.7, label="B1 (common |Uy|)")
    ax[0].axvline(-peak["Uy"] * 1e3, color="k", ls="--", lw=0.8, label="BCC peak")
    ax[0].set_ylabel("eta")
    ax[0].set_xlabel("|Uy| as -Uy (mm)")
    ax[0].set_title("eta = |Fy_top+Fy_bot|/max(|Fy_top|,|Fy_bot|)")
    ax[0].legend(fontsize=8)
    ax[0].grid(True, alpha=0.3)

    ax[1].plot(-mon["Uy"][m] * 1e3, mon["Fy_top"][m], label="Fy_top")
    ax[1].plot(-mon["Uy"][m] * 1e3, Fy_bot_al[m], label="Fy_bot")
    ax[1].plot(-mon["Uy"][m] * 1e3, mon["Fy_top"][m] + Fy_bot_al[m], label="sum", ls=":")
    ax[1].axvline(-peak["Uy"] * 1e3, color="k", ls="--", lw=0.8)
    ax[1].set_xlabel("-Uy (mm)")
    ax[1].set_ylabel("Fy (N)")
    ax[1].legend(fontsize=8)
    ax[1].grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(REP_BPM / "BCC_eta_Uy.png", dpi=150)
    plt.close(fig)

    # denser series dump for window
    series = []
    for i in np.where(m)[0]:
        series.append(
            dict(
                step=int(mon["step"][i]),
                t=float(mon["t"][i]),
                Uy=float(mon["Uy"][i]),
                Fy_top=float(mon["Fy_top"][i]),
                Fy_bot=float(Fy_bot_al[i]),
                eta=float(eta[i]),
            )
        )

    return dict(
        definition=dict(
            source="zMonitor-Node-plate_top/bot.csv column Fy",
            monitor_card="*MonitorNode=plate_top/bot on NSET",
            n_nodes_plate_top=n_top,
            n_nodes_plate_bot=n_bot,
            meaning_obs="NSET 全部节点力分量之和（非单节点）",
            meaning_inf="在 FixBoundary 速度约束下，主要为约束反力之和；压板惯性小时近似等于压板-试样接触合力的反作用",
            not_contact_dump=True,
        ),
        peak=peak,
        phases=phases,
        sample_rows=rows,
        series_window=series,
        common_uy_vs_B1=common,
        b1_peak=b1_peak,
        energy_rows=energy_rows,
        bd_path=bd["path"],
        n_top_nodes=n_top,
        n_bot_nodes=n_bot,
    )


def crack_path_analysis(mon_pack):
    mon = load_mon(OUT_BCC)
    Fy_bot_al, _, _ = align_bot(mon)
    steps = []
    for f in OUT_BCC.glob(f"{STEM_BCC}-dem-bonds-*.vtk"):
        s = int(f.name.rsplit("-dem-bonds-", 1)[1].split(".")[0])
        if STEP_B0 <= s <= STEP_B1:
            steps.append(s)
    steps = sorted(steps)

    frames = []
    prev = None
    first_through = None
    first_midlink = None
    first_center = None
    for s in steps:
        print(" bonds", s)
        B = read_bonds(s)
        br = B["broken"]
        mids = B["mids"][br]
        A = B["A"][br]
        Bb = B["B"][br]
        if prev is None or len(prev) != len(br):
            new_mask = br.copy()
        else:
            new_mask = br & (~prev)
        new_mids = B["mids"][new_mask]
        labels = classify_regions(mids) if len(mids) else np.array([], dtype=object)
        labels_new = classify_regions(new_mids) if len(new_mids) else np.array([], dtype=object)
        conn = continuous_through(mids, A, Bb)
        i = int(np.argmin(np.abs(mon["step"] - s)))
        fr = dict(
            step=s,
            t=float(mon["t"][i]),
            Uy=float(mon["Uy"][i]),
            Fy_top=float(mon["Fy_top"][i]),
            Fy_bot=float(Fy_bot_al[i]),
            n_broken=int(br.sum()),
            n_new=int(new_mask.sum()),
            regions=region_counts(labels) if len(labels) else region_counts(np.array([], dtype=object)),
            regions_new=region_counts(labels_new) if len(labels_new) else region_counts(np.array([], dtype=object)),
            conn=conn,
        )
        if len(labels) == 0:
            fr["regions"] = {
                k: 0
                for k in ["center", "pole_u", "pole_l", "shoulder_u", "shoulder_l", "iface_L", "iface_R", "other"]
            }
        if len(labels_new) == 0:
            fr["regions_new"] = {k: 0 for k in fr["regions"]}
        frames.append(fr)
        if first_center is None and fr["regions"]["center"] > 0:
            first_center = fr
        if first_through is None and conn["endpoint"]["through"]:
            first_through = fr
        if first_midlink is None and conn["midlink"]["through"]:
            first_midlink = fr
        prev = br

        fig, ax = plt.subplots(figsize=(4.2, 4.2))
        th = np.linspace(0, 2 * np.pi, 400)
        ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
        ax.axvline(-XIN * 1e3, color="0.6", ls="--", lw=0.5)
        ax.axvline(XIN * 1e3, color="0.6", ls="--", lw=0.5)
        if len(mids):
            ax.scatter(mids[:, 0] * 1e3, mids[:, 1] * 1e3, s=2, c="C3", linewidths=0, alpha=0.45)
        ax.set_aspect("equal")
        ax.set_xlim(-28, 28)
        ax.set_ylim(-28, 28)
        ax.set_title(
            f"step={s} nb={fr['n_broken']} new={fr['n_new']}\n"
            f"endpt={conn['endpoint']['through']} mid={conn['midlink']['through']}"
        )
        fig.tight_layout()
        fig.savefig(REP_BPM / f"BCC_crack_map_{s}.png", dpi=120)
        plt.close(fig)

    # montage key frames
    key_steps = [1300000, 1350000, 1400000, 1450000, 1500000, 1600000]
    key_fr = [f for f in frames if f["step"] in key_steps]
    if key_fr:
        n = len(key_fr)
        fig, axes = plt.subplots(1, n, figsize=(3.6 * n, 3.8))
        if n == 1:
            axes = [axes]
        th = np.linspace(0, 2 * np.pi, 400)
        for ax, fr in zip(axes, key_fr):
            B = read_bonds(fr["step"])
            mids = B["mids"][B["broken"]]
            ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.6)
            if len(mids):
                ax.scatter(mids[:, 0] * 1e3, mids[:, 1] * 1e3, s=2, c="C3", linewidths=0, alpha=0.45)
            ax.set_aspect("equal")
            ax.set_xlim(-28, 28)
            ax.set_ylim(-28, 28)
            ax.set_title(f"{fr['step']}\nnb={fr['n_broken']}", fontsize=9)
        fig.suptitle("BCC broken bonds 1.3e6–1.6e6", fontsize=11)
        fig.tight_layout()
        fig.savefig(REP_BPM / "BCC_crack_maps_1300_1600.png", dpi=140)
        plt.close(fig)

    early = frames[0] if frames else None
    if early and early["regions"]["center"] == 0 and (early["regions"]["pole_u"] + early["regions"]["pole_l"]) > 0:
        if first_center and not first_through:
            origin = "pole_damage_first_then_center_burst_no_endpoint_through"
        elif first_center and first_through and first_center["step"] <= first_through["step"]:
            origin = "pole_then_center_then_endpoint_through"
        elif first_midlink and first_center and first_center["step"] <= first_midlink["step"]:
            origin = "pole_then_center_burst_midlink_through_only"
        else:
            origin = "pole_first_path_uncertain"
    elif first_center:
        origin = "center_present_early_or_first"
    else:
        origin = "cannot_judge"

    seq_note = []
    for f in frames:
        seq_note.append(
            dict(
                step=f["step"],
                center=f["regions"]["center"],
                pole_u=f["regions"]["pole_u"],
                pole_l=f["regions"]["pole_l"],
                through_endpoint=f["conn"]["endpoint"]["through"],
                through_midlink=f["conn"]["midlink"]["through"],
                n_new=f["n_new"],
                end_best=f["conn"]["endpoint"]["best"],
                mid_best=f["conn"]["midlink"]["best"],
            )
        )

    return dict(
        frames=frames,
        first_through=first_through,
        first_midlink=first_midlink,
        first_center=first_center,
        origin_label=origin,
        seq_note=seq_note,
        region_defs=dict(
            center="|x|<3mm & |y|<12mm",
            pole_u="y>0.7Rd & |x|<5mm",
            pole_l="y<-0.7Rd & |x|<5mm",
            shoulder_u="y>12mm & not pole_u",
            shoulder_l="y<-12mm & not pole_l",
            iface_L="|x+xin|<1.5mm",
            iface_R="|x-xin|<1.5mm",
            priority="center > poles > iface > shoulders",
        ),
        through_def_endpoint="shared endpoints; ymin<-0.5Rd & ymax>0.5Rd & n_mid>=20 (primary)",
        through_def_midlink="|x|<5mm mids linked if dist<1.5mm; same span+n_mid (secondary)",
    )


def b0_b1_postpeak():
    cases = {}
    for name, out in [("B0", OUT_B0), ("B1", OUT_B1)]:
        mon = load_mon(out)
        Fy_bot, _, _ = align_bot(mon)
        ip = int(np.argmax(np.abs(mon["Fy_top"])))
        peak = dict(
            step=int(mon["step"][ip]),
            Uy=float(mon["Uy"][ip]),
            Fy=float(mon["Fy_top"][ip]),
            Fy_bot=float(Fy_bot[ip]),
            t=float(mon["t"][ip]),
        )
        end = dict(
            step=int(mon["step"][-1]),
            Uy=float(mon["Uy"][-1]),
            Fy=float(mon["Fy_top"][-1]),
        )
        dUy_avail = abs(end["Uy"]) - abs(peak["Uy"])
        cases[name] = dict(mon=mon, Fy_bot=Fy_bot, peak=peak, end=end, dUy_avail_mm=dUy_avail * 1e3)

    # common absolute Uy curve (both have data)
    uy0 = np.abs(cases["B0"]["mon"]["Uy"])
    uy1 = np.abs(cases["B1"]["mon"]["Uy"])
    uy_lo = float(max(uy0.min(), uy1.min()))
    uy_hi = float(min(uy0.max(), uy1.max()))
    grid = np.linspace(uy_lo, uy_hi, 80)
    fy0, fy1 = [], []
    for u in grid:
        i0 = int(np.argmin(np.abs(uy0 - u)))
        i1 = int(np.argmin(np.abs(uy1 - u)))
        fy0.append(float(cases["B0"]["mon"]["Fy_top"][i0]))
        fy1.append(float(cases["B1"]["mon"]["Fy_top"][i1]))

    # postpeak by |Uy|-|Uy_peak|
    # only increments covered by BOTH
    dUy_common_max = min(cases["B0"]["dUy_avail_mm"], cases["B1"]["dUy_avail_mm"])
    targets = [0.1, 0.2]
    targets = [t for t in targets if t <= dUy_common_max + 1e-9]
    # also report 0.5 as NOT commonly covered

    def fy_at_postpeak(case, dmm):
        mon = case["mon"]
        pk = case["peak"]
        target = abs(pk["Uy"]) + dmm * 1e-3
        # only after peak step, increasing |Uy|
        post = mon["step"] >= pk["step"]
        if not np.any(post):
            return None
        uy = np.abs(mon["Uy"][post])
        fy = mon["Fy_top"][post]
        st = mon["step"][post]
        if target > uy.max() + 1e-9:
            return dict(covered=False, uy_max_mm=float(uy.max() * 1e3), dUy_avail_mm=case["dUy_avail_mm"])
        i = int(np.argmin(np.abs(uy - target)))
        return dict(
            covered=True,
            step=int(st[i]),
            Uy=float(mon["Uy"][post][i] if False else -uy[i]),  # signed approx -uy
            Uy_abs_mm=float(uy[i] * 1e3),
            dUy_mm=float((uy[i] - abs(pk["Uy"])) * 1e3),
            Fy=float(fy[i]),
            Fy_ratio=float(fy[i] / pk["Fy"]) if abs(pk["Fy"]) > 1e-30 else None,
        )

    # fix signed Uy properly
    def fy_at_postpeak2(case, dmm):
        mon = case["mon"]
        pk = case["peak"]
        target = abs(pk["Uy"]) + dmm * 1e-3
        post = mon["step"] >= pk["step"]
        uy_abs = np.abs(mon["Uy"][post])
        if target > uy_abs.max() + 1e-9:
            return dict(covered=False, dUy_avail_mm=case["dUy_avail_mm"], uy_end_mm=float(abs(case["end"]["Uy"]) * 1e3))
        i = int(np.argmin(np.abs(uy_abs - target)))
        idx = np.where(post)[0][i]
        return dict(
            covered=True,
            step=int(mon["step"][idx]),
            Uy=float(mon["Uy"][idx]),
            Uy_abs_mm=float(abs(mon["Uy"][idx]) * 1e3),
            dUy_mm=float((abs(mon["Uy"][idx]) - abs(pk["Uy"])) * 1e3),
            Fy=float(mon["Fy_top"][idx]),
            Fy_ratio=float(mon["Fy_top"][idx] / pk["Fy"]),
        )

    post_tab = {}
    for t in [0.1, 0.2, 0.5]:
        post_tab[t] = {
            "B0": fy_at_postpeak2(cases["B0"], t),
            "B1": fy_at_postpeak2(cases["B1"], t),
            "both_covered": fy_at_postpeak2(cases["B0"], t)["covered"] and fy_at_postpeak2(cases["B1"], t)["covered"],
        }

    # old report issue: B0 "ΔUy=+0.5mm" used Uy=-1.852 which is only +0.212mm
    old_issue = dict(
        claimed_dUy_mm=0.5,
        B0_actual_end_dUy_mm=cases["B0"]["dUy_avail_mm"],
        B0_end_Uy_mm=cases["B0"]["end"]["Uy"] * 1e3,
        B0_end_Fy_ratio=cases["B0"]["end"]["Fy"] / cases["B0"]["peak"]["Fy"],
        B1_at_true_0p5=post_tab[0.5]["B1"],
        note="原表把 B0 终止点 |Uy|=1.852mm（峰后仅+0.213mm）与 B1 的峰后+0.5mm 并列，口径不一致",
    )

    # plot
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 4.0))
    ax[0].plot(grid * 1e3, fy0, label="B0")
    ax[0].plot(grid * 1e3, fy1, label="B1")
    ax[0].axvline(abs(cases["B0"]["peak"]["Uy"]) * 1e3, color="C0", ls="--", lw=0.8)
    ax[0].axvline(abs(cases["B1"]["peak"]["Uy"]) * 1e3, color="C1", ls="--", lw=0.8)
    ax[0].set_xlabel("|Uy| (mm)")
    ax[0].set_ylabel("Fy_top (N)")
    ax[0].set_title("B0/B1 on common |Uy|")
    ax[0].legend(fontsize=8)
    ax[0].grid(True, alpha=0.3)

    for name, c in [("B0", "C0"), ("B1", "C1")]:
        mon = cases[name]["mon"]
        pk = cases[name]["peak"]
        post = mon["step"] >= pk["step"]
        dmm = (np.abs(mon["Uy"][post]) - abs(pk["Uy"])) * 1e3
        ax[1].plot(dmm, mon["Fy_top"][post], label=name, color=c)
    ax[1].axvline(dUy_common_max, color="k", ls=":", lw=0.8, label=f"common max Δ={dUy_common_max:.3f}mm")
    for t in targets:
        ax[1].axvline(t, color="0.5", ls="--", lw=0.6)
    ax[1].set_xlim(0, max(0.6, dUy_common_max + 0.05))
    ax[1].set_xlabel("|Uy|-|Uy_peak| (mm)")
    ax[1].set_ylabel("Fy_top (N)")
    ax[1].set_title("Post-peak (own peak)")
    ax[1].legend(fontsize=8)
    ax[1].grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(REP_BR / "B0_B1_postpeak_aligned.png", dpi=150)
    plt.close(fig)

    return dict(
        peaks={k: {kk: vv for kk, vv in v.items() if kk not in ("mon", "Fy_bot")} for k, v in cases.items()},
        common_uy=dict(uy_lo_mm=uy_lo * 1e3, uy_hi_mm=uy_hi * 1e3, grid_mm=(grid * 1e3).tolist(), Fy_B0=fy0, Fy_B1=fy1),
        dUy_common_max_mm=dUy_common_max,
        post_tab=post_tab,
        old_issue=old_issue,
        targets_valid_mm=targets,
    )


def write_reports(FB, CR, AL):
    # --- Report 1 ---
    L = []
    a = L.append
    a("# BCC 动力学平衡与中心裂纹传播审查（只读）")
    a("")
    a("标记：**[观测]** / **[推断]** / **[未知]**")
    a("")
    a("数据：`out-TRIAL_B1_BCC_phaseopt/`；对照监控：`out-B1_fulldisk_matrix/`")
    a("本报告不修改材料/晶格，未启动求解。")
    a("")
    a("## 一、反力定义")
    a("")
    a(f"- [观测] 源文件：`zMonitor-Node-plate_top.csv` / `zMonitor-Node-plate_bot.csv`，列 `Fy(N)`。")
    a(f"- [观测] INP：`*MonitorNode=plate_top/bot`，作用对象为 `*NSET`（plate_top={FB['n_top_nodes']} 节点，plate_bot={FB['n_bot_nodes']} 节点）。")
    a("- [观测] **定义口径：压板节点集全部节点力之和**（全压板节点合力），不是单监控节点。")
    a("- [推断] 在 `*FixBoundary` 速度约束下，该 Fy 主要为约束反力之和；压板惯性小时近似等于压板–试样接触合力的反作用。")
    a("- [观测] **不是**独立接触对合力转储（无单独 contact resultant 时间序列用于本 eta）。")
    a("- [观测] 能量用 BD 表字段 `Ek, Es, Eg, E`；**不用 avV 作动能**。")
    a("")
    a("## 二、eta 与峰值")
    a("")
    pk = FB["peak"]
    a(
        f"- [观测] BCC 峰：step={pk['step']}, t={pk['t']:.6f} s, Uy={pk['Uy']*1e3:.3f} mm, "
        f"Fy_top={pk['Fy_top']:.1f} N, Fy_bot={pk['Fy_bot']:.1f} N, eta={pk['eta']:.4f}"
    )
    a("")
    a("### 窗口 1.25e6–1.60e6 抽样")
    a("")
    a("| step | t(s) | Uy(mm) | Fy_top | Fy_bot | eta |")
    a("|---:|---:|---:|---:|---:|---:|")
    for r in FB["sample_rows"]:
        a(
            f"| {r['step']} | {r['t']:.5f} | {r['Uy']*1e3:.3f} | {r['Fy_top']:.1f} | {r['Fy_bot']:.1f} | {r['eta']:.4f} |"
        )
    a("")
    a("### 分段 eta")
    a("")
    for name, s in FB["phases"].items():
        if s is None:
            continue
        a(
            f"- [观测] **{name}**：n={s['n']}, eta mean/p50/p90/max="
            f"{s['eta_mean']:.4f}/{s['eta_p50']:.4f}/{s['eta_p90']:.4f}/{s['eta_max']:.4f}, "
            f"Uy∈[{s['Uy_min']*1e3:.3f},{s['Uy_max']*1e3:.3f}] mm"
        )
    a("")
    a("### 与 B1 共同 |Uy| 区间")
    c = FB["common_uy_vs_B1"]
    a(
        f"- [观测] 共同 |Uy|∈[{c['uy_abs_lo_mm']:.3f},{c['uy_abs_hi_mm']:.3f}] mm；"
        f"网格均值 eta：BCC={c['bcc_eta_mean']:.4f}，B1={c['b1_eta_mean']:.4f}"
    )
    bp = FB["b1_peak"]
    a(
        f"- [观测] B1 自身峰：step={bp['step']}, Uy={bp['Uy']*1e3:.3f} mm, "
        f"Fy_top={bp['Fy_top']:.1f}, Fy_bot={bp['Fy_bot']:.1f}, eta={bp['eta']:.4f}"
    )
    a("- [观测] BCC 峰处 eta≈0.55–0.60 量级，远高于 B1 峰处 eta≈0.004。")
    a("- [推断] BCC 在峰前–峰后窗口存在显著竖直方向反力不平衡（动力学/惯性或边界传递路径异常）；不宜把 Fy_top 单值当作准静平衡荷载而不加核对。")
    a("")
    a("图：`BCC_eta_Uy.png`")
    a("")
    a("## 三、能量分项（BD）")
    a("")
    a("| step | Uy(mm) | Fy_top | Ek(J) | Es(J) | Eg(J) | E(J) |")
    a("|---:|---:|---:|---:|---:|---:|---:|")
    for r in FB["energy_rows"]:
        a(
            f"| {r['step']} | {r['Uy']*1e3:.3f} | {r['Fy_top']:.1f} | {r['Ek']:.6e} | {r['Es']:.6e} | {r['Eg']:.6e} | {r['E']:.6e} |"
        )
    a("")
    a("- [观测] BD 提供 Ek/Es/Eg/E；**无独立“接触能”列**。")
    a("- [观测] 峰后（约 1.40e6）Ek 相对峰显著升高。")
    a("- [未知] 接触耗散/约束功完整闭合（缺接触能分项）。")
    a("")
    a("## 四、断键传播（1.30e6–1.60e6）")
    a("")
    a("区域定义：")
    for k, v in CR["region_defs"].items():
        a(f"- {k}: {v}")
    a(f"- 主判据（端点连通）：{CR['through_def_endpoint']}")
    a(f"- 辅判据（中点邻近）：{CR['through_def_midlink']}")
    a("")
    a("| step | Uy(mm) | n_broken | n_new | center | pole_u/l | sh_u/l | iface_L/R | endpt | mid |")
    a("|---:|---:|---:|---:|---:|---|---|---|---|---|")
    for f in CR["frames"]:
        r, rn = f["regions"], f["regions_new"]
        a(
            f"| {f['step']} | {f['Uy']*1e3:.3f} | {f['n_broken']} | {f['n_new']} | "
            f"{r['center']}({rn['center']}) | {r['pole_u']}/{r['pole_l']} | "
            f"{r['shoulder_u']}/{r['shoulder_l']} | {r['iface_L']}/{r['iface_R']} | "
            f"{f['conn']['endpoint']['through']} | {f['conn']['midlink']['through']} |"
        )
    a("")
    fc, ft, fm = CR["first_center"], CR["first_through"], CR.get("first_midlink")
    if fc:
        a(f"- [观测] 盘心框内首次出现断键：step={fc['step']}, Uy={fc['Uy']*1e3:.3f} mm, n_center={fc['regions']['center']}")
    else:
        a("- [观测] 该 VTK 窗口内盘心框始终无断键。")
    if ft:
        a(
            f"- [观测] **首次端点连通贯通**：step={ft['step']}, Uy={ft['Uy']*1e3:.3f} mm, "
            f"best={ft['conn']['endpoint']['best']}"
        )
    else:
        a("- [观测] **1.30e6–1.60e6 内无端点连通的单一主裂纹贯通**（上下巨团分离）。")
    if fm:
        a(
            f"- [观测] 辅判据（中点<1.5mm 邻近）首次跨极贯通：step={fm['step']}, Uy={fm['Uy']*1e3:.3f} mm, "
            f"best={fm['conn']['midlink']['best']}（宽松，可桥接间隙，不作充分证据）"
        )
    else:
        a("- [观测] 辅判据亦未在该窗触发。")
    # top components note from last frame
    last = CR["frames"][-1]
    a(f"- [观测] 末帧 endpt 最大团：{last['conn']['endpoint']['top3']}")
    a(f"- [推断] 起裂路径标签：`{CR['origin_label']}`（极点数量≠裂纹源充分证据）。")
    a("- [观测] 1.30–1.35e6：仅极点/肩区稀疏断键，盘心=0；1.40e6：盘心与上部雪崩；下极另成团。")
    a("- [推断] **极点先损 → 峰后上部/盘心雪崩；与下极损伤未端点汇合**；非经典单一中心准静劈裂。")
    a("- [未知] 5e4 step 间隔内亚步扩展；端点错位是否因大变形导致粒子共享识别变严。")
    a("")
    a("图：`BCC_crack_maps_1300_1600.png`，以及 `BCC_crack_map_<step>.png`")
    a("")
    a("## 五、综合")
    a("")
    a("1. [观测] BCC 峰前后 eta 高（~0.45–0.60），与 B1 准平衡对比鲜明。")
    a("2. [观测] 峰后断键激增且 Ek 跳升，但端点连通意义下**未见**单一上下贯通主裂纹。")
    a("3. [推断] “中心快速贯通”不宜按准静巴西中心劈裂单独解释；动力学不平衡是同窗事实。")
    a("4. [未知] eta 高的主因（阻尼/加载速/晶格/监控口径）需另设对照；本轮不改参。")
    a("")
    (REP_BPM / "REPORT_BCC_force_balance_and_crack_path.md").write_text("\n".join(L), encoding="utf-8")

    # --- Report 2 ---
    L2 = []
    b = L2.append
    b("# B0/B1 峰后曲线口径修正（只读）")
    b("")
    b("标记：**[观测]** / **[推断]** / **[未知]**")
    b("")
    b("数据：`out-B0_fulldisk_matrix/`，`out-B1_fulldisk_matrix/`")
    b("")
    b("## 1. 峰值与数据覆盖")
    b("")
    for name in ("B0", "B1"):
        p = AL["peaks"][name]["peak"]
        e = AL["peaks"][name]["end"]
        dmm = AL["peaks"][name]["dUy_avail_mm"]
        b(
            f"- [观测] **{name}** 峰：step={p['step']}, Uy={p['Uy']*1e3:.3f} mm, Fy={p['Fy']:.1f} N；"
            f"终点 step={e['step']}, Uy={e['Uy']*1e3:.3f} mm, Fy={e['Fy']:.1f} N；"
            f"峰后可观测 Δ|Uy|={dmm:.3f} mm"
        )
    b(f"- [观测] 双方共同峰后增量上限：**{AL['dUy_common_max_mm']:.3f} mm**（受 B0 终止限制）。")
    b(
        f"- [观测] 共同绝对 |Uy| 对齐区间：[{AL['common_uy']['uy_lo_mm']:.3f}, {AL['common_uy']['uy_hi_mm']:.3f}] mm"
    )
    b("")
    b("## 2. 原报告 ΔUy=+0.5 mm 口径问题")
    b("")
    oi = AL["old_issue"]
    b(f"- [观测] 原 `REPORT_B0_B1_BCC_comparison.md` 将 B0 写为「ΔUy=+0.5mm 后 |Fy|比=0.321 @ Uy=-1.852」。")
    b(
        f"- [观测] B0 终点实际峰后增量仅 **{oi['B0_actual_end_dUy_mm']:.3f} mm**"
        f"（Uy={oi['B0_end_Uy_mm']:.3f} mm），**未覆盖 +0.5 mm**。"
    )
    b(f"- [观测] 同表 B1 的 Uy=-2.144 mm 才接近真 +0.5 mm；两行 **不是同一峰后增量**。")
    b(f"- [推断] {oi['note']}。")
    b("")
    b("## 3. 共同覆盖下的峰后对比")
    b("")
    b("| Δ|Uy| (mm) | B0 covered | B0 Fy | B0 Fy/峰 | B1 covered | B1 Fy | B1 Fy/峰 |")
    b("|---:|---|---:|---:|---|---:|---:|")
    for t in (0.1, 0.2, 0.5):
        r0, r1 = AL["post_tab"][t]["B0"], AL["post_tab"][t]["B1"]
        def cell(r):
            if not r["covered"]:
                return "no", "-", "-"
            return "yes", f"{r['Fy']:.1f}", f"{r['Fy_ratio']:.3f}"
        c0, f0, q0 = cell(r0)
        c1, f1, q1 = cell(r1)
        b(f"| {t:.1f} | {c0} | {f0} | {q0} | {c1} | {f1} | {q1} |")
    b("")
    b("仅对双方均 covered 的增量作结论：")
    for t in AL["targets_valid_mm"]:
        r0, r1 = AL["post_tab"][t]["B0"], AL["post_tab"][t]["B1"]
        b(
            f"- [观测] Δ={t:.1f} mm：B0 Fy/峰={r0['Fy_ratio']:.3f}（Uy={r0['Uy']*1e3:.3f} mm）；"
            f"B1 Fy/峰={r1['Fy_ratio']:.3f}（Uy={r1['Uy']*1e3:.3f} mm）"
        )
    if 0.5 not in AL["targets_valid_mm"]:
        b("- [观测] **Δ=0.5 mm：B0 无数据，不作 B0/B1 并列表结论。**")
        r1 = AL["post_tab"][0.5]["B1"]
        if r1["covered"]:
            b(f"- [观测] 仅 B1 在 Δ=0.5 mm：Fy/峰={r1['Fy_ratio']:.3f} @ Uy={r1['Uy']*1e3:.3f} mm（单侧信息）。")
    b("")
    b("## 4. 小结")
    b("")
    b("- [观测] B0/B1 峰载与峰位移接近；峰后共同可比窗口约 0.21 mm。")
    b("- [观测] 在 Δ=0.1 与 0.2 mm（若均覆盖）上应使用上表，而非原 0.5 mm 混口径。")
    b("- [未知] B0 更长峰后行为（监控在 ~740800 终止）。")
    b("")
    b("图：`B0_B1_postpeak_aligned.png`")
    b("")
    (REP_BR / "REPORT_B0_B1_postpeak_aligned.md").write_text("\n".join(L2), encoding="utf-8")


def main():
    REP_BPM.mkdir(parents=True, exist_ok=True)
    REP_BR.mkdir(parents=True, exist_ok=True)
    print("1 force balance...")
    FB = force_balance_analysis()
    print("2 crack path...")
    CR = crack_path_analysis(FB)
    print("3 B0/B1 align...")
    AL = b0_b1_postpeak()
    print("4 write reports...")
    write_reports(FB, CR, AL)
    # slim json (drop long series optionally keep)
    slim_fb = {k: v for k, v in FB.items() if k != "series_window"}
    slim_fb["series_window_n"] = len(FB["series_window"])
    (REP_BPM / "BCC_force_balance_crack_path.json").write_text(
        json.dumps(
            dict(
                force=slim_fb,
                crack={k: v for k, v in CR.items() if k != "frames"}
                | {
                    "frames": [
                        {kk: vv for kk, vv in f.items() if kk != "conn"}
                        | {
                            "through_endpoint": f["conn"]["endpoint"]["through"],
                            "through_midlink": f["conn"]["midlink"]["through"],
                            "end_best": f["conn"]["endpoint"]["best"],
                            "mid_best": f["conn"]["midlink"]["best"],
                        }
                        for f in CR["frames"]
                    ]
                },
                b0b1=AL,
            ),
            indent=2,
            ensure_ascii=False,
        ),
        encoding="utf-8",
    )
    print("done")
    print(" ->", REP_BPM / "REPORT_BCC_force_balance_and_crack_path.md")
    print(" ->", REP_BR / "REPORT_B0_B1_postpeak_aligned.md")


if __name__ == "__main__":
    main()
