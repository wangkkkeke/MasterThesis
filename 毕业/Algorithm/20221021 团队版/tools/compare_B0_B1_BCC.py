# -*- coding: utf-8 -*-
"""Read-only B0 / B1 / TRIAL BCC comparison."""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
sys.path.insert(0, str(ROOT / "tools"))
from diagnose_B1_FEM_failure import (  # noqa: E402
    XIN,
    Rd,
    classify_cells,
    parse_M,
    read_bonds_ascii,
    _scal,
)

REP = ROOT / "scans" / "Brazil_boundary_matrix"
Y_TOP = float(np.sqrt(Rd * Rd - XIN * XIN))

CASES = {
    "B0": dict(
        out=ROOT / "out-B0_fulldisk_matrix",
        stem="B0_fulldisk_matrix",
        inp=ROOT / "scans" / "Brazil_boundary_matrix" / "B0_baseline_reference" / "B0_fulldisk_matrix.inp",
        label="B0 Random pw12",
    ),
    "B1": dict(
        out=ROOT / "out-B1_fulldisk_matrix",
        stem="B1_fulldisk_matrix",
        inp=ROOT / "scans" / "Brazil_boundary_matrix" / "B1_flat_DEM_only" / "B1_fulldisk_matrix.inp",
        label="B1 Random pw9.75",
    ),
    "BCC": dict(
        out=ROOT / "out-TRIAL_B1_BCC_phaseopt",
        stem="TRIAL_B1_BCC_phaseopt",
        inp=ROOT / "scans" / "BPM_regular_feasibility" / "trial_inp" / "TRIAL_B1_BCC_phaseopt.inp",
        label="TRIAL B1 BCC phaseopt",
    ),
}


def list_M_steps(out: Path, stem: str):
    steps = []
    for f in out.glob(f"{stem}-M-*.vtk"):
        steps.append(int(f.name.rsplit("-M-", 1)[1].split(".")[0]))
    return sorted(steps)


def load_monitor(out: Path):
    top = np.loadtxt(out / "zMonitor-Node-plate_top.csv", delimiter=",", skiprows=1)
    bot = np.loadtxt(out / "zMonitor-Node-plate_bot.csv", delimiter=",", skiprows=1)
    return dict(
        step=top[:, 0].astype(int),
        t=top[:, 2],
        Uy=top[:, 4],
        Fy=top[:, 16],
        F=top[:, 18],
        bot_Fy=bot[:, 16],
        bot_Uy=bot[:, 4],
    )


def peak_from_mon(mon):
    i = int(np.argmax(np.abs(mon["Fy"])))
    return dict(
        step=int(mon["step"][i]),
        Uy=float(mon["Uy"][i]),
        Fy=float(mon["Fy"][i]),
        bot_Fy=float(mon["bot_Fy"][i]),
        t=float(mon["t"][i]),
        idx=i,
    )


def interp_uy(mon, step):
    i = int(np.argmin(np.abs(mon["step"] - step)))
    return float(mon["Uy"][i]), float(mon["Fy"][i]), int(mon["step"][i])


def parse_M_case(case, step):
    # temporarily monkey patch OUT/STEM used by parse_M? Better local parse.
    # reuse diagnose parse by setting module globals
    import diagnose_B1_FEM_failure as d

    old_out, old_stem = d.OUT, d.STEM
    d.OUT = case["out"]
    d.STEM = case["stem"]
    try:
        M = d.parse_M(step)
    finally:
        d.OUT, d.STEM = old_out, old_stem
    M["owners"] = classify_cells(M["cens_ref"])
    return M


def damage_stats(M):
    dmg = M["dmg"]
    owners = M["owners"]
    cens = M["cens_ref"]
    out = {}
    for name in ("fem_left", "fem_right"):
        ids = np.where(owners == name)[0]
        dd = dmg[ids]
        out[name] = dict(
            n=int(len(ids)),
            n_gt0=int((dd > 0).sum()),
            n_gt05=int((dd > 0.5).sum()),
            n_gt09=int((dd > 0.9).sum()),
            mean=float(dd.mean()) if len(dd) else 0.0,
            max=float(dd.max()) if len(dd) else 0.0,
        )
    # zones among damaged
    m = dmg > 0
    if not m.any():
        out["first_cells"] = []
        out["zone"] = dict(n=0)
        return out
    ids = np.where(m)[0]
    # sort by damage desc then near xin
    order = sorted(ids, key=lambda i: (-float(dmg[i]), abs(abs(cens[i, 0]) - XIN)))
    cells = []
    for i in order[:15]:
        c = cens[i]
        cells.append(
            dict(
                id=int(i),
                owner=str(owners[i]),
                damage=float(dmg[i]),
                x=float(c[0]),
                y=float(c[1]),
                z=float(c[2]),
                near_xin=bool(abs(abs(c[0]) - XIN) <= 0.002),
                upper=bool(c[1] > Y_TOP - 0.006),
                lower=bool(c[1] < -Y_TOP + 0.006),
            )
        )
    def cnt(pred):
        return int(sum(1 for i in ids if pred(i)))

    out["first_cells"] = cells
    out["zone"] = dict(
        n=int(len(ids)),
        left=cnt(lambda i: owners[i] == "fem_left"),
        right=cnt(lambda i: owners[i] == "fem_right"),
        near_xin=cnt(lambda i: abs(abs(cens[i, 0]) - XIN) <= 0.002),
        upper=cnt(lambda i: cens[i, 1] > Y_TOP - 0.006),
        lower=cnt(lambda i: cens[i, 1] < -Y_TOP + 0.006),
        LU=cnt(
            lambda i: owners[i] == "fem_left"
            and abs(abs(cens[i, 0]) - XIN) <= 0.002
            and cens[i, 1] > Y_TOP - 0.006
        ),
        RU=cnt(
            lambda i: owners[i] == "fem_right"
            and abs(abs(cens[i, 0]) - XIN) <= 0.002
            and cens[i, 1] > Y_TOP - 0.006
        ),
        LD=cnt(
            lambda i: owners[i] == "fem_left"
            and abs(abs(cens[i, 0]) - XIN) <= 0.002
            and cens[i, 1] < -Y_TOP + 0.006
        ),
        RD=cnt(
            lambda i: owners[i] == "fem_right"
            and abs(abs(cens[i, 0]) - XIN) <= 0.002
            and cens[i, 1] < -Y_TOP + 0.006
        ),
    )
    return out


def find_first_damage(case, mon, steps):
    """Return bracket: last zero frame and first positive frame."""
    last0 = None
    first1 = None
    series = []
    for s in steps:
        M = parse_M_case(case, s)
        st = damage_stats(M)
        uy, fy, _ = interp_uy(mon, s)
        row = dict(step=s, Uy=uy, Fy=fy, n_gt0=st["zone"]["n"], zone=st["zone"], top_cells=st["first_cells"][:5])
        # also totals
        row["left_gt0"] = st["fem_left"]["n_gt0"]
        row["right_gt0"] = st["fem_right"]["n_gt0"]
        row["left_gt05"] = st["fem_left"]["n_gt05"]
        row["right_gt05"] = st["fem_right"]["n_gt05"]
        row["left_gt09"] = st["fem_left"]["n_gt09"]
        row["right_gt09"] = st["fem_right"]["n_gt09"]
        series.append(row)
        if st["zone"]["n"] == 0:
            last0 = row
        elif first1 is None:
            first1 = row
            # keep scanning a bit for context but can break after recording interval
    return dict(last_zero=last0, first_positive=first1, series=series)


def bond_at(case, step):
    import diagnose_B1_FEM_failure as d

    old_out, old_stem = d.OUT, d.STEM
    d.OUT = case["out"]
    d.STEM = case["stem"]
    try:
        path = case["out"] / f"{case['stem']}-dem-bonds-{step}.vtk"
        if not path.exists():
            return None
        B = d.read_bonds_ascii(step)
    finally:
        d.OUT, d.STEM = old_out, old_stem
    br = B["broken"].astype(bool)
    mids = B["mids"]
    nb = int(br.sum())
    if nb == 0:
        return dict(n_broken=0, near_xin=0, near_pole=0, n_total=int(B["n"]))
    bm = mids[br]
    near_xin = int((np.abs(np.abs(bm[:, 0]) - XIN) < 0.002).sum())
    near_pole = int((np.abs(bm[:, 1]) > 0.8 * Rd).sum())
    return dict(
        n_broken=nb,
        n_total=int(B["n"]),
        near_xin=near_xin,
        near_pole=near_pole,
        frac_pole=float(near_pole / nb),
        frac_xin=float(near_xin / nb),
        mids_sample=bm[:30].tolist(),
    )


def extract_inp_fingerprint(path: Path):
    text = path.read_text(encoding="utf-8", errors="ignore")
    lines = text.splitlines()

    def block_after(tag):
        for i, l in enumerate(lines):
            if l.startswith(tag):
                out = []
                for j in range(i + 1, len(lines)):
                    if lines[j].startswith("*"):
                        break
                    s = lines[j].strip()
                    if s and not s.startswith("//"):
                        out.append(s)
                return out
        return []

    pe = block_after("*ParticleElement")
    mp = block_after("*MaterialParticle")
    # continuum node count
    n_nodes = 0
    mode = False
    for l in lines:
        if l.startswith("*NODE"):
            mode = True
            continue
        if l.startswith("*"):
            mode = False
            continue
        if mode and l.strip() and not l.startswith("//"):
            n_nodes += 1

    def elset_counts():
        from collections import Counter

        c = Counter()
        cur = None
        for l in lines:
            if l.startswith("*ELEMENT"):
                m = re.search(r"ELSET\s*=\s*([^,\s]+)", l, re.I)
                cur = m.group(1) if m else cur
                continue
            if l.startswith("*"):
                cur = None
                continue
            if cur and l.strip() and not l.startswith("//"):
                c[cur] += 1
        return dict(c)

    # control cards snippets
    cards = {}
    for key in (
        "*FullContact",
        "*ContactDetectionAlgorithm",
        "*GravitAcc",
        "*TimeStep",
        "*Damping",
        "*FixBoundary",
        "*MonitorNode",
    ):
        # collect following non-* lines briefly
        for i, l in enumerate(lines):
            if l.startswith(key):
                vals = []
                for j in range(i, min(i + 4, len(lines))):
                    vals.append(lines[j].strip())
                    if j > i and lines[j].startswith("*"):
                        vals = vals[:-1]
                        break
                cards[key] = vals
                break

    pe_body = "\n".join(pe)
    return dict(
        path=str(path),
        n_PE=len(pe),
        PE_md5=hashlib.md5(pe_body.encode()).hexdigest() if pe else None,
        MaterialParticle=mp,
        n_nodes=n_nodes,
        elset=elset_counts(),
        cards=cards,
        header=[l for l in lines[:12] if l.startswith("//")],
    )


def compare_inps(b1_fp, bcc_fp):
    diffs = []
    same = []

    def chk(name, a, b):
        if a == b:
            same.append(name)
        else:
            diffs.append(dict(item=name, B1=a, BCC=b))

    chk("n_PE", b1_fp["n_PE"], bcc_fp["n_PE"])
    chk("PE_md5", b1_fp["PE_md5"], bcc_fp["PE_md5"])
    chk("MaterialParticle", b1_fp["MaterialParticle"], bcc_fp["MaterialParticle"])
    chk("n_nodes", b1_fp["n_nodes"], bcc_fp["n_nodes"])
    chk("elset", b1_fp["elset"], bcc_fp["elset"])
    for k in b1_fp["cards"]:
        chk(k, b1_fp["cards"].get(k), bcc_fp["cards"].get(k))
    return dict(same=same, diffs=diffs)


def plot_fy_uy(mons, path, uy_max=None, title=""):
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for name, mon in mons.items():
        uy = -mon["Uy"] * 1e3
        fy = np.abs(mon["Fy"])
        if uy_max is not None:
            m = uy <= uy_max * 1e3 + 1e-9
            ax.plot(uy[m], fy[m], lw=1.2, label=CASES[name]["label"])
        else:
            ax.plot(uy, fy, lw=1.2, label=CASES[name]["label"])
    ax.set_xlabel("|Uy| (mm)")
    ax.set_ylabel("|Fy| (N)")
    ax.set_title(title)
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_first_damage(cases_first, path):
    fig, ax = plt.subplots(figsize=(6.2, 6.0))
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.8)
    ax.axvline(-XIN * 1e3, color="0.5", ls="--", lw=0.8)
    ax.axvline(XIN * 1e3, color="0.5", ls="--", lw=0.8)
    colors = {"B0": "C0", "B1": "C3", "BCC": "C2"}
    for name, fr in cases_first.items():
        if fr is None or not fr.get("top_cells"):
            continue
        xs = [c["x"] * 1e3 for c in fr["top_cells"]]
        ys = [c["y"] * 1e3 for c in fr["top_cells"]]
        ax.scatter(xs, ys, s=36, c=colors[name], label=f"{name} first+ top cells", zorder=5, edgecolors="k", lw=0.3)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("First Damage>0 observation (top damaged cells)")
    ax.legend(fontsize=8)
    ax.set_xlim(-28, 28)
    ax.set_ylim(-28, 28)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_damage_frame(case, step, mon, path, title):
    M = parse_M_case(case, step)
    dmg = M["dmg"]
    owners = M["owners"]
    m = (owners == "fem_left") | (owners == "fem_right")
    cens = M["cens_ref"][m]
    dd = dmg[m]
    uy, fy, _ = interp_uy(mon, step)
    fig, ax = plt.subplots(figsize=(6.0, 5.8))
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.axvline(-XIN * 1e3, color="0.5", ls="--", lw=0.7)
    ax.axvline(XIN * 1e3, color="0.5", ls="--", lw=0.7)
    sc = ax.scatter(
        cens[:, 0] * 1e3,
        cens[:, 1] * 1e3,
        c=dd,
        s=6,
        cmap="hot_r",
        vmin=0,
        vmax=1,
        linewidths=0,
    )
    fig.colorbar(sc, ax=ax, fraction=0.046, label="Damage")
    ax.set_aspect("equal")
    ax.set_title(f"{title}\nstep={step}, Uy={uy*1e3:.3f} mm, Fy={fy:.1f} N")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def plot_bonds(case, step, path, title):
    B = bond_at(case, step)
    if B is None or B["n_broken"] == 0:
        fig, ax = plt.subplots(figsize=(5, 5))
        ax.text(0.5, 0.5, f"no broken bonds\nstep={step}", ha="center", va="center")
        ax.set_axis_off()
        fig.savefig(path, dpi=120)
        plt.close(fig)
        return B
    import diagnose_B1_FEM_failure as d

    old_out, old_stem = d.OUT, d.STEM
    d.OUT = case["out"]
    d.STEM = case["stem"]
    try:
        BB = d.read_bonds_ascii(step)
    finally:
        d.OUT, d.STEM = old_out, old_stem
    mids = BB["mids"][BB["broken"].astype(bool)]
    fig, ax = plt.subplots(figsize=(6.0, 5.8))
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.axvline(-XIN * 1e3, color="0.5", ls="--", lw=0.7)
    ax.axvline(XIN * 1e3, color="0.5", ls="--", lw=0.7)
    ax.scatter(mids[:, 0] * 1e3, mids[:, 1] * 1e3, s=4, c="C3", linewidths=0, alpha=0.6)
    ax.set_aspect("equal")
    ax.set_title(f"{title}\nbroken={B['n_broken']} pole={B['near_pole']} xin={B['near_xin']}")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)
    return B


def main():
    print("load monitors...")
    mons = {k: load_monitor(v["out"]) for k, v in CASES.items()}
    peaks = {k: peak_from_mon(mons[k]) for k in CASES}
    steps = {k: list_M_steps(v["out"], v["stem"]) for k, v in CASES.items()}

    # Part1 common VTK range for B0/B1
    common_b0b1 = sorted(set(steps["B0"]) & set(steps["B1"]))
    print("common B0/B1 steps", common_b0b1)

    print("scan first damage B0/B1/BCC...")
    first = {}
    for k in ("B0", "B1", "BCC"):
        # scan up to useful range
        if k == "B0":
            sc = [s for s in steps[k] if s <= 700000]
        elif k == "B1":
            sc = [s for s in steps[k] if s <= 1000000]  # early+peak window
        else:
            sc = [s for s in steps[k] if s <= 1700000]
        # denser early
        sc = [s for s in sc if s == 1 or s >= 50000]
        print(" ", k, "nframes", len(sc))
        first[k] = find_first_damage(CASES[k], mons[k], sc)

    # INP fingerprints
    print("INP fingerprints...")
    fp = {k: extract_inp_fingerprint(CASES[k]["inp"]) for k in ("B1", "BCC", "B0")}
    # BCC phase meta from prior json if present
    phase_json = ROOT / "scans" / "BPM_regular_feasibility" / "BPM_phase_optimization.json"
    bcc_phase = None
    if phase_json.exists():
        bcc_phase = json.loads(phase_json.read_text(encoding="utf-8")).get("BCC")

    inp_cmp = compare_inps(fp["B1"], fp["BCC"])

    # packing stats from feasibility json
    feas = ROOT / "scans" / "BPM_regular_feasibility" / "BPM_regular_feasibility.json"
    pack = None
    if feas.exists():
        F = json.loads(feas.read_text(encoding="utf-8"))
        pack = dict(random=F.get("random"), BCC=F.get("BCC"))

    # plots
    plot_fy_uy({"B0": mons["B0"], "B1": mons["B1"]}, REP / "CMP_B0_B1_FyUy.png", uy_max=0.00185, title="B0 vs B1 Fy–Uy (common early range)")
    plot_fy_uy({"B1": mons["B1"], "BCC": mons["BCC"]}, REP / "CMP_B1_BCC_FyUy.png", title="B1 Random vs TRIAL BCC Fy–Uy")
    plot_fy_uy({"B0": mons["B0"], "B1": mons["B1"], "BCC": mons["BCC"]}, REP / "CMP_B0_B1_BCC_FyUy.png", uy_max=0.0020, title="All three (Uy<=2.0 mm)")

    first_pos = {k: first[k]["first_positive"] for k in first}
    plot_first_damage(first_pos, REP / "CMP_first_damage_locations.png")

    # damage maps near first+ and near peak (within available)
    for k in ("B0", "B1", "BCC"):
        fp0 = first[k]["first_positive"]
        if fp0:
            plot_damage_frame(CASES[k], fp0["step"], mons[k], REP / f"CMP_{k}_damage_firstpos.png", f"{k} first Damage>0 frame")
        # nearest VTK to peak
        pk = peaks[k]
        avail = steps[k]
        s_near = min(avail, key=lambda s: abs(s - pk["step"]))
        if s_near <= max(avail):
            plot_damage_frame(CASES[k], s_near, mons[k], REP / f"CMP_{k}_damage_nearpeak.png", f"{k} near peak")

    # bonds at first+ and near peak / common 650k 700k
    bonds = {}
    for k in ("B0", "B1", "BCC"):
        bonds[k] = {}
        for tag, s in [
            ("firstpos", first[k]["first_positive"]["step"] if first[k]["first_positive"] else None),
            ("650000", 650000 if 650000 in steps[k] else None),
            ("700000", 700000 if 700000 in steps[k] else None),
            ("nearpeak", min(steps[k], key=lambda s: abs(s - peaks[k]["step"]))),
        ]:
            if s is None:
                continue
            if s not in steps[k]:
                continue
            B = plot_bonds(CASES[k], s, REP / f"CMP_{k}_bonds_{tag}_{s}.png", f"{k} broken bonds {tag}")
            bonds[k][tag] = dict(step=s, **({} if B is None else B))

    # post-peak drop for cases with data past peak
    def postpeak(mon, peak, uy_extra=0.0005):
        # Fy at peak+delta Uy
        uy_t = peak["Uy"] - uy_extra  # more negative
        i = int(np.argmin(np.abs(mon["Uy"] - uy_t)))
        return dict(
            Uy=float(mon["Uy"][i]),
            Fy=float(mon["Fy"][i]),
            step=int(mon["step"][i]),
            Fy_ratio=float(abs(mon["Fy"][i]) / max(abs(peak["Fy"]), 1e-12)),
        )

    post = {k: postpeak(mons[k], peaks[k]) for k in CASES}

    # asymmetry metric at first+ and at Uy~-1mm if available
    def asym_at_uy(case_key, uy_target):
        # find VTK with closest Uy
        best = None
        for s in steps[case_key]:
            uy, fy, _ = interp_uy(mons[case_key], s)
            d = abs(uy - uy_target)
            if best is None or d < best[0]:
                best = (d, s, uy, fy)
        M = parse_M_case(CASES[case_key], best[1])
        st = damage_stats(M)
        L, R = st["fem_left"]["n_gt0"], st["fem_right"]["n_gt0"]
        return dict(
            step=best[1],
            Uy=best[2],
            Fy=best[3],
            left_gt0=L,
            right_gt0=R,
            asym_index=float((L - R) / max(L + R, 1)),
            zone=st["zone"],
        )

    asym = {
        k: {
            "at_first": None
            if not first[k]["first_positive"]
            else dict(
                step=first[k]["first_positive"]["step"],
                Uy=first[k]["first_positive"]["Uy"],
                left=first[k]["first_positive"]["left_gt0"],
                right=first[k]["first_positive"]["right_gt0"],
                zone=first[k]["first_positive"]["zone"],
            ),
            "at_Uy_-1.0mm": asym_at_uy(k, -0.001),
            "at_Uy_-1.625mm": asym_at_uy(k, -0.001625),
        }
        for k in CASES
    }

    R = dict(
        peaks=peaks,
        steps={k: dict(n=len(v), min=min(v), max=max(v)) for k, v in steps.items()},
        common_B0_B1_steps=common_b0b1,
        first_damage=first,
        bonds=bonds,
        postpeak_dUy0p5mm=post,
        asymmetry=asym,
        inp=fp,
        inp_B1_vs_BCC=inp_cmp,
        bcc_phase=dict(
            shift=None if bcc_phase is None else bcc_phase.get("best_shift"),
            best=None if bcc_phase is None else {kk: bcc_phase["best"][kk] for kk in ("N", "phi_dem_body", "cn_all", "sx_over_a", "sy_over_a", "sz_over_a") if kk in bcc_phase.get("best", {})},
        ),
        packing=pack,
        monitor_ends={
            k: dict(step=int(mons[k]["step"][-1]), Uy=float(mons[k]["Uy"][-1]), Fy=float(mons[k]["Fy"][-1]))
            for k in CASES
        },
    )
    (REP / "B0_B1_BCC_comparison.json").write_text(json.dumps(R, indent=2, ensure_ascii=False), encoding="utf-8")
    write_report(R)
    print("done")


def fmt_interval(last0, first1):
    if first1 is None:
        return "全程未见 Damage>0（在已扫描帧内）"
    if last0 is None:
        return f"首个已输出正损伤帧 step={first1['step']}（Uy={first1['Uy']*1e3:.3f} mm）；此前无零损伤帧可界定"
    return (
        f"区间 (step {last0['step']}, {first1['step']}] ，"
        f"Uy∈({last0['Uy']*1e3:.3f}, {first1['Uy']*1e3:.3f}] mm"
    )


def write_report(R):
    lines = []
    a = lines.append
    a("# 完整圆巴西劈裂：B0 / B1 / TRIAL BCC 双层对照（只读）")
    a("")
    a("标记：**[观测]** / **[推断]** / **[未知]**")
    a("")
    a("## 0. 数据覆盖")
    a("")
    for k, st in R["steps"].items():
        pk = R["peaks"][k]
        a(
            f"- **{k}**：VTK step {st['min']}–{st['max']}（{st['n']} 帧）；"
            f"峰 |Fy|={abs(pk['Fy']):.1f} N @ step={pk['step']}, Uy={pk['Uy']*1e3:.3f} mm"
        )
    a(f"- B0∩B1 共同 VTK steps：{R['common_B0_B1_steps']}")
    a("- [观测] B0 VTK 仅至 700000；B0 监控可到 ~740800。主比较不外推 B0 峰后长程行为。")
    a("")
    a("## 第一部分：B0 vs B1（同随机 DEM 核，pw 12→9.75）")
    a("")
    for k in ("B0", "B1"):
        fd = R["first_damage"][k]
        a(f"### {k} 首损")
        a(f"- [观测] 首损观测区间：{fmt_interval(fd['last_zero'], fd['first_positive'])}")
        if fd["first_positive"]:
            z = fd["first_positive"]["zone"]
            cells = fd["first_positive"]["top_cells"]
            a(
                f"- [观测] 该帧 Damage>0：n={z['n']}，L/R={z['left']}/{z['right']}，"
                f"xin带={z['near_xin']}，上/下肩={z['upper']}/{z['lower']}，LU/RU/LD/RD={z['LU']}/{z['RU']}/{z['LD']}/{z['RD']}"
            )
            if cells:
                c0 = cells[0]
                a(
                    f"- [观测] 最高损伤样例：id={c0['id']} owner={c0['owner']} "
                    f"({c0['x']*1e3:.2f},{c0['y']*1e3:.2f}) mm D={c0['damage']:.3f}"
                )
        a("")
    a("### 峰值与峰后（共同可观测范围）")
    a("")
    a("| 算例 | 峰|Fy|(N) | 峰Uy(mm) | 峰step | ΔUy=+0.5mm 后 |Fy|比 |")
    a("|---|---:|---:|---:|---:|")
    for k in ("B0", "B1"):
        pk = R["peaks"][k]
        pp = R["postpeak_dUy0p5mm"][k]
        a(f"| {k} | {abs(pk['Fy']):.1f} | {pk['Uy']*1e3:.3f} | {pk['step']} | {pp['Fy_ratio']:.3f} @ Uy={pp['Uy']*1e3:.3f} |")
    a("")
    a("图：`CMP_B0_B1_FyUy.png`，`CMP_first_damage_locations.png`，`CMP_B0/B1_damage_*.png`，`CMP_B0/B1_bonds_*.png`")
    a("")
    # judgment A
    b0f = R["first_damage"]["B0"]["first_positive"]
    b1f = R["first_damage"]["B1"]["first_positive"]
    a("### 小结（B0 vs B1）")
    a("")
    if b0f and b1f:
        a(
            f"- [观测] B0 首正损伤帧 LU={b0f['zone']['LU']} RU={b0f['zone']['RU']}；"
            f"B1 LU={b1f['zone']['LU']} RU={b1f['zone']['RU']}"
        )
        same_lu = b0f["zone"]["LU"] > 0 and b1f["zone"]["LU"] > 0 and b0f["zone"]["RU"] == 0 and b1f["zone"]["RU"] == 0
        if same_lu:
            a("- [推断] A：两者均表现为左上肩/界面带优先，**位置类型相同**（非证明微观同单元）。")
        else:
            a("- [观测/推断] A：首损空间型不完全相同，见上表分区计数。")
    a(
        f"- [观测] 峰载接近：B0 {abs(R['peaks']['B0']['Fy']):.0f} N vs B1 {abs(R['peaks']['B1']['Fy']):.0f} N；"
        f"峰位移几乎同为 ~1.64 mm。"
    )
    a("")
    a("## 第二部分：TRIAL BCC vs 随机 B1")
    a("")
    a("### INP 核对")
    a("")
    cmp = R["inp_B1_vs_BCC"]
    if cmp["diffs"]:
        a("[观测] **存在差异，不能称为严格单因素对照**：")
        for d in cmp["diffs"]:
            a(f"- {d['item']}: B1={d['B1']} | BCC={d['BCC']}")
    else:
        a("[观测] 所列检查项均一致。")
    a(f"[观测] 相同项：{', '.join(cmp['same']) if cmp['same'] else '（无）'}")
    if R.get("bcc_phase") and R["bcc_phase"].get("best"):
        bp = R["bcc_phase"]["best"]
        a(
            f"- [观测] BCC phaseopt：N={bp.get('N')}, phi_dem_body={bp.get('phi_dem_body')}, "
            f"CN̄={bp.get('cn_all')}, shift/a≈({bp.get('sx_over_a')},{bp.get('sy_over_a')},{bp.get('sz_over_a')})"
        )
    if R.get("packing"):
        pr, pb = R["packing"].get("random"), R["packing"].get("BCC")
        if pr and pb:
            a(
                f"- [观测] 组构对照（可行性统计）：Random N={pr.get('N')}, φ_body={pr.get('phi_dem_body')}, CN̄={pr.get('cn_mean_all')}；"
                f"BCC N={pb.get('N')}, φ_body={pb.get('phi_dem_body')}, CN̄={pb.get('cn_mean_all')}"
            )
            a("- [推断] BCC vs Random 差异同时含有序性、N、密实度、配位/键拓扑，**不可**只写成“随机↔规则”。")
    a("")
    fd = R["first_damage"]["BCC"]
    a("### BCC 首损与曲线")
    a(f"- [观测] 首损观测区间：{fmt_interval(fd['last_zero'], fd['first_positive'])}")
    if fd["first_positive"]:
        z = fd["first_positive"]["zone"]
        a(
            f"- [观测] 首正损伤帧：n={z['n']} L/R={z['left']}/{z['right']} "
            f"LU/RU/LD/RD={z['LU']}/{z['RU']}/{z['LD']}/{z['RD']}"
        )
    pk = R["peaks"]["BCC"]
    a(
        f"- [观测] BCC 峰 |Fy|={abs(pk['Fy']):.1f} N @ Uy={pk['Uy']*1e3:.3f} mm "
        f"（显著晚于/高于随机 B1 峰）"
    )
    a("图：`CMP_B1_BCC_FyUy.png` 等")
    a("")
    a("### 左右不对称（Uy 对齐）")
    a("")
    a("| 算例 | 首损 L/R | Uy=-1.0mm L/R (asym) | Uy=-1.625mm L/R (asym) |")
    a("|---|---|---|---|")
    for k in ("B1", "BCC", "B0"):
        af = R["asymmetry"][k]["at_first"]
        a1 = R["asymmetry"][k]["at_Uy_-1.0mm"]
        a2 = R["asymmetry"][k]["at_Uy_-1.625mm"]
        s0 = "—" if af is None else f"{af['left']}/{af['right']}"
        a(
            f"| {k} | {s0} | {a1['left_gt0']}/{a1['right_gt0']} ({a1['asym_index']:.2f}) | "
            f"{a2['left_gt0']}/{a2['right_gt0']} ({a2['asym_index']:.2f}) |"
        )
    a("")
    a("## 第三部分：汇总矩阵与 A–E")
    a("")
    a("| 量 | B0 Random | B1 Random | B1 BCC trial |")
    a("|---|---|---|---|")
    a(
        f"| 峰\|Fy\|(N) | {abs(R['peaks']['B0']['Fy']):.1f} | {abs(R['peaks']['B1']['Fy']):.1f} | {abs(R['peaks']['BCC']['Fy']):.1f} |"
    )
    a(
        f"| 峰Uy(mm) | {R['peaks']['B0']['Uy']*1e3:.3f} | {R['peaks']['B1']['Uy']*1e3:.3f} | {R['peaks']['BCC']['Uy']*1e3:.3f} |"
    )
    for k in ("B0", "B1", "BCC"):
        pass
    a(
        f"| 首损区间 | {fmt_interval(R['first_damage']['B0']['last_zero'], R['first_damage']['B0']['first_positive'])} | "
        f"{fmt_interval(R['first_damage']['B1']['last_zero'], R['first_damage']['B1']['first_positive'])} | "
        f"{fmt_interval(R['first_damage']['BCC']['last_zero'], R['first_damage']['BCC']['first_positive'])} |"
    )
    a("")
    a("### A–E 判断")
    a("")
    # A
    if b0f and b1f and b0f["zone"]["LU"] > 0 and b1f["zone"]["LU"] > 0:
        a("- **A** [观测/推断]：B0 与 B1 均出现 **左上肩/xin 界面带** 型 FEM 首损（同型，非同单元证明）。")
    else:
        a("- **A** [观测]：见首损分区表；若不全为 LU 主导，则不能说完全相同位置型。")
    # B
    bcf = R["first_damage"]["BCC"]["first_positive"]
    if bcf and bcf["zone"]["LU"] > 0 and bcf["left_gt0"] > 0:
        a("- **B** [观测]：BCC trial **仍出现** 左侧/左上相关首损（见 LU 与 L/R 计数）。")
    elif bcf:
        a(f"- **B** [观测]：BCC 首正损伤帧 L/R={bcf['left_gt0']}/{bcf['right_gt0']}，LU={bcf['zone']['LU']}；是否“仍左上肩”按该计数判断。")
    else:
        a("- **B** [观测]：扫描范围内未见 BCC Damage>0。")
    # C
    a1b = R["asymmetry"]["B1"]["at_Uy_-1.625mm"]["asym_index"]
    a1c = R["asymmetry"]["BCC"]["at_Uy_-1.625mm"]["asym_index"]
    a(f"- **C** [观测]：Uy≈-1.625 mm 时 asym=(L−R)/(L+R)：B1={a1b:.2f}，BCC={a1c:.2f}。")
    if abs(a1c) < abs(a1b) - 0.1:
        a("  [推断] BCC 下左右不对称有所减弱。")
    elif abs(a1c) > abs(a1b) + 0.1:
        a("  [推断] BCC 下左右不对称未见减弱（甚至更大）。")
    else:
        a("  [推断] 在该 Uy 对齐点，不对称变化不明显。")
    # D
    a("- **D** [观测]：断键空间见 `CMP_*_bonds_*.png` 与 JSON `bonds`；")
    a("  仅当中心条带 broken 占优且先于/主导端区时，才可称“转为中心主导劈裂”。")
    a("  **不得**把未观测到的中心起裂写成已发生。具体占比见各帧 near_pole/near_xin。")
    # E
    a(
        f"- **E** [观测]：相对 B1，BCC 峰载比={abs(R['peaks']['BCC']['Fy'])/abs(R['peaks']['B1']['Fy']):.2f}，"
        f"峰|Uy|比={abs(R['peaks']['BCC']['Uy'])/abs(R['peaks']['B1']['Uy']):.2f}；"
        f"B0/B1 峰载比={abs(R['peaks']['B0']['Fy'])/abs(R['peaks']['B1']['Fy']):.3f}。"
    )
    a("  [推断] 峰强/峰位移差异同时来自组构有序、N/φ/CN/键拓扑等，需分项解读。")
    a("")
    a("## 未知与限制")
    a("")
    a("- VTK 输出间隔导致首损时刻只能给区间。")
    a("- 无求解器真实 bond 初始化距离源码；断键图为 VTK `broken` 场，几何候选接触≠真实键。")
    a("- B0 缺长程峰后 VTK；BCC 与 B1 非严格单因素（N/φ/CN 不同）。")
    a("")
    a("本报告只读，未修改结果，未启动计算。")
    a("")
    (REP / "REPORT_B0_B1_BCC_comparison.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
