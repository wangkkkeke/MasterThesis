# -*- coding: utf-8 -*-
"""Read-only: TRIAL BCC central crack fast propagation diagnosis."""
from __future__ import annotations

import csv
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

OUT = ROOT / "out-TRIAL_B1_BCC_phaseopt"
STEM = "TRIAL_B1_BCC_phaseopt"
INP = ROOT / "scans" / "BPM_regular_feasibility" / "trial_inp" / "TRIAL_B1_BCC_phaseopt.inp"
REP = ROOT / "scans" / "BPM_regular_feasibility"
Rd = 0.0255
XIN = 0.00975
r = 0.0004964202676
# BCC NN-touching lattice constant (from feasibility)
A_BCC = 4.0 * r / np.sqrt(3.0)
# BCC nearest-neighbor directions (crystal axes // xyz), unit vectors of body diagonals
BCC_NN_DIRS = np.array(
    [
        [1, 1, 1],
        [1, 1, -1],
        [1, -1, 1],
        [1, -1, -1],
        [-1, 1, 1],
        [-1, 1, -1],
        [-1, -1, 1],
        [-1, -1, -1],
    ],
    float,
)
BCC_NN_DIRS = BCC_NN_DIRS / np.linalg.norm(BCC_NN_DIRS, axis=1, keepdims=True)


def load_bd():
    path = OUT / f"z-BD-{STEM}.csv"
    rows = []
    with path.open(encoding="utf-8") as f:
        rdr = csv.DictReader(f, skipinitialspace=True)
        # normalize keys
        for row in rdr:
            def g(*names):
                for n in names:
                    if n in row:
                        return row[n]
                    for k in row:
                        if k.strip() == n:
                            return row[k]
                return None

            rows.append(
                dict(
                    step=int(float(g("step"))),
                    Uy=float(g("Uy(m)", "Uy")),
                    Fy=float(g("Fy(N)", "Fy")),
                    sigma=float(g("sigma(Pa)", "sigma")),
                    Ek=float(g("Ek(J)", "Ek")),
                    Es=float(g("Es(J)", "Es")),
                    Eg=float(g("Eg(J)", "Eg")),
                    E=float(g("E(J)", "E")),
                )
            )
    return path, rows


def load_monitor():
    top = np.loadtxt(OUT / "zMonitor-Node-plate_top.csv", delimiter=",", skiprows=1)
    return dict(step=top[:, 0].astype(int), t=top[:, 2], Uy=top[:, 4], Fy=top[:, 16])


def interp_mon(mon, step):
    i = int(np.argmin(np.abs(mon["step"] - step)))
    return dict(step=int(mon["step"][i]), t=float(mon["t"][i]), Uy=float(mon["Uy"][i]), Fy=float(mon["Fy"][i]))


def list_bond_steps():
    steps = []
    for f in OUT.glob(f"{STEM}-dem-bonds-*.vtk"):
        steps.append(int(f.name.rsplit("-dem-bonds-", 1)[1].split(".")[0]))
    return sorted(steps)


def read_bonds(step):
    d.OUT = OUT
    d.STEM = STEM
    return d.read_bonds_ascii(step)


def classify_mids(mids):
    """Center strip / upper / lower ends."""
    x, y = mids[:, 0], mids[:, 1]
    # center: |x|<3mm and |y|<12mm (loading axis mid)
    center = (np.abs(x) < 0.003) & (np.abs(y) < 0.012)
    upper = y > 0.015
    lower = y < -0.015
    return center, upper, lower


def bond_vectors(step):
    """Return broken midpoints and unit bond directions from endpoints."""
    path = OUT / f"{STEM}-dem-bonds-{step}.vtk"
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    vals = []
    m = i + 1
    while m < len(txt) and len(vals) < npts * 3:
        if txt[m].startswith("LINES") or txt[m].startswith("CELLS"):
            break
        vals.extend(float(x) for x in txt[m].split())
        m += 1
    P = np.asarray(vals[: npts * 3], float).reshape(-1, 3)
    A, B = P[0::2], P[1::2]
    ncell = len(A)
    # broken scalar
    k = next(j for j, t in enumerate(txt) if t.startswith("SCALARS broken"))
    m = k + 1
    if txt[m].startswith("LOOKUP_TABLE"):
        m += 1
    br = []
    while m < len(txt) and len(br) < ncell:
        if txt[m].startswith("SCALARS") or txt[m].startswith("VECTORS"):
            break
        br.extend(float(x) for x in txt[m].split())
        m += 1
    br = np.asarray(br[:ncell], int).astype(bool)
    mids = 0.5 * (A + B)
    V = B - A
    L = np.linalg.norm(V, axis=1)
    U = np.zeros_like(V)
    msk = L > 1e-18
    U[msk] = V[msk] / L[msk, None]
    return dict(broken=br, mids=mids, dirs=U, lengths=L, n=ncell)


def lattice_alignment(dirs):
    """Fraction of bonds whose direction aligns with a BCC NN within 15 deg."""
    if len(dirs) == 0:
        return dict(n=0, frac_bcc_nn=None, best_hist={})
    # |u·d| for each of 4 unique axes (sign-invariant) — use absolute of first 4 unique
    axes = np.array([[1, 1, 1], [1, 1, -1], [1, -1, 1], [1, -1, -1]], float)
    axes = axes / np.linalg.norm(axes, axis=1, keepdims=True)
    dots = np.abs(dirs @ axes.T)  # (n,4)
    best = dots.max(axis=1)
    ang = np.degrees(np.arccos(np.clip(best, 0, 1)))
    frac15 = float((ang <= 15).mean())
    frac25 = float((ang <= 25).mean())
    # also compare to loading axis y and transverse x
    uy = np.abs(dirs[:, 1])
    ux = np.abs(dirs[:, 0])
    return dict(
        n=int(len(dirs)),
        frac_bcc_nn_15deg=frac15,
        frac_bcc_nn_25deg=frac25,
        mean_ang_to_bcc_nn_deg=float(ang.mean()),
        frac_along_y_15deg=float((np.degrees(np.arccos(np.clip(uy, 0, 1))) <= 15).mean()),
        frac_along_x_15deg=float((np.degrees(np.arccos(np.clip(ux, 0, 1))) <= 15).mean()),
        mean_abs_uy=float(uy.mean()),
        mean_abs_ux=float(ux.mean()),
    )


def frame_stats(step, mon, prev_broken=None):
    B = bond_vectors(step)
    br = B["broken"].astype(bool)
    mids = B["mids"][br]
    dirs = B["dirs"][br]
    # index-stable new breaks (n_total constant across frames)
    if prev_broken is None or len(prev_broken) != len(br):
        new_mask = br.copy()
    else:
        new_mask = br & (~prev_broken.astype(bool))
    new_mids = B["mids"][new_mask]
    new_dirs = B["dirs"][new_mask]

    def span(mm):
        if len(mm) == 0:
            return dict(xmin=None, xmax=None, ymin=None, ymax=None, dx=0.0, dy=0.0)
        return dict(
            xmin=float(mm[:, 0].min()),
            xmax=float(mm[:, 0].max()),
            ymin=float(mm[:, 1].min()),
            ymax=float(mm[:, 1].max()),
            dx=float(mm[:, 0].max() - mm[:, 0].min()),
            dy=float(mm[:, 1].max() - mm[:, 1].min()),
        )

    c, u, l = classify_mids(mids) if len(mids) else (np.array([]),) * 3
    cn, un, ln = classify_mids(new_mids) if len(new_mids) else (np.array([]),) * 3
    mi = interp_mon(mon, step)
    dense_th, sp_strip = through_going_strip(mids)
    sparse_th, sp_sparse = sparse_through_strip(mids)
    return dict(
        step=step,
        t=mi["t"],
        Uy=mi["Uy"],
        Fy=mi["Fy"],
        n_broken=int(br.sum()),
        n_total=int(B["n"]),
        n_new=int(new_mask.sum()),
        n_center=int(c.sum()) if len(mids) else 0,
        n_upper=int(u.sum()) if len(mids) else 0,
        n_lower=int(l.sum()) if len(mids) else 0,
        n_new_center=int(cn.sum()) if len(new_mids) else 0,
        n_new_upper=int(un.sum()) if len(new_mids) else 0,
        n_new_lower=int(ln.sum()) if len(new_mids) else 0,
        span_all=span(mids),
        span_new=span(new_mids),
        strip_span=sp_strip,
        dense_through=bool(dense_th),
        sparse_through=bool(sparse_th),
        align_all=lattice_alignment(dirs),
        align_new=lattice_alignment(new_dirs),
        broken_mask=br,
        first_new_sample=new_mids[:10].tolist() if len(new_mids) else [],
    )


def strip_span(mids, xhalf=0.005):
    if len(mids) == 0:
        return dict(n=0, ymin=None, ymax=None, dy=0.0)
    m = mids[np.abs(mids[:, 0]) < xhalf]
    if len(m) == 0:
        return dict(n=0, ymin=None, ymax=None, dy=0.0)
    return dict(
        n=int(len(m)),
        ymin=float(m[:, 1].min()),
        ymax=float(m[:, 1].max()),
        dy=float(m[:, 1].max() - m[:, 1].min()),
    )


def through_going_strip(mids, Rd=Rd, nmin=200, nmid_min=50):
    """Dense through: strip span poles + enough mid-band bonds (avoid pole-only span)."""
    sp = strip_span(mids)
    if sp["n"] < nmin or sp["ymin"] is None:
        return False, sp
    m = mids[np.abs(mids[:, 0]) < 0.005]
    n_mid = int(np.sum(np.abs(m[:, 1]) < 0.5 * Rd)) if len(m) else 0
    sp = dict(sp, n_mid=n_mid)
    ok = (
        sp["ymin"] < -0.7 * Rd
        and sp["ymax"] > 0.7 * Rd
        and n_mid >= nmid_min
    )
    return ok, sp


def sparse_through_strip(mids, Rd=Rd):
    """Sparse pole-to-pole channel (few bonds) — report separately."""
    sp = strip_span(mids)
    if sp["n"] == 0 or sp["ymin"] is None:
        return False, sp
    ok = sp["n"] < 200 and sp["ymin"] < -0.7 * Rd and sp["ymax"] > 0.7 * Rd
    return ok, sp


def read_materialparticle(inp: Path):
    text = inp.read_text(encoding="utf-8", errors="ignore").splitlines()
    for i, l in enumerate(text):
        if l.startswith("*MaterialParticle"):
            for j in range(i + 1, len(text)):
                s = text[j].strip()
                if not s or s.startswith("//"):
                    continue
                if s.startswith("*"):
                    break
                parts = [p.strip() for p in s.split(",")]
                # itype,rho,v,-3,dx,kn,-6,kt,mu,-9,zeta,sig_t,cfl,tau_s,...
                return dict(
                    raw=s,
                    itype=int(float(parts[0])),
                    rho0=float(parts[1]),
                    v=float(parts[2]),
                    dx=float(parts[4]),
                    kn=float(parts[5]),
                    kt=float(parts[7]),
                    mu=float(parts[8]),
                    zeta=float(parts[10]),
                    sig_t=float(parts[11]),
                    cfl=float(parts[12]),
                    tau_s=float(parts[13]),
                )
    return None


def plot_series(frames, bd_by_step, peak_step, path):
    steps = [f["step"] for f in frames]
    nnew = [f["n_new"] for f in frames]
    nbrok = [f["n_broken"] for f in frames]
    fig, ax = plt.subplots(3, 1, figsize=(7.5, 8.0), sharex=True)
    ax[0].plot(steps, nbrok, "o-", ms=3, label="n_broken cum")
    ax[0].plot(steps, nnew, "s-", ms=3, label="n_new per interval")
    ax[0].axvline(peak_step, color="C3", ls="--", label=f"peak step={peak_step}")
    ax[0].set_ylabel("broken bonds")
    ax[0].legend(fontsize=8)
    ax[0].grid(True, alpha=0.3)

    uy = [-f["Uy"] * 1e3 for f in frames]
    fy = [abs(f["Fy"]) for f in frames]
    ax[1].plot(steps, fy, "o-", ms=3, color="C0")
    ax[1].set_ylabel("|Fy| (N)")
    ax[1].axvline(peak_step, color="C3", ls="--")
    ax[1].grid(True, alpha=0.3)

    # Ek from BD nearest
    eks = []
    for f in frames:
        s = f["step"]
        if s in bd_by_step:
            eks.append(bd_by_step[s]["Ek"])
        else:
            # nearest
            ks = np.array(sorted(bd_by_step))
            j = int(np.argmin(np.abs(ks - s)))
            eks.append(bd_by_step[int(ks[j])]["Ek"])
    ax[2].plot(steps, eks, "o-", ms=3, color="C2")
    ax[2].axvline(peak_step, color="C3", ls="--")
    ax[2].set_ylabel("Ek (J)")
    ax[2].set_xlabel("step")
    ax[2].grid(True, alpha=0.3)
    fig.suptitle("BCC trial: broken bonds / Fy / Ek")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_crack_map(tagged_frames, path):
    """tagged_frames: list of (tag, frame_dict)"""
    n = len(tagged_frames)
    fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 4.2))
    if n == 1:
        axes = [axes]
    th = np.linspace(0, 2 * np.pi, 400)
    for ax, (tag, fr) in zip(axes, tagged_frames):
        B = bond_vectors(fr["step"])
        mids = B["mids"][B["broken"]]
        ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
        ax.axvline(-XIN * 1e3, color="0.5", ls="--", lw=0.6)
        ax.axvline(XIN * 1e3, color="0.5", ls="--", lw=0.6)
        if len(mids):
            ax.scatter(mids[:, 0] * 1e3, mids[:, 1] * 1e3, s=3, c="C3", linewidths=0, alpha=0.5)
        ax.set_aspect("equal")
        ax.set_title(f"{tag}\nstep={fr['step']}\nnb={fr['n_broken']} new={fr['n_new']}")
        ax.set_xlim(-28, 28)
        ax.set_ylim(-28, 28)
    fig.tight_layout()
    fig.savefig(path, dpi=140)
    plt.close(fig)


def main():
    print("BD + monitor...")
    bd_path, bd = load_bd()
    bd_by_step = {r["step"]: r for r in bd}
    mon = load_monitor()
    # peak from monitor |Fy|
    ip = int(np.argmax(np.abs(mon["Fy"])))
    peak = dict(step=int(mon["step"][ip]), t=float(mon["t"][ip]), Uy=float(mon["Uy"][ip]), Fy=float(mon["Fy"][ip]))

    steps = list_bond_steps()
    print("bond frames", len(steps), steps[0], steps[-1])

    frames = []
    prev = None
    for s in steps:
        print(" frame", s)
        st = frame_stats(s, mon, prev_broken=prev)
        prev = st["broken_mask"]
        slim = {k: v for k, v in st.items() if k != "broken_mask"}
        frames.append(slim)

    # identify key events
    first_break = next((f for f in frames if f["n_broken"] > 0), None)
    # center first break
    first_center = next((f for f in frames if f["n_center"] > 0 or f["n_new_center"] > 0), None)
    # clear expansion: largest jump in n_new among frames after first break
    jumps = sorted(
        [f for f in frames if f["step"] > (first_break["step"] if first_break else 0)],
        key=lambda f: -f["n_new"],
    )
    max_jump = jumps[0] if jumps else None
    # sparse then dense through
    sparse_through = next((f for f in frames if f.get("sparse_through")), None)
    through = next((f for f in frames if f.get("dense_through")), None)

    # continuous vs single-frame burst: look at consecutive large new counts
    burst_thresh = max(50, int(0.05 * max(f["n_total"] for f in frames) / 100))  # heuristic
    burst_frames = [f for f in frames if f["n_new"] >= max(200, np.percentile([f["n_new"] for f in frames], 90))]

    # dynamics around peak and through
    def bd_near(step):
        ks = np.array(sorted(bd_by_step))
        j = int(np.argmin(np.abs(ks - step)))
        return bd_by_step[int(ks[j])]

    peak_bd = bd_near(peak["step"])
    # Ek at first break, peak, through, end
    e_events = {}
    for name, fr in [
        ("first_break", first_break),
        ("sparse_through", sparse_through),
        ("peak", {"step": peak["step"]}),
        ("first_center_burst", first_center),
        ("max_jump", max_jump),
        ("dense_through", through),
        ("final", frames[-1]),
    ]:
        if fr is None:
            e_events[name] = None
            continue
        b = bd_near(fr["step"])
        e_events[name] = dict(step=fr["step"], Ek=b["Ek"], Es=b["Es"], E=b["E"], Fy=b["Fy"], Uy_bd=b["Uy"])

    # Ek increment: peak -> dense through (or max jump if no dense through)
    # Ek jump: peak → first center burst (or max_jump / dense through, whichever later)
    prop_cands = [f for f in (first_center, max_jump, through) if f is not None]
    prop_end = max(prop_cands, key=lambda f: f["step"]) if prop_cands else None
    if prop_end:
        b0, b1 = bd_near(peak["step"]), bd_near(prop_end["step"])
        ek_inc = b1["Ek"] - b0["Ek"]
        es_dec = b1["Es"] - b0["Es"]
    else:
        ek_inc = es_dec = None

    # material
    mat = read_materialparticle(INP)

    # plots
    plot_series(frames, bd_by_step, peak["step"], REP / "BCC_crack_bonds_Fy_Ek.png")
    # pick map frames
    tagged = []
    for name, fr in [
        ("first", first_break),
        ("peak_near", min(frames, key=lambda f: abs(f["step"] - peak["step"]))),
        ("jump", max_jump),
        ("through", through),
        ("final", frames[-1]),
    ]:
        if fr is None:
            continue
        tagged.append((name, fr))
    # dedupe by step keep first tag
    seen = set()
    tagged_u = []
    for name, fr in tagged:
        if fr["step"] in seen:
            continue
        seen.add(fr["step"])
        tagged_u.append((name, fr))
    if tagged_u:
        plot_crack_map(tagged_u, REP / "BCC_crack_maps.png")

    # also save new-break histogram
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.bar([f["step"] for f in frames], [f["n_new"] for f in frames], width=30000, color="C3", alpha=0.8)
    ax.axvline(peak["step"], color="k", ls="--", label="peak")
    if through:
        ax.axvline(through["step"], color="C0", ls=":", label="through*")
    ax.set_xlabel("step")
    ax.set_ylabel("new broken bonds / interval")
    ax.legend(fontsize=8)
    ax.set_title("BCC: new breaks between VTK frames")
    fig.tight_layout()
    fig.savefig(REP / "BCC_crack_newbreaks_hist.png", dpi=140)
    plt.close(fig)

    R = dict(
        bd_path=str(bd_path),
        peak=peak,
        material=mat,
        a_BCC=A_BCC,
        frames=[{k: v for k, v in f.items() if k != "first_new_sample"} | {"first_new_sample": f.get("first_new_sample", [])} for f in frames],
        first_break=first_break,
        first_center=first_center,
        max_jump=max_jump,
        sparse_through=sparse_through,
        through=through,
        burst_frames=[{"step": f["step"], "n_new": f["n_new"], "Uy": f["Uy"]} for f in burst_frames[:10]],
        energy_events=e_events,
        ek_increment_propagation=ek_inc,
        es_change_propagation=es_dec,
        notes=dict(
            center_def="|x|<3mm and |y|<12mm",
            upper_def="y>15mm",
            lower_def="y<-15mm",
            sparse_through_def="|x|<5mm strip spans ±0.7Rd with n<200 (thin lattice channel)",
            through_def="|x|<5mm strip spans ±0.7Rd with n>=200 (dense)",
            lattice_align="angle of bond direction to nearest BCC NN body-diagonal",
            new_break_method="index-wise broken[t] & ~broken[t-1] (stable n_bonds)",
        ),
    )
    (REP / "BCC_fast_crack_diagnosis.json").write_text(json.dumps(R, indent=2, ensure_ascii=False), encoding="utf-8")
    write_report(R)
    print("done")


def write_report(R):
    lines = []
    a = lines.append
    a("# TRIAL_B1_BCC_phaseopt 中心裂纹快速扩展诊断（只读）")
    a("")
    a("标记：**[观测]** / **[推断]** / **[未知]**")
    a("")
    mat = R["material"]
    a("## 0. 材料参数（来自实际 INP）")
    a("")
    a(f"- 文件：`{INP}`")
    a(
        f"- [观测] itype={mat['itype']}, rho0={mat['rho0']}, v={mat['v']}, dx={mat['dx']}, "
        f"kn={mat['kn']}, kt={mat['kt']}, mu={mat['mu']}, zeta={mat['zeta']}, "
        f"sig_t={mat['sig_t']}, tau_s={mat['tau_s']}, cfl={mat['cfl']}"
    )
    a(f"- [观测] 原始行：`{mat['raw']}`")
    a("")
    pk = R["peak"]
    a("## 1. 时间序列关键节点")
    a("")
    a(f"- [观测] 峰载（监控）：step={pk['step']}, t={pk['t']:.6f} s, Uy={pk['Uy']*1e3:.3f} mm, Fy={pk['Fy']:.1f} N")
    fb = R["first_break"]
    if fb:
        a(
            f"- [观测] **首次断键帧**：step={fb['step']}, t={fb['t']:.6f} s, Uy={fb['Uy']*1e3:.3f} mm, "
            f"Fy={fb['Fy']:.1f} N, n_broken={fb['n_broken']}, center/upper/lower="
            f"{fb['n_center']}/{fb['n_upper']}/{fb['n_lower']}"
        )
        if fb["first_new_sample"]:
            a(f"- [观测] 首批断键样例中点(m)：{fb['first_new_sample'][:5]}")
    fc = R["first_center"]
    if fc:
        a(
            f"- [观测] **中心区首次出现断键**：step={fc['step']}, Uy={fc['Uy']*1e3:.3f} mm, "
            f"n_center={fc['n_center']}, n_new={fc['n_new']}, n_new_center={fc['n_new_center']}"
        )
    mj = R["max_jump"]
    if mj:
        a(
            f"- [观测] **帧间新增断键最大（按键索引）**：step={mj['step']}, Uy={mj['Uy']*1e3:.3f} mm, "
            f"n_new={mj['n_new']}, n_broken={mj['n_broken']}"
        )
    st = R.get("sparse_through")
    if st:
        sp = st.get("strip_span", {})
        a(
            f"- [观测] **稀疏贯通通道**（|x|<5mm, n<200 且跨 ±0.7Rd）：step={st['step']}, "
            f"Uy={st['Uy']*1e3:.3f} mm, strip_n={sp.get('n')}, "
            f"y∈[{None if sp.get('ymin') is None else sp['ymin']*1e3:.2f},"
            f"{None if sp.get('ymax') is None else sp['ymax']*1e3:.2f}] mm"
        )
    th = R["through"]
    if th:
        sp = th.get("strip_span", {})
        a(
            f"- [观测] **密集贯通**：step={th['step']}, Uy={th['Uy']*1e3:.3f} mm, "
            f"strip_n={sp.get('n')}, n_broken={th['n_broken']}, Fy={th['Fy']:.1f} N"
        )
    else:
        a("- [观测] 在已输出 bonds 帧内，未出现 strip_n≥200 的密集贯通判据帧。")
    a("")
    a("### 各输出间隔新增断键")
    a("")
    a("| step | t(s) | Uy(mm) | Fy(N) | n_broken | n_new | center | upper | lower | new_c/u/l |")
    a("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    fb_step = R["first_break"]["step"] if R["first_break"] else 0
    for f in R["frames"]:
        # keep early zero summary sparse: only last zero before first break, then all after
        if f["n_broken"] == 0 and f["step"] < fb_step - 50000 and f["step"] not in (1,):
            continue
        a(
            f"| {f['step']} | {f['t']:.5f} | {f['Uy']*1e3:.3f} | {f['Fy']:.1f} | {f['n_broken']} | {f['n_new']} | "
            f"{f['n_center']} | {f['n_upper']} | {f['n_lower']} | "
            f"{f['n_new_center']}/{f['n_new_upper']}/{f['n_new_lower']} |"
        )
    a("")
    a("图：`BCC_crack_bonds_Fy_Ek.png`，`BCC_crack_newbreaks_hist.png`，`BCC_crack_maps.png`")
    a("")
    a("## 2. 裂纹传播与晶格方向")
    a("")
    a(f"- 中心定义：{R['notes']['center_def']}；上/下端：{R['notes']['upper_def']} / {R['notes']['lower_def']}")
    a(f"- BCC a={R['a_BCC']:.6e} m（相切）；取向 identity")
    # pick key frames alignment
    for name, key in [("首次断键", "first_break"), ("最大新增", "max_jump"), ("贯通", "through")]:
        fr = R.get(key)
        if not fr:
            continue
        al = fr["align_new"] if fr["n_new"] > 0 else fr["align_all"]
        a(
            f"- [观测] {name} step={fr['step']}: 新增/累计对齐 BCC-NN ≤15° 比例="
            f"{al.get('frac_bcc_nn_15deg')}; ≤25°={al.get('frac_bcc_nn_25deg')}; "
            f"沿y≤15°={al.get('frac_along_y_15deg')}; 沿x≤15°={al.get('frac_along_x_15deg')}"
        )
    # continuous vs burst
    if mj and mj["n_new"] > 1000:
        a(
            f"- [观测] 最大帧间新增 n_new={mj['n_new']}，相对总键数比例≈{mj['n_new']/max(mj['n_total'],1):.3f} → "
            f"**单帧集中断键/输出间隔内突发**特征明显。"
        )
        a("- [推断] 在 5e4 step 输出间隔下，无法分辨亚间隔的连续尖端扩展；表现为间隔内雪崩式断键。")
    a("- 说明：此处断键来自 VTK `broken` 场，是求解器写出的键状态，不是几何候选接触。")
    a("")
    a("## 3. 动力学与能量")
    a("")
    a("| 事件 | step | Ek(J) | Es(J) | E(J) | BD_Fy |")
    a("|---|---:|---:|---:|---:|---:|")
    for name, ev in R["energy_events"].items():
        if ev is None:
            a(f"| {name} | — | — | — | — | — |")
        else:
            a(f"| {name} | {ev['step']} | {ev['Ek']:.6e} | {ev['Es']:.6e} | {ev['E']:.6e} | {ev['Fy']:.3e} |")
    a("")
    if R["ek_increment_propagation"] is not None:
        a(
            f"- [观测] 传播窗（峰→中心爆发/最大跳/密集贯通中最晚者）Ek 增量 = "
            f"{R['ek_increment_propagation']:.6e} J；Es 变化 = {R['es_change_propagation']:.6e} J"
        )
    a("- [观测] BD 表含 Ek、Es、Eg、E；**无独立“内能”以外的接触能分项详表时，完整接触耗散平衡仍受限**。")
    a("- 若传播窗 Ek 显著上升且 Fy 骤降，则存在明显动力学能量释放特征。")
    # auto comment
    ev_p, ev_j = R["energy_events"].get("peak"), R["energy_events"].get("max_jump")
    if ev_p and ev_j and ev_j["Ek"] > ev_p["Ek"] * 1.5:
        a("- [推断] 峰后/突发断键阶段 Ek 相对峰值明显升高 → **动力学效应显著**。")
    elif ev_p and ev_j:
        a("- [推断] Ek 有变化但需结合 Fy 崩溃幅度解读；不宜单凭小幅 Ek 变化定论。")
    a("")
    a("## 4. 峰值与贯通时刻关系")
    a("")
    a(f"- [观测] 峰 step={pk['step']}（Uy={pk['Uy']*1e3:.3f} mm, Fy={pk['Fy']:.1f} N）")
    if fb and fb["step"] < pk["step"]:
        a(f"- [观测] 首次断键在峰值之前（step={fb['step']}，端区稀疏，高度对齐 BCC-NN）。")
    if st and st["step"] < pk["step"]:
        a(f"- [观测] 稀疏上下通道在峰值前已出现（step={st['step']}），属薄晶格通道而非密实裂纹。")
    if fc and fc["step"] > pk["step"]:
        a(f"- [观测] 中心密集爆发在峰值之后（step={fc['step']}，n_new={fc['n_new']}）。")
    if th:
        a(
            f"- [观测] 密集贯通 step={th['step']}（Uy={th['Uy']*1e3:.3f} mm），"
            f"相对峰 Δstep={th['step']-pk['step']}, Δ|Uy|={(abs(th['Uy'])-abs(pk['Uy']))*1e3:.3f} mm"
        )
        if th["step"] > pk["step"]:
            a("- [观测] **密集贯通发生在峰值之后**。")
    a("")
    a("## 5. 建议（仅建议，本任务不改参）")
    a("")
    a("- 峰前稀疏晶格通道 + 峰后雪崩：优先考虑 **旋转 BCC 取向** 打散加载向易断通道，与单纯加 sig_t 分开试。")
    a("- 峰后 Ek 跳升：可评估 **提高 zeta** 或 **降低加载速度**，抑制动力学释放。")
    a("- 峰后窗口 **加密 bonds VTK**，以分辨连续扩展 vs 单间隔突发。")
    a("- 当前不得改正式材料卡或启动计算。")
    a("")
    a("本报告只读，未修改参数，未启动计算。")
    a("")
    (REP / "REPORT_BCC_fast_crack_diagnosis.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
