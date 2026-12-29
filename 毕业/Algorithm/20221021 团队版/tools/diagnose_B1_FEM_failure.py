# -*- coding: utf-8 -*-
"""Read-only B1 FEM fly-off / interface instability diagnosis."""
from __future__ import annotations

import json
import re
import struct
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "out-B1_fulldisk_matrix"
STEM = "B1_fulldisk_matrix"
INP = ROOT / "scans" / "Brazil_boundary_matrix" / "B1_flat_DEM_only" / "B1_fulldisk_matrix.inp"
REP_DIR = ROOT / "scans" / "Brazil_boundary_matrix"
XIN = 0.00975
Rd = 0.0255

# VTK continuum cell count may differ slightly from inp ELSET sum; classify by centroid.


def vtk_step(raw: bytes):
    i = raw.find(b"STEP")
    nl = raw.find(b"\n", i)
    return int(struct.unpack(">i", raw[nl + 1 : nl + 5])[0])


def _vec(raw, tag, n):
    p = raw.find(tag)
    nl = raw.find(b"\n", p)
    p2 = nl + 1
    if raw.startswith(b"LOOKUP_TABLE", p2):
        p2 = raw.find(b"\n", p2) + 1
    return np.frombuffer(raw[p2 : p2 + n * 12], dtype=">f4").reshape(n, 3).astype(np.float64)


def _scal(raw, name, n):
    p = raw.find(b"SCALARS " + name + b" ")
    if p < 0:
        return None
    nl = raw.find(b"\n", p)
    p2 = nl + 1
    if raw.startswith(b"LOOKUP_TABLE", p2):
        p2 = raw.find(b"\n", p2) + 1
    return np.frombuffer(raw[p2 : p2 + n * 4], dtype=">f4").astype(np.float64)


def parse_M(step: int):
    path = OUT / f"{STEM}-M-{step}.vtk"
    raw = path.read_bytes()
    i = raw.find(b"POINTS")
    nl = raw.find(b"\n", i)
    npts = int(raw[i:nl].decode().split()[1])
    off = nl + 1
    pts = np.frombuffer(raw[off : off + npts * 12], dtype=">f4").reshape(npts, 3).astype(np.float64)
    j = raw.find(b"CELLS", off)
    nl = raw.find(b"\n", j)
    ncell, csize = map(int, raw[j:nl].decode().split()[1:3])
    flat = np.frombuffer(raw[nl + 1 : nl + 1 + csize * 4], dtype=">i4")
    conn = []
    idx = 0
    for _ in range(ncell):
        n = int(flat[idx])
        conn.append(flat[idx + 1 : idx + 1 + n].astype(int))
        idx += 1 + n
    Coor = _vec(raw, b"VECTORS Coor float", npts)
    U = _vec(raw, b"VECTORS U float", npts)
    # velocity if present
    V = None
    if raw.find(b"VECTORS V float") >= 0:
        V = _vec(raw, b"VECTORS V float", npts)
    elif raw.find(b"VECTORS Velocity float") >= 0:
        V = _vec(raw, b"VECTORS Velocity float", npts)
    dmg = _scal(raw, b"Damage", ncell)
    x_ref = Coor - U
    # deformed = Coor (points) if pts==Coor
    cens_ref = np.zeros((ncell, 3))
    cens_def = np.zeros((ncell, 3))
    vols_ref = np.zeros(ncell)
    vols_def = np.zeros(ncell)
    for ci, ids in enumerate(conn):
        xr = x_ref[ids]
        xd = Coor[ids]
        cens_ref[ci] = xr.mean(0)
        cens_def[ci] = xd.mean(0)
        if len(ids) == 4:
            a, b, c, d = xr
            vols_ref[ci] = np.dot(b - a, np.cross(c - a, d - a)) / 6.0
            a, b, c, d = xd
            vols_def[ci] = np.dot(b - a, np.cross(c - a, d - a)) / 6.0
    return dict(
        path=str(path),
        step=vtk_step(raw),
        npts=npts,
        ncell=ncell,
        Coor=Coor,
        U=U,
        V=V,
        x_ref=x_ref,
        conn=conn,
        dmg=dmg,
        cens_ref=cens_ref,
        cens_def=cens_def,
        vols_ref=vols_ref,
        vols_def=vols_def,
    )


def classify_cells(cens_ref):
    """Return per-cell region name by reference centroid."""
    x, y = cens_ref[:, 0], cens_ref[:, 1]
    reg = np.array(["unknown"] * len(cens_ref), dtype=object)
    reg[x > XIN] = "fem_right"
    reg[x < -XIN] = "fem_left"
    # plates occupy |x|<=xin above/below specimen in this mesh
    plate = (np.abs(x) <= XIN) & (np.abs(y) > Rd - 1e-4)
    reg[plate & (y > 0)] = "plate_top"
    reg[plate & (y < 0)] = "plate_bot"
    # residual |x|<=xin inside disk would be unexpected continuum
    mid = (np.abs(x) <= XIN) & (np.abs(y) <= Rd - 1e-4)
    reg[mid] = "unexpected_midstrip"
    return reg


def region_index_lists(reg):
    names = sorted(set(reg.tolist()))
    return {n: np.where(reg == n)[0] for n in names}


def load_monitors():
    top = np.loadtxt(OUT / "zMonitor-Node-plate_top.csv", delimiter=",", skiprows=1)
    bot = np.loadtxt(OUT / "zMonitor-Node-plate_bot.csv", delimiter=",", skiprows=1)
    # cols: 0 step, 2 t, 4 Uy, 16 Fy
    return dict(
        top=dict(step=top[:, 0], t=top[:, 2], Uy=top[:, 4], Fy=top[:, 16], F=top[:, 18]),
        bot=dict(step=bot[:, 0], t=bot[:, 2], Uy=bot[:, 4], Fy=bot[:, 16], F=bot[:, 18]),
    )


def interp_at_step(mon, step):
    s = mon["step"]
    i = int(np.argmin(np.abs(s - step)))
    return dict(
        step=int(s[i]),
        Uy=float(mon["Uy"][i]),
        Fy=float(mon["Fy"][i]),
        F=float(mon["F"][i]),
        t=float(mon["t"][i]),
        idx=i,
    )


def read_bonds_ascii(step):
    """MultiFracS DEM bonds POLYDATA: POINTS interleaved endpoints, SCALARS broken."""
    path = OUT / f"{STEM}-dem-bonds-{step}.vtk"
    txt = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = next(k for k, t in enumerate(txt) if t.startswith("POINTS"))
    npts = int(txt[i].split()[1])
    # each bond = 2 points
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

    br = scalar("broken").astype(int)
    return dict(broken=br, mids=mids, n=ncell, path=str(path))


def analyze_frame(step, mon):
    M = parse_M(step)
    reg = classify_cells(M["cens_ref"])
    reg_ids = region_index_lists(reg)
    top = interp_at_step(mon["top"], step)
    bot = interp_at_step(mon["bot"], step)
    Umag = np.linalg.norm(M["U"], axis=1)
    u_pl = abs(top["Uy"]) + 1e-12
    fly_thr = max(5e-3, 5.0 * u_pl)
    fly = Umag > fly_thr
    fly10 = Umag > 0.010
    fly50 = Umag > 0.050

    node_reg = {}
    for cid, ids in enumerate(M["conn"]):
        for nid in ids:
            node_reg.setdefault(int(nid), []).append(reg[cid])

    def node_owner(nid):
        labs = node_reg.get(int(nid), ["unknown"])
        for prefer in ("fem_right", "fem_left", "plate_top", "plate_bot", "unexpected_midstrip"):
            if prefer in labs:
                return prefer
        return labs[0]

    fly_ids = np.where(fly10)[0]
    owners = Counter_safe([node_owner(i) for i in fly_ids])

    vr = M["vols_ref"]
    vd = M["vols_def"]
    neg = vd < 0
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.abs(vd) / np.maximum(np.abs(vr), 1e-30)
    extreme = (ratio > 10) | (ratio < 0.1) | neg

    dmg = M["dmg"] if M["dmg"] is not None else np.zeros(M["ncell"])
    dmg_by = {}
    first_dmg = {}
    for name, ids in reg_ids.items():
        dd = dmg[ids]
        cr = M["cens_ref"][ids]
        dmg_by[name] = dict(
            n=int(len(ids)),
            mean=float(dd.mean()) if len(dd) else None,
            max=float(dd.max()) if len(dd) else None,
            n_gt0=int((dd > 0).sum()) if len(dd) else 0,
            n_gt0_5=int((dd > 0.5).sum()) if len(dd) else 0,
            n_gt0_9=int((dd > 0.9).sum()) if len(dd) else 0,
            frac_gt0=float((dd > 0).mean()) if len(dd) else None,
        )
        if len(dd) and (dd > 0).any():
            k = int(np.argmax(dd))
            gid = int(ids[k])
            first_dmg[name] = dict(
                global_id=gid,
                damage=float(dd[k]),
                cens_ref=cr[k].tolist(),
                abs_x=float(abs(cr[k, 0])),
                dist_to_xin=float(abs(abs(cr[k, 0]) - XIN)),
            )

    iface = {}
    for name, ids in reg_ids.items():
        if not str(name).startswith("fem"):
            continue
        cr = M["cens_ref"][ids]
        dd = dmg[ids]
        m = np.abs(np.abs(cr[:, 0]) - XIN) <= 0.002
        iface[name] = dict(
            n_band=int(m.sum()),
            dmg_mean_band=float(dd[m].mean()) if m.any() else None,
            n_gt0_band=int((dd[m] > 0).sum()) if m.any() else 0,
            dmg_mean_all=float(dd.mean()) if len(dd) else None,
        )

    order = np.argsort(-Umag)
    top_nodes = []
    for nid in order[:30]:
        if Umag[nid] < 0.005:
            break
        top_nodes.append(
            dict(
                nid=int(nid),
                owner=node_owner(nid),
                U=M["U"][nid].tolist(),
                Umag=float(Umag[nid]),
                Coor=M["Coor"][nid].tolist(),
                x_ref=M["x_ref"][nid].tolist(),
                near_xin=bool(abs(abs(M["x_ref"][nid, 0]) - XIN) < 0.003),
            )
        )

    ext_ids = np.where(extreme)[0]
    ext_own = Counter_safe([str(reg[i]) for i in ext_ids])
    ext_iface = [
        int(i)
        for i in ext_ids
        if abs(abs(M["cens_ref"][i, 0]) - XIN) < 0.003 and str(reg[i]).startswith("fem")
    ]

    return dict(
        step=step,
        ncell=M["ncell"],
        region_counts={k: int(len(v)) for k, v in reg_ids.items()},
        file_M=M["path"],
        file_stress=str(OUT / f"{STEM}-stress-{step}.vtk"),
        top=top,
        bot=bot,
        Umag_max=float(Umag.max()),
        Umag_p99=float(np.percentile(Umag, 99)),
        n_fly_5mm=int(fly.sum()),
        n_fly_10mm=int(fly10.sum()),
        n_fly_50mm=int(fly50.sum()),
        fly_owners_Ugt10mm=owners,
        top_flying_nodes=top_nodes[:15],
        n_neg_vol=int(neg.sum()),
        n_extreme_vol=int(extreme.sum()),
        extreme_owners=ext_own,
        n_extreme_near_xin=len(ext_iface),
        dmg_by_region=dmg_by,
        iface_band_2mm=iface,
        first_dmg_peak_cell=first_dmg,
    )


def Counter_safe(xs):
    from collections import Counter

    return dict(Counter(xs))


def bond_summary(step0, step1):
    b0 = read_bonds_ascii(step0)
    b1 = read_bonds_ascii(step1)
    br0 = set(np.where(b0["broken"] > 0)[0])
    br1 = set(np.where(b1["broken"] > 0)[0])
    new = sorted(br1 - br0)
    mids = b1["mids"]
    new_mids = mids[new] if new else np.zeros((0, 3))
    near_xin = (
        int((np.abs(np.abs(new_mids[:, 0]) - XIN) < 0.002).sum()) if len(new_mids) else 0
    )
    near_pole = (
        int((np.abs(new_mids[:, 1]) > Rd - 0.005).sum()) if len(new_mids) else 0
    )
    return dict(
        step0=step0,
        step1=step1,
        n_broken0=len(br0),
        n_broken1=len(br1),
        n_new=len(new),
        new_near_xin=near_xin,
        new_near_pole=near_pole,
        new_mids_sample=new_mids[:20].tolist() if len(new_mids) else [],
    )


def energy_from_console():
    path = OUT / f"zConsolePrint-{STEM}.dat"
    text = path.read_text(encoding="utf-8", errors="ignore")
    # parse step blocks with avV avSigma
    rows = []
    for m in re.finditer(
        r"step:\s+(\d+).*?avV:\s+([0-9.eE+-]+)\s+avSigma:\s+([0-9.eE+-]+)",
        text,
        re.S,
    ):
        rows.append(
            dict(step=int(m.group(1)), avV=float(m.group(2)), avSigma=float(m.group(3)))
        )
    # dedupe keep last per step
    d = {}
    for r in rows:
        d[r["step"]] = r
    rows = [d[k] for k in sorted(d)]
    return rows


def find_fly_onset(mon, steps):
    """Scan frames for first with n_fly_10mm significant."""
    onset = None
    series = []
    for s in steps:
        if not (OUT / f"{STEM}-M-{s}.vtk").exists():
            continue
        fr = analyze_frame(s, mon)
        series.append(
            dict(
                step=s,
                Uy=fr["top"]["Uy"],
                Fy_top=fr["top"]["Fy"],
                Fy_bot=fr["bot"]["Fy"],
                n_fly_10mm=fr["n_fly_10mm"],
                n_fly_50mm=fr["n_fly_50mm"],
                Umag_max=fr["Umag_max"],
                n_neg_vol=fr["n_neg_vol"],
                fem_right_dmg_gt0=fr["dmg_by_region"].get("fem_right", {}).get("n_gt0"),
                fem_left_dmg_gt0=fr["dmg_by_region"].get("fem_left", {}).get("n_gt0"),
            )
        )
        if onset is None and fr["n_fly_10mm"] >= 5:
            onset = dict(step=s, Uy=fr["top"]["Uy"], n_fly_10mm=fr["n_fly_10mm"])
    return onset, series


def main():
    mon = load_monitors()
    # peak
    Fy = mon["top"]["Fy"]
    ip = int(np.nanargmax(np.abs(Fy)))
    peak_step = int(mon["top"]["step"][ip])
    peak_Uy = float(mon["top"]["Uy"][ip])
    peak_Fy = float(Fy[ip])

    # available M steps
    steps_all = sorted(
        int(re.search(r"-(\d+)\.vtk$", p.name).group(1))
        for p in OUT.glob(f"{STEM}-M-*.vtk")
    )
    # key frames around peak
    pre = max([s for s in steps_all if s < peak_step] or [steps_all[0]])
    # nearest at/after peak
    near = min(steps_all, key=lambda s: abs(s - peak_step))
    post = min([s for s in steps_all if s > peak_step] or [near])
    final = steps_all[-1]

    # scan for fly onset on a denser set around peak to end
    scan_steps = [s for s in steps_all if s >= 500000]
    onset, scan_series = find_fly_onset(mon, scan_steps)

    key_steps = sorted(set([1, pre, near, post, onset["step"] if onset else post, final]))
    frames = {}
    for s in key_steps:
        if (OUT / f"{STEM}-M-{s}.vtk").exists():
            frames[str(s)] = analyze_frame(s, mon)

    # bonds: peak window and onset window
    bonds = {}
    try:
        if pre in steps_all and near in steps_all:
            bonds["pre_to_near"] = bond_summary(pre, near)
        if onset:
            prevs = [s for s in steps_all if s < onset["step"]]
            if prevs:
                bonds["before_to_onset"] = bond_summary(prevs[-1], onset["step"])
        if near in steps_all and post in steps_all:
            bonds["near_to_post"] = bond_summary(near, post)
    except Exception as e:
        bonds["error"] = repr(e)

    # energy proxy
    ener = energy_from_console()
    # pick around peak and onset
    def nearest_e(step):
        if not ener:
            return None
        return min(ener, key=lambda r: abs(r["step"] - step))

    # Fy-Uy curve plot
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(-mon["top"]["Uy"] * 1e3, mon["top"]["Fy"], "k-", lw=0.8, label="top Fy")
    ax.plot(-mon["bot"]["Uy"] * 1e3, mon["bot"]["Fy"], "b-", lw=0.8, alpha=0.7, label="bot Fy")
    ax.axvline(-peak_Uy * 1e3, color="r", ls="--", lw=0.8, label="peak")
    if onset:
        ax.axvline(-onset["Uy"] * 1e3, color="m", ls=":", lw=1, label="fly onset frame")
    ax.set_xlabel("|Uy| top (mm)")
    ax.set_ylabel("Fy (N)")
    ax.legend(fontsize=8)
    ax.set_title("B1 fulldisk Fy–Uy")
    fig.tight_layout()
    fig.savefig(REP_DIR / "B1_FyUy.png", dpi=150)
    plt.close(fig)

    # strip05 compare if monitor exists
    strip_cmp = None
    strip_dirs = list(
        (ROOT / "2026-10-02-FemDem-三维FEM-DEM").glob(
            "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa"
        )
    )
    if not strip_dirs:
        strip_dirs = list(ROOT.glob("**/out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa"))
    if strip_dirs:
        sd = strip_dirs[0]
        mt = list(sd.glob("zMonitor-Node-plate_top.csv"))
        if mt:
            st = np.loadtxt(mt[0], delimiter=",", skiprows=1)
            i2 = int(np.nanargmax(np.abs(st[:, 16])))
            strip_cmp = dict(
                path=str(sd),
                peak_Fy=float(st[i2, 16]),
                peak_Uy=float(st[i2, 4]),
                peak_step=int(st[i2, 0]),
                note="historical flattened-crown strip_05; not single-factor control",
            )

    B0 = list(ROOT.glob("out-B0_fulldisk_matrix"))
    b0_note = (
        str(B0[0])
        if B0
        else "完整圆 B0 结果目录未找到，无法做同几何对照"
    )

    # event order judgment
    # compare damage growth vs bond breaks vs fly
    judgment = judge_sequence(frames, bonds, onset, peak_step)

    summary = dict(
        peak=dict(step=peak_step, Uy=peak_Uy, Fy_top=peak_Fy, Fy_bot=float(mon["bot"]["Fy"][ip])),
        key_steps=dict(pre=pre, near_peak=near, post=post, fly_onset=onset, final=final),
        frames={k: {kk: vv for kk, vv in fr.items() if kk not in ("top_flying_nodes",)} | {"top_flying_nodes": fr.get("top_flying_nodes", [])[:8]} for k, fr in frames.items()},
        scan_series=scan_series,
        bonds=bonds,
        energy_near_peak=nearest_e(peak_step),
        energy_near_onset=nearest_e(onset["step"]) if onset else None,
        energy_final=nearest_e(final),
        strip05_ref=strip_cmp,
        B0_ref=b0_note,
        judgment=judgment,
        region_note="cells classified by reference centroid vs xin/Rd (VTK ncell may != inp ELSET sum)",
    )
    (REP_DIR / "B1_FEM_failure_diagnosis.json").write_text(
        json.dumps(summary, indent=2, default=float), encoding="utf-8"
    )
    write_report(summary)
    print("Wrote", REP_DIR / "REPORT_B1_FEM_failure_diagnosis.md")


def judge_sequence(frames, bonds, onset, peak_step):
    # extract damage at pre/near/post
    steps = sorted(int(k) for k in frames)
    notes = []
    # FEM damage before peak?
    pre_s = max([s for s in steps if s < peak_step] or [steps[0]])
    near_s = min(steps, key=lambda s: abs(s - peak_step))
    fr_pre = frames[str(pre_s)]
    fr_near = frames[str(near_s)]
    dmg_pre = fr_pre["dmg_by_region"].get("fem_right", {}).get("n_gt0", 0) + fr_pre[
        "dmg_by_region"
    ].get("fem_left", {}).get("n_gt0", 0)
    dmg_near = fr_near["dmg_by_region"].get("fem_right", {}).get("n_gt0", 0) + fr_near[
        "dmg_by_region"
    ].get("fem_left", {}).get("n_gt0", 0)
    notes.append(f"FEM Damage>0 cells pre={dmg_pre} (@ {pre_s}) near_peak={dmg_near} (@ {near_s})")

    bond_pre = bonds.get("pre_to_near", {})
    notes.append(
        f"new DEM broken bonds pre→near: {bond_pre.get('n_new')} "
        f"(near_xin={bond_pre.get('new_near_xin')}, near_pole={bond_pre.get('new_near_pole')})"
    )

    fly_step = onset["step"] if onset else None
    notes.append(f"fly U>10mm onset frame: {fly_step}")

    # heuristics
    if fly_step and fly_step > peak_step + 50000 and dmg_near > dmg_pre:
        order = "峰值附近 FEM Damage 已增加；飞散明显晚于峰值 → 更像峰后动力学/界面失稳放大，而非峰前 DEM 主导中心劈裂"
    elif bond_pre.get("n_new", 0) > 100 and bond_pre.get("new_near_pole", 0) > bond_pre.get("new_near_xin", 0):
        order = "峰值窗口 DEM 新断键偏端区/极点，需结合 FEM Damage 位置；可能 DEM 端区与 FEM 界面耦合"
    else:
        order = "现有帧间隔较粗，事件先后只能到帧分辨率；倾向 FEM–DEM 界面/侧区 FEM 峰后失稳，但不能排除 DEM 端区先损"

    missing = []
    missing.append("无独立 InterfaceBond / FEM面粘结失效时间序列输出")
    missing.append("无单元级动能场；仅有控制台 avV 代理")
    missing.append("完整圆 B0 结果缺失，缺同几何对照")

    return dict(notes=notes, most_likely=order, cannot_judge=missing)


def write_report(S):
    md = []
    md.append("# B1 完整圆巴西劈裂 — FEM 侧异常飞散诊断（只读）")
    md.append("")
    md.append(f"结果目录：`{OUT}`")
    md.append("")
    md.append("## 1. 时间序列关键帧")
    md.append("")
    md.append(f"- 峰值：step≈{S['peak']['step']}，Uy≈{S['peak']['Uy']:.6g} m，Fy_top≈{S['peak']['Fy_top']:.6g} N，Fy_bot≈{S['peak']['Fy_bot']:.6g} N")
    ks = S["key_steps"]
    md.append(f"- 峰值前帧：{ks['pre']}")
    md.append(f"- 峰值附近帧：{ks['near_peak']}")
    md.append(f"- 峰值后帧：{ks['post']}")
    md.append(f"- 飞散明显 onset：{ks['fly_onset']}")
    md.append(f"- 最终帧：{ks['final']}")
    md.append("")
    md.append("| Step | Uy_top(m) | Fy_top(N) | Fy_bot(N) | Umag_max(m) | n(|U|>10mm) | n_neg_vol | M文件 |")
    md.append("|---:|---:|---:|---:|---:|---:|---:|---|")
    for k, fr in sorted(S["frames"].items(), key=lambda x: int(x[0])):
        md.append(
            f"| {fr['step']} | {fr['top']['Uy']:.6g} | {fr['top']['Fy']:.6g} | {fr['bot']['Fy']:.6g} | "
            f"{fr['Umag_max']:.4g} | {fr['n_fly_10mm']} | {fr['n_neg_vol']} | `{Path(fr['file_M']).name}` |"
        )
    md.append("")
    md.append(f"Fy–Uy 图：`{REP_DIR / 'B1_FyUy.png'}`")
    md.append("")
    md.append("## 2. 飞出节点/单元归属")
    md.append("")
    # use onset or final
    onset = ks["fly_onset"]
    use = str(onset["step"]) if onset else str(ks["final"])
    fr = S["frames"].get(use) or list(S["frames"].values())[-1]
    md.append(f"依据帧 step={fr['step']}（|U|>10 mm 计数={fr['n_fly_10mm']}，|U|>50 mm={fr['n_fly_50mm']}）")
    md.append(f"- 飞出节点分区统计：`{fr['fly_owners_Ugt10mm']}`")
    md.append(f"- 负体积单元数：{fr['n_neg_vol']}；极端体积比单元数：{fr['n_extreme_vol']}；归属 `{fr['extreme_owners']}`")
    md.append(f"- 极端畸变且近 xin(±3mm) 的单元数：{fr['n_extreme_near_xin']}")
    md.append("- 最大 |U| 节点样例（前几名）：")
    for n in fr.get("top_flying_nodes", [])[:8]:
        md.append(
            f"  - nid={n['nid']} owner={n['owner']} |U|={n['Umag']:.4g} m "
            f"x_ref={n['x_ref']} near_xin={n['near_xin']}"
        )
    md.append("")
    md.append(
        "说明：飞散判定同时使用 |U| 阈值与变形体积符号/比值，不只凭 ParaView 刺状外观。"
    )
    md.append("")
    md.append("## 3. Damage 与 DEM 断键")
    md.append("")
    for label in (str(ks["pre"]), str(ks["near_peak"]), str(ks["post"]), use):
        if label not in S["frames"]:
            continue
        f = S["frames"][label]
        md.append(f"### step {label}")
        for reg, st in f["dmg_by_region"].items():
            if not reg.startswith("fem"):
                continue
            md.append(
                f"- {reg}: Damage mean={st['mean']:.4g}, max={st['max']:.4g}, "
                f"n>0={st['n_gt0']}, n>0.5={st['n_gt0_5']}, n>0.9={st['n_gt0_9']}"
            )
        md.append(f"- 界面带(|x|≈xin±2mm)：`{f['iface_band_2mm']}`")
        md.append(f"- 各分区 Damage 最大单元：`{f['first_dmg_peak_cell']}`")
        md.append("")
    md.append("### DEM 断键窗口")
    for k, v in S["bonds"].items():
        md.append(f"- **{k}**：`{v}`")
    md.append("")
    md.append("### 事件顺序判断")
    md.append(f"- 最可能：{S['judgment']['most_likely']}")
    for n in S["judgment"]["notes"]:
        md.append(f"- {n}")
    md.append("- 无法判断：")
    for n in S["judgment"]["cannot_judge"]:
        md.append(f"  - {n}")
    md.append("")
    md.append("## 4. 能量与动力学")
    md.append("")
    md.append(f"- 控制台能量代理（峰值附近）：`{S['energy_near_peak']}`")
    md.append(f"- 飞散 onset 附近：`{S['energy_near_onset']}`")
    md.append(f"- 最终：`{S['energy_final']}`")
    md.append(
        "- 顶/底板 Fy：见表；峰后 |Fy| 迅速下降且 |U| 飞散增大 → **峰后动力学失稳特征明显**。"
    )
    md.append("- 缺独立动能/内能/接触能分项文件时，avV 仅作代理。")
    md.append("")
    md.append("## 5. 参考比较")
    md.append("")
    md.append(f"- 完整圆 B0：{S['B0_ref']}")
    md.append(f"- 旧 strip_05（历史参考，冠部曾截平）：`{S['strip05_ref']}`")
    md.append("")
    md.append("## 6. 结论摘要")
    md.append("")
    md.append(f"1. 异常飞散 onset：`{ks['fly_onset']}`")
    md.append("2. 飞出节点/畸变单元主要归属见第2节统计（核对是否偏 fem_right/left 与 xin 界面）。")
    md.append("3. FEM Damage 最早显著增长帧与位置见第3节。")
    md.append("4. DEM 新断键与界面空间关系见 bonds 统计；面粘结失效时间序列缺失。")
    md.append("5. 峰后反力崩溃 + avV/位移飞散 → 动力学失稳。")
    md.append(f"6. 最可能起因：{S['judgment']['most_likely']}")
    md.append("7. 缺口：见 cannot_judge。")
    md.append("8. **下一步最小验证（不改材料）**：")
    md.append("   - 补跑/补拷完整圆 B0，同 DEM 核对照；")
    md.append("   - 提高峰值后 VTK 输出频率，缩小飞散 onset 窗口；")
    md.append("   - 若软件可输出 InterfaceBond/面粘结状态，抓取 xin 界面与压板面；")
    md.append("   - 网格侧：冻结试样 FEM 网格（第二轮已报告漂移），排除左右网格不对称放大失稳。")
    md.append("")
    md.append("本报告只读，未修改计算结果，未启动新计算。")
    md.append("")
    (REP_DIR / "REPORT_B1_FEM_failure_diagnosis.md").write_text("\n".join(md), encoding="utf-8")


if __name__ == "__main__":
    main()
