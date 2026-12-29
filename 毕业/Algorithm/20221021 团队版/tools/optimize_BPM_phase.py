# -*- coding: utf-8 -*-
"""BCC/FCC lattice translation-phase scan (geometry candidates only)."""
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
import build_BPM_regular_feasibility as bpm  # noqa: E402

OUT = bpm.OUT
Rd, xin, t, r = bpm.Rd, bpm.xin, bpm.t, bpm.r
FEM_CAP = bpm.FEM_CAPTURE_EMPIRICAL
Y_TOP = float(np.sqrt(Rd * Rd - xin * xin))
N_PHASE = 5  # 5^3 = 125 phases per lattice
TOLS = (1.000, 1.001, 1.005, 1.01, 1.02)


def lattice_params(kind: str):
    if kind == "BCC":
        a = 4.0 * r / np.sqrt(3.0)
        basis = np.array([[0, 0, 0], [0.5, 0.5, 0.5]]) * a
    elif kind == "FCC":
        a = 2.0 * r * np.sqrt(2.0)
        basis = np.array([[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]]) * a
    else:
        raise ValueError(kind)
    return float(a), basis


def gen_shifted(kind: str, shift: np.ndarray):
    a, basis = lattice_params(kind)
    xlo, xhi = -(xin - r) - a, (xin - r) + a
    ylo, yhi = -(Rd - r) - a, (Rd - r) + a
    zlo, zhi = r - a, (t - r) + a
    nx = int(np.floor((xhi - xlo) / a)) + 3
    ny = int(np.floor((yhi - ylo) / a)) + 3
    nz = int(np.floor((zhi - zlo) / a)) + 3
    pts = []
    base0 = np.array([xlo, ylo, zlo]) + np.asarray(shift, float)
    for i in range(-2, nx):
        for j in range(-2, ny):
            for k in range(-2, nz):
                corner = base0 + a * np.array([i, j, k], float)
                for b in basis:
                    pts.append(corner + b)
    P = np.asarray(pts, float)
    P = P[bpm.center_ok(P)]
    P = np.unique(np.round(P, 12), axis=0)
    return P, a


def zone_masks(P):
    y = P[:, 1]
    upper = y > (Y_TOP - 0.006)
    lower = y < (-Y_TOP + 0.006)
    mid = ~(upper | lower)
    return upper, mid, lower


def iface_detail(P, cn):
    """Clarify iface emp: surface-to-|x|=xin plane gap <= FEM_CAP."""
    gap = xin - (np.abs(P[:, 0]) + r)  # >0 outside/sep, ~0 near face
    emp = gap <= FEM_CAP
    left = emp & (P[:, 0] < 0)
    right = emp & (P[:, 0] >= 0)
    upper, mid, lower = zone_masks(P)

    def block(mask):
        ids = np.where(mask)[0]
        if len(ids) == 0:
            return dict(n=0, cn_mean=None, cn_sum=0)
        return dict(
            n=int(len(ids)),
            cn_mean=float(cn[ids].mean()),
            cn_sum=int(cn[ids].sum()),
            cn_hist={str(i): int((cn[ids] == i).sum()) for i in range(0, int(cn[ids].max()) + 1)}
            if len(ids)
            else {},
        )

    return dict(
        definition=(
            f"iface_emp particle: gap=(xin-|x|-r) <= {FEM_CAP} m "
            f"(empirical FEM-face capture; NOT solver-confirmed). "
            f"cn = DEM–DEM geometric candidate degree at TOL=1.005."
        ),
        n_left=int(left.sum()),
        n_right=int(right.sum()),
        left_cn=block(left),
        right_cn=block(right),
        left_upper=block(left & upper),
        left_mid=block(left & mid),
        left_lower=block(left & lower),
        right_upper=block(right & upper),
        right_mid=block(right & mid),
        right_lower=block(right & lower),
        lr_abs_diff=int(abs(left.sum() - right.sum())),
        lr_rel_diff=float(abs(left.sum() - right.sum()) / max(left.sum() + right.sum(), 1)),
    )


def load_end_counts(P):
    y_thr = 0.8 * (Rd - r)
    top = P[:, 1] > y_thr
    bot = P[:, 1] < -y_thr
    return int(top.sum()), int(bot.sum()), float(y_thr)


def analyze_phase(P, Vcent, Vbody, tol=1.005):
    edges, dists = bpm.geometric_pairs(P, tol=tol)
    cn = bpm.coordination(len(P), edges)
    near = bpm.boundary_mask(P)
    interior = ~near
    fab = bpm.fabric_tensor(P, edges)
    cc = bpm.connected_components(len(P), edges)
    ov = bpm.overlaps_and_nn(P, edges, dists)
    n_top, n_bot, y_thr = load_end_counts(P)
    iface = iface_detail(P, cn)
    N = len(P)
    Vs = N * (4.0 / 3.0) * np.pi * r**3
    # out-of-domain should be 0 by clip; check numerical
    n_oob = int((~bpm.center_ok(P)).sum()) if len(P) else 0
    tb_rel = abs(n_top - n_bot) / max(n_top + n_bot, 1)
    return dict(
        N=N,
        phi_center=float(Vs / Vcent),
        phi_dem_body=float(Vs / Vbody),
        n_edges=len(edges),
        cn_all=float(cn.mean()) if N else 0.0,
        cn_int=float(cn[interior].mean()) if interior.any() else None,
        cn_bnd=float(cn[near].mean()) if near.any() else None,
        rattler=float((cn == 0).mean()) if N else 1.0,
        largest_frac=cc["largest_frac"],
        n_components=cc["n_components"],
        n_top=n_top,
        n_bot=n_bot,
        tb_rel=float(tb_rel),
        n_iface_L=iface["n_left"],
        n_iface_R=iface["n_right"],
        lr_rel=iface["lr_rel_diff"],
        max_overlap=ov["max_overlap_m"],
        n_overlap=ov["n_overlap_pairs"],
        nn_mean=ov["nn_mean"],
        nn_min=ov["nn_min"],
        fab_eigs=fab["eigvals"],
        fab_aniso=fab["anisotropy"],
        n_oob=n_oob,
        iface=iface,
        cn=cn,
        y_thr=y_thr,
    )


def score_row(row):
    """Lower is better. Hard rejects -> large score."""
    if row["n_oob"] > 0:
        return 1e9
    if row["max_overlap"] > 1e-9:
        return 1e9
    if row["largest_frac"] < 0.98:
        return 1e9
    if row["rattler"] > 0.01:
        return 1e9
    if row["cn_bnd"] is None or row["cn_bnd"] < 2.0:
        return 1e9
    # reject empty FEM–DEM interface band (lr_rel=0 with nL=nR=0 is a false optimum)
    if row["n_iface_L"] + row["n_iface_R"] < 100:
        return 1e9
    if row["n_top"] + row["n_bot"] < 100:
        return 1e9
    # soft: balance top/bot, L/R iface; mild penalty on boundary CN collapse vs interior
    cn_pen = 0.0
    if row["cn_int"] and row["cn_bnd"]:
        cn_pen = max(0.0, (row["cn_int"] - row["cn_bnd"]) / max(row["cn_int"], 1e-9) - 0.35)
    return (
        10.0 * row["tb_rel"]
        + 10.0 * row["lr_rel"]
        + 5.0 * row["rattler"]
        + 2.0 * cn_pen
        + 0.1 * abs(row["fab_aniso"])
    )


def phase_grid(a, n=N_PHASE):
    # sample [0,a) excluding duplicate a
    vals = np.linspace(0.0, a, n, endpoint=False)
    for sx in vals:
        for sy in vals:
            for sz in vals:
                yield np.array([sx, sy, sz], float)


def scan_kind(kind, Vcent, Vbody):
    a, _ = lattice_params(kind)
    rows = []
    best = None
    best_score = 1e99
    best_P = None
    best_shift = None
    for idx, shift in enumerate(phase_grid(a)):
        P, _ = gen_shifted(kind, shift)
        st = analyze_phase(P, Vcent, Vbody, tol=1.005)
        sc = score_row(st)
        row = dict(
            idx=idx,
            sx=float(shift[0]),
            sy=float(shift[1]),
            sz=float(shift[2]),
            sx_over_a=float(shift[0] / a),
            sy_over_a=float(shift[1] / a),
            sz_over_a=float(shift[2] / a),
            score=float(sc),
            N=st["N"],
            phi_center=st["phi_center"],
            phi_dem_body=st["phi_dem_body"],
            n_edges=st["n_edges"],
            cn_all=st["cn_all"],
            cn_int=st["cn_int"],
            cn_bnd=st["cn_bnd"],
            rattler=st["rattler"],
            largest_frac=st["largest_frac"],
            n_components=st["n_components"],
            n_top=st["n_top"],
            n_bot=st["n_bot"],
            tb_rel=st["tb_rel"],
            n_iface_L=st["n_iface_L"],
            n_iface_R=st["n_iface_R"],
            lr_rel=st["lr_rel"],
            max_overlap=st["max_overlap"],
            n_overlap=st["n_overlap"],
            nn_mean=st["nn_mean"],
            nn_min=st["nn_min"],
            fab_e0=st["fab_eigs"][0],
            fab_e1=st["fab_eigs"][1],
            fab_e2=st["fab_eigs"][2],
            fab_aniso=st["fab_aniso"],
            n_oob=st["n_oob"],
            iface_L_upper=st["iface"]["left_upper"]["n"],
            iface_L_mid=st["iface"]["left_mid"]["n"],
            iface_L_lower=st["iface"]["left_lower"]["n"],
            iface_R_upper=st["iface"]["right_upper"]["n"],
            iface_R_mid=st["iface"]["right_mid"]["n"],
            iface_R_lower=st["iface"]["right_lower"]["n"],
            iface_L_cn_mean=st["iface"]["left_cn"]["cn_mean"],
            iface_R_cn_mean=st["iface"]["right_cn"]["cn_mean"],
        )
        rows.append(row)
        if sc < best_score:
            best_score = sc
            best = row
            best_P = P
            best_shift = shift.copy()
            best_st = st
        if idx % 25 == 0:
            print(f"  {kind} phase {idx}/{N_PHASE**3} N={st['N']} score={sc:.4f}")
    return rows, best, best_P, best_shift, best_st, a


def tol_sensitivity(P, Vcent, Vbody):
    out = []
    for tol in TOLS:
        st = analyze_phase(P, Vcent, Vbody, tol=tol)
        out.append(
            dict(
                tol=tol,
                n_edges=st["n_edges"],
                cn_all=st["cn_all"],
                cn_int=st["cn_int"],
                rattler=st["rattler"],
                largest_frac=st["largest_frac"],
                n_components=st["n_components"],
                max_overlap=st["max_overlap"],
                n_overlap=st["n_overlap"],
            )
        )
    return out


def write_csv(path: Path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for row in rows:
            w.writerow(row)


def plot_balance(P, kind, shift, path_tb, path_lr):
    # top/bot scatter
    y_thr = 0.8 * (Rd - r)
    fig, ax = plt.subplots(figsize=(5.2, 5.0))
    ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, s=1, c="0.75", linewidths=0)
    top = P[:, 1] > y_thr
    bot = P[:, 1] < -y_thr
    ax.scatter(P[top, 0] * 1e3, P[top, 1] * 1e3, s=4, c="C3", label=f"top n={top.sum()}")
    ax.scatter(P[bot, 0] * 1e3, P[bot, 1] * 1e3, s=4, c="C0", label=f"bot n={bot.sum()}")
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.axvline(-xin * 1e3, ls="--", color="gray", lw=0.8)
    ax.axvline(xin * 1e3, ls="--", color="gray", lw=0.8)
    ax.set_aspect("equal")
    ax.legend(fontsize=8)
    ax.set_title(f"{kind} optimal phase top/bot\nshift={np.round(shift,6)}")
    fig.tight_layout()
    fig.savefig(path_tb, dpi=140)
    plt.close(fig)

    gap = xin - (np.abs(P[:, 0]) + r)
    emp = gap <= FEM_CAP
    left = emp & (P[:, 0] < 0)
    right = emp & (P[:, 0] >= 0)
    upper, mid, lower = zone_masks(P)
    fig, ax = plt.subplots(figsize=(5.2, 5.0))
    ax.scatter(P[:, 0] * 1e3, P[:, 1] * 1e3, s=1, c="0.85", linewidths=0)
    for mask, c, lab in [
        (left & upper, "C1", "L-upper"),
        (left & mid, "C3", "L-mid"),
        (left & lower, "C5", "L-lower"),
        (right & upper, "C0", "R-upper"),
        (right & mid, "C2", "R-mid"),
        (right & lower, "C4", "R-lower"),
    ]:
        if mask.any():
            ax.scatter(P[mask, 0] * 1e3, P[mask, 1] * 1e3, s=8, c=c, label=f"{lab} n={mask.sum()}")
    ax.axvline(-xin * 1e3, ls="--", color="k", lw=0.8)
    ax.axvline(xin * 1e3, ls="--", color="k", lw=0.8)
    ax.plot(Rd * 1e3 * np.cos(th), Rd * 1e3 * np.sin(th), "k-", lw=0.7)
    ax.set_aspect("equal")
    ax.legend(fontsize=7, loc="lower right")
    ax.set_title(f"{kind} iface emp zones (gap<=0.30mm)")
    fig.tight_layout()
    fig.savefig(path_lr, dpi=140)
    plt.close(fig)


def write_pe(path: Path, P):
    with path.open("w", encoding="utf-8") as f:
        f.write("// *ParticleElement x,y,z,r,matid,vx,vy,vz,ifix,-9  (phase-optimized candidate)\n")
        for x, y, z in P:
            f.write(f"{x:.12g},{y:.12g},{z:.12g},{r:.12g},0,0,0,0,0,-9\n")


def write_xyz(path: Path, P, kind, shift):
    with path.open("w", encoding="utf-8") as f:
        f.write(f"{len(P)}\n")
        f.write(f"{kind} phase-opt shift={shift.tolist()} r={r}\n")
        for x, y, z in P:
            f.write(f"C {x:.12g} {y:.12g} {z:.12g}\n")


def write_report(R):
    lines = []
    a = lines.append
    a("# BCC/FCC 规则 BPM 晶格平移相位优化（候选核）")
    a("")
    a("旧版 `pack_BCC/FCC.xyz` 与 `BCC/FCC_ParticleElement.txt` **保留未改**。")
    a("本轮仅新增相位扫描与 `*_phaseopt_*` 建议核。")
    a("")
    a("## 0. iface emp 定义（澄清）")
    a("")
    a(
        f"- **iface emp 颗粒**：球心在 DEM 域内，且到竖直面 `|x|=xin` 的表面间隙 "
        f"`gap = xin − |x| − r ≤ {FEM_CAP} m`（0.30 mm）。"
    )
    a("- 该 0.30 mm 来自既往面粘结经验捕获距离，**不是**工作区源码确认的求解器阈值。")
    a("- **界面颗粒的几何候选连接数**：该颗粒在 DEM–DEM 几何候选图（d≤2r×1.005）上的度数 CN。")
    a("- 上肩/下肩/中部：以分区肩高 y_top=√(Rd²−xin²) 为参考，|y| 距肩点 6 mm 内为肩区，其余为中部。")
    a("")
    a("## 1. 扫描设置")
    a("")
    a(f"- 取向 identity；粒径与相切晶格常数不变")
    a(f"- 每轴 {N_PHASE} 点，共 {N_PHASE**3} 相位 / 晶格；平移 ∈ [0,a)")
    a(f"- 域裁剪不变：x²+y²≤(Rd−r)²，|x|≤xin−r，z∈[r,t−r]")
    a("- 选择：硬过滤（无重叠、无越界、最大连通≥0.98、rattler≤1%、边界CN≥2、**界面颗粒≥100**），再最小化顶底/左右相对失衡")
    a("- 说明：曾出现“空界面使 lr_rel=0”的伪优，终选已排除")
    a("")
    for kind in ("BCC", "FCC"):
        b = R[kind]["best"]
        a(f"## 2. {kind} 最优相位")
        a("")
        a(
            f"- shift/a = ({b['sx_over_a']:.3f}, {b['sy_over_a']:.3f}, {b['sz_over_a']:.3f})；"
            f"score={b['score']:.4f}"
        )
        a(
            f"- N={b['N']}, phi_center={b['phi_center']:.6f}, phi_dem_body={b['phi_dem_body']:.6f}"
        )
        a(
            f"- CN 全/内/边={b['cn_all']:.2f}/{b['cn_int']:.2f}/{b['cn_bnd']:.2f}；"
            f"rattler={b['rattler']:.4f}；largest={b['largest_frac']:.4f}"
        )
        a(
            f"- 顶/底={b['n_top']}/{b['n_bot']}（tb_rel={b['tb_rel']:.4f}）；"
            f"iface L/R={b['n_iface_L']}/{b['n_iface_R']}（lr_rel={b['lr_rel']:.4f}）"
        )
        a(
            f"- 左肩/中/下={b['iface_L_upper']}/{b['iface_L_mid']}/{b['iface_L_lower']}；"
            f"右={b['iface_R_upper']}/{b['iface_R_mid']}/{b['iface_R_lower']}"
        )
        a(
            f"- 界面颗粒 CN 均值 L/R={b['iface_L_cn_mean']}/{b['iface_R_cn_mean']}；"
            f"max_overlap={b['max_overlap']}"
        )
        a(f"- 相对零相位：见 JSON 中 `{kind}.zero_vs_best`")
        a("")
        a(f"### {kind} 阈值敏感性（最优相位，几何候选）")
        a("")
        a("| tol×2r | n_edges | CN̄ | CN̄_int | rattler | largest | n_comp | n_overlap |")
        a("|---:|---:|---:|---:|---:|---:|---:|---:|")
        for row in R[kind]["tol_sensitivity"]:
            a(
                f"| {row['tol']} | {row['n_edges']} | {row['cn_all']:.3f} | {row['cn_int']} | "
                f"{row['rattler']:.4f} | {row['largest_frac']:.4f} | {row['n_components']} | {row['n_overlap']} |"
            )
        a("")
    a("## 3. 结论")
    a("")
    a(f"- BCC 建议相位：{R['BCC']['verdict_note']}")
    a(f"- FCC 建议相位：{R['FCC']['verdict_note']}")
    a("- 仍为几何候选网络结论；不得称为真实 bond / 材料已校准。")
    a("")
    a("## 4. 输出文件")
    a("")
    for name in sorted(p.name for p in OUT.glob("*phase*")):
        a(f"- `{name}`")
    a("- 另：`REPORT_BPM_phase_optimization.md`（本文件）")
    a("")
    a("未修改 Random 核、正式 INP；未建 R0–R3；未启动求解。")
    a("")
    (OUT / "REPORT_BPM_phase_optimization.md").write_text("\n".join(lines), encoding="utf-8")


def main():
    print("volumes...")
    Vcent, _ = bpm.V_center_domain()
    Vbody = bpm.V_dem_body()
    summary = dict(
        V_center_domain=Vcent,
        V_dem_body=Vbody,
        N_PHASE=N_PHASE,
        n_phases=N_PHASE**3,
        iface_definition=(
            f"gap=xin-|x|-r <= {FEM_CAP}; cn=DEM-DEM geometric degree at tol=1.005"
        ),
    )

    for kind in ("BCC", "FCC"):
        print("scan", kind)
        rows, best, P, shift, st, a_lat = scan_kind(kind, Vcent, Vbody)
        write_csv(OUT / f"{kind}_phase_scan.csv", rows)
        # zero phase reference
        P0, _ = gen_shifted(kind, np.zeros(3))
        st0 = analyze_phase(P0, Vcent, Vbody)
        zero_row = dict(
            N=st0["N"],
            tb_rel=st0["tb_rel"],
            lr_rel=st0["lr_rel"],
            n_top=st0["n_top"],
            n_bot=st0["n_bot"],
            n_iface_L=st0["n_iface_L"],
            n_iface_R=st0["n_iface_R"],
            rattler=st0["rattler"],
            largest_frac=st0["largest_frac"],
            score=score_row(st0),
        )
        write_pe(OUT / f"{kind}_phaseopt_ParticleElement.txt", P)
        write_xyz(OUT / f"pack_{kind}_phaseopt.xyz", P, kind, shift)
        plot_balance(
            P,
            kind,
            shift,
            OUT / f"{kind}_phaseopt_topbot.png",
            OUT / f"{kind}_phaseopt_iface.png",
        )
        tsens = tol_sensitivity(P, Vcent, Vbody)
        # also zero-phase tol for comparison at 1.005 already have
        improved = (
            best["score"] < zero_row["score"]
            and best["tb_rel"] <= zero_row["tb_rel"] + 1e-12
            and best["lr_rel"] <= zero_row["lr_rel"] + 1e-12
        ) or best["score"] < zero_row["score"]
        note = (
            f"采用 shift={shift.tolist()}（相对 a 归一化 "
            f"{[best['sx_over_a'], best['sy_over_a'], best['sz_over_a']]}）；"
            f"相对零相位 score {zero_row['score']:.4f}→{best['score']:.4f}，"
            f"tb_rel {zero_row['tb_rel']:.4f}→{best['tb_rel']:.4f}，"
            f"lr_rel {zero_row['lr_rel']:.4f}→{best['lr_rel']:.4f}"
        )
        summary[kind] = dict(
            a_m=a_lat,
            best=best,
            best_shift=shift.tolist(),
            zero=zero_row,
            zero_vs_best=dict(
                dN=best["N"] - zero_row["N"],
                dtb=best["tb_rel"] - zero_row["tb_rel"],
                dlr=best["lr_rel"] - zero_row["lr_rel"],
                dscore=best["score"] - zero_row["score"],
            ),
            tol_sensitivity=tsens,
            iface_detail=st["iface"],
            verdict_note=note,
            improved_vs_zero=bool(best["score"] < zero_row["score"]),
            n_rows=len(rows),
            n_pass_hard=sum(1 for r in rows if r["score"] < 1e8),
        )
        print(kind, "best", best["score"], "shift", shift, "vs zero", zero_row["score"])

    (OUT / "BPM_phase_optimization.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    write_report(summary)
    print("done")


if __name__ == "__main__":
    main()
