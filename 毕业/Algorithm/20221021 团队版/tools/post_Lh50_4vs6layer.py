"""Postprocess L/h=50 4-layer vs 6-layer Pure FE (single-variable section sensitivity)."""
from __future__ import annotations

import csv
import math
import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import IntegrationWarning

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cantilever_elastica_compare as ec  # noqa: E402
from mesh_quality_refined import parse_mesh  # noqa: E402
from partitioned_c2c3_validate import read_m_vtk  # noqa: E402
import partitioned_shape_quantify as psq  # noqa: E402
from post_Lh50_4layer import binned_centerline_lh50  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-slender_Lh50_benchmark"
OUT4 = ROOT / "out-cantilever_fe_Lh50_4layer"
OUT6 = ROOT / "out-cantilever_fe_Lh50_6layer"
STEM4 = "cantilever_fe_Lh50_4layer"
STEM6 = "cantilever_fe_Lh50_6layer"
L = 0.5
EI = 0.125
P = 0.401002
Y_ELA = 0.125000
T1 = 0.61
UY4_MM = 110.420110  # archived official last-10
ERR4 = (UY4_MM / 1000 - Y_ELA) / Y_ELA * 100  # -11.664%
SHAPE_RMS4 = 7.0126
SHAPE_MAX4 = 14.5832
Y0, Z0, RC = 0.005, 0.005, 0.0025


def g(row: dict, key: str) -> float:
    for k, v in row.items():
        if k.strip() == key:
            return float(v)
    raise KeyError(key)


def load_monitor(path: Path) -> list[dict]:
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    return [
        {
            "step": int(g(r, "ncmstep")),
            "t": g(r, "t_mech(s)"),
            "Uy": g(r, "Uy(m)"),
            "Ux": g(r, "Ux(m)"),
            "Vy": g(r, "Vy(m/s)"),
        }
        for r in rows
    ]


def last10_metrics(series: list[dict]) -> dict:
    last10 = series[-10:]
    old10 = series[-20:-10]
    uy = sum(abs(s["Uy"]) for s in last10) / 10
    ux = sum(s["Ux"] for s in last10) / 10
    vy = [abs(s["Vy"]) for s in last10]
    uy_old = sum(abs(s["Uy"]) for s in old10) / 10
    drift = abs(uy_old - uy) / L
    return {
        "Uy": uy,
        "Ux": ux,
        "max_Vy": max(vy),
        "mean_Vy": sum(vy) / 10,
        "drift": drift,
        "vel_pass": all(v < 1e-3 for v in vy),
        "drift_pass": drift < 1e-4,
        "step": last10[-1]["step"],
        "t": last10[-1]["t"],
    }


def window_stats(series: list[dict], t0: float, t1: float) -> dict | None:
    w = [s for s in series if t0 <= s["t"] <= t1]
    if not w:
        return None
    Uys = [abs(s["Uy"]) for s in w]
    Vys = [s["Vy"] for s in w]
    aVys = [abs(v) for v in Vys]
    return {
        "n": len(w),
        "t0": w[0]["t"],
        "t1": w[-1]["t"],
        "Uy_mean": sum(Uys) / len(Uys),
        "Uy_min": min(Uys),
        "Uy_max": max(Uys),
        "Uy_ptp": max(Uys) - min(Uys),
        "absVy_mean": sum(aVys) / len(aVys),
        "absVy_max": max(aVys),
    }


def parse_nset(inp: Path, name: str) -> list[int]:
    ids: list[int] = []
    on = False
    for line in inp.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        key = s.replace(" ", "").upper()
        if s.upper().startswith("*NSET") and f"NSET={name.upper()}" in key:
            on = True
            continue
        if on:
            if s.startswith("*"):
                break
            if not s or s.startswith("//"):
                continue
            for tok in s.replace(",", " ").split():
                if tok.isdigit():
                    ids.append(int(tok))
    return ids


def latest_vtk(out_dir: Path, stem: str) -> Path:
    cands = list(out_dir.glob(f"{stem}-M-*.vtk"))
    if not cands:
        raise FileNotFoundError(f"no M-vtk under {out_dir}")
    return max(cands, key=lambda p: int(p.stem.split("-M-")[-1]))


def face_vtk_stats(out_dir: Path, stem: str, nset_name: str) -> dict:
    nodes = parse_mesh(ROOT / f"{stem}.inp")[0]
    tip_ids = parse_nset(ROOT / f"{stem}.inp", nset_name)
    m = latest_vtk(out_dir, stem)
    ids, _pts, us = read_m_vtk(m)
    id_to_i = {ids[i]: i for i in range(len(ids))}
    uys = []
    for nid in tip_ids:
        if nid not in id_to_i:
            continue
        uys.append(abs(us[id_to_i[nid]][1]))
    if not uys:
        raise RuntimeError(f"no tip face displacements in {m.name}")
    return {
        "n": len(uys),
        "Uy_mean": float(np.mean(uys)),
        "Uy_min": float(np.min(uys)),
        "Uy_max": float(np.max(uys)),
        "vtk_step": int(m.stem.split("-M-")[-1]),
    }


def samples_fe(out_dir: Path, stem: str) -> tuple[list[dict], int]:
    m = latest_vtk(out_dir, stem)
    nodes = parse_mesh(ROOT / f"{stem}.inp")[0]
    ids, _pts, us = read_m_vtk(m)
    id_to_i = {ids[i]: i for i in range(len(ids))}
    rows = []
    for nid, (x0, y0, z0) in nodes.items():
        if abs(y0 - Y0) > RC or abs(z0 - Z0) > RC:
            continue
        if nid not in id_to_i:
            continue
        ux, uy, _ = us[id_to_i[nid]]
        rows.append(
            {
                "x0_m": x0,
                "x_num_m": x0 + ux,
                "y_num_down_m": -uy,
                "ux_m": ux,
                "uy_down_m": -uy,
                "source": "FEM",
            }
        )
    rows.sort(key=lambda r: r["x0_m"])
    return rows, int(m.stem.split("-M-")[-1])


def elastica_rows():
    warnings.filterwarnings("ignore", category=IntegrationWarning)
    ec.L = L
    ec.EI = EI
    s, xs, ys, thL, xL, yL = ec.elastica_curve(P, n=101)
    rows = []
    for i, si in enumerate(s):
        if i == 0:
            th = 0.0
        elif i == len(s) - 1:
            th = thL
        else:
            th = math.atan2(ys[i] - ys[i - 1], xs[i] - xs[i - 1])
        rows.append(
            {
                "s_m": si,
                "x_m": xs[i],
                "y_down_m": ys[i],
                "theta_deg": math.degrees(th),
            }
        )
    rows[-1]["x_m"] = xL
    rows[-1]["y_down_m"] = yL
    rows[-1]["theta_deg"] = math.degrees(thL)
    return rows, thL, xL, yL


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def plot_tip(c6: list[dict], f6: list[dict], tip4: list[dict]) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(8.0, 6.5), sharex=True)
    ax = axes[0]
    ax.plot([s["t"] for s in tip4], [abs(s["Uy"]) * 1000 for s in tip4], label="4-layer tip", color="C0", lw=1.0)
    ax.plot([s["t"] for s in c6], [abs(s["Uy"]) * 1000 for s in c6], label="6-layer center", color="C1", lw=1.0)
    ax.plot([s["t"] for s in f6], [abs(s["Uy"]) * 1000 for s in f6], label="6-layer face", color="C2", lw=0.9, alpha=0.85)
    ax.axhline(Y_ELA * 1000, color="0.3", ls="--", label="Elastica 125 mm")
    ax.set_ylabel("|Uy| (mm)")
    ax.legend(loc="best", fontsize=8)
    ax.set_title("Lh50 tip: 4-layer vs 6-layer vs Elastica")
    ax.grid(True, alpha=0.3)

    ax = axes[1]
    ax.plot([s["t"] for s in tip4], [abs(s["Vy"]) for s in tip4], label="4-layer |Vy|", color="C0", lw=0.9)
    ax.plot([s["t"] for s in c6], [abs(s["Vy"]) for s in c6], label="6-layer center |Vy|", color="C1", lw=0.9)
    ax.plot([s["t"] for s in f6], [abs(s["Vy"]) for s in f6], label="6-layer face |Vy|", color="C2", lw=0.8, alpha=0.85)
    ax.axhline(1e-3, color="0.4", ls="--", label="QS |Vy|<1e-3")
    ax.set_xlabel("t (s)")
    ax.set_ylabel("|Vy| (m/s)")
    ax.set_yscale("log")
    ax.legend(loc="best", fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "Lh50_4vs6layer_tip.png", dpi=140)
    plt.close(fig)


def plot_shape(err6: list[dict], err4: list[dict] | None) -> None:
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.plot([0, L * 1000], [0, 0], color="0.65", lw=1, label="Initial")
    ax.plot(
        [r["x_elastica_mm"] for r in err6],
        [r["y_elastica_mm"] for r in err6],
        "k--",
        label="Elastica",
        lw=1.4,
    )
    if err4 is not None:
        ax.plot(
            [r["x_numeric_mm"] for r in err4],
            [r["y_numeric_mm"] for r in err4],
            label="4-layer Pure FEM",
            color="C0",
            lw=1.2,
        )
    ax.plot(
        [r["x_numeric_mm"] for r in err6],
        [r["y_numeric_mm"] for r in err6],
        label="6-layer Pure FEM",
        color="C1",
        lw=1.2,
    )
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y down (mm)")
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend(loc="best", fontsize=8)
    ax.set_title("Lh50 shape: Elastica vs 6-layer (vs 4-layer)")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "Lh50_6layer_shape.png", dpi=140)
    plt.close(fig)


def plot_shape_error(err6: list[dict], err4: list[dict] | None) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    if err4 is not None:
        ax.plot([r["s_over_L"] for r in err4], [r["dy_mm"] for r in err4], label="4-layer dy", color="C0")
    ax.plot([r["s_over_L"] for r in err6], [r["dy_mm"] for r in err6], label="6-layer dy", color="C1")
    ax.axhline(0.0, color="0.4", ls="--", lw=0.8)
    ax.set_xlabel("s/L")
    ax.set_ylabel("dy = y_FEM - y_Elastica (mm)")
    ax.legend(loc="best", fontsize=8)
    ax.set_title("Lh50 shape error: 4-layer vs 6-layer")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "Lh50_4vs6layer_shape_error.png", dpi=140)
    plt.close(fig)


def verdict(err6_pct: float, delta_u_pct: float) -> tuple[str, str]:
    """Classify section-resolution contribution. Positive delta_U means tip moved toward larger |Uy|."""
    abs4 = abs(ERR4)
    abs6 = abs(err6_pct)
    recovered = abs4 - abs6  # percentage-points recovered toward Elastica
    # Significant: recover >= half of the original |error|, or |e6|<5%
    if recovered >= 0.5 * abs4 or abs6 < 5.0:
        code = "A"
        msg = "截面分辨率是主要误差来源"
    elif recovered >= 0.15 * abs4 or abs(delta_u_pct) >= 3.0:
        code = "B"
        msg = "截面分辨率是部分误差来源"
    else:
        code = "C"
        msg = "截面分辨率不是主要误差来源"
    return code, msg


def main() -> None:
    tip_c_path = OUT6 / "zMonitor-Node-tip_center.csv"
    tip_f_path = OUT6 / "zMonitor-Node-tip_face.csv"
    tip4_path = OUT4 / "zMonitor-Node-tip.csv"
    for p in (tip_c_path, tip_f_path, tip4_path):
        if not p.is_file():
            raise SystemExit(f"missing monitor: {p}")

    c6 = load_monitor(tip_c_path)
    f6 = load_monitor(tip_f_path)
    tip4 = load_monitor(tip4_path)

    m_c = last10_metrics(c6)
    m_f = last10_metrics(f6)
    t_end = c6[-1]["t"]
    w_c = window_stats(c6, t_end - T1, t_end)
    w_f = window_stats(f6, t_end - T1, t_end)
    assert w_c is not None and w_f is not None

    # Official tip for 6-layer: section-center last-10 (primary), face as companion
    uy6 = m_c["Uy"]
    uy6_mm = uy6 * 1000
    err6 = (uy6 - Y_ELA) / Y_ELA * 100
    delta_u = (uy6_mm - UY4_MM) / UY4_MM * 100

    face_vtk = face_vtk_stats(OUT6, STEM6, "tip_face")

    ela, thL, xL, yL = elastica_rows()
    raw6, vtk_step = samples_fe(OUT6, STEM6)
    psq.write_csv(OUT / "shape_Lh50_6layer_FE.csv", raw6)
    center6 = binned_centerline_lh50(raw6)
    ec.L = L
    psq.L = L
    err6_rows = psq.resample(center6, ela)
    # comparison CSV requested name
    cmp_rows = []
    for r in err6_rows:
        cmp_rows.append(
            {
                "s_over_L": r["s_over_L"],
                "x_elastica_mm": r["x_elastica_mm"],
                "y_elastica_mm": r["y_elastica_mm"],
                "x_6layer_mm": r["x_numeric_mm"],
                "y_6layer_mm": r["y_numeric_mm"],
                "dx_mm": r["dx_mm"],
                "dy_mm": r["dy_mm"],
                "abs_d_mm": r["abs_d_mm"],
            }
        )
    write_csv(OUT / "Lh50_6layer_shape_comparison.csv", cmp_rows)
    st6 = psq.stats(err6_rows)

    err4_rows = None
    err4_path = OUT / "shape_error_Lh50_4layer.csv"
    if err4_path.is_file():
        err4_rows = list(csv.DictReader(err4_path.open(encoding="utf-8")))
        for r in err4_rows:
            for k in (
                "s_over_L",
                "x_elastica_mm",
                "y_elastica_mm",
                "x_numeric_mm",
                "y_numeric_mm",
                "dx_mm",
                "dy_mm",
                "abs_d_mm",
            ):
                r[k] = float(r[k])

    plot_tip(c6, f6, tip4)
    plot_shape(err6_rows, err4_rows)
    plot_shape_error(err6_rows, err4_rows)

    code, msg = verdict(err6, delta_u)
    improve = "是" if code in ("A", "B") and abs(err6) < abs(ERR4) else "否"

    lines = [
        "Lh50 4-layer vs 6-layer Pure FE — section sensitivity",
        f"6-layer step={m_c['step']} t={m_c['t']:.6f}s vtk_step={vtk_step}",
        "",
        "=== Tip (official last-10) ===",
        f"4-layer: Uy={UY4_MM:.6f} mm  error={ERR4:.4f}%",
        f"6-layer center: Uy={uy6_mm:.6f} mm  error={err6:.4f}%",
        f"6-layer face monitor last10 |Uy|={m_f['Uy']*1000:.6f} mm",
        f"delta_U=(Uy6-Uy4)/Uy4*100 = {delta_u:.4f}%",
        f"Elastica yL={Y_ELA*1000:.3f} mm",
        "",
        "=== Last T1 window (~0.61 s) ===",
        f"Uy_center: mean={w_c['Uy_mean']*1000:.4f} min={w_c['Uy_min']*1000:.4f} "
        f"max={w_c['Uy_max']*1000:.4f} ptp={w_c['Uy_ptp']*1000:.4f} mm  n={w_c['n']}",
        f"Uy_face:   mean={w_f['Uy_mean']*1000:.4f} min={w_f['Uy_min']*1000:.4f} "
        f"max={w_f['Uy_max']*1000:.4f} ptp={w_f['Uy_ptp']*1000:.4f} mm  n={w_f['n']}",
        f"Vy_center: mean|Vy|={w_c['absVy_mean']:.6e} max|Vy|={w_c['absVy_max']:.6e}",
        f"Vy_face:   mean|Vy|={w_f['absVy_mean']:.6e} max|Vy|={w_f['absVy_max']:.6e}",
        "",
        "=== Face VTK (final frame) ===",
        f"Uy_face_vtk mean={face_vtk['Uy_mean']*1000:.4f} min={face_vtk['Uy_min']*1000:.4f} "
        f"max={face_vtk['Uy_max']*1000:.4f} mm  n={face_vtk['n']}",
        "",
        "=== Quasi-static (criteria unchanged; no retune) ===",
        f"4-layer: DRIFT=PASS VELOCITY=FAIL (archived)",
        f"6-layer center: DRIFT={'PASS' if m_c['drift_pass'] else 'FAIL'} "
        f"drift/L={m_c['drift']:.6e}; "
        f"VELOCITY={'PASS' if m_c['vel_pass'] else 'FAIL'} max|Vy|={m_c['max_Vy']:.6e}",
        f"6-layer face:   DRIFT={'PASS' if m_f['drift_pass'] else 'FAIL'} "
        f"drift/L={m_f['drift']:.6e}; "
        f"VELOCITY={'PASS' if m_f['vel_pass'] else 'FAIL'} max|Vy|={m_f['max_Vy']:.6e}",
        "",
        "=== Shape ===",
        f"4-layer: Shape RMS={SHAPE_RMS4:.3f} mm  Shape Max={SHAPE_MAX4:.3f} mm",
        f"6-layer: Shape RMS={st6['rms_y']:.3f} mm  Shape Max={st6['max_y']:.3f} mm",
        f"6-layer: RMS/L={st6['rms_y']/(L*1000)*100:.4f}%  Max/L={st6['max_y']/(L*1000)*100:.4f}%",
        "",
        "=== Verdict ===",
        f"[{code}] {msg}",
        f"增加截面层数是否明显改善一致性？ {improve}",
        "未启动 8-layer，未改参数，未自动重跑。",
        "",
        "Files:",
        "  Lh50_6layer_shape_comparison.csv",
        "  Lh50_4vs6layer_tip.png",
        "  Lh50_6layer_shape.png",
        "  Lh50_4vs6layer_shape_error.png",
    ]
    text = "\n".join(lines) + "\n"
    (OUT / "Lh50_4vs6layer_summary.txt").write_text(text, encoding="utf-8")
    (OUT / "RUN_STATUS_6layer.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
