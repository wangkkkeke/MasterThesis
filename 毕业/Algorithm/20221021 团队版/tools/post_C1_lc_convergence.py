"""C1/C3 Pure-FE C3D4 mesh convergence (lc=0.006/0.0048/0.0040) vs Elastica. No solver.

usage: post_C1_lc_convergence.py [C1|C3]   (default C1)

h is measured from each mesh (median unique-edge length; cbrt(mean tet volume) as
a second definition). Tip is evaluated both as last-10-record mean and as mean
over the last WINDOW seconds; the fit e = e0 + C h^p is done for both.
"""
from __future__ import annotations

import math
import statistics
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cantilever_elastica_compare import L, elastica_tip, read_csv  # noqa: E402
from fe_refined_shape_quantify import g, latest_m_vtk, samples_fe  # noqa: E402
from partitioned_shape_quantify import (  # noqa: E402
    S_GRID,
    binned_centerline,
    elastica_rows,
    resample,
    stats,
    write_csv,
)

ROOT = Path(__file__).resolve().parents[1]
WINDOW = 0.05
CASES = {
    "C1": (23.77, [
        ("lc0060", 0.006, "cantilever_fe_quasistatic_C1_fine"),
        ("lc0048", 0.0048, "cantilever_fe_quasistatic_C1_lc0048"),
        ("lc0040", 0.0040, "cantilever_fe_quasistatic_C1_lc0040"),
    ]),
    "C3": (126.74, [
        ("lc0060", 0.006, "cantilever_fe_static_refined_C3"),
        ("lc0048", 0.0048, "cantilever_fe_static_refined_C3_lc0048"),
        ("lc0040", 0.0040, "cantilever_fe_static_refined_C3_lc0040"),
    ]),
}
CASE = sys.argv[1] if len(sys.argv) > 1 else "C1"
P, LEVELS = CASES[CASE]
OUT = ROOT / f"out-{CASE}_lc_convergence"


def mesh_h(inp: Path) -> dict:
    lines = inp.read_text(encoding="utf-8", errors="replace").splitlines()
    nodes: dict[int, tuple[float, ...]] = {}
    tets: list[list[int]] = []
    mode = None
    for s in lines:
        if s.startswith("*"):
            mode = "n" if s == "*NODE" else ("t" if s.startswith("*ELEMENT, type=C3D4") else None)
            continue
        if mode == "n":
            p = s.split(",")
            nodes[int(p[0])] = tuple(float(v) for v in p[1:4])
        elif mode == "t":
            tets.append([int(v) for v in s.split(",")[1:5]])
    edges = set()
    vol = 0.0
    for t in tets:
        for a in range(4):
            for b in range(a + 1, 4):
                edges.add((min(t[a], t[b]), max(t[a], t[b])))
        p0, p1, p2, p3 = (nodes[i] for i in t)
        u = [p1[k] - p0[k] for k in range(3)]
        v = [p2[k] - p0[k] for k in range(3)]
        w = [p3[k] - p0[k] for k in range(3)]
        det = (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
               + u[2] * (v[0] * w[1] - v[1] * w[0]))
        vol += abs(det) / 6
    lens = [math.dist(nodes[a], nodes[b]) for a, b in edges]
    return {
        "n_nodes": len(nodes),
        "n_tets": len(tets),
        "h_edge_median": statistics.median(lens),
        "h_edge_mean": sum(lens) / len(lens),
        "h_vol": (vol / len(tets)) ** (1 / 3),
        "volume": vol,
    }


def tip_metrics(stem: str) -> dict:
    _, tip = read_csv(ROOT / f"out-{stem}" / "zMonitor-Node-tip.csv")
    t = [g(r, "t_mech(s)") for r in tip]
    uy = [-g(r, "Uy(m)") for r in tip]
    vy = [abs(g(r, "Vy(m/s)")) for r in tip]
    e10, v10 = uy[-10:], vy[-10:]
    p10 = uy[-20:-10]
    t_end = t[-1]
    k0 = next(i for i, x in enumerate(t) if x >= t_end - WINDOW)
    uw, vw = uy[k0:], vy[k0:]
    return {
        "step_end": int(g(tip[-1], "ncmstep")),
        "t_end": t_end,
        "Uy_end10_mean": sum(e10) / 10,
        "Uy_end10_ptp": max(e10) - min(e10),
        "Vy_end10_max": max(v10),
        "drift_over_L": abs(sum(p10) / 10 - sum(e10) / 10) / L,
        "Uy_window_mean": sum(uw) / len(uw),
        "Uy_window_ptp": max(uw) - min(uw),
        "Vy_window_max": max(vw),
        "window_n": len(uw),
        "window_t0": t[k0],
    }


SHAPE_W = 0.006


def _interp(xq: float, xp: list[float], fp: list[float]) -> float:
    if xq <= xp[0]:
        return fp[0]
    for i in range(1, len(xp)):
        if xq <= xp[i]:
            t = (xq - xp[i - 1]) / (xp[i] - xp[i - 1])
            return fp[i - 1] + t * (fp[i] - fp[i - 1])
    return fp[-1]


def shape_local(raw: list[dict], ela: list[dict]) -> list[dict]:
    """Centerline at material coordinate s: local linear fit of (x, y) vs x0
    over centre-band nodes with |x0 - sL| <= SHAPE_W; independent of node spacing."""
    se = [r["s_m"] / L for r in ela]
    xe = [r["x_m"] for r in ela]
    ye = [r["y_down_m"] for r in ela]
    out = []
    for s in S_GRID:
        x0 = s * L
        w = SHAPE_W
        while True:
            pts = [r for r in raw if abs(r["x0_m"] - x0) <= w]
            if len(pts) >= 4 and len({round(r["x0_m"], 9) for r in pts}) >= 2:
                break
            w *= 1.25
        if s == 0.0:
            xn, yn = 0.0, 0.0
        else:
            n = len(pts)
            d = [r["x0_m"] - x0 for r in pts]
            md = sum(d) / n
            sdd = sum((v - md) ** 2 for v in d)

            def at0(key: str) -> float:
                f = [r[key] for r in pts]
                mf = sum(f) / n
                b = sum((a - md) * (c - mf) for a, c in zip(d, f)) / sdd
                return mf - b * md

            xn, yn = at0("x_num_m"), at0("y_num_down_m")
        x_e, y_e = _interp(s, se, xe), _interp(s, se, ye)
        dx, dy = (xn - x_e) * 1000, (yn - y_e) * 1000
        out.append({"s_over_L": s, "n_nodes": len(pts), "half_width_mm": w * 1000,
                    "x_elastica_mm": x_e * 1000, "y_elastica_mm": y_e * 1000,
                    "x_numeric_mm": xn * 1000, "y_numeric_mm": yn * 1000,
                    "dx_mm": dx, "dy_mm": dy, "abs_d_mm": math.hypot(dx, dy)})
    return out


def fit3(h: list[float], e: list[float]) -> dict:
    """Exact e = e0 + C h^p through 3 points (h descending)."""
    (h1, h2, h3), (e1, e2, e3) = h, e
    if e2 == e3:
        return {"ok": False, "why": "e2==e3"}
    r = (e1 - e2) / (e2 - e3)
    if r <= 0:
        return {"ok": False, "why": f"non-monotone (ratio={r:.3f})"}

    def f(p: float) -> float:
        return (h1 ** p - h2 ** p) / (h2 ** p - h3 ** p) - r

    lo, hi = 0.05, 8.0
    if f(lo) * f(hi) > 0:
        return {"ok": False, "why": f"no p in [{lo},{hi}] (ratio={r:.3f})"}
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    p = (lo + hi) / 2
    c = (e1 - e2) / (h1 ** p - h2 ** p)
    return {"ok": True, "p": p, "C": c, "e0": e1 - c * h1 ** p}


def fit_fixed(h: list[float], e: list[float], p: float) -> dict:
    x = [v ** p for v in h]
    n = len(x)
    mx, me = sum(x) / n, sum(e) / n
    sxx = sum((a - mx) ** 2 for a in x)
    c = sum((a - mx) * (b - me) for a, b in zip(x, e)) / sxx
    e0 = me - c * mx
    res = [b - (e0 + c * a) for a, b in zip(x, e)]
    return {"p": p, "C": c, "e0": e0, "max_resid": max(abs(v) for v in res)}


def classify(f3: dict, n: int) -> str:
    if n < 3:
        return "C (fewer than 3 levels; no exact fit)"
    if not f3["ok"]:
        return f"C ({f3['why']})"
    p, e0 = f3["p"], f3["e0"]
    if not 0.5 <= p <= 4.0:
        return f"C (p={p:.2f} outside [0.5,4])"
    if abs(e0) <= 1.0:
        return "A"
    if -4.0 <= e0 <= -2.0:
        return "B"
    return f"between (e0={e0:.2f}%, not A/B band)"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    thL, xL, yL = elastica_tip(P)
    ela = elastica_rows(P)
    rows = []
    shapes = {}
    for tag, lc, stem in LEVELS:
        if not (ROOT / f"out-{stem}" / "zMonitor-Node-tip.csv").is_file():
            print(f"skip {tag}: no output")
            continue
        mh = mesh_h(ROOT / f"{stem}.inp")
        tm = tip_metrics(stem)
        raw, vtk_step = samples_fe(stem)
        err_old = resample(binned_centerline(raw), ela)
        write_csv(OUT / f"shape_error_{tag}_old_binned.csv", err_old)
        st_old = stats(err_old)
        err_rows = shape_local(raw, ela)
        shapes[tag] = err_rows
        write_csv(OUT / f"shape_error_{tag}.csv", err_rows)
        st = stats(err_rows)
        dt = tm["t_end"] / tm["step_end"]
        r = {"tag": tag, "lc": lc, **mh, **tm,
             "e_end10_pct": (tm["Uy_end10_mean"] - yL) / yL * 100,
             "e_window_pct": (tm["Uy_window_mean"] - yL) / yL * 100,
             "vtk_step": vtk_step, "vtk_t": vtk_step * dt,
             "Shape_RMS_mm": st["rms_y"], "Shape_RMS_over_L": st["rms_y"] / (L * 1000),
             "Shape_Max_mm": st["max_y"],
             "Shape_tip_y_mm": err_rows[-1]["y_numeric_mm"],
             "Shape_min_band_nodes": min(r["n_nodes"] for r in err_rows[1:]),
             "Shape_max_half_width_mm": max(r["half_width_mm"] for r in err_rows[1:]),
             "Shape_RMS_old_binned_mm": st_old["rms_y"],
             "QS": "PASS" if (tm["Vy_end10_max"] < 1e-3 and tm["drift_over_L"] < 1e-4) else "FAIL"}
        rows.append(r)
        print(f"{tag}: h_med={mh['h_edge_median']*1e3:.3f}mm e_end10={r['e_end10_pct']:.3f}% "
              f"e_win={r['e_window_pct']:.3f}% RMS/L={r['Shape_RMS_over_L']*100:.3f}% QS={r['QS']}")
    if not rows:
        raise SystemExit("no levels")

    write_csv(OUT / "levels.csv", [{k: (f"{v:.6e}" if isinstance(v, float) else v)
                                    for k, v in r.items()} for r in rows])

    lines = [
        f"{CASE} Pure FE C3D4 mesh convergence vs Elastica",
        f"Elastica yL = {yL*1e3:.3f} mm (P={P} N); window = last {WINDOW} s; same T for all levels",
        "",
    ]
    for r in rows:
        lines += [
            f"[{r['tag']}] lc={r['lc']} nodes={r['n_nodes']} tets={r['n_tets']} "
            f"h_edge_median={r['h_edge_median']*1e3:.4f} mm h_edge_mean={r['h_edge_mean']*1e3:.4f} mm "
            f"h_vol={r['h_vol']*1e3:.4f} mm",
            f"  t_end={r['t_end']:.5f} s step={r['step_end']}",
            f"  Uy_end10_mean={r['Uy_end10_mean']*1e3:.4f} mm ptp={r['Uy_end10_ptp']*1e3:.4e} mm "
            f"Vy_end10_max={r['Vy_end10_max']:.3e} drift/L={r['drift_over_L']:.3e} QS={r['QS']}",
            f"  Uy_window_mean={r['Uy_window_mean']*1e3:.4f} mm ptp={r['Uy_window_ptp']*1e3:.4e} mm "
            f"Vy_window_max={r['Vy_window_max']:.3e} (n={r['window_n']}, t0={r['window_t0']:.5f})",
            f"  e_end10={r['e_end10_pct']:.3f}%  e_window={r['e_window_pct']:.3f}%",
            f"  Shape (vtk step {r['vtk_step']}, t={r['vtk_t']:.5f} s): RMS={r['Shape_RMS_mm']:.4f} mm "
            f"RMS/L={r['Shape_RMS_over_L']*100:.4f}% Max={r['Shape_Max_mm']:.4f} mm "
            f"tip_y={r['Shape_tip_y_mm']:.4f} mm min_band_nodes={r['Shape_min_band_nodes']} "
            f"max_half_width={r['Shape_max_half_width_mm']:.2f} mm "
            f"| old binned RMS={r['Shape_RMS_old_binned_mm']:.4f} mm (mesh-dependent, not used)",
        ]
    lines.append("")

    fits = {}
    for hkey in ("h_edge_median", "h_vol"):
        h = [r[hkey] * 1e3 for r in rows]
        for ekey in ("e_end10_pct", "e_window_pct"):
            e = [r[ekey] for r in rows]
            f3 = fit3(h, e) if len(rows) == 3 else {"ok": False, "why": "n<3"}
            fx = [fit_fixed(h, e, p) for p in (1.0, 2.0)] if len(rows) >= 2 else []
            cls = classify(f3, len(rows))
            fits[(hkey, ekey)] = (f3, fx, cls)
            s = f"fit h={hkey}[mm], e={ekey}: "
            s += (f"exact3 e0={f3['e0']:.3f}% p={f3['p']:.3f} C={f3['C']:.4g}" if f3["ok"]
                  else f"exact3 n/a ({f3['why']})")
            for q in fx:
                s += f" | p={q['p']:.0f}: e0={q['e0']:.3f}% resid={q['max_resid']:.3f}"
            s += f" | case {cls}"
            lines.append(s)
    lines.append("")

    main_e = fits[("h_edge_median", "e_end10_pct")]
    alt_e = fits[("h_edge_median", "e_window_pct")]
    lines.append(f"Primary (h_edge_median, end10): case {main_e[2]}")
    lines.append(f"Window  (h_edge_median, window): case {alt_e[2]}")
    if main_e[0].get("ok") and alt_e[0].get("ok"):
        d = abs(main_e[0]["e0"] - alt_e[0]["e0"])
        lines.append(f"|e0_end10 - e0_window| = {d:.3f} pct-pt"
                     + ("  -> UNCERTAIN: end10 and window disagree" if d > 0.5 or main_e[2] != alt_e[2] else ""))
    elif main_e[2] != alt_e[2]:
        lines.append("UNCERTAIN: end10 and window give different cases")
    txt = "\n".join(lines) + "\n"
    (OUT / "summary.txt").write_text(txt, encoding="utf-8")
    print(txt)

    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    h = [r["h_edge_median"] * 1e3 for r in rows]
    ax.plot(h, [r["e_end10_pct"] for r in rows], "o", label="end10")
    ax.plot(h, [r["e_window_pct"] for r in rows], "s", mfc="none", label=f"last {WINDOW}s window")
    hs = [i * max(h) / 100 for i in range(101)]
    f3 = main_e[0]
    if f3.get("ok"):
        ax.plot(hs, [f3["e0"] + f3["C"] * x ** f3["p"] for x in hs], "-",
                label=f"fit end10: e0={f3['e0']:.2f}%, p={f3['p']:.2f}")
    for q in main_e[1]:
        ax.plot(hs, [q["e0"] + q["C"] * x ** q["p"] for x in hs], ":", label=f"p={q['p']:.0f}: e0={q['e0']:.2f}%")
    ax.axhline(0, color="0.5", lw=0.8)
    ax.set_xlabel("h (median edge length) [mm]")
    ax.set_ylabel("tip error vs Elastica [%]")
    ax.set_title(f"{CASE} Pure FE C3D4: tip error vs mesh size")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "tip_error_vs_h.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    e_any = next(iter(shapes.values()))
    ax.plot([r["x_elastica_mm"] for r in e_any], [r["y_elastica_mm"] for r in e_any],
            color="k", lw=2.0, label=f"Elastica (tip {yL*1e3:.2f} mm)")
    for r in rows:
        s = shapes[r["tag"]]
        ax.plot([q["x_numeric_mm"] for q in s], [q["y_numeric_mm"] for q in s], "--", lw=1.3,
                label=f"C3D4 {r['tag']} h={r['h_edge_median']*1e3:.2f} mm "
                      f"(tip err {r['e_end10_pct']:+.2f}%, RMS/L {r['Shape_RMS_over_L']*100:.3f}%)")
    ax.set_xlabel("x [mm]")
    ax.set_ylabel("deflection y [mm], downward positive")
    ax.set_title(f"{CASE}: deformed centerline, Pure FE C3D4 mesh levels vs Elastica "
                 f"(t={rows[0]['vtk_t']:.3f} s)")
    ax.set_xlim(0, L * 1000 * 1.02)
    ax.set_ylim(-0.03 * yL * 1e3, 1.08 * yL * 1e3)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "shape_levels_vs_elastica.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
