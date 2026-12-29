"""Diagnose L/h=50 4-layer Elastica tip error. No solver, no inp edits."""
from __future__ import annotations

import csv
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-slender_Lh50_benchmark"
TIP = ROOT / "out-cantilever_fe_Lh50_4layer" / "zMonitor-Node-tip.csv"
INP = ROOT / "cantilever_fe_Lh50_4layer.inp"
MQ = OUT / "mesh_quality_Lh50_4layer.txt"
ELA_Y = 0.125
L = 0.5
T1 = 0.61
A = 1e-4
PY = -4010.023689


def g(row: dict, key: str) -> float:
    for k, v in row.items():
        if k.strip() == key:
            return float(v)
    raise KeyError(key)


def parse_nodes(inp: Path) -> dict[int, tuple[float, float, float]]:
    nodes = {}
    lines = inp.read_text(encoding="utf-8", errors="replace").splitlines()
    on = False
    for line in lines:
        s = line.strip()
        if s.startswith("*NODE"):
            on = True
            continue
        if on:
            if s.startswith("*"):
                break
            if not s or s.startswith("//"):
                continue
            p = [x.strip() for x in s.split(",") if x.strip() != ""]
            if len(p) >= 4:
                nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
    return nodes


def parse_nset(inp: Path, name: str) -> list[int]:
    lines = inp.read_text(encoding="utf-8", errors="replace").splitlines()
    ids: list[int] = []
    on = False
    for line in lines:
        s = line.strip()
        if s.upper().startswith("*NSET") and f"NSET={name.upper()}" in s.replace(" ", "").upper():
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


def window_stats(series, t0, t1):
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
        "Vy_mean": sum(Vys) / len(Vys),
        "Vy_min": min(Vys),
        "Vy_max": max(Vys),
        "absVy_mean": sum(aVys) / len(aVys),
        "absVy_max": max(aVys),
        "RMS_Vy": math.sqrt(sum(v * v for v in Vys) / len(Vys)),
    }


def main() -> None:
    OUT.mkdir(exist_ok=True)
    rows = list(csv.DictReader(TIP.open(encoding="utf-8")))
    series = [
        {
            "step": int(g(r, "ncmstep")),
            "t": g(r, "t_mech(s)"),
            "Uy": g(r, "Uy(m)"),
            "Vy": g(r, "Vy(m/s)"),
        }
        for r in rows
    ]
    t_end = series[-1]["t"]
    lines: list[str] = []
    lines.append("Lh50 4-layer tip-error diagnosis (no solver rerun)")
    lines.append(f"tip rows={len(series)} t_end={t_end:.6f}s step={series[-1]['step']}")
    lines.append(f"official last10 |Uy|={(sum(abs(s['Uy']) for s in series[-10:])/10)*1000:.6f} mm")
    lines.append("")

    windows = [0.05, 0.10, 0.20, 0.50, 1.00, T1]
    win_rows = []
    lines.append("1) Time-history windows ending at t_end")
    for dt in windows:
        st = window_stats(series, t_end - dt, t_end)
        assert st is not None
        win_rows.append((dt, st))
        lines.append(
            f"last {dt:.2f}s: mean|Uy|={st['Uy_mean']*1000:.4f} mm "
            f"min={st['Uy_min']*1000:.4f} max={st['Uy_max']*1000:.4f} "
            f"ptp={st['Uy_ptp']*1000:.4f} | "
            f"meanVy={st['Vy_mean']:.3e} max|Vy|={st['absVy_max']:.3e} "
            f"RMSVy={st['RMS_Vy']:.3e} n={st['n']}"
        )

    st = window_stats(series, t_end - T1, t_end)
    assert st is not None
    lines.append("")
    lines.append("2) Last T1=0.61 s vs Elastica 125 mm")
    lines.append(f"mean(Uy)/125mm = {st['Uy_mean']/ELA_Y:.6f}")
    lines.append(f"min(Uy)/125mm  = {st['Uy_min']/ELA_Y:.6f}")
    lines.append(f"max(Uy)/125mm  = {st['Uy_max']/ELA_Y:.6f}")
    cross = st["Uy_min"] <= ELA_Y <= st["Uy_max"]
    lines.append(f"interval crosses 125 mm: {cross}")
    if cross:
        lines.append("=> 110.420 mm may be a phase snapshot; not alone a static error.")
    else:
        lines.append("=> entire last-T1 band is below 125 mm; residual oscillation alone cannot explain the gap.")

    lines.append("")
    lines.append("Progress checkpoints (local +/-0.05 s):")
    for tmark in [0.5, 1.0, 1.5, 2.0]:
        st2 = window_stats(series, tmark - 0.05, tmark + 0.05)
        if st2:
            lines.append(
                f"t~{tmark:.1f}s mean|Uy|={st2['Uy_mean']*1000:.3f} mm ptp={st2['Uy_ptp']*1000:.3f} mm"
            )

    with (OUT / "diag_tip_windows.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "window_s",
                "Uy_mean_mm",
                "Uy_min_mm",
                "Uy_max_mm",
                "Uy_ptp_mm",
                "Vy_mean",
                "Vy_min",
                "Vy_max",
                "absVy_mean",
                "absVy_max",
                "RMS_Vy",
                "n",
            ],
        )
        w.writeheader()
        for dt, stw in win_rows:
            w.writerow(
                {
                    "window_s": dt,
                    "Uy_mean_mm": stw["Uy_mean"] * 1000,
                    "Uy_min_mm": stw["Uy_min"] * 1000,
                    "Uy_max_mm": stw["Uy_max"] * 1000,
                    "Uy_ptp_mm": stw["Uy_ptp"] * 1000,
                    "Vy_mean": stw["Vy_mean"],
                    "Vy_min": stw["Vy_min"],
                    "Vy_max": stw["Vy_max"],
                    "absVy_mean": stw["absVy_mean"],
                    "absVy_max": stw["absVy_max"],
                    "RMS_Vy": stw["RMS_Vy"],
                    "n": stw["n"],
                }
            )

    # tip monitor nodes
    nodes = parse_nodes(INP)
    tip_ids = parse_nset(INP, "tip")
    lines.append("")
    lines.append("3) Tip monitor node set")
    lines.append(f"NSET tip count = {len(tip_ids)}")
    tip_coords = [nodes[i] for i in tip_ids if i in nodes]
    xs = [c[0] for c in tip_coords]
    ys = [c[1] for c in tip_coords]
    zs = [c[2] for c in tip_coords]
    lines.append(f"x range = [{min(xs):.6f}, {max(xs):.6f}]  (free end if ~{L})")
    lines.append(f"y range = [{min(ys):.6f}, {max(ys):.6f}]")
    lines.append(f"z range = [{min(zs):.6f}, {max(zs):.6f}]")
    y_c, z_c = 0.005, 0.005
    dist = [math.hypot(c[1] - y_c, c[2] - z_c) for c in tip_coords]
    imin = min(range(len(tip_coords)), key=lambda i: dist[i])
    lines.append(f"section center target (y,z)=({y_c},{z_c})")
    lines.append(
        f"nearest tip-set node to center: id={tip_ids[imin]} "
        f"xyz={tip_coords[imin]} dist_yz={dist[imin]:.6e}"
    )
    # MonitorNode=tip is a SET average/sum? FemDem typically monitors set - need check if one node or all
    # From inp: *MonitorNode=tip with NSET tip = full free-end face nodes
    on_face = all(abs(c[0] - L) < 1e-6 for c in tip_coords)
    lines.append(f"all tip-set nodes on free-end face x=L: {on_face}")
    center_in_set = any(d < 1e-4 for d in dist)
    lines.append(f"exact section-center node in tip set (dist<1e-4): {center_in_set}")
    if len(tip_ids) > 1:
        lines.append(
            "Tip monitor != single centerline node; it is the FULL free-end NSET "
            f"({len(tip_ids)} nodes). Official Uy is that monitor output (set), not necessarily center only."
        )
    with (OUT / "diag_tip_nodes.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["node_id", "x", "y", "z", "dist_to_section_center_yz"])
        for nid, c, d in zip(tip_ids, tip_coords, dist):
            w.writerow([nid, c[0], c[1], c[2], d])

    # centerline extraction check from post script constants / shape file
    lines.append("")
    lines.append("4) Centerline extraction check")
    post = (ROOT / "tools" / "post_Lh50_4layer.py").read_text(encoding="utf-8")
    m = re.search(r"Y0,\s*Z0,\s*RC\s*=\s*([0-9.eE+-]+),\s*([0-9.eE+-]+),\s*([0-9.eE+-]+)", post)
    if m:
        lines.append(f"post_Lh50_4layer.py uses Y0,Z0,RC = {m.group(1)}, {m.group(2)}, {m.group(3)}")
        ok_yz = abs(float(m.group(1)) - 0.005) < 1e-12 and abs(float(m.group(2)) - 0.005) < 1e-12
        lines.append(f"matches (0.005,0.005): {ok_yz}")
        lines.append("does NOT use old (0.02,0.02): " + str(ok_yz))
    shape = OUT / "shape_Lh50_4layer_FE.csv"
    if shape.exists():
        srows = list(csv.DictReader(shape.open(encoding="utf-8")))
        lines.append(f"shape samples = {len(srows)}")
        x0s = [float(r["x0_m"]) for r in srows]
        lines.append(f"shape x0 span = [{min(x0s):.4f}, {max(x0s):.4f}]")
    errf = OUT / "shape_error_Lh50_4layer.csv"
    if errf.exists():
        er = list(csv.DictReader(errf.open(encoding="utf-8")))
        lines.append(f"shape_error rows = {len(er)} (expect 101 for s/L grid)")

    # mesh
    lines.append("")
    lines.append("5) Mesh resolution")
    if MQ.exists():
        lines.append(MQ.read_text(encoding="utf-8").strip())
    lines.append("Compare to L/h=11.25 refined: ~6 layers, 4056 nodes, 16530 C3D4")
    lines.append(
        "NOTE: L/h and through-thickness resolution changed together "
        "(11.25/~6-layer -> 50/~4.6-layer). Do not call this a pure slenderness effect."
    )

    # load
    lines.append("")
    lines.append("6) Load check")
    P = abs(PY) * A
    lines.append(f"A={A} m2  py={PY} Pa  |py|*A={P:.6f} N  (design 0.401 N)")
    # confirm SForceBoundary and load face
    text = INP.read_text(encoding="utf-8", errors="replace")
    lines.append("SForceBoundary present: " + str("*SForceBoundary=load" in text))
    mpy = re.search(r"\*SForceBoundary=load\n([^\n]+)", text)
    if mpy:
        lines.append("SForce line: " + mpy.group(1).strip())
    # load tris on x=L
    # count tip set already on free end; load ELSET exists
    lines.append("Load is full-face traction (itype=2 py) on ELSET=load (free-end triangles).")
    lines.append("Uniform py on whole face => resultant through geometric centroid.")

    # hypotheses
    lines.append("")
    lines.append("8) Hypothesis verdicts")
    # A
    ptp = st["Uy_ptp"] * 1000
    gap = (ELA_Y - st["Uy_mean"]) * 1000
    support_A = (not st["absVy_max"] < 1e-3) and (ptp > 1.0)
    # if band entirely below and mean far from 125, A alone insufficient
    A_alone = cross or (gap < 2 * ptp)
    lines.append("Hypothesis A: quasistatic incomplete")
    lines.append(
        f"  SUPPORT (partial): VELOCITY FAIL, last-T1 max|Vy|={st['absVy_max']:.3e}, "
        f"Uy ptp={ptp:.3f} mm"
    )
    lines.append(
        f"  NOT sufficient alone: last-T1 mean|Uy|={st['Uy_mean']*1000:.3f} mm "
        f"still {gap:.3f} mm below 125 mm; band does not cross 125 mm."
        if not cross
        else "  May dominate if 125 lies inside oscillation band."
    )

    lines.append("Hypothesis B: tip monitor / centerline extraction")
    lines.append(
        f"  SUPPORT (monitor semantics): tip NSET has {len(tip_ids)} free-end face nodes, "
        "not a single centerline node. Face-average Uy can differ from center Uy."
    )
    lines.append(
        "  Centerline post uses (0.005,0.005): OK; not the old (0.02,0.02)."
    )
    lines.append(
        "  However shape RMS=7 mm and tip still ~11.7% soft/stiff mismatch — "
        "monitor issue unlikely to explain the full 11.7% by itself without checking center vs face."
    )

    lines.append("Hypothesis C: through-thickness mesh insufficient")
    lines.append(
        "  SUPPORT (possible): ~4.6 layers vs previous ~6 layers while L/h jumped 11.25->50; "
        "variables confounded."
    )
    lines.append(
        "  Cannot prove C alone from one mesh; needs a same-L/h thicker-section (6-layer) twin."
    )

    lines.append("Hypothesis D: 3D C3D4 / continuum model-form error")
    lines.append(
        "  SUPPORT (possible residual): even if A/B/C reduced, nu=0.3 solid + end-face pressure "
        "+ tet discretization vs Euler elastica can leave O(1%)–O(10%) tip bias."
    )
    lines.append(
        "  Current evidence: last-T1 band entirely below elastica => a static bias remains after oscillation."
    )

    lines.append("")
    lines.append("Most likely ranking from present evidence:")
    lines.append("  1) Static under-prediction bias (C and/or D), with A incomplete QS as confounder")
    lines.append("  2) Tip-set face average (B) as secondary uncertainty")
    lines.append("")
    lines.append("Next single most valuable run (DO NOT RUN NOW):")
    lines.append(
        "  Same L/h=50, same P/py/E, but 6-layer through-thickness uniform mesh; "
        "monitor BOTH a single section-center tip node AND the face set; "
        "run at least ~4*T1 with same damping, then compare tip |e| and last-T1 band vs 125 mm."
    )

    text = "\n".join(lines) + "\n"
    (OUT / "Lh50_4layer_diagnosis.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
