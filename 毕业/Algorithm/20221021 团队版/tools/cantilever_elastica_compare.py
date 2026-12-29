"""Elastica vs FE/symbiotic quasistatic cantilever comparison.

MonitorNode Fy on a node set is the SUM of nodal forces (probe 2026-09-22:
|Fy_fix| >> |Fy_n1|, |Fy_n2|). Reaction Ry = Fy from zMonitor-Node-fix.csv.
"""
from __future__ import annotations

import csv
import math
import struct
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-cantilever_static_compare"

L = 0.45
B = H = 0.04
E = 1.5e8
Ixx = B * H**3 / 12
EI = E * Ixx
Y0 = 0.02
Z0 = 0.02
RCENTER = 0.008
NFIX = 31
FY_MODE = "sum"

CASES = [
    ("FE-C1", "out-cantilever_fe_quasistatic_C1", 23.77),
    ("FE-C2", "out-cantilever_fe_quasistatic_C2", 72.80),
    ("FE-C3", "out-cantilever_fe_quasistatic_C3", 126.74),
    ("SYM-C1", "out-cantilever_quasistatic_C1", 23.77),
    ("SYM-C2", "out-cantilever_quasistatic_C2", 72.80),
    ("SYM-C3", "out-cantilever_quasistatic_C3", 126.74),
]


def integrals(thL: float):
    s0 = math.sqrt(thL)

    def w(t: float) -> float:
        th = thL - t * t
        d = math.sin(thL) - math.sin(th)
        if d > 0:
            return 2 * t / math.sqrt(d)
        return 2 / math.sqrt(math.cos(thL))

    I0 = quad(w, 0, s0, limit=400, epsabs=1e-10)[0]
    Ic = quad(lambda t: w(t) * math.cos(thL - t * t), 0, s0, limit=400, epsabs=1e-10)[0]
    Is = quad(lambda t: w(t) * math.sin(thL - t * t), 0, s0, limit=400, epsabs=1e-10)[0]
    return I0, Ic, Is


def elastica_tip(P: float):
    c = math.sqrt(EI / (2 * P))

    def f(thL: float) -> float:
        return c * integrals(thL)[0] - L

    thL = brentq(f, 1e-9, math.pi / 2 - 1e-6)
    I0, Ic, Is = integrals(thL)
    return thL, c * Ic, c * Is


def elastica_curve(P: float, n: int = 41):
    thL, xL, yL = elastica_tip(P)
    s_grid = [i * L / (n - 1) for i in range(n)]
    xs, ys = [], []
    c = math.sqrt(EI / (2 * P))

    def w(t: float, th_end: float) -> float:
        th = th_end - t * t
        d = math.sin(thL) - math.sin(th)
        if d > 0:
            return 2 * t / math.sqrt(d)
        return 2 / math.sqrt(math.cos(thL))

    for s_tgt in s_grid:
        if s_tgt <= 0:
            xs.append(0.0)
            ys.append(0.0)
            continue
        if abs(s_tgt - L) < 1e-12:
            xs.append(xL)
            ys.append(yL)
            continue

        def g(th_end: float) -> float:
            s0 = math.sqrt(th_end)
            I0 = quad(lambda t: w(t, th_end), 0, s0, limit=400, epsabs=1e-10)[0]
            return c * I0 - s_tgt

        th_end = brentq(g, 1e-9, thL)
        s0 = math.sqrt(th_end)
        Ic = quad(lambda t: w(t, th_end) * math.cos(th_end - t * t), 0, s0, limit=400, epsabs=1e-10)[0]
        Is = quad(lambda t: w(t, th_end) * math.sin(th_end - t * t), 0, s0, limit=400, epsabs=1e-10)[0]
        xs.append(c * Ic)
        ys.append(c * Is)
    return s_grid, xs, ys, thL, xL, yL


def read_csv(path: Path):
    if not path.is_file():
        return None, None
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        rows = list(csv.reader(fh))
    if not rows:
        return None, None
    header = [h.strip() for h in rows[0]]
    data = []
    for row in rows[1:]:
        if not row:
            continue
        data.append({header[i]: row[i].strip() for i in range(min(len(header), len(row)))})
    return header, data


def fget(row: dict, key: str) -> float:
    return float(row[key])


def tip_metrics(rows: list[dict]) -> dict:
    last10 = rows[-10:]
    old10 = rows[-20:-10] if len(rows) >= 20 else rows[: max(len(rows) // 2, 1)]
    uy = [fget(r, "Uy(m)") for r in last10]
    vy = [fget(r, "Vy(m/s)") for r in last10]
    uy_new = sum(uy) / len(uy)
    uy_old = sum(fget(r, "Uy(m)") for r in old10) / len(old10)
    vy_ok = all(abs(v) < 1e-3 for v in vy)
    drift_ok = abs(uy_old - uy_new) / L < 1e-4
    return {
        "Uy_final": uy_new,
        "Vy_max_last10": max(abs(v) for v in vy),
        "vy_ok": vy_ok,
        "drift": abs(uy_old - uy_new),
        "drift_ok": drift_ok,
        "step_end": last10[-1].get("nhcstep", ""),
    }


def ry_from_fix(rows: list[dict]) -> float:
    last10 = rows[-10:]
    fy = sum(fget(r, "Fy(N)") for r in last10) / len(last10)
    if FY_MODE == "sum":
        return fy
    if FY_MODE == "mean":
        return fy * NFIX
    return fy


def energy_ratio(rows: list[dict] | None) -> float | None:
    if not rows:
        return None
    last = rows[-1]
    ek = fget(last, "Ek(J)")
    es = fget(last, "Es(J)")
    if abs(es) < 1e-30:
        # zmhis Es is identically 0 in this solver build; do not use KE/IE
        return None
    return ek / es


def parse_inp_nodes(inp: Path):
    nodes = {}
    lines = inp.read_text(encoding="utf-8", errors="replace").splitlines()
    in_node = False
    for line in lines:
        s = line.strip()
        if s.startswith("*NODE"):
            in_node = True
            continue
        if in_node:
            if s.startswith("*"):
                break
            if not s or s.startswith("//"):
                continue
            parts = [p.strip() for p in s.split(",")]
            if len(parts) >= 4:
                nid = int(parts[0])
                nodes[nid] = (float(parts[1]), float(parts[2]), float(parts[3]))
    return nodes


def read_vtk_points_u(vtk: Path, n_expect: int | None = None):
    raw = vtk.read_bytes()
    marker = b"POINTS "
    i = raw.find(marker)
    if i < 0:
        raise SystemExit(f"no POINTS in {vtk}")
    line_end = raw.find(b"\n", i)
    header = raw[i:line_end].decode("ascii", "replace")
    npts = int(header.split()[1])
    start = line_end + 1
    nbytes = npts * 3 * 4
    pts = []
    chunk = raw[start : start + nbytes]
    for k in range(npts):
        x, y, z = struct.unpack(">fff", chunk[k * 12 : (k + 1) * 12])
        pts.append((x, y, z))
    um = raw.find(b"VECTORS U float", start + nbytes)
    if um < 0:
        raise SystemExit(f"no VECTORS U in {vtk}")
    u_end = raw.find(b"\n", um)
    ustart = u_end + 1
    uchunk = raw[ustart : ustart + nbytes]
    us = []
    for k in range(npts):
        ux, uy, uz = struct.unpack(">fff", uchunk[k * 12 : (k + 1) * 12])
        us.append((ux, uy, uz))
    if n_expect is not None and npts != n_expect:
        print(f"warn vtk npts={npts} expect={n_expect}")
    return pts, us


def check_point_order(inp: Path, vtk: Path) -> str:
    nodes = parse_inp_nodes(inp)
    if not vtk.is_file():
        return "vtk missing"
    pts, _ = read_vtk_points_u(vtk)
    ids = sorted(nodes)
    n = min(len(ids), len(pts), 962)
    max_d = 0.0
    for i in range(n):
        x0, y0, z0 = nodes[ids[i]]
        x, y, z = pts[i]
        d = math.sqrt((x - x0) ** 2 + (y - y0) ** 2 + (z - z0) ** 2)
        if d > max_d:
            max_d = d
    ok = max_d < 1e-6
    return f"{'PASS' if ok else 'FAIL'} max_d={max_d:.3e} n={n}"


def shape_rows(inp: Path, vtk: Path, P: float):
    nodes = parse_inp_nodes(inp)
    pts, us = read_vtk_points_u(vtk)
    ids = sorted(nodes)
    n = min(len(ids), len(pts))
    # 20 bins along original x
    bins = [[] for _ in range(20)]
    for i in range(n):
        x0, y0, z0 = nodes[ids[i]]
        if abs(y0 - Y0) >= RCENTER or abs(z0 - Z0) >= RCENTER:
            continue
        ux, uy, uz = us[i]
        ib = min(int(x0 / L * 20), 19)
        bins[ib].append((x0, ux, uy))
    s_grid, xs, ys, thL, xL, yL = elastica_curve(P)
    out = []
    for ib, items in enumerate(bins):
        if not items:
            continue
        x0 = sum(v[0] for v in items) / len(items)
        ux = sum(v[1] for v in items) / len(items)
        uy = sum(v[2] for v in items) / len(items)
        # Elastica: x(s)-s as Ux, -y(s) if FE Uy is upward? FE load is -Y, Uy negative downward.
        # Elastica y downward positive. FE Uy compared to -y_elastica.
        s = x0
        # interpolate elastica by s~x0 (undeformed x as arc-length proxy)
        k = min(max(int(round(s / L * (len(s_grid) - 1))), 0), len(s_grid) - 1)
        x_e, y_e = xs[k], ys[k]
        out.append(
            {
                "bin": ib,
                "x0": x0,
                "n": len(items),
                "Ux_fe": ux,
                "Uy_fe": uy,
                "Ux_elastica": x_e - x0,
                "Uy_elastica": -y_e,
            }
        )
    return out, thL, xL, yL


def pf(ok: bool) -> str:
    return "PASS" if ok else "FAIL"


def main() -> None:
    OUT.mkdir(exist_ok=True)
    summaries = []
    lines = [
        f"FY_MODE={FY_MODE} (probe: |Fy_fix| >> |Fy_n1|,|Fy_n2| => sum; Ry=Fy_fix)",
        f"L={L} EI={EI:.3f}",
        "",
    ]
    for tag, out_rel, P in CASES:
        d = ROOT / out_rel
        tip_h, tip = read_csv(d / "zMonitor-Node-tip.csv")
        fix_h, fix = read_csv(d / "zMonitor-Node-fix.csv")
        his_h, his = read_csv(d / "zmhis.csv")
        rec = {"tag": tag, "P": P, "out": out_rel, "exists": d.is_dir()}
        if not tip:
            rec["note"] = "no tip csv"
            summaries.append(rec)
            lines.append(f"{tag}: SKIP no tip csv")
            continue
        tm = tip_metrics(tip)
        thL, xL, yL = elastica_tip(P)
        uy_fe = tm["Uy_final"]
        rec.update(tm)
        rec["thetaL_deg"] = math.degrees(thL)
        rec["xL"] = xL
        rec["yL_elastica"] = yL
        rec["Uy_abs"] = abs(uy_fe)
        rec["err_elastica"] = (abs(uy_fe) - yL) / yL
        Ry = None
        ry_ok = False
        if fix:
            Ry = ry_from_fix(fix)
            ry_ok = abs(Ry - P) / P < 0.01 if abs(Ry) > 0 else False
            # load is -Y; reaction should oppose, so Ry vs +P: compare magnitudes
            ry_ok = abs(abs(Ry) - P) / P < 0.01
        rec["Ry"] = Ry
        rec["ry_ok"] = ry_ok
        keie = energy_ratio(his)
        rec["KE_IE"] = keie
        ke_ok = keie is not None and abs(keie) < 0.01
        rec["ke_ok"] = ke_ok
        stem = out_rel.replace("out-", "")
        inp = ROOT / f"{stem}.inp"
        vtk1 = d / f"{stem}-M-1.vtk"
        rec["point_order"] = check_point_order(inp, vtk1) if inp.is_file() else "no inp"
        vtk_end = None
        if d.is_dir():
            cands = sorted(d.glob(f"{stem}-M-*.vtk"), key=lambda p: p.stat().st_mtime)
            vtk_end = cands[-1] if cands else None
        if vtk_end and inp.is_file():
            shape, _, _, _ = shape_rows(inp, vtk_end, P)
            sp = OUT / f"shape_{tag}.csv"
            with sp.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(shape[0].keys()) if shape else ["bin"])
                w.writeheader()
                for row in shape:
                    w.writerow(row)
            rec["shape_file"] = sp.name
        summaries.append(rec)
        lines.append(
            f"{tag} P={P:.2f} Elastica_yL={yL:.5f} |Uy|={abs(uy_fe):.5f} "
            f"err={(abs(uy_fe)-yL)/yL*100:.2f}% Ry={Ry} {pf(ry_ok)} "
            f"Vy {pf(tm['vy_ok'])} drift {pf(tm['drift_ok'])} "
            f"KE/IE={keie} {pf(ke_ok)} order={rec['point_order']}"
        )

    # relative FE vs symbiotic
    lines.append("")
    lines.append("symbiotic vs FE:")
    by = {r["tag"]: r for r in summaries}
    for c in ("C1", "C2", "C3"):
        fe = by.get(f"FE-{c}")
        sy = by.get(f"SYM-{c}")
        if not fe or not sy or "Uy_abs" not in fe or "Uy_abs" not in sy:
            lines.append(f"  {c}: incomplete")
            continue
        rel = (sy["Uy_abs"] - fe["Uy_abs"]) / fe["Uy_abs"] if fe["Uy_abs"] else None
        lines.append(f"  {c}: FE={fe['Uy_abs']:.5f} SYM={sy['Uy_abs']:.5f} (SYM-FE)/FE={rel}")

    OUT.mkdir(exist_ok=True)
    keys = [
        "tag", "P", "yL_elastica", "Uy_abs", "err_elastica", "Ry", "ry_ok",
        "Vy_max_last10", "vy_ok", "drift", "drift_ok", "KE_IE", "ke_ok",
        "thetaL_deg", "xL", "point_order", "note",
    ]
    with (OUT / "summary.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for rec in summaries:
            w.writerow(rec)
    (OUT / "summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
