"""Frozen-parameter partitioned C2/C3 vs Elastica. No parameter changes."""
from __future__ import annotations

import csv
import math
import struct
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cantilever_elastica_compare import (  # noqa: E402
    L,
    elastica_curve,
    elastica_tip,
    read_csv,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-cantilever_partitioned_validation"
Y0, Z0, R = 0.02, 0.02, 0.006

CASES = {
    "C1": {"P": 23.77, "py": -14853, "stem": "cantilever_quasistatic_C1", "role": "calibration", "yl_over_L": 0.05},
    "C2": {"P": 72.80, "py": -45501, "stem": "cantilever_quasistatic_C2", "role": "medium deformation", "yl_over_L": 0.15},
    "C3": {"P": 126.74, "py": -79210, "stem": "cantilever_quasistatic_C3", "role": "large deformation", "yl_over_L": 0.25},
}


def tip_state(stem: str):
    d = ROOT / f"out-{stem}"
    _, tip = read_csv(d / "zMonitor-Node-tip.csv")
    if not tip or len(tip) < 20:
        return None
    last, old = tip[-10:], tip[-20:-10]
    uy = sum(float(r["Uy(m)"]) for r in last) / 10
    uyo = sum(float(r["Uy(m)"]) for r in old) / 10
    vym = max(abs(float(r["Vy(m/s)"])) for r in last)
    drift = abs(uyo - uy)
    return {
        "uy": uy,
        "abs_uy": abs(uy),
        "vy": vym,
        "drift": drift,
        "qs": vym < 1e-3 and drift / L < 1e-4,
        "step": tip[-1]["nhcstep"],
        "t": tip[-1]["t_mech(s)"],
    }


def parse_nodes(inp: Path):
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
            p = [x.strip() for x in s.split(",")]
            if len(p) >= 4:
                nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
    return nodes


def read_m_vtk(path: Path):
    raw = path.read_bytes()
    i = raw.find(b"POINTS ")
    line_end = raw.find(b"\n", i)
    npts = int(raw[i:line_end].split()[1])
    start = line_end + 1
    pts = [struct.unpack(">fff", raw[start + k * 12 : start + (k + 1) * 12]) for k in range(npts)]
    um = raw.find(b"VECTORS U float", start)
    ustart = raw.find(b"\n", um) + 1
    us = [struct.unpack(">fff", raw[ustart + k * 12 : ustart + (k + 1) * 12]) for k in range(npts)]
    # VTK point order matches inp node order (node id = index+1). The id field is not a node id.
    ids = list(range(1, npts + 1))
    return ids, pts, us


def read_particles(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = next(k for k, line in enumerate(text) if line.startswith("POINTS "))
    n = int(text[i].split()[1])
    pts = []
    for line in text[i + 1 :]:
        parts = line.split()
        if len(parts) < 3:
            break
        pts.append((float(parts[0]), float(parts[1]), float(parts[2])))
        if len(pts) == n:
            break
    return pts


def centerline(stem: str):
    d = ROOT / f"out-{stem}"
    nodes = parse_nodes(ROOT / f"{stem}.inp")
    m = d / f"{stem}-M-2000000.vtk"
    if not m.is_file():
        cands = sorted(d.glob(f"{stem}-M-*.vtk"), key=lambda p: int(p.stem.split("-")[-1]))
        m = cands[-1]
    step = int(m.stem.split("-")[-1])
    ids, pts, us = read_m_vtk(m)
    id_to_i = {ids[i]: i for i in range(len(ids))}
    samples = []  # x0, x, y_down
    matched = 0
    for nid, (x0, y0, z0) in nodes.items():
        if abs(y0 - Y0) > R or abs(z0 - Z0) > R:
            continue
        if not (x0 <= 0.15 + 1e-8 or x0 >= 0.30 - 1e-8):
            continue
        if nid not in id_to_i:
            continue
        matched += 1
        i = id_to_i[nid]
        ux, uy, uz = us[i]
        samples.append((x0, x0 + ux, -(y0 + uy - Y0)))
    p0 = d / f"{stem}-dem-particles-1.vtk"
    p1 = d / f"{stem}-dem-particles-{step}.vtk"
    npart = 0
    if p0.is_file() and p1.is_file():
        a = read_particles(p0)
        b = read_particles(p1)
        n = min(len(a), len(b))
        for k in range(n):
            x0, y0, z0 = a[k]
            if abs(y0 - Y0) > R or abs(z0 - Z0) > R:
                continue
            x, y, z = b[k]
            samples.append((x0, x, -(y - Y0)))
            npart += 1
    samples.sort(key=lambda t: t[0])
    # bin by original x
    bins = []
    if samples:
        acc = [samples[0]]
        for s in samples[1:]:
            if abs(s[0] - acc[-1][0]) < 0.004:
                acc.append(s)
            else:
                bins.append(acc)
                acc = [s]
        bins.append(acc)
    rows = []
    for acc in bins:
        x0 = sum(v[0] for v in acc) / len(acc)
        x = sum(v[1] for v in acc) / len(acc)
        y = sum(v[2] for v in acc) / len(acc)
        rows.append((x0, x, y, len(acc)))
    return rows, matched, npart, step


def shape_table(rows, P):
    s, xs, ys, thL, xL, yL = elastica_curve(P, n=81)
    out = []
    for x0, xn, yn, n in rows:
        # elastica parameterized by arc s; compare at s=x0
        k = min(range(len(s)), key=lambda i: abs(s[i] - x0))
        xe, ye = xs[k], ys[k]
        out.append(
            {
                "x0": x0,
                "x_elastica": xe,
                "y_elastica": ye,
                "x_numeric": xn,
                "y_numeric": yn,
                "dx": xn - xe,
                "dy": yn - ye,
                "n": n,
            }
        )
    return out, math.degrees(thL), xL, yL


def main():
    OUT.mkdir(exist_ok=True)
    results = {}
    for tag, meta in CASES.items():
        st = tip_state(meta["stem"])
        thL, xL, yL = elastica_tip(meta["P"])
        rec = dict(meta)
        rec["theta"] = math.degrees(thL)
        rec["xL"] = xL
        rec["yL"] = yL
        rec["state"] = st
        if tag in ("C2", "C3") and st:
            rows, nf, np_, step = centerline(meta["stem"])
            table, _, _, _ = shape_table(rows, meta["P"])
            rec["shape"] = table
            rec["nfem"] = nf
            rec["npart"] = np_
            rec["vtk_step"] = step
            sp = OUT / f"shape_{tag}_partitioned.csv"
            with sp.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(table[0].keys()))
                w.writeheader()
                w.writerows(table)
        results[tag] = rec

    # summary csv for C2 C3 plus note
    fields = [
        "Case", "P_N", "py_Pa", "Elastica_yL_mm", "Partitioned_yL_mm",
        "Abs_Error_mm", "Relative_Error_percent", "Elastica_thetaL_deg",
        "QuasiStatic_PASS", "Tip_Error_PASS", "Overall_PASS",
    ]
    lines = []
    c2_ok = c3_ok = False
    with (OUT / "summary_partitioned_C2C3.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for tag in ("C2", "C3"):
            rec = results[tag]
            st = rec["state"]
            if not st:
                row = {"Case": tag, "QuasiStatic_PASS": "NO_OUTPUT", "Tip_Error_PASS": "NO_OUTPUT", "Overall_PASS": "NO_OUTPUT"}
            else:
                ey = rec["yL"] * 1000
                py = st["abs_uy"] * 1000
                rel = (st["abs_uy"] - rec["yL"]) / rec["yL"] * 100
                tip_ok = abs(rel) <= 10
                qs = st["qs"]
                overall = tip_ok and qs
                if tag == "C2":
                    c2_ok = overall
                else:
                    c3_ok = overall
                row = {
                    "Case": tag,
                    "P_N": rec["P"],
                    "py_Pa": rec["py"],
                    "Elastica_yL_mm": f"{ey:.3f}",
                    "Partitioned_yL_mm": f"{py:.3f}",
                    "Abs_Error_mm": f"{py-ey:.3f}",
                    "Relative_Error_percent": f"{rel:.3f}",
                    "Elastica_thetaL_deg": f"{rec['theta']:.3f}",
                    "QuasiStatic_PASS": "PASS" if qs else "FAIL",
                    "Tip_Error_PASS": "PASS" if tip_ok else "FAIL",
                    "Overall_PASS": "PASS" if overall else "FAIL",
                }
            w.writerow(row)
            lines.append(row)

    # plots
    def plot_shape(tag):
        rec = results[tag]
        if not rec.get("shape"):
            return False
        sh = rec["shape"]
        fig, ax = plt.subplots(figsize=(7.2, 4.2))
        ax.plot([0, L * 1000], [0, 0], color="0.6", lw=1, label="Initial beam")
        ax.plot([r["x_elastica"] * 1000 for r in sh], [r["y_elastica"] * 1000 for r in sh], label="Elastica")
        ax.plot([r["x_numeric"] * 1000 for r in sh], [r["y_numeric"] * 1000 for r in sh], label="Partitioned FEM-DEM")
        ax.set_xlabel("x [mm]")
        ax.set_ylabel("y [mm], downward positive")
        ax.set_title(f"{tag}: Elastica vs Partitioned FEM-DEM")
        ax.legend()
        ax.set_aspect("equal", adjustable="datalim")
        fig.tight_layout()
        fig.savefig(OUT / f"{tag}_shape.png", dpi=140)
        plt.close(fig)
        return True

    ok_s2 = plot_shape("C2")
    ok_s3 = plot_shape("C3")

    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    pe, pp = [], []
    for tag in ("C1", "C2", "C3"):
        rec = results[tag]
        pe.append((rec["P"], rec["yL"] * 1000))
        if rec["state"]:
            pp.append((rec["P"], rec["state"]["abs_uy"] * 1000))
    ax.plot([a for a, _ in pe], [b for _, b in pe], "o-", label="Elastica")
    if pp:
        ax.plot([a for a, _ in pp], [b for _, b in pp], "s-", label="Partitioned FEM-DEM")
    ax.set_xlabel("P [N]")
    ax.set_ylabel("|Uy| [mm]")
    ax.set_title("P-Uy: Elastica vs Partitioned FEM-DEM")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "P_Uy_partitioned_vs_elastica.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    xs, ys = [], []
    for tag in ("C1", "C2", "C3"):
        rec = results[tag]
        if not rec["state"]:
            continue
        rel = (rec["state"]["abs_uy"] - rec["yL"]) / rec["yL"] * 100
        xs.append(rec["yl_over_L"])
        ys.append(rel)
    ax.plot(xs, ys, "o-", label="Partitioned")
    ax.axhline(10, color="0.3", ls="--", label="+10%")
    ax.axhline(-10, color="0.3", ls="--", label="-10%")
    ax.set_xlabel("yL/L")
    ax.set_ylabel("Relative error [%]")
    ax.set_title("Error vs deformation level")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "error_vs_deformation_level.png", dpi=140)
    plt.close(fig)

    def block(tag):
        rec = results[tag]
        st = rec["state"]
        if not st:
            return f"{tag}: NO OUTPUT\n"
        rel = (st["abs_uy"] - rec["yL"]) / rec["yL"] * 100
        extra = ""
        if tag in ("C2", "C3"):
            extra = (
                f"centerline: FEM nodes matched={rec.get('nfem')} "
                f"center particles={rec.get('npart')} vtk_step={rec.get('vtk_step')}\n"
                f"method: section center is (y,z)=(0.02,0.02) not (0,0); radius 0.006 m; "
                f"FEM VTK point order = inp node order; only x<=0.15 or x>=0.30; "
                f"DEM particles are ASCII, matched by file order from step 1 to final; "
                f"same original-x bins averaged. y downward positive = -(Y-0.02).\n"
            )
        return (
            f"{tag} {rec['role']}\n"
            f"P={rec['P']} N py={rec['py']} Pa\n"
            f"Elastica yL={rec['yL']*1000:.3f} mm theta={rec['theta']:.3f} deg\n"
            f"Partitioned |Uy|={st['abs_uy']*1000:.3f} mm\n"
            f"Error={rel:.3f}%  abs={(st['abs_uy']-rec['yL'])*1000:.3f} mm\n"
            f"QuasiStatic={'PASS' if st['qs'] else 'FAIL'} Vy={st['vy']:.3e} drift={st['drift']:.3e} step={st['step']}\n"
            f"Tip_Error={'PASS' if abs(rel)<=10 else 'FAIL'}\n"
            f"Reaction = UNVERIFIED\nKE/IE = UNAVAILABLE\n"
            f"{extra}\n"
        )

    overall = "PASS" if c2_ok and c3_ok else "FAIL"
    text = (
        "Frozen C1 kn/kt. No retuning.\n"
        "C1 calibration\n"
        "Elastica = 22.50 mm\n"
        "Partitioned = see computed value below\n"
        "Status = CALIBRATION\n\n"
        + block("C1")
        + block("C2")
        + block("C3")
        + "Validation conclusion:\n"
        "C1: calibration\nC2: validation\nC3: large-deformation validation\n"
        "C2/C3 use frozen C1 parameters.\nNo parameter retuning was performed.\n"
        f"Overall_PASS = {overall}\n"
        "Reaction = UNVERIFIED\nKE/IE = UNAVAILABLE\n"
    )
    (OUT / "summary_partitioned_C2C3.txt").write_text(text, encoding="utf-8")
    print(text)
    print("shape png", ok_s2, ok_s3)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
