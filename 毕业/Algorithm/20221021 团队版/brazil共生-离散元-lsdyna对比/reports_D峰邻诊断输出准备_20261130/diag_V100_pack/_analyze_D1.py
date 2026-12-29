# -*- coding: utf-8 -*-
from pathlib import Path
import csv, re, json
import numpy as np

OUT = Path(__file__).resolve().parent / "out-D_diag_D1_peak_orf20k_ctype11"
FORMAL = Path(
    r"D:\WK\毕业\Algorithm\20221021 团队版\brazil共生-离散元-lsdyna对比\共生\out-D_d50pack_symbiotic_v2p2_ctype11"
)
REP = Path(__file__).resolve().parent


def parse_bond(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while not text[i].startswith("POINTS"):
        i += 1
    npts = int(text[i].split()[1])
    i += 1
    coords = []
    while len(coords) < npts * 3:
        coords.extend(float(x) for x in text[i].split())
        i += 1
    pts = np.asarray(coords).reshape(npts, 3)
    while not text[i].startswith("LINES"):
        i += 1
    nlines = int(text[i].split()[1])
    i += 1
    lines = []
    while len(lines) < nlines:
        p = [int(x) for x in text[i].split()]
        assert p[0] == 2
        lines.append((p[1], p[2]))
        i += 1
    lines = np.asarray(lines)
    while not text[i].startswith("SCALARS broken"):
        i += 1
    i += 2
    broken = []
    while len(broken) < nlines:
        broken.extend(int(float(x)) for x in text[i].split())
        i += 1
    broken = np.asarray(broken[:nlines])
    mid = 0.5 * (pts[lines[:, 0]] + pts[lines[:, 1]])
    m = mid[broken == 1]
    if len(m):
        absx = np.abs(m[:, 0])
        sp = dict(
            n=int(len(m)),
            central_frac=float((absx < 0.005).mean()),
            left_frac=float((m[:, 0] < 0).mean()),
            right_frac=float((m[:, 0] > 0).mean()),
            platen_frac=float((np.abs(m[:, 1]) > 0.020).mean()),
        )
    else:
        sp = dict(n=0)
    return {
        "n_bonds": int(nlines),
        "n_broken": int((broken == 1).sum()),
        "frac": float((broken == 1).mean()),
        "spatial": sp,
        "broken": broken,
        "mid": mid,
    }


def load_bd(path: Path):
    rows = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            d = {k.strip(): v.strip() for k, v in row.items()}
            d["step"] = int(float(d["step"]))
            d["Uy"] = abs(float(d["Uy(m)"])) * 1000
            d["Fy"] = abs(float(d["Fy(N)"]))
            d["sig"] = float(d["sigma(Pa)"]) / 1e6
            rows.append(d)
    return rows


def main():
    bd = load_bd(OUT / "z-BD-D_diag_D1_peak_orf20k_ctype11.csv")
    peak = max(bd, key=lambda r: r["Fy"])
    bdF = load_bd(FORMAL / "z-BD-D_d50pack_symbiotic_v2p2_ctype11.csv")
    peakF = max(bdF, key=lambda r: r["Fy"])
    print("D1 peak", {k: peak[k] for k in ["step", "Uy", "Fy", "sig"]})
    print("formal peak", {k: peakF[k] for k in ["step", "Uy", "Fy", "sig"]})

    steps = []
    for p in OUT.glob("*-dem-bonds-*.vtk"):
        m = re.search(r"dem-bonds-(\d+)\.vtk", p.name)
        if m:
            steps.append(int(m.group(1)))
    steps = sorted(steps)
    print("bond steps", steps)

    series = []
    prev = None
    for s in steps:
        dat = parse_bond(OUT / f"D_diag_D1_peak_orf20k_ctype11-dem-bonds-{s}.vtk")
        nb = min(bd, key=lambda r: abs(r["step"] - s))
        item = {
            "vtk_step": s,
            "n_broken": dat["n_broken"],
            "frac": dat["frac"],
            "bd_Fy": nb["Fy"],
            "bd_sig": nb["sig"],
            "bd_Uy": nb["Uy"],
            "spatial": dat["spatial"],
        }
        if prev is not None:
            mask = (prev["broken"] == 0) & (dat["broken"] == 1)
            m = dat["mid"][mask]
            item["new_broken"] = int(mask.sum())
            if len(m):
                absx = np.abs(m[:, 0])
                item["new_spatial"] = dict(
                    central_frac=float((absx < 0.005).mean()),
                    left_frac=float((m[:, 0] < 0).mean()),
                    right_frac=float((m[:, 0] > 0).mean()),
                    platen_frac=float((np.abs(m[:, 1]) > 0.020).mean()),
                )
            else:
                item["new_spatial"] = {}
        series.append(item)
        prev = dat

    print("BD 118k-150k:")
    for r in bd:
        if 118000 <= r["step"] <= 150000:
            print(r["step"], round(r["Uy"], 4), round(r["Fy"], 2), round(r["sig"], 4))

    out = {
        "peak_D1": {k: peak[k] for k in ["step", "Uy", "Fy", "sig"]},
        "peak_formal": {k: peakF[k] for k in ["step", "Uy", "Fy", "sig"]},
        "Fy_match": abs(peak["Fy"] - peakF["Fy"]) < 1e-6,
        "bond_series": series,
    }
    (REP / "D1_peak_diag_summary.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("--- series ---")
    for s in series:
        pct = s["frac"] * 100
        print(
            s["vtk_step"],
            "broken",
            s["n_broken"],
            f"{pct:.2f}%",
            "Fy",
            round(s["bd_Fy"], 1),
            "new",
            s.get("new_broken"),
            s.get("new_spatial"),
        )


if __name__ == "__main__":
    main()
