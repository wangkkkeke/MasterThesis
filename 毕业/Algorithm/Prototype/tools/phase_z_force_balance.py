# -*- coding: utf-8 -*-
"""Phase Z: Z0 vs Z1 bond force-balance + Z2 ranking."""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
Z0 = ROOT / "Result" / "BR2_Projection_PhaseZ_Z0" / "report"
Z1 = ROOT / "Result" / "BR2_Projection_PhaseZ_Z1" / "report"
OUT = ROOT / "Result" / "BR2_Projection_PhaseZ_Z2"
OUT.mkdir(parents=True, exist_ok=True)


def read_kv(path: Path) -> dict:
    d = {}
    if not path.exists():
        return d
    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "metric":
                d[row[0]] = row[1]
    return d


def read_mech(path: Path) -> list[dict]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def fnum(x, default=0.0):
    try:
        return float(x)
    except Exception:
        return default


def summarize(tag: str, rows: list[dict], sum_kv: dict) -> dict:
    n = len(rows)
    by_cls = defaultdict(int)
    by_mode = defaultdict(int)
    by_cls_mode = defaultdict(int)
    sum_fout = 0.0
    sum_fout_comp = 0.0
    sum_fout_ten = 0.0
    sum_frad = 0.0
    sum_ftan = 0.0
    for r in rows:
        cls = r.get("class", "?")
        mode = r.get("mode", "?")
        fout = fnum(r.get("fout_h1"))
        fr = fnum(r.get("frad_h1"))
        ft = fnum(r.get("ftan_h1"))
        by_cls[cls] += 1
        by_mode[mode] += 1
        by_cls_mode[f"{cls}|{mode}"] += 1
        sum_fout += fout
        sum_frad += fr
        sum_ftan += ft
        if mode == "compression":
            sum_fout_comp += fout
        elif mode == "tension":
            sum_fout_ten += fout
    ranked = sorted(rows, key=lambda r: fnum(r.get("fout_h1")))
    top_in = ranked[:10]
    top_out = list(reversed(ranked[-10:]))
    return {
        "tag": tag,
        "n": n,
        "c01_fout_net_file": fnum(sum_kv.get("c01_fout_net")),
        "c01_fout_net_rows": sum_fout,
        "n_comp": by_mode.get("compression", 0),
        "n_ten": by_mode.get("tension", 0),
        "n_in": int(fnum(sum_kv.get("n_fout_inward"))),
        "n_out": int(fnum(sum_kv.get("n_fout_outward"))),
        "sum_fout_comp": sum_fout_comp,
        "sum_fout_ten": sum_fout_ten,
        "sum_frad": sum_frad,
        "sum_ftan": sum_ftan,
        "by_cls": dict(by_cls),
        "by_cls_mode": dict(by_cls_mode),
        "top_in": top_in,
        "top_out": top_out,
        "ranked": ranked,
    }


def write_rank_csv(path: Path, rows: list[dict], case: str):
    fields = [
        "rank", "case", "bond", "attach", "hop1", "class", "ang_x_deg",
        "mode", "fn", "eng", "L", "L0", "lambda0",
        "fout_h1", "frad_h1", "ftan_h1", "contrib_to_c01_net",
    ]
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for i, r in enumerate(rows, 1):
            w.writerow({
                "rank": i,
                "case": case,
                "bond": r.get("bond"),
                "attach": r.get("attach"),
                "hop1": r.get("hop1"),
                "class": r.get("class"),
                "ang_x_deg": r.get("ang_x_deg"),
                "mode": r.get("mode"),
                "fn": r.get("fn"),
                "eng": r.get("eng"),
                "L": r.get("L"),
                "L0": r.get("L0"),
                "lambda0": r.get("lambda0"),
                "fout_h1": r.get("fout_h1"),
                "frad_h1": r.get("frad_h1"),
                "ftan_h1": r.get("ftan_h1"),
                "contrib_to_c01_net": r.get("contrib_to_c01_net"),
            })


def main():
    z0_rows = read_mech(Z0 / "z_bond_mech.csv")
    z1_rows = read_mech(Z1 / "z_bond_mech.csv")
    z0_sum = read_kv(Z0 / "z_mech_summary.csv")
    z1_sum = read_kv(Z1 / "z_mech_summary.csv")
    z0_fm = read_kv(Z0 / "force_matrix_summary.csv")
    z1_fm = read_kv(Z1 / "force_matrix_summary.csv")

    s0 = summarize("Z0", z0_rows, z0_sum)
    s1 = summarize("Z1", z1_rows, z1_sum)

    write_rank_csv(OUT / "z2_rank_Z0_inward_first.csv", s0["ranked"], "Z0")
    write_rank_csv(OUT / "z2_rank_Z1_inward_first.csv", s1["ranked"], "Z1")

    # compare summary
    with (OUT / "z2_compare_summary.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["metric", "Z0", "Z1", "delta_Z1_minus_Z0"])
        pairs = [
            ("n_cross_0_1", s0["n"], s1["n"]),
            ("c01_fout_net", s0["c01_fout_net_rows"], s1["c01_fout_net_rows"]),
            ("force_matrix_c01_net", fnum(z0_fm.get("cross_0_1_Fx_out_net")),
             fnum(z1_fm.get("cross_0_1_Fx_out_net"))),
            ("n_compression", s0["n_comp"], s1["n_comp"]),
            ("n_tension", s0["n_ten"], s1["n_ten"]),
            ("n_fout_inward", s0["n_in"], s1["n_in"]),
            ("n_fout_outward", s0["n_out"], s1["n_out"]),
            ("sum_fout_from_compression", s0["sum_fout_comp"], s1["sum_fout_comp"]),
            ("sum_fout_from_tension", s0["sum_fout_ten"], s1["sum_fout_ten"]),
            ("sum_frad_h1", s0["sum_frad"], s1["sum_frad"]),
            ("sum_ftan_h1", s0["sum_ftan"], s1["sum_ftan"]),
        ]
        for name, a, b in pairs:
            w.writerow([name, a, b, b - a])

    # class x mode breakdown Z1
    with (OUT / "z2_Z1_class_mode.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["class_mode", "count", "sum_fout_h1", "sum_fn", "mean_eng"])
        buckets = defaultdict(lambda: {"n": 0, "fout": 0.0, "fn": 0.0, "eng": 0.0})
        for r in z1_rows:
            k = f"{r.get('class')}|{r.get('mode')}"
            buckets[k]["n"] += 1
            buckets[k]["fout"] += fnum(r.get("fout_h1"))
            buckets[k]["fn"] += fnum(r.get("fn"))
            buckets[k]["eng"] += fnum(r.get("eng"))
        for k, v in sorted(buckets.items()):
            mean_eng = v["eng"] / v["n"] if v["n"] else 0.0
            w.writerow([k, v["n"], v["fout"], v["fn"], mean_eng])

    # verdict text
    lines = []
    lines.append(f"Z0 n={s0['n']} c01_net={s0['c01_fout_net_rows']:.4e} "
                 f"comp/ten={s0['n_comp']}/{s0['n_ten']} in/out={s0['n_in']}/{s0['n_out']}")
    lines.append(f"Z1 n={s1['n']} c01_net={s1['c01_fout_net_rows']:.4e} "
                 f"comp/ten={s1['n_comp']}/{s1['n_ten']} in/out={s1['n_in']}/{s1['n_out']}")
    dnet = s1["c01_fout_net_rows"] - s0["c01_fout_net_rows"]
    lines.append(f"delta_net(Z1-Z0)={dnet:.4e}")
    lines.append(f"Z1 sum_fout_comp={s1['sum_fout_comp']:.4e} "
                 f"sum_fout_ten={s1['sum_fout_ten']:.4e}")
    lines.append(f"Z1 by_cls={s1['by_cls']} by_cls_mode={s1['by_cls_mode']}")
    lines.append("Z1 top-5 inward contributors:")
    for r in s1["top_in"][:5]:
        lines.append(
            f"  bond={r.get('bond')} {r.get('class')}/{r.get('mode')} "
            f"fout={fnum(r.get('fout_h1')):.4e} frad={fnum(r.get('frad_h1')):.4e} "
            f"ftan={fnum(r.get('ftan_h1')):.4e} eng={fnum(r.get('eng')):.4e} "
            f"ang={fnum(r.get('ang_x_deg')):.1f}"
        )
    # mechanism hint
    if s1["sum_fout_comp"] < s1["sum_fout_ten"] and s1["sum_fout_comp"] < 0:
        lines.append(
            "MECH: compression bonds dominate inward fout on hop1 "
            "(oblique geometry maps compressive axial force to inward)."
        )
    elif s1["sum_fout_ten"] < 0 and abs(s1["sum_fout_ten"]) > abs(s1["sum_fout_comp"]):
        lines.append(
            "MECH: tension bonds dominate inward fout "
            "(pulling hop1 toward center via bond orientation)."
        )
    else:
        lines.append("MECH: mixed; see z2_Z1_class_mode.csv and rank files.")

    text = "\n".join(lines) + "\n"
    (OUT / "z2_verdict.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
