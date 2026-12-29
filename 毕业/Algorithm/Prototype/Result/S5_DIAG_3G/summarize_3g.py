# -*- coding: utf-8 -*-
import csv
from pathlib import Path

U = 2.5e-4
stages = {"5%U": 0.05 * U, "10%U": 0.10 * U, "13%U": 0.13 * U}
base = Path(r"d:\WK\毕业\Algorithm\Prototype\Result")


def load(p):
    rows = []
    with open(p, newline="") as f:
        for row in csv.DictReader(f):
            r = {k: (int(float(v)) if k == "step" else float(v)) for k, v in row.items()}
            rows.append(r)
    return rows


def nearest(rows, disp):
    return min(rows, key=lambda r: abs(r["disp"] - disp))


strip = load(base / "S5_DIAG_2B" / "strip_L_overlap_hist.csv")
sides = {
    "Pure_base": load(base / "S5_DIAG_2B" / "puredem_overlap_hist.csv"),
    "Pure_3E": load(base / "S5_DIAG_3E" / "puredem_equiv_hist.csv"),
    "Pure_3F": load(base / "S5_DIAG_3F" / "puredem_3f_hist.csv"),
    "Pure_3G": load(base / "S5_DIAG_3G" / "puredem_3g_hist.csv"),
}

print((base / "S5_DIAG_3G" / "pack_state.csv").read_text(encoding="utf-8"))
hdr = "stage,side,N,P_dem,P_over_N,ratio_P,ratio_PN"
print(hdr)
out = [hdr]
for name, dtarget in stages.items():
    rs = nearest(strip, dtarget)
    ps = rs["P_dem"] / rs["contact_count"]
    for side, rows in [("Strip", None)] + list(sides.items()):
        r = rs if side == "Strip" else nearest(rows, dtarget)
        pn = r["P_dem"] / r["contact_count"] if r["contact_count"] else float("nan")
        line = (
            f"{name},{side},{int(r['contact_count'])},{r['P_dem']:.6e},{pn:.6e},"
            f"{r['P_dem']/rs['P_dem']:.4f},{pn/ps:.4f}"
        )
        print(line)
        out.append(line)
    print()

(base / "S5_DIAG_3G" / "compare_5_10_13.csv").write_text("\n".join(out) + "\n", encoding="utf-8")
