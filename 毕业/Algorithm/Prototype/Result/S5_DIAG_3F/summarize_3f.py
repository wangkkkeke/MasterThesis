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
            r = {}
            for k, v in row.items():
                r[k] = int(float(v)) if k == "step" else float(v)
            rows.append(r)
    return rows


def nearest(rows, disp):
    return min(rows, key=lambda r: abs(r["disp"] - disp))


strip = load(base / "S5_DIAG_2B" / "strip_L_overlap_hist.csv")
pure0 = load(base / "S5_DIAG_2B" / "puredem_overlap_hist.csv")
pure_e = load(base / "S5_DIAG_3E" / "puredem_equiv_hist.csv")
pure_f = load(base / "S5_DIAG_3F" / "puredem_3f_hist.csv")

print("pack_state 3F:")
print((base / "S5_DIAG_3F" / "pack_state.csv").read_text(encoding="utf-8"))

hdr = (
    "stage,side,N,P_dem,P_over_N,mean_ov,ratio_P_vs_Strip,ratio_PN_vs_Strip"
)
print(hdr)
out = [hdr]
for name, dtarget in stages.items():
    rs = nearest(strip, dtarget)
    for side, r in (
        ("Strip", rs),
        ("Pure_base", nearest(pure0, dtarget)),
        ("Pure_3E", nearest(pure_e, dtarget)),
        ("Pure_3F", nearest(pure_f, dtarget)),
    ):
        pn = r["P_dem"] / r["contact_count"] if r["contact_count"] else float("nan")
        ps = rs["P_dem"] / rs["contact_count"] if rs["contact_count"] else float("nan")
        line = (
            f"{name},{side},{int(r['contact_count'])},{r['P_dem']:.6e},{pn:.6e},"
            f"{r['mean_overlap']:.6e},{r['P_dem']/rs['P_dem']:.4f},{pn/ps:.4f}"
        )
        print(line)
        out.append(line)
    print()

(base / "S5_DIAG_3F" / "compare_5_10_13.csv").write_text(
    "\n".join(out) + "\n", encoding="utf-8"
)
