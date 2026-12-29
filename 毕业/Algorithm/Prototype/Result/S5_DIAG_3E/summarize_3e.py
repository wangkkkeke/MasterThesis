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
            r = {k: float(v) if k != "step" else int(float(v)) for k, v in row.items()}
            rows.append(r)
    return rows


def nearest(rows, disp):
    return min(rows, key=lambda r: abs(r["disp"] - disp))


strip = load(base / "S5_DIAG_2B" / "strip_L_overlap_hist.csv")
pure0 = load(base / "S5_DIAG_2B" / "puredem_overlap_hist.csv")
pure_eq = load(base / "S5_DIAG_3E" / "puredem_equiv_hist.csv")

print(
    "stage,side,step,disp,N,P_dem,P_over_N,mean_overlap,sum_overlap,"
    "ratio_P_vs_Strip,ratio_PN_vs_Strip"
)
out = []
for name, dtarget in stages.items():
    rs = nearest(strip, dtarget)
    rp0 = nearest(pure0, dtarget)
    rpe = nearest(pure_eq, dtarget)
    for side, r in (("Strip", rs), ("Pure_base", rp0), ("Pure_equiv", rpe)):
        pn = r["P_dem"] / r["contact_count"] if r["contact_count"] else float("nan")
        mean_ov = r.get("mean_overlap", 0.0)
        ratio_p = r["P_dem"] / rs["P_dem"] if rs["P_dem"] else float("nan")
        ratio_pn = pn / (rs["P_dem"] / rs["contact_count"]) if rs["contact_count"] else float("nan")
        line = (
            f"{name},{side},{r['step']},{r['disp']:.6e},{int(r['contact_count'])},"
            f"{r['P_dem']:.6e},{pn:.6e},{mean_ov:.6e},{r['sum_overlap']:.6e},"
            f"{ratio_p:.4f},{ratio_pn:.4f}"
        )
        print(line)
        out.append(line)
    print()

out_path = base / "S5_DIAG_3E" / "compare_5_10_13.csv"
with open(out_path, "w", encoding="utf-8") as f:
    f.write(
        "stage,side,step,disp,N,P_dem,P_over_N,mean_overlap,sum_overlap,"
        "ratio_P_vs_Strip,ratio_PN_vs_Strip\n"
    )
    for line in out:
        f.write(line + "\n")

# pack state summary
print("=== pack state ===")
print("Strip: R_used=6.81867e-4 phi=0.2840 ov=0 min_gap=+3.13e-3")
print("Pure_base: R_used~7.40e-4 phi=0.5575 ov=41972 min_gap=-1.26e-2")
print("Pure_equiv: R_used=7.4625e-4 phi=0.5713 ov=0 min_gap~1e-9")
