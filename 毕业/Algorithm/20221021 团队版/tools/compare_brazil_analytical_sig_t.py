import math
import csv
from pathlib import Path

D = 0.051
t = 0.026
sig_t_ref = 5.0e6  # MaterialSph sig_t [Pa]


def peak_fy(path: Path):
    rows = list(csv.reader(path.open(encoding="utf-8")))
    h = [c.strip() for c in rows[0]]
    ify = h.index("Fy(N)")
    fy = [(float(r[0]), float(r[ify])) for r in rows[1:]]
    return max(fy, key=lambda x: abs(x[1]))


def sigma_bts(P: float) -> float:
    return 2.0 * abs(P) / (math.pi * D * t)


cases = []
for name, rel in [
    ("symbiotic_v10", "out-brazil_symbiotic/zMonitor-Node-plate_top.csv"),
    ("pure_FE_v10", "out-brazil_fe/zMonitor-Node-plate_top.csv"),
]:
    path = Path(rel)
    if not path.exists():
        print("missing", path)
        continue
    step, P = peak_fy(path)
    s = sigma_bts(P)
    err = abs(s - sig_t_ref) / sig_t_ref
    cases.append((name, step, P, s, err))
    print(name, "P", P, "sigma", s, "rel_err", err, "PASS10", err <= 0.1)

P_need = sig_t_ref * math.pi * D * t / 2.0

lines = [
    "巴西解析自洽（材料卡抗拉强度）",
    "------------------------------------------------",
    "解析式: sigma_t = 2*P_peak / (pi * D * t)",
    f"D = {D} m, t = {t} m",
    "sigma_t_ref = MaterialSph.sig_t = 5.0e6 Pa",
    "  来源: brazil_symbiotic_skeleton *MaterialSph=dem_strip",
    "  字段: ... -9, zeta=0.3, sig_t=5e6, cfl=0.2 ...",
    "  说明: 共生主破在 DEM 条带，以粘结抗拉强度 sig_t 为解析目标。",
    f"精确匹配所需 P_peak = {P_need:.6e} N",
    "",
    f"{'case':16} {'P_peak':>12} {'sigma_sim':>12} {'rel_err':>10} {'<=10%':>6}",
]
for name, step, P, s, err in cases:
    flag = "PASS" if err <= 0.1 else "FAIL"
    lines.append(
        f"{name:16} {P:12.4e} {s:12.4e} {err*100:9.1f}% {flag:>6}  @step {step:.0f}"
    )
lines += [
    "",
    "建议门: |sigma_sim - sigma_t_ref| / sigma_t_ref <= 10%",
    "结论: 当前两跑换算强度均远离 5 MPa，解析自洽未过。",
    "下一步: 调 DEM 粘结/加载使 P_peak 靠近约 {:.3e} N，或确认是否改用其它强度字段。".format(
        P_need
    ),
]
text = "\n".join(lines) + "\n"
Path("out-brazil_symbiotic/COMPARE_analytical_sig_t.txt").write_text(text, encoding="utf-8")
Path("out-brazil_fe/COMPARE_analytical_sig_t.txt").write_text(text, encoding="utf-8")
print(text)
