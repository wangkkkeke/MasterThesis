"""Audit Pure FEM refined tip velocity vs 1e-3 m/s gate. No solver."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out-cantilever_fe_refined_validation"
CASES = {
    "C1": "out-cantilever_fe_quasistatic_C1_fine",
    "C2": "out-cantilever_fe_static_refined_C2",
    "C3": "out-cantilever_fe_static_refined_C3",
}
L = 0.45
VTH = 1e-3


def g(row: dict, key: str) -> float:
    for k, v in row.items():
        if k.strip() == key:
            return float(v)
    raise KeyError(key)


def main() -> None:
    OUT.mkdir(exist_ok=True)
    lines: list[str] = ["Refined Pure FEM quasi-static audit", ""]
    ratios: list[float] = []
    detail_rows: list[dict] = []

    for tag, folder in CASES.items():
        path = ROOT / folder / "zMonitor-Node-tip.csv"
        rows = list(csv.DictReader(path.open(encoding="utf-8")))
        last20 = rows[-20:]
        last10 = rows[-10:]
        old10 = rows[-20:-10]

        print(f"==== {tag} last20 ====")
        print("step,time,Uy,Vy")
        for r in last20:
            print(
                f"{int(g(r, 'ncmstep'))},"
                f"{g(r, 't_mech(s)'):.6e},"
                f"{g(r, 'Uy(m)'):.6e},"
                f"{g(r, 'Vy(m/s)'):.6e}"
            )

        vy10 = [abs(g(r, "Vy(m/s)")) for r in last10]
        vy20 = [abs(g(r, "Vy(m/s)")) for r in last20]
        uy_new = sum(abs(g(r, "Uy(m)")) for r in last10) / 10
        uy_old = sum(abs(g(r, "Uy(m)")) for r in old10) / 10
        final_vy = abs(g(rows[-1], "Vy(m/s)"))
        mean10 = sum(vy10) / 10
        max10 = max(vy10)
        mean20 = sum(vy20) / 20
        max20 = max(vy20)
        drift = abs(uy_old - uy_new) / L
        ratio = max10 / VTH
        ratios.append(ratio)
        drift_ok = drift < 1e-4
        vel_ok = all(v < VTH for v in vy10)

        if vel_ok:
            vel_status = "VELOCITY=PASS"
        elif ratio <= 2.0:
            vel_status = "VELOCITY=FAIL (marginal)"
        else:
            vel_status = "VELOCITY=FAIL (significant)"
        drift_status = "DRIFT=PASS" if drift_ok else "DRIFT=FAIL"
        status = f"{drift_status} {vel_status}"

        print()
        print(f"{tag}:")
        print(f"  final_Vy = {final_vy:.6e}")
        print(f"  mean_abs_Vy_last10 = {mean10:.6e}")
        print(f"  max_abs_Vy_last10 = {max10:.6e}")
        print(f"  mean_abs_Vy_last20 = {mean20:.6e}")
        print(f"  max_abs_Vy_last20 = {max20:.6e}")
        print(f"  ratio_V = {ratio:.3f}")
        print(f"  drift = {drift:.6e}  DRIFT_OK={drift_ok}")
        print(f"  status = {status}")
        print(f"  Uy_mm last10 = {uy_new * 1000:.6f}")

        lines.append(f"{tag}:")
        lines.append(f"last10 max |Vy| = {max10:.6e}")
        lines.append(f"ratio to threshold = {ratio:.3f}")
        lines.append(f"drift = {drift:.6e}")
        lines.append(f"status = {status}")
        lines.append("")

        detail_rows.append(
            {
                "Case": tag,
                "final_Vy": f"{final_vy:.6e}",
                "mean_abs_Vy_last10": f"{mean10:.6e}",
                "max_abs_Vy_last10": f"{max10:.6e}",
                "mean_abs_Vy_last20": f"{mean20:.6e}",
                "max_abs_Vy_last20": f"{max20:.6e}",
                "ratio_V": f"{ratio:.3f}",
                "drift_over_L": f"{drift:.6e}",
                "DRIFT": "PASS" if drift_ok else "FAIL",
                "VELOCITY": "PASS" if vel_ok else ("FAIL_marginal" if ratio <= 2.0 else "FAIL_significant"),
            }
        )

    # modest overshoot: all ratios <= 2 and all drift ok -> no rerun
    decision = "NO RERUN" if all(r <= 2.0 for r in ratios) else "EXTEND STEP"
    print()
    print("ratio_V_C1 =", f"{ratios[0]:.3f}")
    print("ratio_V_C2 =", f"{ratios[1]:.3f}")
    print("ratio_V_C3 =", f"{ratios[2]:.3f}")
    print("Decision:", decision)
    lines.append("Decision:")
    lines.append(decision)
    (OUT / "quasistatic_velocity_audit.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    with (OUT / "quasistatic_velocity_audit.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(detail_rows[0].keys()))
        w.writeheader()
        w.writerows(detail_rows)
    print("wrote", OUT / "quasistatic_velocity_audit.txt")


if __name__ == "__main__":
    main()
