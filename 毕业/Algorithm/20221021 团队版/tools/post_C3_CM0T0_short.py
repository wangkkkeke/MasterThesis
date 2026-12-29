"""Compare C3 Pure FE refined CM0+Total0 short run with CM1+Total1 baseline at matched steps."""
from __future__ import annotations

import csv
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "out-cantilever_fe_static_refined_C3"
NEW = ROOT / "out-cantilever_fe_static_refined_C3_CM0T0"
LOG_BASE = ROOT / "run_cantilever_fe_static_refined_C3.log"
LOG_NEW = ROOT / "run_cantilever_fe_static_refined_C3_CM0T0.log"
L = 0.45
Y_ELA_MM = 112.503
CHECK_STEPS = [50001, 100001, 200001, 300001]


def g(row: dict, key: str) -> float:
    for k, v in row.items():
        if k.strip() == key:
            return float(v)
    raise KeyError(key)


def load_tip(out_dir: Path) -> dict[int, dict]:
    rows = csv.DictReader((out_dir / "zMonitor-Node-tip.csv").open(encoding="utf-8"))
    return {
        int(g(r, "ncmstep")): {
            "t": g(r, "t_mech(s)"),
            "Uy": g(r, "Uy(m)"),
            "Vy": g(r, "Vy(m/s)"),
            "Ux": g(r, "Ux(m)"),
        }
        for r in rows
    }


def load_sigma(log: Path) -> dict[int, float]:
    text = log.read_text(encoding="utf-8", errors="replace")
    out: dict[int, float] = {}
    for m in re.finditer(r"step:\s+(\d+).*?avSigma:\s+(\S+)", text, re.S):
        try:
            out[int(m.group(1))] = float(m.group(2))
        except ValueError:
            out[int(m.group(1))] = float("nan")
    return out


def main() -> None:
    base = load_tip(BASE)
    new = load_tip(NEW)
    sb = load_sigma(LOG_BASE)
    sn = load_sigma(LOG_NEW)

    steps = sorted(s for s in new if s in base)
    rows = []
    for s in steps:
        rows.append(
            {
                "ncmstep": s,
                "t_mech_s": new[s]["t"],
                "Uy_CM1T1_mm": abs(base[s]["Uy"]) * 1000,
                "Uy_CM0T0_mm": abs(new[s]["Uy"]) * 1000,
                "dUy_mm": (abs(new[s]["Uy"]) - abs(base[s]["Uy"])) * 1000,
                "Vy_CM1T1": base[s]["Vy"],
                "Vy_CM0T0": new[s]["Vy"],
            }
        )
    with (NEW / "C3_CM0T0_vs_CM1T1_tip.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    sig_steps = sorted(s for s in sn if s in sb)
    with (NEW / "C3_CM0T0_vs_CM1T1_avSigma.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["step", "avSigma_CM1T1", "avSigma_CM0T0", "ratio"])
        for s in sig_steps:
            r = sn[s] / sb[s] if sb[s] else float("nan")
            w.writerow([s, sb[s], sn[s], r])

    nan_step = next((s for s in sorted(new) if math.isnan(new[s]["Uy"])), None)
    over_L = next((s for s in sorted(new) if abs(new[s]["Uy"]) > L), None)
    sig_zero = [s for s in sig_steps if s > 1000 and sn[s] == 0.0]
    sig_nan = [s for s in sig_steps if math.isnan(sn[s])]
    ratios = [sn[s] / sb[s] for s in sig_steps if s > 1000 and sb[s] > 0 and not math.isnan(sn[s])]

    win = [s for s in steps if 200001 <= s <= 300001]
    lines = [
        "C3 Pure FE refined: CM0+Total0 vs CM1+Total1 (short run, matched steps)",
        "inp: cantilever_fe_static_refined_C3_CM0T0.inp",
        "diff vs original: CModelType 1->0, TotalOrIncrementMethod 1->0, *step 1500000->300000",
        f"CM0T0 last step = {max(new)}  t = {new[max(new)]['t']:.6f} s",
        "",
        "Tip |Uy| at matched steps (mm):",
    ]
    for s in CHECK_STEPS:
        if s in new and s in base:
            ub = abs(base[s]["Uy"]) * 1000
            un = abs(new[s]["Uy"]) * 1000
            lines.append(
                f"  step {s:>7d}  t={new[s]['t']:.4f}s  CM1T1={ub:9.3f}  CM0T0={un:9.3f}  "
                f"dUy={un-ub:+9.3f}  Vy: {base[s]['Vy']:+.3e} / {new[s]['Vy']:+.3e}"
            )
    dmax = max(abs(r["dUy_mm"]) for r in rows)
    lines += [
        f"max|dUy| over run = {dmax:.4f} mm",
    ]
    if win:
        mb = sum(abs(base[s]["Uy"]) for s in win) / len(win) * 1000
        mn = sum(abs(new[s]["Uy"]) for s in win) / len(win) * 1000
        pb = (max(abs(base[s]["Uy"]) for s in win) - min(abs(base[s]["Uy"]) for s in win)) * 1000
        pn = (max(abs(new[s]["Uy"]) for s in win) - min(abs(new[s]["Uy"]) for s in win)) * 1000
        lines += [
            f"window 2e5-3e5: mean|Uy| CM1T1={mb:.3f} CM0T0={mn:.3f} (d={mn-mb:+.3f} mm); "
            f"ptp {pb:.2f} / {pn:.2f} mm",
            "(not converged; Elastica comparison not valid at 3e5 steps)",
        ]
    lines += [
        "",
        "avSigma:",
        f"  zero after step 1000: {len(sig_zero)} samples; NaN: {len(sig_nan)} samples",
        (
            f"  ratio CM0T0/CM1T1 min/median/max = {min(ratios):.4f} / "
            f"{sorted(ratios)[len(ratios)//2]:.4f} / {max(ratios):.4f}"
            if ratios
            else "  ratio unavailable"
        ),
        "",
        f"NaN in tip: {'step ' + str(nan_step) if nan_step else 'none'}",
        f"|Uy| > L: {'step ' + str(over_L) if over_L else 'none'}",
        f"STABLE = {nan_step is None and over_L is None and not sig_zero and not sig_nan}",
        f"Baseline CM1T1 final (1.5e6 steps): |Uy|={abs(base[max(base)]['Uy'])*1000:.3f} mm "
        f"(Elastica {Y_ELA_MM} mm)",
    ]
    text = "\n".join(lines) + "\n"
    (NEW / "CM0T0_short_summary.txt").write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
