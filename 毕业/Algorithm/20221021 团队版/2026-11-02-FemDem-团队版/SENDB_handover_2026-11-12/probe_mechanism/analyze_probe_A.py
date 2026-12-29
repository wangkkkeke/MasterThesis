# -*- coding: utf-8 -*-
"""Compare Probe A seat/reload_same/continuous/reload_newbc."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

TEAM = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
OUT = Path(__file__).resolve().parent / "results"
N1 = 30000


def load_mon(path: Path):
    with path.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))

    def g(row, name):
        for k, v in row.items():
            if k.strip() == name:
                return float(v)
        raise KeyError(name)

    step = np.array([int(g(r, "nhcstep")) for r in rows])
    data = {
        "step": step,
        "t": np.array([g(r, "t_mech(s)") for r in rows]),
        "Uy": np.array([g(r, "Uy(m)") for r in rows]),
        "Vy": np.array([g(r, "Vy(m/s)") for r in rows]),
        "Fy": np.array([g(r, "Fy(N)") for r in rows]),
    }
    return data


def at_step(data, step):
    i = int(np.argmin(np.abs(data["step"] - step)))
    return {k: (float(v[i]) if k != "step" else int(v[i])) for k, v in data.items()}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = {
        "seat": TEAM / "out-PROBE_A_seat",
        "reload_same": TEAM / "out-PROBE_A_reload_same",
        "continuous": TEAM / "out-PROBE_A_continuous",
        "reload_newbc": TEAM / "out-PROBE_A_reload_newbc",
    }
    lines = []
    mons = {}
    for lab, d in cases.items():
        if not d.exists():
            lines.append(f"{lab}: MISSING {d}")
            continue
        for ch in ("support_L", "load_head"):
            p = d / f"zMonitor-Node-{ch}.csv"
            mons[f"{lab}:{ch}"] = load_mon(p)
            last = at_step(mons[f"{lab}:{ch}"], mons[f"{lab}:{ch}"]["step"][-1])
            lines.append(
                f"{lab}/{ch}: n={len(mons[f'{lab}:{ch}']['step'])} "
                f"step_last={last['step']} Fy={last['Fy']:.6e} "
                f"Uy={last['Uy']:.6e} Vy={last['Vy']:.6e}"
            )

    lines.append("")
    lines.append("=== A-8: segmented(reload_same @ N1+N2) vs continuous @ same step ===")
    if "reload_same:support_L" in mons and "continuous:support_L" in mons:
        rs = mons["reload_same:support_L"]
        ct = mons["continuous:support_L"]
        # compare at final step of reload_same
        s_end = int(rs["step"][-1])
        a = at_step(rs, s_end)
        b = at_step(ct, s_end)
        for key in ("Fy", "Uy"):
            da = a[key] - b[key]
            ref = max(abs(a[key]), abs(b[key]), 1e-12)
            lines.append(
                f"support_L {key} @ step {s_end}: reload={a[key]:.6e} cont={b[key]:.6e} "
                f"diff={da:.6e} rel={da/ref:.4e}"
            )
        # also compare seat end vs continuous at N1
        if "seat:support_L" in mons:
            se = at_step(mons["seat:support_L"], N1)
            ce = at_step(ct, N1)
            for key in ("Fy", "Uy"):
                da = se[key] - ce[key]
                ref = max(abs(se[key]), abs(ce[key]), 1e-12)
                lines.append(
                    f"support_L {key} @ N1={N1}: seat={se[key]:.6e} cont={ce[key]:.6e} "
                    f"diff={da:.6e} rel={da/ref:.4e}"
                )

    lines.append("")
    lines.append("=== A-7: reload_newbc load_head velocity / force ===")
    if "reload_newbc:load_head" in mons:
        lh = mons["reload_newbc:load_head"]
        # first samples after restore and last
        for idx in (0, 1, 2, -3, -2, -1):
            i = idx if idx >= 0 else len(lh["step"]) + idx
            lines.append(
                f"  i={i} step={int(lh['step'][i])} Vy={lh['Vy'][i]:.6e} "
                f"Uy={lh['Uy'][i]:.6e} Fy={lh['Fy'][i]:.6e}"
            )
        # seat load_head should have Vy=0
        if "seat:load_head" in mons:
            s = mons["seat:load_head"]
            lines.append(
                f"  seat end: step={int(s['step'][-1])} Vy={s['Vy'][-1]:.6e} Fy={s['Fy'][-1]:.6e}"
            )

    # restore-instant continuity: first row of reload_same vs last of seat
    lines.append("")
    lines.append("=== restore-instant vs seat-end (support_L Fy/Uy) ===")
    if "seat:support_L" in mons and "reload_same:support_L" in mons:
        se = at_step(mons["seat:support_L"], mons["seat:support_L"]["step"][-1])
        rs0 = at_step(mons["reload_same:support_L"], mons["reload_same:support_L"]["step"][0])
        lines.append(f"seat_end: step={se['step']} Fy={se['Fy']:.6e} Uy={se['Uy']:.6e}")
        lines.append(f"reload_first: step={rs0['step']} Fy={rs0['Fy']:.6e} Uy={rs0['Uy']:.6e}")
        lines.append(
            f"dFy={rs0['Fy']-se['Fy']:.6e} dUy={rs0['Uy']-se['Uy']:.6e}"
        )

    text = "\n".join(lines) + "\n"
    outp = OUT / "PROBE_A_compare.txt"
    outp.write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
