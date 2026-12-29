# -*- coding: utf-8 -*-
"""Analyze Probe B Monitor baselines vs W_pad theory."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

TEAM = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
OUT = Path(__file__).resolve().parent / "results"
W_PAD = 0.528892416  # N, rho=7800, V=6.912e-6, g=9.81

CHANNELS = {
    "support_L": "zMonitor-Node-support_L.csv",
    "support_R": "zMonitor-Node-support_R.csv",
    "load_head": "zMonitor-Node-load_head.csv",
}


def load_fy(path: Path):
    with path.open(encoding="utf-8", errors="replace", newline="") as f:
        r = csv.DictReader(f)
        rows = list(r)
    # column names vary; find Fy
    keys = rows[0].keys() if rows else []
    fy_key = None
    for k in keys:
        kk = k.strip()
        if kk in ("Fy(N)", "Fy", "fy(N)", "Fy (N)"):
            fy_key = k
            break
    if fy_key is None:
        # fallback: often column index — print headers
        raise SystemExit(f"no Fy col in {path.name}: {list(keys)}")
    step_key = next((k for k in keys if "step" in k.lower() or k.strip() == "nhcstep"), None)
    fy = np.array([float(row[fy_key]) for row in rows], dtype=float)
    step = (
        np.array([int(float(row[step_key])) for row in rows], dtype=int)
        if step_key
        else np.arange(len(rows))
    )
    return step, fy, fy_key


def summarize(fy: np.ndarray, frac_tail=0.25):
    n = len(fy)
    i0 = max(0, int(n * (1.0 - frac_tail)))
    tail = fy[i0:]
    return {
        "n": n,
        "first": float(fy[0]),
        "last": float(fy[-1]),
        "mean_all": float(fy.mean()),
        "mean_tail": float(tail.mean()),
        "std_tail": float(tail.std()),
        "min_tail": float(tail.min()),
        "max_tail": float(tail.max()),
        "cv_tail": float(tail.std() / abs(tail.mean())) if abs(tail.mean()) > 1e-12 else float("nan"),
    }


def analyze_case(out_dir: Path, label: str):
    lines = [f"=== {label} ===", f"out: {out_dir}"]
    baselines = {}
    for name, fname in CHANNELS.items():
        p = out_dir / fname
        if not p.exists():
            lines.append(f"{name}: MISSING {fname}")
            continue
        step, fy, col = load_fy(p)
        s = summarize(fy)
        baselines[name] = s
        ratio = s["mean_tail"] / W_PAD if W_PAD else float("nan")
        lines.append(
            f"{name}: col={col} n={s['n']} first={s['first']:.6e} last={s['last']:.6e} "
            f"tail_mean={s['mean_tail']:.6e} std={s['std_tail']:.3e} "
            f"tail/W_pad={ratio:.4f} CV={s['cv_tail']:.4f}"
        )
    return "\n".join(lines), baselines


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cases = [
        (TEAM / "out-PROBE_B_pads_gravity", "B1 gravity g=-9.81"),
        (TEAM / "out-PROBE_B_pads_nogravity", "B2 no gravity"),
    ]
    chunks = [f"W_pad_theory = {W_PAD:.9f} N", ""]
    all_b = {}
    for d, lab in cases:
        txt, b = analyze_case(d, lab)
        chunks.append(txt)
        chunks.append("")
        all_b[lab] = b

    # branch hint for B1
    if "B1 gravity g=-9.81" in all_b and all_b["B1 gravity g=-9.81"]:
        chunks.append("=== branch hint (B1 tail_mean vs ±W_pad) ===")
        for name, s in all_b["B1 gravity g=-9.81"].items():
            m = s["mean_tail"]
            for sign, target in (("+W", W_PAD), ("-W", -W_PAD), ("0", 0.0)):
                err = abs(m - target)
                chunks.append(f"  {name}: vs {sign} abs_err={err:.4e} rel={err/W_PAD:.4f}")

    out = OUT / "PROBE_B_baseline.txt"
    out.write_text("\n".join(chunks) + "\n", encoding="utf-8")
    print(out.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
