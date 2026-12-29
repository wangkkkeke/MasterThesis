# -*- coding: utf-8 -*-
"""Plan A seating acceptance vs R1–R7 (05 freeze + 06 S3/S5)."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

TEAM = Path(r"D:\WK\毕业\Algorithm\20221021 团队版\2026-11-02-FemDem-团队版")
ROOT = Path(__file__).resolve().parent
OUT = TEAM / "out-SENDB_beta0_planA_seat"

R = 13.1353482816
W_SPEC = 26.2706965632
T1 = 1.524e-4
DT = 5.573638e-09
WIN_STEPS = max(int(np.ceil(2 * T1 / DT)), 50 * 100)  # 2*T1 or 50 monitor samples


def g(row, name):
    for k, v in row.items():
        if k.strip() == name:
            return float(v)
    raise KeyError(name)


def load_mon(name):
    p = OUT / f"zMonitor-Node-{name}.csv"
    with p.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    return {
        "step": np.array([int(g(r, "nhcstep")) for r in rows]),
        "t": np.array([g(r, "t_mech(s)") for r in rows]),
        "Uy": np.array([g(r, "Uy(m)") for r in rows]),
        "Vy": np.array([g(r, "Vy(m/s)") for r in rows]),
        "Fy": np.array([g(r, "Fy(N)") for r in rows]),
    }


def load_zmhis():
    p = OUT / "zmhis.csv"
    with p.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    keys = {k.strip(): k for k in rows[0].keys()}

    def col(name):
        return np.array([float(r[keys[name]]) for r in rows])

    return {
        "step": np.array([int(float(r[keys["nhcstep"]])) for r in rows]),
        "damage_volume": col("damage_volume(m3)"),
        "Ek": col("Ek(J)"),
        "Es": col("Es(J)"),
        "Eg": col("Eg(J)"),
    }


def window_mask(step, n_end_steps):
    s_max = step[-1]
    return step >= (s_max - n_end_steps)


def main():
    lines = []
    if not OUT.exists():
        raise SystemExit(f"missing {OUT}")

    L = load_mon("support_L")
    Rch = load_mon("support_R")
    H = load_mon("load_head")
    Z = load_zmhis()

    # align by step
    steps = L["step"]
    assert np.array_equal(steps, Rch["step"]) and np.array_equal(steps, H["step"])

    # window: last WIN_STEPS of mechanical steps → monitor samples with step spacing 100
    mask = window_mask(steps, WIN_STEPS)
    # ensure >=50 points
    if mask.sum() < 50:
        mask = np.zeros_like(steps, dtype=bool)
        mask[-50:] = True

    FL = L["Fy"][mask]
    FR = Rch["Fy"][mask]
    Fl = H["Fy"][mask]
    # B=0 → raw F; R1 uses |ΔF|=|F|
    medL, medR = np.median(np.abs(FL)), np.median(np.abs(FR))
    cvL = np.std(FL) / abs(np.mean(FL)) if abs(np.mean(FL)) > 1e-12 else np.nan
    cvR = np.std(FR) / abs(np.mean(FR)) if abs(np.mean(FR)) > 1e-12 else np.nan

    lines.append("=== Plan A seating acceptance ===")
    lines.append(f"out={OUT}")
    lines.append(f"n_samples={len(steps)} step_end={int(steps[-1])} t_end={L['t'][-1]:.6e}")
    lines.append(f"window: last {WIN_STEPS} steps → {mask.sum()} monitor points")
    lines.append("")

    # R1
    r1_band = (7.88 <= medL <= 18.39) and (7.88 <= medR <= 18.39)
    r1_cv = (cvL <= 0.15) and (cvR <= 0.15)
    lines.append("--- R1 dual support platform ---")
    lines.append(f"|FL| median={medL:.4f} N  CV={cvL:.4f}  (band 7.88–18.39, CV<=0.15)")
    lines.append(f"|FR| median={medR:.4f} N  CV={cvR:.4f}")
    lines.append(f"R1: {'PASS' if (r1_band and r1_cv) else 'FAIL'}")

    # R2
    eps = 0.1
    asym = np.abs(FL - FR) / np.maximum(np.maximum(np.abs(FL), np.abs(FR)), eps)
    n = len(asym)
    half = n // 2
    a_mean, a_max = float(asym.mean()), float(asym.max())
    drift = abs(float(asym[half:].mean()) - float(asym[:half].mean()))
    r2 = (a_mean <= 0.15) and (a_max <= 0.30) and (drift <= 0.05)
    lines.append("")
    lines.append("--- R2 symmetry ---")
    lines.append(f"asym mean={a_mean:.4f} max={a_max:.4f} half_drift={drift:.4f}")
    lines.append(f"R2: {'PASS' if r2 else 'FAIL'}")

    # R3
    eta = np.abs(FL + FR + W_SPEC) / W_SPEC
    eta_mean, eta_max = float(eta.mean()), float(eta.max())
    eta_drift = abs(float(eta[half:].mean()) - float(eta[:half].mean()))
    r3 = eta_mean <= 0.25
    lines.append("")
    lines.append("--- R3 self-weight reconcile (B=0, raw F) ---")
    lines.append(f"eta_seat mean={eta_mean:.4f} max={eta_max:.4f} drift={eta_drift:.4f}")
    lines.append(f"FL+FR mean={float((FL+FR).mean()):.4f}  -W_spec={-W_SPEC:.4f}")
    lines.append(f"R3: {'PASS' if r3 else 'FAIL'} (compat only, not true dynamic balance)")

    # R4
    med_head = float(np.median(np.abs(Fl)))
    uy_span = float(H["Uy"][mask].max() - H["Uy"][mask].min())
    vy_abs = float(np.max(np.abs(H["Vy"][mask])))
    r4_mon = med_head <= 0.2
    r4_kin = (vy_abs < 1e-12) and (uy_span < 1e-12)
    lines.append("")
    lines.append("--- R4 head isolation ---")
    lines.append(f"|Fl| median={med_head:.6e} N (<=0.2); Uy_span={uy_span:.3e}; |Vy|_max={vy_abs:.3e}")
    lines.append(f"R4 monitor+kinematics: {'PASS' if (r4_mon and r4_kin) else 'FAIL'}")
    lines.append("R4 geometry: see S4_geometry_verify.txt (mesh gap); runtime min gap not in CSV")

    # R5
    dv = Z["damage_volume"]
    r5 = bool(np.all(dv == 0.0))
    lines.append("")
    lines.append("--- R5 material ---")
    lines.append(f"damage_volume max={dv.max():.3e} over {len(dv)} zmhis samples")
    lines.append(
        f"R5 damage_volume series: {'PASS' if r5 else 'FAIL'}; "
        "Damage/plastic: only claim checked output frames (see report)"
    )

    # R7 record
    lines.append("")
    lines.append("--- R7 energy (record) ---")
    lines.append(
        f"Ek last={Z['Ek'][-1]:.6e} Es={Z['Es'][-1]:.6e} Eg={Z['Eg'][-1]:.6e} "
        f"Ek/Es={(Z['Ek'][-1]/Z['Es'][-1]) if abs(Z['Es'][-1])>0 else float('nan'):.4e}"
    )

    # R6 structural
    sav = TEAM / "SENDB_beta0_planA_seat.sav"
    lines.append("")
    lines.append("--- R6 stage separation ---")
    lines.append(f"sav exists: {sav.exists()} path={sav if sav.exists() else 'N/A'}")
    if sav.exists():
        lines.append(f"sav size={sav.stat().st_size} B")

    lines.append("")
    overall = r1_band and r1_cv and r2 and r3 and r4_mon and r4_kin and r5
    lines.append(f"OVERALL numeric (R1∧R2∧R3∧R4mon∧R5): {'PASS' if overall else 'FAIL'}")
    lines.append("Note: R6 mechanism already probed; R4 geometry S4 pre-checked; VTK plastic wording constrained.")

    text = "\n".join(lines) + "\n"
    outp = ROOT / "results_PLAN_A_seat_accept.txt"
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
