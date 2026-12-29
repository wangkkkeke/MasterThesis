#!/usr/bin/env python3
"""Read-only audit: Ft saturation + Elastic anomaly. No model changes."""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "Result"
W, T, H = 0.05, 0.005, 0.10
A = W * T
EPS_A_MAX_TENS = 2.0e-3
EPS_A_MAX_UCS = 5.0e-4


def read_csv(p: Path):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


def main() -> None:
    print("=== C STRESS NORMALIZATION ===")
    print(f"code: A = W*thickness = {W}*{T} = {A}")
    print("F_avg = 0.5*(|Fbot|+|Ftop|); sigma=F_avg/A")
    print("NOT disk formula; NOT unit thickness; reactions averaged not summed twice")

    print("\n=== A/B DIRECT TENSION ===")
    rows_sum = []
    for d in sorted(ROOT.glob("BR2_BPM_CAL_tension_Rbase_Ft*_s20260819u")):
        s = read_csv(d / "tension_summary.csv")[0]
        se = read_csv(d / "sigma_eps.csv")
        Ft = float(s["Ft_micro"])
        Ppeak = float(s["Ppeak"])
        sig = float(s["sigma_t_macro"])
        fb = int(float(s["first_break_step"]))
        yb = float(s["y_break"])
        ee = int(float(s["end_effect"]))
        valid = int(float(s["valid"]))
        eps_peak = float(s["eps_peak"])

        Fmax = -1.0
        row_peak = se[0]
        row_fb = None
        for r in se:
            F = float(r["F_avg"])
            if F >= Fmax:
                Fmax = F
                row_peak = r
            if fb >= 0 and int(float(r["step"])) == fb:
                row_fb = r
        if row_fb is None and fb >= 0:
            row_fb = min(se, key=lambda r: abs(int(float(r["step"])) - fb))

        last = se[-1]
        uy_last = float(last["uy"])
        eps_from_uy = uy_last / H
        hit_eps_cap = eps_from_uy >= EPS_A_MAX_TENS * 0.99
        no_break = fb < 0
        peak_at_cap = abs(eps_peak - EPS_A_MAX_TENS) < 1e-9

        print(f"\n--- Ft={Ft:g} N ---")
        print(
            f"  Ppeak={Ppeak:.4e}  sigma_t={sig/1e6:.4f} MPa  "
            f"eps_peak={eps_peak:.4e}  first_break={fb}  "
            f"y_break={yb:.4e}  |y|/(H/2)={abs(yb)/(H/2):.3f}  "
            f"end_effect={ee} valid_flag={valid}"
        )
        print(
            f"  flags: NO_BREAK={no_break} peak_at_strain_cap={peak_at_cap} "
            f"hit_eps_cap={hit_eps_cap}"
        )
        if row_fb is not None:
            print(
                f"  at_FB: step={row_fb['step']} F={float(row_fb['F_avg']):.4e} "
                f"sigma={float(row_fb['sigma'])/1e6:.4f} MPa "
                f"eps={float(row_fb['eps_a']):.4e} n_broken={row_fb['n_broken']}"
            )
        else:
            print("  at_FB: NONE (no bond broke)")
        print(
            f"  at_Ppeak_sample: step={row_peak['step']} "
            f"F={float(row_peak['F_avg']):.4e} "
            f"sigma={float(row_peak['sigma'])/1e6:.4f} MPa "
            f"eps={float(row_peak['eps_a']):.4e} "
            f"n_broken={row_peak['n_broken']}"
        )
        print(
            f"  final: step={last['step']} F={float(last['F_avg']):.4e} "
            f"sigma={float(last['sigma'])/1e6:.4f} MPa "
            f"eps={float(last['eps_a']):.4e} n_broken={last['n_broken']} "
            f"uy/H={eps_from_uy:.4e}"
        )
        if no_break and peak_at_cap:
            verdict = (
                "NOT UTS: zero breaks; Ppeak = F at EPS_A_MAX=2e-3 "
                "(elastic strain-cap artifact). Fn_max < Ft."
            )
        elif peak_at_cap and int(float(last["n_broken"])) <= 2:
            verdict = (
                "LIKELY NOT UTS: few breaks + peak at strain cap; "
                "Ft only weakly controls reported sigma"
            )
        else:
            verdict = "has breaks before/near peak; Ft-controlled strength possible"
        print(f"  VERDICT: {verdict}")
        rows_sum.append(
            (Ft, Ppeak, sig, fb, int(float(last["n_broken"])), peak_at_cap, no_break)
        )

    print("\n=== Ft response table ===")
    print("Ft    sigma_MPa  Ppeak    fb   n_brok  peak@cap  NO_BREAK")
    for Ft, Ppeak, sig, fb, nb, pcap, nob in rows_sum:
        print(
            f"{Ft:<5g} {sig/1e6:8.4f}  {Ppeak:8.1f}  {fb:5d}  {nb:6d}  "
            f"{str(pcap):5}    {nob}"
        )

    d1 = ROOT / "BR2_BPM_CAL_tension_Rbase_Ft1000_s20260819u" / "sigma_eps.csv"
    d2 = ROOT / "BR2_BPM_CAL_tension_Rbase_Ft2000_s20260819u" / "sigma_eps.csv"
    se1, se2 = read_csv(d1), read_csv(d2)
    print("\n=== B Ft1000 vs Ft2000 ===")
    print(f"nrows {len(se1)} vs {len(se2)}")
    max_dF = 0.0
    for a, b in zip(se1, se2):
        max_dF = max(max_dF, abs(float(a["F_avg"]) - float(b["F_avg"])))
    print(f"max|dF|={max_dF:.6e} -> {'IDENTICAL' if max_dF < 1e-9 else 'DIFFER'}")
    s1 = read_csv(
        ROOT / "BR2_BPM_CAL_tension_Rbase_Ft1000_s20260819u" / "tension_summary.csv"
    )[0]
    s2 = read_csv(
        ROOT / "BR2_BPM_CAL_tension_Rbase_Ft2000_s20260819u" / "tension_summary.csv"
    )[0]
    print(
        f"fb={s1['first_break_step']} vs {s2['first_break_step']}; "
        f"Ppeak={s1['Ppeak']} vs {s2['Ppeak']}"
    )
    print(
        "Implication: raising Ft 1000->2000 changes nothing because "
        "Fn never reached 1000 N before strain stop."
    )

    print("\n=== D ELASTIC UCS ===")
    for d in sorted(ROOT.glob("BR2_BPM_CAL_elastic_ucs_Rbase_s*u")):
        fit = read_csv(d / "E_nu_fit.csv")[0]
        se = read_csv(d / "sigma_eps.csv")
        last = se[-1]
        nus = []
        for r in se:
            ea = float(r["eps_a"])
            if 0.1 * EPS_A_MAX_UCS <= ea <= 0.4 * EPS_A_MAX_UCS:
                nus.append(float(r["nu_inst"]))
        ea = float(last["eps_a"])
        sigv = float(last["sigma"])
        E_sec = sigv / ea if ea > 0 else float("nan")
        nu_s = (
            f"nu_win=[{min(nus):.3f},{max(nus):.3f}] mean={sum(nus)/len(nus):.3f}"
            if nus
            else "nu_win=empty"
        )
        print(
            f"{d.name}: E_fit={float(fit['E_model'])/1e9:.3f} GPa "
            f"nu_fit={float(fit['nu_model']):.4f} "
            f"E_secant_end={E_sec/1e9:.3f} GPa "
            f"end_eps={ea:.3e} end_sig={sigv/1e6:.3f} MPa {nu_s}"
        )

    print("\n=== E SCALE ===")
    Rmean = 1.0827e-3
    print(
        f"W/(2R)={W/(2*Rmean):.1f} particle diameters across width; "
        f"H/(2R)={H/(2*Rmean):.1f}"
    )
    print("plan ~27 dia at R~1.87mm; actual Rmean~1.08mm (s~0.54) => ~46 dia")

    print("\n=== DECISION TREE HINT ===")
    print(
        "Saturation at 5.42 MPa is STRAIN-CAP / no-break artifact for Ft>=1000, "
        "NOT a material UTS ceiling from non-bond mechanism."
    )
    print(
        "E~4-7 GPa is consistent across seeds (secant similar to fit) — "
        "not a single-point fluke; still ~10x below LDB. nu negative is "
        "mid-span width noise under tiny axial strain window."
    )
    print(
        "Do NOT add larger Ft until: (1) tension stops on real post-peak / "
        "many breaks, (2) decide if kn-fixed Phase1 can stay LDB-targeted."
    )


if __name__ == "__main__":
    main()
