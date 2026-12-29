# Compare BR2_G0 elastic history to frozen Result/BR2_F (elastic window).
# Not bit-identity — packing/geometry/contact-onset differ (no BC on G0).
import csv
from pathlib import Path

ROOT = Path(r"d:\WK\毕业\Algorithm\Prototype\Result")
G0 = ROOT / "BR2_G0_AB" / "curve" / "history_elastic.csv"
F = ROOT / "BR2_F" / "curve" / "history.csv"
OUT = ROOT / "BR2_G0_AB" / "report"
OUT.mkdir(parents=True, exist_ok=True)

F_MAX_STEP = 130000


def load_f(path):
    rows = []
    for r in csv.DictReader(path.open()):
        step = int(float(r["step"]))
        if step > F_MAX_STEP:
            break
        if int(float(r.get("bond_break", 0))) > 0:
            break
        rows.append({
            "step": step,
            "disp": float(r["disp"]),
            "load": float(r["load"]),
            "rtop": float(r["reaction_top"]),
            "rbot": float(r["reaction_bottom"]),
            "pf_force": float(r.get("PF_force", 0)),
            "pf_active": int(float(r.get("PF_active", 0))),
            "ke": float(r.get("KE", 0)),
            "se": float(r.get("SE", 0)),
        })
    return rows


def load_g0(path):
    rows = []
    for r in csv.DictReader(path.open()):
        rows.append({
            "step": int(float(r["step"])),
            "disp": float(r["disp"]),
            "load": float(r["load"]),
            "rtop": float(r["reaction_top"]),
            "rbot": float(r["reaction_bottom"]),
            "pf_force": float(r.get("PF_force", 0)),
            "pf_active": int(float(r.get("PF_active", 0))),
            "ke": float(r.get("KE", 0)),
            "se": float(r.get("SE", 0)),
        })
    return rows


def nearest(rows, disp):
    return min(rows, key=lambda r: abs(r["disp"] - disp))


def onset(rows, thr=1.0):
    for r in rows:
        if r["load"] > thr:
            return r
    return None


def rising_after_onset(rows, o):
    if not o:
        return False
    after = [r for r in rows if r["step"] >= o["step"]]
    if not after:
        return False
    return max(r["load"] for r in after) > max(10.0, o["load"] * 1.2)


def main():
    if not G0.exists():
        raise SystemExit(f"missing {G0}")
    if not F.exists():
        raise SystemExit(f"missing {F}")

    bf = load_f(F)
    g0 = load_g0(G0)
    bf_peak = max(bf, key=lambda r: r["load"])
    g0_peak = max(g0, key=lambda r: r["load"])
    o_f, o_g = onset(bf), onset(g0)

    max_pf_f = max(r["pf_active"] for r in bf)
    max_pf_g = max(r["pf_active"] for r in g0)
    max_pf_force_f = max(r["pf_force"] for r in bf)
    max_pf_force_g = max(r["pf_force"] for r in g0)

    gates = []
    gates.append(("F_elastic_window_has_load", "PASS" if bf_peak["load"] > 1 else "FAIL"))
    gates.append(("G0_window_has_load", "PASS" if g0_peak["load"] > 1 else "FAIL"))
    gates.append(("G0_rising_after_onset", "PASS" if rising_after_onset(g0, o_g) else "FAIL"))
    gates.append(("F_rising_after_onset", "PASS" if rising_after_onset(bf, o_f) else "FAIL"))
    gates.append(("F_PF_active_pos", "PASS" if max_pf_f > 0 else "FAIL"))
    gates.append(("G0_PF_active_pos", "PASS" if max_pf_g > 0 else "FAIL"))
    gates.append(("G0_energy_nonneg",
                  "PASS" if all(r["ke"] >= -1e-18 and r["se"] >= -1e-18 for r in g0) else "FAIL"))
    gates.append(("F_energy_nonneg",
                  "PASS" if all(r["ke"] >= -1e-18 and r["se"] >= -1e-18 for r in bf) else "FAIL"))
    if o_f and o_g:
        gates.append(("onset_order_consistent_with_no_BC",
                      "PASS" if o_g["disp"] >= o_f["disp"] * 0.5 else "WARN"))
    else:
        gates.append(("onset_order_consistent_with_no_BC", "FAIL"))

    fail = any(v == "FAIL" for _, v in gates)
    verdict = "PASS_NO_ANOMALY" if not fail else "FAIL_ANOMALY"

    targets = sorted(set([
        1e-4, 2e-4, 3e-4, 3.35e-4, 5e-4,
        o_f["disp"] if o_f else 3e-4,
        o_g["disp"] if o_g else 1.6e-3,
        (o_g["disp"] + 2e-4) if o_g else 1.8e-3,
        bf_peak["disp"],
        g0_peak["disp"],
    ]))

    with (OUT / "elastic_ab_samples.csv").open("w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow([
            "disp_target",
            "F_step", "F_load", "F_rtop", "F_PF_active", "F_PF_force", "F_KE", "F_SE",
            "G0_step", "G0_load", "G0_rtop", "G0_PF_active", "G0_PF_force", "G0_KE", "G0_SE",
        ])
        for d in targets:
            rf = nearest(bf, d)
            rg = nearest(g0, d)
            w.writerow([
                d,
                rf["step"], rf["load"], rf["rtop"], rf["pf_active"], rf["pf_force"],
                rf["ke"], rf["se"],
                rg["step"], rg["load"], rg["rtop"], rg["pf_active"], rg["pf_force"],
                rg["ke"], rg["se"],
            ])

    with (OUT / "elastic_ab_gates.csv").open("w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["gate", "result"])
        for k, v in gates:
            w.writerow([k, v])
        w.writerow(["verdict", verdict])

    with (OUT / "Elastic_AB_Report.md").open("w", encoding="utf-8") as fp:
        fp.write("# Elastic A/B — BR2_G0 vs BR2_F\n\n")
        fp.write("**Purpose:** ADR024 review — G0 no-BC path not elastically dead/anomalous.\n")
        fp.write("**Not required:** P–u identity (packing / BC / onset differ).\n\n")
        fp.write("| | BR2_F | BR2_G0_AB |\n|--|--:|--:|\n")
        fp.write("| geometry | SC + BC | SC + Clip, no BC |\n")
        fp.write(f"| peak load | {bf_peak['load']:.4e} | {g0_peak['load']:.4e} |\n")
        fp.write(f"| peak disp | {bf_peak['disp']:.4e} | {g0_peak['disp']:.4e} |\n")
        if o_f and o_g:
            fp.write(f"| load onset disp | {o_f['disp']:.4e} | {o_g['disp']:.4e} |\n")
        fp.write(f"| max PF_active | {max_pf_f} | {max_pf_g} |\n")
        fp.write(f"| max PF_force | {max_pf_force_f:.3e} | {max_pf_force_g:.3e} |\n\n")
        fp.write("## Gates\n\n")
        for k, v in gates:
            fp.write(f"- `{k}`: **{v}**\n")
        fp.write(f"\n## Verdict: **{verdict}**\n\n")
        fp.write("## Notes\n\n")
        fp.write("1. BR2_F engages earlier (BC rims). G0 onset tracks plate travel over mesh/Rd gap.\n")
        fp.write("2. Absolute peak load is not an identity gate.\n")
        fp.write("3. Default driver switch still needs G0 fracture acceptance.\n")

    print("verdict", verdict)
    print("F peak", bf_peak["load"], "onset", o_f["disp"] if o_f else None)
    print("G0 peak", g0_peak["load"], "onset", o_g["disp"] if o_g else None)


if __name__ == "__main__":
    main()
