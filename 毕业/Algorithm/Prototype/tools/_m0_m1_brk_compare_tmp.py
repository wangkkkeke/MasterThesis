# -*- coding: utf-8 -*-
"""M0 vs M1 band035 fracture compare (tmp). Uncovered kept as force/P, no remap."""
import csv
import math
import re
import sys
from pathlib import Path
import importlib.util

sys.stdout.reconfigure(encoding="utf-8")
ROOT = Path(".")
RD = 0.05
FT = 500.0
FF = 2
BAND = 0.0175
POLAR_Y = 0.80
CORE_Y = 0.30
U_MAX = 3.0e-3
T_RAMP = 1.0e-3  # matches L3XBC default in driver
DT = 1.0e-8
SEEDS = [20260819, 20260820, 20260821, 20260822, 20260823]

spec = importlib.util.spec_from_file_location(
    "pks", "tools/puredem_prebreak_strata_kinematics.py"
)
pks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pks)


def load_fm():
    # Avoid executing field-metrics script's top-level print loop.
    path = Path("tools/_m0_m1_field_metrics_tmp.py")
    src = path.read_text(encoding="utf-8")
    # Truncate at the print loop
    cut = src.find('\nprint(\n    f"{\'tag\'')
    if cut < 0:
        cut = src.find("\nprint(")
    mod_src = src[:cut] if cut > 0 else src
    g = {}
    exec(compile(mod_src, str(path), "exec"), g)
    return g


fm = load_fm()


def kv_csv(path):
    d = {}
    if not path.exists():
        return d
    with open(path, encoding="utf-8", errors="replace") as f:
        for row in csv.reader(f):
            if len(row) >= 2 and row[0] != "key":
                d[row[0]] = row[1]
    return d


def zone(yf):
    if yf >= POLAR_Y:
        return "polar"
    if yf < CORE_Y:
        return "core"
    return "mid"


def pct(xs, p):
    if not xs:
        return float("nan")
    s = sorted(xs)
    k = (len(s) - 1) * p
    i = int(math.floor(k))
    j = min(i + 1, len(s) - 1)
    w = k - i
    return s[i] * (1 - w) + s[j] * w


def mean(xs):
    xs = [x for x in xs if x == x]
    return sum(xs) / len(xs) if xs else float("nan")


def closing_disp(step):
    t = step * DT
    frac = min(1.0, t / T_RAMP)
    return 2.0 * U_MAX * frac  # dual plate ±U_MAX


def parse_log(tag, seed):
    if seed == 20260819:
        name = f"_run_proto_br2_bpm_l3xbc_puredem_band035_{tag}_brk.log"
    else:
        name = f"_run_proto_br2_bpm_l3xbc_puredem_band035_{tag}_brk_s{seed}.log"
    path = ROOT / "Result" / name
    out = {}
    if not path.exists():
        return out
    txt = path.read_text(encoding="utf-8", errors="replace")
    m = re.search(r"stop after first_break_pre\+\d+ step=(\d+) broken=(\d+)", txt)
    if m:
        out["stop_step"] = int(m.group(1))
        out["broken"] = int(m.group(2))
    m = re.search(
        r"first_break n=\d+/\d+ P=([0-9.eE+-]+)/([0-9.eE+-]+)", txt
    )
    if m:
        out["P_top"] = float(m.group(1))
        out["P_bot"] = float(m.group(2))
    return out


def ledger_P_curve(led_path):
    if not led_path.exists():
        return []
    rows = list(csv.DictReader(open(led_path, encoding="utf-8", errors="replace")))
    pts = []
    for r in rows:
        step = int(float(r["step"]))
        P = 0.5 * (float(r["P_top"]) + float(r["P_bot"]))
        if P > 0:
            pts.append((step, P, closing_disp(step)))
    return pts


def stiffness_and_peak(pts, end_step):
    if not pts:
        return float("nan"), float("nan")
    pre = [p for p in pts if p[0] <= end_step]
    if not pre:
        pre = pts
    Ppeak = max(p[1] for p in pre)
    # early 30% of pre-break by step
    lim_step = max(1, int(end_step * 0.30))
    early = [p for p in pre if p[0] <= lim_step]
    if len(early) < 4:
        early = pre[: max(4, len(pre) // 3)]
    if len(early) < 2:
        return Ppeak, float("nan")
    d0, p0 = early[0][2], early[0][1]
    d1, p1 = early[-1][2], early[-1][1]
    if abs(d1 - d0) < 1e-18:
        return Ppeak, float("nan")
    return Ppeak, (p1 - p0) / (d1 - d0)


def uncovered_frac(led_path, end_step):
    if not led_path.exists():
        return float("nan")
    rows = list(csv.DictReader(open(led_path, encoding="utf-8", errors="replace")))
    good = []
    for r in rows:
        step = int(float(r["step"]))
        if step > end_step or step < max(1, end_step - 50):
            continue
        Pt = float(r["P_top"])
        Pb = float(r["P_bot"])
        if Pt < 1.0:
            continue
        if "uncovered_top" not in r:
            continue
        ut = abs(float(r["uncovered_top"]))
        ub = abs(float(r["uncovered_bot"]))
        # force uncovered / plate reaction
        ft = ut / Pt if Pt > 1e-12 else float("nan")
        fb = ub / Pb if Pb > 1e-12 else float("nan")
        if ft == ft and fb == fb:
            good.append(0.5 * (ft + fb))
    return mean(good)


def kin_at_pre(base, step):
    vtk = base / "vtk"
    out = {
        "U_polar_p95": float("nan"),
        "dLp_outer_p95": float("nan"),
        "dLp_core_p95": float("nan"),
        "vtk_step": -1,
    }
    cands = sorted(vtk.glob("Bond_step_*.vtk")) if vtk.exists() else []
    best = None
    for c in cands:
        s = int(c.stem.split("_")[-1])
        if s <= step and s > 0:
            best = s
    if best is None:
        return out
    step = best
    out["vtk_step"] = step
    b0 = vtk / "Bond_step_000000.vtk"
    bp = vtk / f"Bond_step_{step:06d}.vtk"
    p0 = vtk / "Particle_step_000000.vtk"
    pp = vtk / f"Particle_step_{step:06d}.vtk"
    if not (bp.exists() and pp.exists() and p0.exists()):
        return out
    pts0, _, _, _ = pks.parse_vtk_unstructured(p0)
    pts1, _, _, _ = pks.parse_vtk_unstructured(pp)
    Us = []
    for (x0, y0, _), (x1, y1, _) in zip(pts0, pts1):
        ay = abs(y0) / RD
        if ay < POLAR_Y:
            continue
        Us.append(math.hypot(x1 - x0, y1 - y0))
    out["U_polar_p95"] = pct(Us, 0.95)

    _, cells, cd, _ = pks.parse_vtk_unstructured(bp)
    _, cells0, _, _ = pks.parse_vtk_unstructured(b0) if b0.exists() else (None, [], {}, None)
    L = cd.get("bond_L", cd.get("bond_length", []))
    L0 = cd.get("bond_L0", [])
    ptype = cd.get("bond_pair_type", [0] * len(cells))
    active = cd.get("bond_active", [1] * len(cells))
    outer, core = [], []
    for k, ids in enumerate(cells):
        if int(ptype[k]) != FF or int(active[k]) != 1 or len(ids) < 2:
            continue
        x0, y0, _ = pts1[ids[0]]
        x1, y1, _ = pts1[ids[1]]
        mx, my = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        if abs(mx) > BAND:
            continue
        yf = abs(my) / RD
        if k < len(L) and k < len(L0) and float(L0[k]) > 0:
            dL = float(L[k]) - float(L0[k])
        elif k < len(cells0) and len(cells0[k]) >= 2:
            a, c = cells0[k][0], cells0[k][1]
            Lrest = math.hypot(pts0[a][0] - pts0[c][0], pts0[a][1] - pts0[c][1])
            dL = math.hypot(x1 - x0, y1 - y0) - Lrest
        else:
            continue
        if dL <= 0:
            continue
        if yf >= 0.60:
            outer.append(dL)
        if yf < CORE_Y:
            core.append(dL)
    out["dLp_outer_p95"] = pct(outer, 0.95)
    out["dLp_core_p95"] = pct(core, 0.95)
    return out


def one_case(tag, seed):
    base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_{tag}_brk_s{seed}u"
    field_base = ROOT / f"Result/BR2_BPM_L3XBC_PUREDEM_Rbase_band035_{tag}_s{seed}u"
    r = {"tag": tag, "seed": seed, "ok": 0}
    if not base.exists():
        r["err"] = "missing OUT"
        return r
    pf = kv_csv(base / "report/puredem_field.csv")
    if not pf:
        r["err"] = "no puredem_field"
        return r
    step = int(float(pf["step"]))
    fx = float(pf["first_break_x_over_Rd"])
    fy = float(pf["first_break_y_over_Rd"])
    yf = abs(fy)
    r.update(
        {
            "ok": 1,
            "step": step,
            "fb_id": int(float(pf["first_break_id"])),
            "x_Rd": fx,
            "y_Rd": fy,
            "abs_y_Rd": yf,
            "zone": zone(yf),
        }
    )

    brk = base / "monitor/ff_break_at_time.csv"
    fn_ft = float("nan")
    if brk.exists():
        rows = list(csv.DictReader(open(brk, encoding="utf-8", errors="replace")))
        if rows:
            fn_ft = float(rows[0]["fn_over_ft"])
    r["fn_ft"] = fn_ft

    logi = parse_log(tag, seed)
    r["broken"] = logi.get("broken", 0)
    pts = ledger_P_curve(base / "monitor/mapx_ledger.csv")
    Ppeak, K0 = stiffness_and_peak(pts, step)
    if "P_top" in logi:
        # prefer reaction at first_break from log if larger
        Ppeak = max(Ppeak if Ppeak == Ppeak else 0.0, 0.5 * (logi["P_top"] + logi["P_bot"]))
    r["Ppeak"] = Ppeak
    r["K0"] = K0
    r["unc_frac"] = uncovered_frac(base / "monitor/mapx_ledger.csv", step)

    cracks = list((base / "vtk").glob("Crack_step_*.vtk")) if (base / "vtk").exists() else []
    # count crack VTKs with content (>200 bytes empty-ish header)
    r["n_crack_vtk"] = sum(1 for c in cracks if c.stat().st_size > 200)

    kin = kin_at_pre(base, step)
    r.update(kin)

    r["R_co"] = r["E_flat"] = r["grad"] = float("nan")
    fa_path = field_base / "report/puredem_field_audit.csv"
    if fa_path.exists():
        fa = list(csv.DictReader(open(fa_path, encoding="utf-8")))[-1]
        fstep = int(float(fa["step"]))
        R, E, g, m, n = fm["metrics"](field_base, fstep)
        r["R_co"], r["E_flat"], r["grad"], r["mirror"] = R, E, g, m
    return r


def fmt(x, nd=3):
    if x != x:
        return "nan"
    return f"{x:.{nd}f}"


def main():
    rows = []
    for tag in ("m0", "m1"):
        for seed in SEEDS:
            rows.append(one_case(tag, seed))

    print("=== per-seed ===")
    print(
        f"{'tag':3} {'seed':>10} {'|y|/Rd':>7} {'zone':6} {'Fn/Ft':>6} "
        f"{'Ppeak':>8} {'K0':>10} {'brk':>3} {'unc%':>5} "
        f"{'Upol95':>9} {'dLo95':>9} {'dLc95':>9} {'R_co':>6} {'Eflat':>6}"
    )
    for r in rows:
        if not r.get("ok"):
            print(f"{r['tag']:3} {r['seed']:>10} FAIL {r.get('err','')}")
            continue
        unc_pct = 100.0 * r["unc_frac"] if r["unc_frac"] == r["unc_frac"] else float("nan")
        print(
            f"{r['tag']:3} {r['seed']:>10} {r['abs_y_Rd']:7.3f} {r['zone']:6} "
            f"{r['fn_ft']:6.3f} {r['Ppeak']:8.1f} {r['K0']:10.1e} "
            f"{r['broken']:3d} {unc_pct:5.1f} "
            f"{r['U_polar_p95']:9.2e} {r['dLp_outer_p95']:9.2e} "
            f"{r['dLp_core_p95']:9.2e} {r['R_co']:6.3f} {r['E_flat']:6.3f}"
        )

    print("\n=== 5-seed mean ===")
    print(f"{'metric':22} {'M0':>12} {'M1':>12} {'d(M1-M0)':>12}")
    keys = [
        ("abs_y_Rd", "first_break |y|/Rd"),
        ("fn_ft", "first_break Fn/Ft"),
        ("Ppeak", "Ppeak"),
        ("K0", "K0 (P-d)"),
        ("broken", "broken bonds"),
        ("unc_frac", "uncovered frac"),
        ("U_polar_p95", "polar |U| P95"),
        ("dLp_outer_p95", "outer dL+ P95"),
        ("dLp_core_p95", "core dL+ P95"),
        ("R_co", "R_co (field)"),
        ("E_flat", "E_flat (field)"),
        ("grad", "grad (field)"),
    ]
    by = {
        "m0": [r for r in rows if r["tag"] == "m0" and r.get("ok")],
        "m1": [r for r in rows if r["tag"] == "m1" and r.get("ok")],
    }
    for k, name in keys:
        m0 = mean([r[k] for r in by["m0"] if k in r])
        m1 = mean([r[k] for r in by["m1"] if k in r])
        d = m1 - m0 if m0 == m0 and m1 == m1 else float("nan")
        if k in ("Ppeak", "K0"):
            print(f"{name:22} {m0:12.4e} {m1:12.4e} {d:12.4e}")
        elif k == "unc_frac":
            print(f"{name:22} {100*m0:11.2f}% {100*m1:11.2f}% {100*d:11.2f}%")
        else:
            print(f"{name:22} {fmt(m0, 4):>12} {fmt(m1, 4):>12} {fmt(d, 4):>12}")

    print("\nzone counts:")
    for tag in ("m0", "m1"):
        zs = [r["zone"] for r in by[tag]]
        print(
            f"  {tag}: "
            + ", ".join(f"{z}={zs.count(z)}" for z in ("polar", "mid", "core"))
        )
        print(
            "    |y|/Rd: "
            + ", ".join(f"{r['seed']%100}:{r['abs_y_Rd']:.3f}" for r in by[tag])
        )


if __name__ == "__main__":
    main()
