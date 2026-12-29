# -*- coding: utf-8 -*-
import csv
from pathlib import Path

U = 2.5e-4
stages_U = {"5%U": 0.05 * U, "10%U": 0.10 * U, "13%U": 0.13 * U}


def load(p):
    rows = []
    with open(p, newline="") as f:
        for row in csv.DictReader(f):
            out = {}
            for k, v in row.items():
                if k == "step":
                    out[k] = int(float(v))
                else:
                    try:
                        out[k] = float(v)
                    except ValueError:
                        out[k] = v
            rows.append(out)
    return rows


def nearest_disp(rows, target):
    return min(rows, key=lambda r: abs(r["disp"] - target))


def by_step(rows, step):
    return min(rows, key=lambda r: abs(r["step"] - step))


def pre_fb(rows, fb):
    cand = [r for r in rows if r["step"] < fb]
    return cand[-1] if cand else None


def at_fb(rows, fb):
    ge = [r for r in rows if r["step"] >= fb]
    return ge[0] if ge else by_step(rows, fb)


def metrics(r):
    n = r["contact_count"]
    so = r["sum_overlap"]
    mean_ov = so / n if n else float("nan")
    p_n = r["P_dem"] / n if n else float("nan")
    p_so = r["P_dem"] / so if so > 0 else float("nan")
    return mean_ov, p_n, p_so


def rat(a, b):
    if b is None or b != b or abs(b) == 0:
        return float("nan")
    return a / b


base = Path(__file__).resolve().parent
S = load(base / "strip_L_overlap_hist.csv")
P = load(base / "puredem_overlap_hist.csv")
print("cols:", list(S[0].keys()))

fb_s, fb_p = 15603, 19050
snaps = {
    "5%U": (nearest_disp(S, stages_U["5%U"]), nearest_disp(P, stages_U["5%U"])),
    "10%U": (nearest_disp(S, stages_U["10%U"]), nearest_disp(P, stages_U["10%U"])),
    "13%U": (nearest_disp(S, stages_U["13%U"]), nearest_disp(P, stages_U["13%U"])),
    "preFB": (pre_fb(S, fb_s), pre_fb(P, fb_p)),
    "FB": (at_fb(S, fb_s), at_fb(P, fb_p)),
    "FB+2k": (by_step(S, fb_s + 2000), by_step(P, fb_p + 2000)),
}

hdr = (
    "stage,side,step,disp,contact_count,sum_overlap,mean_overlap,max_overlap,"
    "mean_contact_force,max_contact_force,P_dem,P_over_N,P_over_sum_dn"
)
print(hdr)
out_rows = []
for name, (rs, rp) in snaps.items():
    for side, r in (("Strip", rs), ("Pure", rp)):
        mo, pn, ps = metrics(r)
        mean_dn = r.get("mean_overlap", mo)
        mean_f = r.get("mean_contact_force", r.get("mean_fn", float("nan")))
        max_f = r.get("max_contact_force", r.get("max_fn", float("nan")))
        line = (
            f"{name},{side},{r['step']},{r['disp']:.6e},{int(r['contact_count'])},"
            f"{r['sum_overlap']:.6e},{mean_dn:.6e},{r['max_overlap']:.6e},"
            f"{mean_f:.6e},{max_f:.6e},{r['P_dem']:.6e},{pn:.6e},{ps:.6e}"
        )
        print(line)
        out_rows.append(line)
    mo_s, pn_s, ps_s = metrics(rs)
    mo_p, pn_p, ps_p = metrics(rp)
    rline = (
        f"{name},Pure/Strip,—,{rp['disp']/rs['disp']:.4f},"
        f"{rat(rp['contact_count'], rs['contact_count']):.4f},"
        f"{rat(rp['sum_overlap'], rs['sum_overlap']):.4f},"
        f"{rat(mo_p, mo_s):.4f},"
        f"{rat(rp['max_overlap'], rs['max_overlap']):.4f},"
        f"—,—,"
        f"{rat(rp['P_dem'], rs['P_dem']):.4f},"
        f"{rat(pn_p, pn_s):.4f},"
        f"{rat(ps_p, ps_s):.4f}"
    )
    print(rline)
    out_rows.append(rline)

with open(base / "diag_2b_table.csv", "w", encoding="utf-8") as f:
    f.write(hdr + "\n")
    for line in out_rows:
        f.write(line + "\n")

# early-window focus for Q1/Q2 (5/10/13%)
print("\n=== Q focus early U ===")
for name in ("5%U", "10%U", "13%U", "preFB", "FB"):
    rs, rp = snaps[name]
    mo_s, pn_s, ps_s = metrics(rs)
    mo_p, pn_p, ps_p = metrics(rp)
    print(
        f"{name}: mean_dn Pure/Strip={rat(mo_p,mo_s):.3f} "
        f"sum_dn={rat(rp['sum_overlap'],rs['sum_overlap']):.3f} "
        f"P={rat(rp['P_dem'],rs['P_dem']):.3f} "
        f"P/N={rat(pn_p,pn_s):.3f} "
        f"P/sum_dn={rat(ps_p,ps_s):.3f}"
    )
