# -*- coding: utf-8 -*-
"""05 MPa FemDem version regression: old baseline vs latest out (NOT xin135).

Checks run completion, vy/dt/step, Fy-Uy/Fy-step/Ek overlay, bond-break timing.
Does not start solver; does not edit physics.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
OLD = dict(
    tag="old_baseline",
    out=DEM / "out-12brazil_vstrip_arc_lscirc_r050",
    stem="12brazil_vstrip_arc_lscirc_r050",
    inp=DEM / "12brazil_vstrip_arc_lscirc_r050.inp",
    expected_peak_step=3_400_000,
    expected_peak_Fy=2300.0,
    expected_peak_Uy=2.04e-3,
)
NEW = dict(
    tag="new_femdem_05MPa",
    out=DEM / "out-12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
    stem="12brazil_vstrip_arc_lscirc_r050_sigt_05MPa",
    inp=ROOT / "scans" / "sigt_scan_from12" / "sigt_05MPa" / "12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp",
)
NOTES = ROOT / "scans" / "sigt_05MPa_version_regress"
FIG = NOTES / "figures"
NOTES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

XIN, RD = 0.00975, 0.0255
H_CENTER = 0.003  # |x|<3mm mid corridor


def write_csv(path, rows, fields=None):
    if not rows:
        return
    if fields is None:
        ks = set()
        for r in rows:
            ks |= set(r.keys())
        fields = sorted(ks)
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def parse_inp(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    out = {}
    for k, L in enumerate(lines):
        if L.startswith("*TimeStepSize") and k + 1 < len(lines):
            out["dt_line"] = lines[k + 1]
            nums = re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", lines[k + 1])
            # field after -6 flag historically is dt; also capture 6.47e-8-like values
            out["dt_candidates"] = [float(x) for x in nums if float(x) > 0]
        if L.startswith("*step"):
            out["step_cmd"] = L
            m = re.search(r"(\d+)", L)
            out["nstep_target"] = int(m.group(1)) if m else None
        if L.startswith("*MaterialParticle") and k + 1 < len(lines):
            out["MP"] = lines[k + 1]
            a = [x.strip() for x in lines[k + 1].split(",") if x.strip()]
            # known layout: ... 0.8, sig_t, 0.2, tau_s ...
            try:
                i = a.index("0.8")
                out["sig_t"] = float(a[i + 1])
                out["tau_s"] = float(a[i + 3])
            except Exception:
                out["sig_t"] = out["tau_s"] = None
        if L.startswith("*FixBoundary=plate_top") and k + 1 < len(lines) and lines[k + 1].startswith("2,"):
            out["vy_row"] = lines[k + 1]
            out["vy"] = float(lines[k + 1].split(",")[1])
    return out


def read_bd(out: Path, stem: str):
    p = out / f"z-BD-{stem}.csv"
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        hdr = [h.strip() for h in next(f).split(",")]
        for L in f:
            a = [x.strip() for x in L.split(",")]
            if len(a) >= 8:
                rows.append([float(x) for x in a[:8]])
    A = np.asarray(rows, float)
    return hdr, A  # step,Uy,Fy,sigma,Ek,Es,Eg,E


def read_mon_top(out: Path):
    p = out / "zMonitor-Node-plate_top.csv"
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        next(f)
        for L in f:
            a = L.split(",")
            if len(a) >= 17:
                # nhcstep, ncmstep, t, Ux,Uy,..., Vy, ..., Fy
                rows.append(
                    [
                        float(a[0]),
                        float(a[1]),
                        float(a[2]),
                        float(a[4]),
                        float(a[8]),
                        float(a[16]),
                    ]
                )
    return np.asarray(rows, float)  # nhc,ncm,t,Uy,Vy,Fy


def read_mhis(out: Path):
    p = out / "zmhis.csv"
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        next(f)
        for L in f:
            a = L.split(",")
            if len(a) >= 5:
                rows.append([float(a[0]), float(a[1]), float(a[2]), float(a[4])])
    return np.asarray(rows, float)  # nhc,ncm,t,Ek


def console_diag(out: Path, stem: str):
    p = out / f"zConsolePrint-{stem}.dat"
    text = p.read_text(encoding="utf-8", errors="ignore") if p.is_file() else ""
    steps = [int(x) for x in re.findall(r"step:\s+(\d+)", text)]
    last = steps[-1] if steps else None
    finished_kw = any(
        s in text.lower()
        for s in ("calculation finished", "job finished", "normal end", "end of analysis", "计算完成", "正常结束")
    )
    # abrupt if last lines still mid-step chatter without end marker
    tail = text[-800:] if text else ""
    return dict(
        console_exists=p.is_file(),
        n_step_prints=len(steps),
        last_console_step=last,
        finished_keyword=finished_kw,
        tail_preview=tail.replace("\n", " | ")[-400:],
    )


def list_outputs(out: Path, stem: str):
    files = list(out.glob("*"))
    kinds = {
        "dem_bonds": len(list(out.glob(f"{stem}-dem-bonds-*.vtk"))),
        "dem_particles": len(list(out.glob(f"{stem}-dem-particles-*.vtk"))),
        "fem_like": len([p for p in files if re.search(r"fem|continuum|C3D|Damage|stress", p.name, re.I)]),
        "fragment_csv": len(list(out.glob(f"{stem}-fragment-*.csv"))),
        "has_BD": (out / f"z-BD-{stem}.csv").is_file(),
        "has_mhis": (out / "zmhis.csv").is_file(),
        "has_mon_top": (out / "zMonitor-Node-plate_top.csv").is_file(),
        "has_mon_bot": (out / "zMonitor-Node-plate_bot.csv").is_file(),
        "n_files": len([p for p in files if p.is_file()]),
    }
    # sample fem filenames
    fem_names = sorted(
        p.name
        for p in files
        if p.is_file() and re.search(r"fem|Damage|stress|continuum|fragment", p.name, re.I)
    )[:20]
    kinds["fem_name_samples"] = ";".join(fem_names)
    return kinds


def bond_frame_steps(out: Path, stem: str):
    return sorted(int(p.stem.rsplit("-", 1)[-1]) for p in out.glob(f"{stem}-dem-bonds-*.vtk"))


def count_bonds_vtk(path: Path) -> int:
    # binary or ascii: look for CELLS / LINES n
    raw = path.read_bytes()
    # try ascii markers
    for key in (b"LINES ", b"CELLS ", b"CONNECTIVITY "):
        i = raw.find(key)
        if i >= 0:
            chunk = raw[i : i + 80].decode("ascii", errors="ignore")
            m = re.search(r"(?:LINES|CELLS)\s+(\d+)", chunk)
            if m:
                return int(m.group(1))
    # binary VTK: POINTS n then later CELLS
    m = re.search(br"LINES\s+(\d+)", raw)
    if m:
        return int(m.group(1))
    m = re.search(br"CELLS\s+(\d+)", raw)
    if m:
        return int(m.group(1))
    return -1


def infer_dt_from_bd(bd, vy):
    """Estimate effective |dt| from early BD rows: Uy ≈ |vy|*dt*step."""
    if len(bd) < 3 or abs(vy) < 1e-12:
        return None
    # use rows with step>=1000
    est = []
    for row in bd[1:8]:
        step, uy = row[0], abs(row[1])
        if step > 0 and uy > 0:
            est.append(uy / (abs(vy) * step))
    return float(np.median(est)) if est else None


def peak_of(bd, step_hi=None):
    A = bd
    if step_hi is not None:
        A = A[A[:, 0] <= step_hi]
    if len(A) == 0:
        return None
    i = int(np.argmax(A[:, 2]))
    return dict(step=float(A[i, 0]), Uy=float(A[i, 1]), Fy=float(A[i, 2]), Ek=float(A[i, 4]), i=i)


def first_bond_break(steps, counts):
    if not steps or not counts or counts[0] < 0:
        return None
    n0 = counts[0]
    for s, n in zip(steps, counts):
        if n >= 0 and n < n0:
            return dict(step=s, n_bonds=n, broken_from_first=n0 - n)
    return dict(step=None, n_bonds=n0, broken_from_first=0)


def spatialize_breaks(out, stem, step_a, step_b, r_guess=5e-4):
    """Broken bonds proxy: bonds present at a but not b, using endpoint midpoints.

    Uses ASCII/binary-agnostic: parse POINTS from both frames; match by nearest.
    For speed/robustness: if VTK binary hard, skip and return None.
    """
    # Prefer particle VTK disp for spatial class later; here use bond endpoints if ascii
    pa = out / f"{stem}-dem-bonds-{step_a}.vtk"
    pb = out / f"{stem}-dem-bonds-{step_b}.vtk"
    if not pa.is_file() or not pb.is_file():
        return None

    def read_points_cells(path):
        raw = path.read_bytes()
        # ascii POINTS
        if b"DATASET" in raw[:200] or b"POINTS" in raw[:500]:
            try:
                text = raw.decode("utf-8", errors="ignore").splitlines()
            except Exception:
                return None, None
            pts = []
            cells = []
            mode = None
            n_expect = 0
            for L in text:
                if L.startswith("POINTS"):
                    mode = "P"
                    n_expect = int(L.split()[1])
                    continue
                if L.startswith("LINES") or L.startswith("CELLS"):
                    mode = "C"
                    continue
                if mode == "P":
                    a = L.split()
                    if len(a) >= 3:
                        try:
                            pts.append([float(a[0]), float(a[1]), float(a[2])])
                        except ValueError:
                            mode = None
                    if len(pts) >= n_expect:
                        mode = None
                elif mode == "C":
                    a = L.split()
                    if len(a) >= 3:
                        try:
                            # LINES: 2 i j
                            if int(a[0]) == 2:
                                cells.append((int(a[1]), int(a[2])))
                        except ValueError:
                            pass
            if not pts:
                return None, None
            return np.asarray(pts, float), cells
        return None, None

    Pa, Ca = read_points_cells(pa)
    Pb, Cb = read_points_cells(pb)
    if Pa is None or Pb is None:
        return dict(note="bonds VTK not ASCII-parseable; skip spatial this frame pair", ok=False)

    def keys(P, C):
        # bond id by quantized midpoint
        outk = set()
        mids = []
        for i, j in C:
            if i >= len(P) or j >= len(P):
                continue
            m = 0.5 * (P[i] + P[j])
            mids.append(m)
            q = tuple(np.round(m * 1e7).astype(int))
            outk.add(q)
        return outk, np.asarray(mids, float) if mids else np.zeros((0, 3))

    Ka, Ma = keys(Pa, Ca)
    Kb, Mb = keys(Pb, Cb)
    broken_q = Ka - Kb
    # recover approx mids from Ma by quantization
    broken = []
    if len(Ma):
        for m in Ma:
            q = tuple(np.round(m * 1e7).astype(int))
            if q in broken_q:
                broken.append(m)
    B = np.asarray(broken, float) if broken else np.zeros((0, 3))
    n = len(B)
    if n == 0:
        return dict(ok=True, n_broken_proxy=0, center_frac=None, iface_frac=None)
    center = np.abs(B[:, 0]) < H_CENTER
    iface = (np.abs(B[:, 0]) > (XIN - 0.002)) & (np.abs(B[:, 0]) < (XIN + 0.002))
    return dict(
        ok=True,
        n_broken_proxy=n,
        center_frac=float(center.mean()),
        iface_frac=float(iface.mean()),
        note="geo midpoints of bonds lost between frames; NOT solver event log",
    )


def main():
    rows_end = []
    curves = {}
    peaks = {}
    bond_stats = {}

    for cfg in (OLD, NEW):
        tag = cfg["tag"]
        out, stem, inp = cfg["out"], cfg["stem"], cfg["inp"]
        assert out.is_dir(), out
        pin = parse_inp(inp)
        bd_hdr, bd = read_bd(out, stem)
        mon = read_mon_top(out)
        mhis = read_mhis(out)
        cons = console_diag(out, stem)
        outs = list_outputs(out, stem)
        steps_b = bond_frame_steps(out, stem)
        # subsample bond counts (every frame for new; stride for old)
        stride = 1 if len(steps_b) <= 80 else max(1, len(steps_b) // 60)
        use_steps = steps_b[::stride]
        if steps_b and steps_b[-1] not in use_steps:
            use_steps.append(steps_b[-1])
        counts = []
        for s in use_steps:
            counts.append(count_bonds_vtk(out / f"{stem}-dem-bonds-{s}.vtk"))
        fb = first_bond_break(use_steps, counts)

        vy = pin.get("vy", -0.05)
        dt_eff = infer_dt_from_bd(bd, vy)
        dt_inp = None
        if pin.get("dt_candidates"):
            # prefer 1.2e-8-like
            cands = pin["dt_candidates"]
            dt_inp = min(cands, key=lambda x: abs(x - 1.2e-8))

        last_step_bd = float(bd[-1, 0]) if len(bd) else None
        last_uy = float(bd[-1, 1]) if len(bd) else None
        last_fy = float(bd[-1, 2]) if len(bd) else None
        peak = peak_of(bd)
        peaks[tag] = peak

        # completion judgment
        target = pin.get("nstep_target")
        reached_old_peak_uy = (last_uy is not None) and (abs(last_uy) >= 0.98 * OLD["expected_peak_Uy"])
        # normal end if console finished OR last_step >= target
        normal_end = bool(cons["finished_keyword"]) or (
            last_step_bd is not None and target is not None and last_step_bd >= target - 1
        )
        # also check gap console vs bd
        incomplete = (not normal_end) or (target is not None and last_step_bd is not None and last_step_bd < 0.5 * target)

        uy_from_kin = None
        if dt_eff is not None and last_step_bd is not None:
            uy_from_kin = abs(vy) * dt_eff * last_step_bd

        rows_end.append(
            dict(
                tag=tag,
                out=str(out),
                vy=vy,
                dt_inp_near_1p2e8=dt_inp,
                dt_eff_from_BD=dt_eff,
                dt_ratio_eff_over_inp=(dt_eff / dt_inp) if (dt_eff and dt_inp) else None,
                nstep_target=target,
                last_BD_step=last_step_bd,
                last_console_step=cons["last_console_step"],
                last_Uy_m=last_uy,
                last_Uy_mm=(last_uy * 1e3) if last_uy is not None else None,
                Uy_kin_mm=(uy_from_kin * 1e3) if uy_from_kin else None,
                last_Fy_N=last_fy,
                peak_step=peak["step"] if peak else None,
                peak_Uy_mm=(peak["Uy"] * 1e3) if peak else None,
                peak_Fy_N=peak["Fy"] if peak else None,
                reached_ref_peak_Uy_2p04mm=reached_old_peak_uy,
                console_finished_keyword=cons["finished_keyword"],
                normal_end=normal_end,
                likely_incomplete=incomplete,
                sig_t=pin.get("sig_t"),
                tau_s=pin.get("tau_s"),
                n_bond_vtk=outs["dem_bonds"],
                n_part_vtk=outs["dem_particles"],
                n_fem_like=outs["fem_like"],
                fem_samples=outs["fem_name_samples"],
                first_break_step=fb["step"] if fb else None,
                bonds_at_first_frame=counts[0] if counts else None,
                bonds_at_last_sampled=counts[-1] if counts else None,
                mon_last_t=float(mon[-1, 2]) if len(mon) else None,
                mon_last_Vy=float(mon[-1, 4]) if len(mon) else None,
                mon_last_Uy=float(mon[-1, 3]) if len(mon) else None,
                note_dt="Compare Uy not raw step if dt_eff differs",
            )
        )
        curves[tag] = dict(bd=bd, mon=mon, mhis=mhis, bond_steps=use_steps, bond_counts=counts)
        bond_stats[tag] = dict(fb=fb, steps=use_steps, counts=counts)

        # save per-case curve downsample
        step_ds = max(1, len(bd) // 2000)
        write_csv(
            NOTES / f"curve_{tag}_BD_downsampled.csv",
            [
                dict(step=float(r[0]), Uy_m=float(r[1]), Fy_N=float(r[2]), Ek_J=float(r[4]))
                for r in bd[::step_ds]
            ],
        )

    write_csv(NOTES / "run_endpoint_and_params.csv", rows_end)

    # --- overlays on Uy and step ---
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.2), dpi=140)
    for tag, style in (("old_baseline", "-"), ("new_femdem_05MPa", "--")):
        bd = curves[tag]["bd"]
        axes[0, 0].plot(np.abs(bd[:, 1]) * 1e3, bd[:, 2], style, lw=1.0, label=tag)
        axes[0, 1].plot(bd[:, 0] / 1e6, bd[:, 2], style, lw=1.0, label=tag)
        axes[1, 0].plot(np.abs(bd[:, 1]) * 1e3, bd[:, 4], style, lw=1.0, label=tag)
        bs, bc = bond_stats[tag]["steps"], bond_stats[tag]["counts"]
        if bs and bc and bc[0] >= 0:
            broken = [bc[0] - c if c >= 0 else np.nan for c in bc]
            axes[1, 1].plot(np.asarray(bs) / 1e6, broken, style + "o", ms=3, lw=0.8, label=tag)
    axes[0, 0].axvline(2.04, color="0.5", ls=":", label="old peak Uy~2.04mm")
    axes[0, 0].set_xlabel("|Uy| (mm)")
    axes[0, 0].set_ylabel("Fy (N)")
    axes[0, 0].set_title("Fy–Uy")
    axes[0, 0].legend(fontsize=8)
    axes[0, 1].axvline(3.4, color="0.5", ls=":", label="old peak step 3.4M")
    axes[0, 1].set_xlabel("step / 1e6")
    axes[0, 1].set_ylabel("Fy (N)")
    axes[0, 1].set_title("Fy–step (raw; dt may differ)")
    axes[0, 1].legend(fontsize=8)
    axes[1, 0].set_xlabel("|Uy| (mm)")
    axes[1, 0].set_ylabel("Ek (J)")
    axes[1, 0].set_title("Ek–Uy")
    axes[1, 0].legend(fontsize=8)
    axes[1, 1].set_xlabel("step / 1e6")
    axes[1, 1].set_ylabel("broken bonds vs frame0")
    axes[1, 1].set_title("DEM bond loss (VTK count proxy)")
    axes[1, 1].legend(fontsize=8)
    fig.suptitle("05 MPa FemDem version regress (strip case; NOT xin135)")
    fig.tight_layout()
    fig.savefig(FIG / "Fy_Uy_step_Ek_bonds_overlay.png")
    plt.close(fig)

    # common-Uy compare: interpolate old/new Fy on Uy grid up to min max|Uy|
    bd_o, bd_n = curves["old_baseline"]["bd"], curves["new_femdem_05MPa"]["bd"]
    u_o, f_o = np.abs(bd_o[:, 1]), bd_o[:, 2]
    u_n, f_n = np.abs(bd_n[:, 1]), bd_n[:, 2]
    u_max = min(u_o.max(), u_n.max())
    grid = np.linspace(0, u_max, 400)
    # ensure monotonic for interp by averaging duplicates
    def prep(u, f):
        order = np.argsort(u)
        u, f = u[order], f[order]
        # unique
        uu, idx = np.unique(u, return_index=True)
        return uu, f[idx]

    uo, fo = prep(u_o, f_o)
    un, fn = prep(u_n, f_n)
    fo_i = np.interp(grid, uo, fo)
    fn_i = np.interp(grid, un, fn)
    rel = (fn_i - fo_i) / np.maximum(np.abs(fo_i), 1.0)
    write_csv(
        NOTES / "Fy_compare_on_common_Uy.csv",
        [
            dict(Uy_mm=float(g * 1e3), Fy_old=float(a), Fy_new=float(b), rel_diff=(b - a) / max(abs(a), 1.0))
            for g, a, b in zip(grid[::4], fo_i[::4], fn_i[::4])
        ],
    )
    # metrics on common range
    peak_o_c = peak_of(bd_o[np.abs(bd_o[:, 1]) <= u_max + 1e-12])
    peak_n_c = peak_of(bd_n[np.abs(bd_n[:, 1]) <= u_max + 1e-12])
    rms = float(np.sqrt(np.mean((fn_i - fo_i) ** 2)))
    max_abs = float(np.max(np.abs(fn_i - fo_i)))

    # spatial break between early frames if possible
    spat_rows = []
    for tag, cfg in (("old_baseline", OLD), ("new_femdem_05MPa", NEW)):
        steps = bond_stats[tag]["steps"]
        if len(steps) >= 2:
            # first drop frame vs frame0
            c0 = bond_stats[tag]["counts"][0]
            pair = None
            for s, c in zip(steps, bond_stats[tag]["counts"]):
                if c >= 0 and c0 >= 0 and c < c0:
                    pair = (steps[0], s)
                    break
            if pair is None and len(steps) >= 2:
                pair = (steps[0], steps[min(5, len(steps) - 1)])
            sp = spatialize_breaks(cfg["out"], cfg["stem"], pair[0], pair[1])
            spat_rows.append(dict(tag=tag, step_a=pair[0], step_b=pair[1], **(sp or {"ok": False})))
    if spat_rows:
        write_csv(NOTES / "bond_break_spatial_proxy.csv", spat_rows)

    # short conclusions
    new_row = rows_end[1]
    old_row = rows_end[0]
    # verdict
    if new_row["likely_incomplete"] and not new_row["reached_ref_peak_Uy_2p04mm"]:
        gate = (
            "INCOMPLETE_RUN: new case stopped before reference peak Uy; "
            "do NOT discuss material strength from new peak yet."
        )
        code = "incomplete_hold_peak_compare"
    elif new_row["dt_eff_from_BD"] and old_row["dt_eff_from_BD"] and abs(new_row["dt_eff_from_BD"] / old_row["dt_eff_from_BD"] - 1) > 0.2:
        gate = (
            "DT_MISMATCH: effective dt from BD differs >20%; compare on Uy axis only; "
            "investigate solver dt vs inp before attributing Fy differences to FemDem version."
        )
        code = "dt_mismatch_investigate"
    else:
        # compare peaks on common Uy
        fy_rel = abs(peak_n_c["Fy"] - peak_o_c["Fy"]) / max(abs(peak_o_c["Fy"]), 1.0)
        if fy_rel < 0.1 and rms < 0.15 * abs(peak_o_c["Fy"]):
            gate = "CURVES_SIMILAR on common Uy range (provisional); still not xin135."
            code = "provisional_similar"
        else:
            gate = "CURVES_DIFFER on common Uy; investigate version/algorithm before xin135."
            code = "curves_differ"

    write_csv(
        NOTES / "short_conclusions.csv",
        [
            dict(
                item="scope",
                answer="old out-12brazil...r050 vs new out-...sigt_05MPa; NOT xin135_reweld",
                code="scope",
            ),
            dict(
                item="new_endpoint",
                answer=(
                    f"last_step={new_row['last_BD_step']}; target={new_row['nstep_target']}; "
                    f"Uy={new_row['last_Uy_mm']:.3f}mm; normal_end={new_row['normal_end']}; "
                    f"console_finished={new_row['console_finished_keyword']}"
                ),
                code="ok" if new_row["normal_end"] else "warn",
            ),
            dict(
                item="dt_check",
                answer=(
                    f"old dt_eff={old_row['dt_eff_from_BD']}; new dt_eff={new_row['dt_eff_from_BD']}; "
                    f"inp both ~1.2e-8; mon Vy new={new_row['mon_last_Vy']}"
                ),
                code="warn" if code.startswith("dt_") else "ok",
            ),
            dict(
                item="peak_ref_old",
                answer=f"documented ~step3.4e6 Fy~2300N Uy~2.04mm; measured peak_step={old_row['peak_step']} Fy={old_row['peak_Fy_N']:.1f} Uy_mm={old_row['peak_Uy_mm']:.3f}",
                code="",
            ),
            dict(
                item="peak_new_so_far",
                answer=f"peak_step={new_row['peak_step']} Fy={new_row['peak_Fy_N']:.1f} Uy_mm={new_row['peak_Uy_mm']:.3f}; reached_2.04mm={new_row['reached_ref_peak_Uy_2p04mm']}",
                code="",
            ),
            dict(
                item="common_Uy_compare",
                answer=(
                    f"Uy_max_common={u_max*1e3:.3f}mm; peakFy_old={peak_o_c['Fy']:.1f} peakFy_new={peak_n_c['Fy']:.1f}; "
                    f"RMS_dFy={rms:.1f}N max|dFy|={max_abs:.1f}N"
                ),
                code="",
            ),
            dict(
                item="bonds",
                answer=(
                    f"old first_break={bond_stats['old_baseline']['fb']}; "
                    f"new first_break={bond_stats['new_femdem_05MPa']['fb']}"
                ),
                code="",
            ),
            dict(
                item="outputs_new",
                answer=f"fem_like={new_row['n_fem_like']}; samples={new_row['fem_samples']}",
                code="",
            ),
            dict(item="verdict", answer=gate, code=code),
            dict(
                item="next",
                answer="If incomplete: continue/restart to pass Uy>=2.04mm before strength talk; if dt_eff≠inp: check new FemDem time-step control.",
                code="action",
            ),
        ],
        ["item", "answer", "code"],
    )

    print("VERDICT", code)
    print(gate)
    for r in rows_end:
        print(
            r["tag"],
            "last_step",
            r["last_BD_step"],
            "Uy_mm",
            r["last_Uy_mm"],
            "dt_eff",
            r["dt_eff_from_BD"],
            "peakFy",
            r["peak_Fy_N"],
            "incomplete",
            r["likely_incomplete"],
        )
    print("common Uy mm", u_max * 1e3, "RMS", rms, "maxabs", max_abs)


if __name__ == "__main__":
    main()
