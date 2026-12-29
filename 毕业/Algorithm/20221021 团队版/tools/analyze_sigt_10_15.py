# -*- coding: utf-8 -*-
"""Post-process sigt 10/15 MPa (and baseline 12=5MPa if available)."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
DEM = ROOT / "2026-10-02-FemDem-三维FEM-DEM"
RD, T, D = 0.0255, 0.026, 0.051
H_C, W_I, XIN, X_C = 0.003, 0.002, 0.00975, 0.003
SOFT = 0.25  # Fy < SOFT * Fpeak after peak
COMPARE_UY = [0.001, 0.002, 0.003, 0.004]  # m common displacements


def read_mon(p: Path) -> np.ndarray:
    rows = []
    with p.open(encoding="utf-8", errors="ignore") as f:
        next(f)
        for L in f:
            a = L.split(",")
            if len(a) < 17:
                continue
            rows.append(
                [float(a[0]), float(a[2]), float(a[4]), float(a[8]), float(a[16])]
            )
    return np.array(rows)  # step,t,Uy,Vy,Fy


def nearest_uy(mon: np.ndarray, uy_target: float):
    # Uy negative under compression; compare by abs
    i = int(np.argmin(np.abs(np.abs(mon[:, 2]) - abs(uy_target))))
    return mon[i]


def read_broken_mids(vtk: Path) -> np.ndarray:
    text = vtk.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while not text[i].startswith("POINTS"):
        i += 1
    n = int(text[i].split()[1])
    i += 1
    pts = np.zeros((n, 2))
    for k in range(n):
        a = text[i].split()
        pts[k] = [float(a[0]), float(a[1])]
        i += 1
    while i < len(text) and not (
        text[i].startswith("SCALARS") and "broken" in text[i].lower()
    ):
        i += 1
    i += 2
    nb = n // 2
    vals = []
    while i < len(text) and len(vals) < nb:
        if text[i].startswith("SCALARS") or text[i].startswith("VECTORS"):
            break
        s = text[i].strip()
        if s:
            vals.append(float(s))
        i += 1
    vals = np.asarray(vals[:nb])
    mids = 0.5 * (pts[0::2] + pts[1::2])
    return mids[vals > 0.5]


def zone_stats(mids: np.ndarray) -> dict:
    if len(mids) == 0:
        return {k: 0 for k in ("N", "contact", "interface", "interior", "center", "mid")}
    ax, ay = np.abs(mids[:, 0]), np.abs(mids[:, 1])
    contact = ay > (RD - H_C)
    interface = (~contact) & (ax > (XIN - W_I))
    interior = (~contact) & (~interface)
    center = interior & (ax < X_C)
    mid = interior & (ax >= X_C)
    return dict(
        N=len(mids),
        contact=int(contact.sum()),
        interface=int(interface.sum()),
        interior=int(interior.sum()),
        center=int(center.sum()),
        mid=int(mid.sum()),
    )


def find_vtk_near(out_dir: Path, step: int) -> Path | None:
    best, bd = None, None
    for p in out_dir.glob("*-dem-bonds-*.vtk"):
        try:
            s = int(p.stem.rsplit("-", 1)[-1])
        except ValueError:
            continue
        d = abs(s - step)
        if bd is None or d < bd:
            best, bd = p, d
    return best


def first_break_info(out_dir: Path) -> dict:
    """Scan early bond VTKs for first non-zero broken and zone."""
    frames = []
    for p in out_dir.glob("*-dem-bonds-*.vtk"):
        try:
            s = int(p.stem.rsplit("-", 1)[-1])
        except ValueError:
            continue
        frames.append((s, p))
    frames.sort()
    # only early + sparse until first break found
    early = [fp for fp in frames if fp[0] <= 3000000]
    for s, p in early:
        mids = read_broken_mids(p)
        if len(mids) == 0:
            continue
        z = zone_stats(mids)
        order = sorted(
            [
                ("contact", z["contact"]),
                ("interface", z["interface"]),
                ("center", z["center"]),
                ("mid", z["mid"]),
            ],
            key=lambda x: -x[1],
        )
        return {"step": s, "N": z["N"], "dom": order[0][0], "zones": z}
    return {"step": None, "N": 0, "dom": None, "zones": {}}


def energy_from_bd(bd: Path) -> dict | None:
    if not bd.is_file():
        return None
    # try header
    with bd.open(encoding="utf-8", errors="ignore") as f:
        head = f.readline().strip()
        cols = [c.strip() for c in head.replace(";", ",").split(",")]
    # look for ke/ie like names
    ke_i = ie_i = step_i = None
    for i, c in enumerate(cols):
        cl = c.lower()
        if step_i is None and ("step" in cl or "nhc" in cl):
            step_i = i
        if ke_i is None and ("kinetic" in cl or cl in ("ke", "ekin", "e_k")):
            ke_i = i
        if ie_i is None and (
            "internal" in cl or "strain" in cl or cl in ("ie", "ein", "e_i", "pot")
        ):
            ie_i = i
    if ke_i is None and ie_i is None:
        return {"available": False, "header": cols[:20]}
    return {"available": True, "header": cols, "ke_i": ke_i, "ie_i": ie_i, "step_i": step_i}


def analyze_case(tag: str, sigt_mpa: float, out_dir: Path, mon_alt: Path | None = None):
    print("=" * 68)
    print(f"{tag}  sig_t={sigt_mpa} MPa  out={out_dir.name if out_dir else mon_alt}")
    print("=" * 68)
    if out_dir and out_dir.is_dir():
        mon_p = out_dir / "zMonitor-Node-plate_top.csv"
        bd = out_dir / f"z-BD-{out_dir.name.replace('out-','')}.csv"
        if not bd.is_file():
            bds = list(out_dir.glob("z-BD-*.csv"))
            bd = bds[0] if bds else bd
    else:
        raise SystemExit(f"missing {out_dir}")

    mon = read_mon(mon_p)
    step, t, uy, vy, fy = mon.T
    i_pk = int(np.argmax(np.abs(fy)))
    fy_pk, uy_pk, step_pk = fy[i_pk], uy[i_pk], step[i_pk]
    # soft after peak
    after = fy[i_pk:]
    soft_idx = None
    for j in range(len(after)):
        if abs(after[j]) < SOFT * abs(fy_pk):
            # require sustained: next 50 points mostly below
            win = after[j : j + 50]
            if len(win) >= 10 and np.mean(np.abs(win) < SOFT * abs(fy_pk)) > 0.8:
                soft_idx = i_pk + j
                break
    soft_ok = soft_idx is not None
    step_end, uy_end, fy_end = step[-1], uy[-1], fy[-1]
    sig_app = 2 * abs(fy_pk) / (np.pi * D * T)
    status = "COMPLETE_SOFT" if soft_ok else "INCOMPLETE_NO_SOFT"
    if step_end < 12e6 - 1:
        status = "INCOMPLETE_LT_12e6"

    print(
        f"  end_step={step_end:.0f}  Vy={vy[-1]}  dt~{t[-1]/max(step_end,1):.3e}  "
        f"Uy_end={uy_end*1e3:.3f}mm  status={status}"
    )
    print(
        f"  Fy_peak={fy_pk:.1f} N @ step={step_pk:.0f}  Uy_peak={uy_pk*1e3:.3f} mm"
    )
    print(f"  nominal_sigma_t={sig_app/1e6:.3f} MPa  (2P/piDt)")
    print(f"  Fy_end={fy_end:.1f} N  residual/peak={fy_end/fy_pk:.3f}")
    if soft_ok:
        print(
            f"  soft(<{SOFT}*peak) first at step={step[soft_idx]:.0f} "
            f"Uy={uy[soft_idx]*1e3:.3f}mm Fy={fy[soft_idx]:.1f}"
        )
    else:
        print(f"  soft criterion NOT met by end (threshold {SOFT}*|Fy_peak|)")

    print("  load at common |Uy|:")
    for u in COMPARE_UY:
        r = nearest_uy(mon, u)
        print(
            f"    |Uy|~{abs(r[2])*1e3:.3f}mm (target {u*1e3:.1f})  "
            f"step={r[0]:.0f} Fy={r[4]:.1f}  Fy/Fy_peak={r[4]/fy_pk:.3f}"
        )

    # zones at peak / post / ~12e6
    for label, starget in [
        ("peak", int(step_pk)),
        ("post_soft_or_end", int(step[soft_idx]) if soft_ok else int(step_end)),
        ("checkpoint_12e6", 12000000),
    ]:
        vtk = find_vtk_near(out_dir, starget)
        if vtk is None:
            print(f"  zones[{label}]: no vtk near {starget}")
            continue
        actual = int(vtk.stem.rsplit("-", 1)[-1])
        z = zone_stats(read_broken_mids(vtk))
        N = z["N"] or 1
        print(
            f"  zones[{label}] vtk_step={actual} broken={z['N']}: "
            f"contact={z['contact']}({100*z['contact']/N:.0f}%) "
            f"iface={z['interface']}({100*z['interface']/N:.0f}%) "
            f"interior={z['interior']}({100*z['interior']/N:.0f}%) "
            f"[center={z['center']} mid={z['mid']}]"
        )

    fb = first_break_info(out_dir)
    print(
        f"  first_break: step={fb['step']} N={fb['N']} dominant={fb['dom']} zones={fb['zones']}"
    )

    en = energy_from_bd(bd)
    if en is None:
        print("  energy: BD missing")
    elif not en.get("available"):
        print(f"  energy: BD has no clear KE/IE columns; header sample={en.get('header')}")
    else:
        print(f"  energy: columns present ke_i={en['ke_i']} ie_i={en['ie_i']}")

    return dict(
        tag=tag,
        sigt=sigt_mpa,
        status=status,
        fy_pk=float(fy_pk),
        uy_pk=float(uy_pk),
        step_pk=float(step_pk),
        fy_end=float(fy_end),
        uy_end=float(uy_end),
        step_end=float(step_end),
        sig_app=float(sig_app),
        soft_ok=soft_ok,
        fy_at_2mm=float(nearest_uy(mon, 0.002)[4]),
    )


def analyze_baseline12_zip():
    """Optional: baseline 5MPa from earlier collect zip monitor."""
    import zipfile

    zpath = ROOT / "out-12brazil_vstrip_arc_lscirc_r050_collect.zip"
    # may not exist; try DEM collect from earlier analysis path
    cands = [
        ROOT / "out-12brazil_vstrip_arc_lscirc_r050_collect.zip",
        DEM / "out-12brazil_vstrip_arc_lscirc_r050_collect.zip",
        ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "out-12brazil_vstrip_arc_lscirc_r050_collect.zip",
    ]
    # Also the peak csv from earlier session at ROOT
    peak = ROOT / "out-12brazil_vstrip_arc_lscirc_r050_peak.csv"
    # Use zip if present
    for zp in cands:
        if zp.is_file():
            with zipfile.ZipFile(zp) as z:
                name = [n for n in z.namelist() if "plate_top" in n][0]
                raw = z.read(name).decode("utf-8", "ignore")
            tmp = ROOT / "scans" / "sigt_scan_from12" / "_tmp_mon_12.csv"
            tmp.parent.mkdir(parents=True, exist_ok=True)
            tmp.write_text(raw, encoding="utf-8")
            mon = read_mon(tmp)
            i_pk = int(np.argmax(np.abs(mon[:, 4])))
            fy_pk, uy_pk = mon[i_pk, 4], mon[i_pk, 2]
            sig = 2 * abs(fy_pk) / (np.pi * D * T)
            print("=" * 68)
            print("baseline case12 (=sig_t 5MPa) from collect zip")
            print(
                f"  Fy_peak={fy_pk:.1f} Uy_peak={uy_pk*1e3:.3f}mm "
                f"sigma={sig/1e6:.3f}MPa end_step={mon[-1,0]:.0f} Fy_end={mon[-1,4]:.1f}"
            )
            print(f"  Fy@2mm={nearest_uy(mon,0.002)[4]:.1f}")
            return dict(
                tag="12_5MPa",
                sigt=5,
                fy_pk=float(fy_pk),
                uy_pk=float(uy_pk),
                sig_app=float(sig),
                fy_at_2mm=float(nearest_uy(mon, 0.002)[4]),
                status="REF",
            )
    if peak.is_file():
        print("baseline peak csv:", peak.read_text(encoding="utf-8").strip())
    return None


def main():
    rows = []
    # 05: scan case lives in unsuffixed out-12..._r050 (same sig_t as case12)
    d05 = DEM / "out-12brazil_vstrip_arc_lscirc_r050"
    if (d05 / "zMonitor-Node-plate_top.csv").is_file():
        rows.append(analyze_case("sigt_05MPa", 5, d05))
    else:
        ref = analyze_baseline12_zip()
        if ref:
            rows.append(ref)
    for mpa in (10, 15):
        d = DEM / f"out-12brazil_vstrip_arc_lscirc_r050_sigt_{mpa}MPa"
        rows.append(analyze_case(f"sigt_{mpa}MPa", mpa, d))

    print("\n" + "=" * 68)
    print("SUMMARY")
    print("=" * 68)
    print(
        f"{'case':<12} {'status':<22} {'Fy_pk':>8} {'Uy_pkmm':>8} {'sigMPa':>8} "
        f"{'Fy@2mm':>8} {'Fy_end':>8} {'end/pk':>8}"
    )
    for r in rows:
        end = r.get("fy_end", float("nan"))
        pk = r["fy_pk"]
        print(
            f"{r['tag']:<12} {r.get('status','?'):<22} {pk:8.1f} {r['uy_pk']*1e3:8.3f} "
            f"{r['sig_app']/1e6:8.3f} {r.get('fy_at_2mm',float('nan')):8.1f} "
            f"{end:8.1f} {end/pk if pk else float('nan'):8.3f}"
        )
    # scaling note
    if len(rows) >= 2:
        print("\nFy_peak vs sig_t (relative to first row):")
        r0 = rows[0]
        for r in rows:
            print(
                f"  {r['tag']}: sig_t_ratio={r['sigt']/r0['sigt']:.2f}  "
                f"Fy_ratio={r['fy_pk']/r0['fy_pk']:.2f}  "
                f"Uy_pk_mm={r['uy_pk']*1e3:.3f}"
            )


if __name__ == "__main__":
    main()
